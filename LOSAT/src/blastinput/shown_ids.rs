//! Whether LOSAT shows the ids of a run under `-parse_deflines` as NCBI does ([`ShownIds`]): the one
//! rule that refuses the finds which LOSAT writes since line RG-XT items qloc-ownid and X7-2g-R3, in
//! a run whose reports show an id otherwise. Every such find was refused before, so such a run is
//! refused as before.

use std::hash::{BuildHasher, Hash, Hasher};
use std::sync::{Mutex, MutexGuard, PoisonError};

use rustc_hash::{FxBuildHasher, FxHashMap, FxHashSet, FxHasher};

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::query_batch::RefusedFormats;
use crate::report::db_subject::{is_acc_ver, text_accession};
use crate::report::query_bioseq::{FoundWriter, FoundWriters};
use crate::seqid::mask_handle::{
    general_info_id, handle_is_own, info_doc_type, info_letters, info_spelling, packed_family,
    InfoSpelling, PackedFamily,
};
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::{exact_handle_key, OwnKeys};

/// The ids of a run that LOSAT shows another way than NCBI, with a find or without:
/// - of a query that LOSAT reads as a repeat of an earlier one of its scope
///   (`query_batch::Meets::Repeat`), by an id of one accession and version (or number) in another
///   handle (`gb|X.1|` after `gb|X.1|NAMEA`), which NCBI's scope holds beside it; or that has an id
///   of an earlier one beside ids of its own and another best id;
/// - of a record, a sequence or a query that repeats no other, with an id that its handle gives back
///   in another spelling, the one that NCBI read first ([`NamedId`]): the type of a
///   packed GenBank, EMBL or DDBJ accession is that of the first id of its prefix, number of digits
///   and version (`gb|Y.1|` for `emb|Y.1|` after `gb|X.1|`), the letters of a name or a patent those
///   of the first (`NAMEA` for `namea`), and so those of a general id past its first 64, whatever its
///   number;
/// - of a query that NCBI dropped from its scope before its report, which its own id finds as a
///   database sequence;
/// - in BLASTN's archive, of a masked query whose accession without its version is bound to another
///   one, of which NCBI posts a warning that the archive holds
///   (`report::query_bioseq::check_unposted_synonyms`);
/// - in SAM without a `-query_loc` range, of a sequence written as itself whose display id finds a
///   query of which LOSAT does not tell that NCBI shows it (`report::query_bioseq::check`; under a
///   range such a sequence is refused where a row shows it);
/// - of a `-subject` record that LOSAT finds as one query where NCBI's scope takes another
///   (`query_batch::SubjectFinds::resolve`).
///
/// A query that repeats an earlier one's handle is shown by that one's id, so its own spelling shows
/// in the formats of [`NamesIn`] alone.
///
/// A run without a find writes them as before (line RG-XT item query-repeat-other-handle). These
/// finds are refused beside them, where the second of the two comes, the find or the id:
/// - of a sequence found by its Seq-align id in a `-query_loc` search: at the find's check
///   (`report::query_bioseq::check`), at a later batch's reading
///   (`query_batch::QueryScopes::add_batch_records`) or at a later reported sequence;
/// - of a `-subject` record that is found by its Seq-align id as several queries, of which a report
///   shows the one that NCBI's scope takes: likewise;
/// - of a `-subject` record that LOSAT refused with #2498 in every run
///   (`query_batch::SubjectFinds::resolve`, `query_batch::refused_with_2498`), or in a description line
///   that LOSAT refused or wrote with another title before
///   (`report::query_bioseq::FoundShown::wrote_before`), or at a later batch's reading.
///
/// Each format of a library call is refused as its command line alone: the finds that the
/// description lines alone write ([`RefusedFormats::Lines`]) refuse no other format
/// (`report::query_bioseq::refuse_shown_batch`), nor their own beside an id that their reports do not
/// show another way: `emb|X.1|` that NCBI holds as `gb`, but of DELTABLAST under a range
/// ([`RefusedFormats::of_lines`]).
///
/// An ordinary run keeps none of it (`query_batch::QueryScopes::with_query_range`,
/// `query_batch::QueryScopes::with_subject_ids`), and one that notes its ids keeps nothing of a query
/// but of a name with a lower-case letter, and of two queries of one scope with one id; the library's calls
/// of one run share theirs (`query_batch::BatchScope`), as NCBI's one process does.
#[derive(Debug, Default)]
pub(crate) struct ShownIds {
    noted: Mutex<Noted>,
}

/// What the refusals of a run name ([`ShownIds`]), after the batch or the sequence that brings the
/// second of the two.
pub(crate) const REFUSED: &str =
    "comes in a run that reports a sequence found as a query and that has ids which NCBI BLAST+ \
     shows in the type, name or record that it read first";

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1540-1546, 1855-1860
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:362, 1331-1356
/// The formats in which NCBI names a query of a `-subject` search that repeats an earlier one's
/// handle by that one's id where LOSAT writes the query's own (NCBI BLAST+ 2.17.0, 2026-12-28).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct NamesIn {
    /// Outfmt 8, 9, 11 and 12, where the query spells the handle otherwise (`emb|X.1|` after
    /// `gb|X.1|`): the Seq-aligns are rebuilt by the handles, whose id is the first one read.
    pub(crate) aligns: bool,
    /// SAM, where the first query has no text id, by which SAM names both (`report::sam::fasta_sam_id`),
    /// and the query spells the handle otherwise (`pat|us|..` after `pat|US|..`).
    pub(crate) sam: bool,
}

impl NamesIn {
    /// Whether the format of `writer` is one of these.
    fn has(self, writer: &FoundWriter<'_>) -> bool {
        match writer {
            FoundWriter::Annots | FoundWriter::SubjectArchive => self.aligns,
            FoundWriter::Sam { .. } => self.sam,
            _ => false,
        }
    }
}

/// What the ids and the finds of a run read so far tell ([`ShownIds`]): the one answer to which of a
/// call's formats is refused, by its find ([`RefusedFormats`]) and by how it names a query ([`NamesIn`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct ShownVerdict {
    /// Whether a find was written that every format writes, every one but the archive, or the
    /// description lines alone.
    found: bool,
    found_but_archive: bool,
    found_lines: bool,
    /// Whether an id shows another way in NCBI's reports, in the formats of [`NamesIn`] alone, and in the
    /// description lines: not a type, nor the letters of a name beside an accession, which they do not
    /// write, nor of two queries of one title and one sequence.
    misread: bool,
    names: NamesIn,
    lines: bool,
}

impl ShownVerdict {
    /// Whether the format of `writer` is refused, as its command line alone.
    pub(crate) fn refuses(self, writer: &FoundWriter<'_>) -> bool {
        let found =
            self.found || self.found_but_archive && RefusedFormats::ButArchive.made_by(writer);
        found && (self.misread || self.names.has(writer))
            || self.found_lines && self.lines && RefusedFormats::Lines.made_by(writer)
    }

    /// Whether every format is refused, whichever a call writes.
    pub(crate) fn refuses_every(self) -> bool {
        self.found && self.misread
    }

    /// Whether some format is refused.
    pub(crate) fn refuses_some(self) -> bool {
        let NamesIn { aligns, sam } = self.names;
        (self.found || self.found_but_archive) && (self.misread || aligns || sam)
            || self.found_lines && self.lines
    }

    /// Whether a format of the call `writers` is refused, or a call of none; without them some format.
    pub(crate) fn refuses_call(self, writers: Option<&FoundWriters<'_>>) -> bool {
        writers.map_or(self.refuses_some(), |writers| {
            self.refuses_every() || writers.writers.iter().any(|writer| self.refuses(writer))
        })
    }

    /// Whether a report wrote a find.
    fn wrote_find(self) -> bool {
        self.found || self.found_but_archive || self.found_lines
    }

    /// Notes an id that NCBI shows in the spelling of an earlier one, with `lines` in the description lines
    /// too; of a query that repeats an earlier one (`repeats`) in the formats of [`NamesIn`] alone.
    fn note_spelling(&mut self, repeats: bool, lines: bool) {
        match repeats {
            true => self.names.aligns = true,
            false => self.note(true, lines),
        }
    }

    /// Notes, where `misread`, an id that shows another way, with `lines` in the description lines too.
    fn note(&mut self, misread: bool, lines: bool) {
        self.misread |= misread;
        self.lines |= misread && lines;
    }
}

#[derive(Debug, Default)]
struct Noted {
    verdict: ShownVerdict,
    /// Whether the `-subject` records are noted.
    records: bool,
    /// Whether a query of the scope has an id of an earlier one.
    met: bool,
    /// The queries that `firsts` does not hold yet, with their ids: read where a report wrote a find, or at
    /// the end of a scope in which a query met another. Of a scope those queries alone are listed that have an
    /// id of an earlier one, after the first with it (`query_batch::QueryScopes::add_records`).
    unread: Vec<QueryRead>,
    unread_ids: Vec<IdRead>,
    /// By the scope's key of an id (`seqid::defline_set::scope_keys`), the id of the first query listed of
    /// the scope with it, and that query.
    firsts: FxHashMap<u64, (u64, QueryRead)>,
    /// By the key of a handle (`exact_handle_key`), the first query listed of the scope with it, as which
    /// NCBI shows a later one (every query of a handle but the first of its key has an id of an earlier one).
    handles: FxHashMap<u64, ShownQuery>,
    /// The number of queries noted.
    count: usize,
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:936-966, 1161-1185
    /// The type (`ParsedSeqId::alternative`) first read of the packed accessions of one tree, prefix,
    /// digit count and version, which keep one (GenBank, EMBL and DDBJ share a tree): of the family last
    /// asked, and of all where the run has several.
    last: Option<(PackedFamily, u8)>,
    types: FxHashMap<PackedFamily, u8>,
    /// The ids read of the other handles that do not give back what they are asked by.
    named: NamedIds,
    /// Holds a name while its hash is made ([`name_hash`]).
    name: Vec<u8>,
}

/// The ids of a run whose handle does not give back the letters that it is asked by: a text id with a
/// name or an accession of more than 64 letters, a patent's, and a long local or general id's. Two text ids
/// of one name and handle differ in the letter case of the name alone, so one of the two has a lower-case
/// letter: of the queries, most of which no report names again, those alone are listed, 8 bytes each, and of
/// the others a bit of the key. They are compared once a report writes a find ([`Self::read`]), by their
/// spelling, not by a hash of it ([`NamedId`]).
#[derive(Debug, Default)]
struct NamedIds {
    /// In the order read: the sequences and records, the queries that [`may_be_first`], and those whose
    /// key one of these has.
    unread: Vec<NamedId>,
    /// The sequences and records of `unread`, each once.
    shown: FxHashSet<NamedId>,
    /// By handle, the letters of the first id read ([`NamedId`]).
    first: FxHashMap<u64, u32>,
    /// The scope's keys of the ids listed.
    kept: KeyBits,
    /// The scope's keys of the queries' ids that are not listed.
    upper: KeyBits,
    /// The spellings that an id's bits do not hold ([`NamedId::spelling`]).
    long: LongSpellings,
}

impl NamedIds {
    /// The letters of [`Self::first`] where a query of a bit was the first, of a name without a lower-case
    /// letter.
    const UPPER: u32 = u32::MAX;

    /// Notes the id `id`, of the scope's key `key`, of a query or not; `repeats`: of a query that repeats an
    /// earlier one.
    fn note(&mut self, id: &ParsedSeqId, key: u64, of_query: bool, repeats: bool) {
        if !of_query || may_be_first(id) {
            self.kept.insert(key);
        } else {
            self.upper.insert(key);
            if !self.kept.has(key) {
                return;
            }
        }
        let Some(mut named) = NamedId::of(id, key, &mut self.long) else {
            return;
        };
        // A record in the letters of such a query, noted after the queries, shows as itself.
        named.set(NamedId::AFTER_UPPER, lower_name(id) && self.upper.has(key));
        named.set(NamedId::REPEATS, repeats);
        if of_query || named.letters() == NamedId::UNTOLD || self.shown.insert(named) {
            self.unread.push(named);
        }
    }

    /// Notes in `verdict` which of the ids noted since the last call NCBI shows in the letters of one read
    /// before, or LOSAT does not tell ([`KeyBits`]: only for a name with a lower-case letter).
    fn read(&mut self, verdict: &mut ShownVerdict) {
        use std::collections::hash_map::Entry;
        self.shown.clear();
        for named in self.unread.drain(..) {
            let misread = match self.first.entry(named.handle()) {
                Entry::Vacant(place) => {
                    let upper = named.has(NamedId::AFTER_UPPER);
                    place.insert(if upper { Self::UPPER } else { named.letters() });
                    upper
                }
                // Two ids of one hash count as one handle: of two that spell alike either may stand for
                // both, and two that do not, or of which one comes after a query of a bit, are refused.
                Entry::Occupied(first) => {
                    named.is_other(*first.get()) || named.has(NamedId::AFTER_UPPER)
                }
            };
            if misread {
                verdict.note_spelling(named.has(NamedId::REPEATS), named.has(NamedId::LINES));
            }
        }
    }

    /// Whether the handle of the id `named`, which is read, shows it in the letters of an earlier one.
    fn shows_first(&self, named: NamedId) -> bool {
        (self.first.get(&named.handle())).is_some_and(|&first| named.is_other(first))
    }
}

// NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:161-170, 193-200, 300-312
// (`m_Variant`, the letter case, which `operator==` does not compare and `GetSeqId` gives back)
/// An id as [`NamedIds`] lists it: 40 bits of its handle's hash, and in 21 what NCBI shows of it in the
/// spelling of the first id of its handle that its scope read, exactly ([`Self::spelling`]): the letters of a
/// name, a patent whole, and of any id the letters after its first 64 (`mask_handle::info_letters`; of a
/// general id those of its database, whatever its number, `mask_handle::general_info_id`). So two ids of one
/// handle that are spelled apart never compare alike, whatever the hash: no find is written on a hash taken
/// for equality. Two handles of one hash may be refused as one. A handle keeps the type (`gb`, `emb`, `dbj`)
/// and the release of a name, and gives back the letter case of an accession, a local or general id and a
/// PDB id (NCBI BLAST+ 2.17.0, 2026-12-28).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct NamedId(u64);

impl NamedId {
    /// A query that is not listed has its key, or a key of its bit.
    const AFTER_UPPER: u64 = 1;
    /// Description lines show its letters: not those of a name beside an accession.
    const LINES: u64 = 2;
    /// It is of a query that repeats an earlier one, whose id the reports show for it.
    const REPEATS: u64 = 4;
    const FLAGS: u32 = 3;
    const HANDLE: u32 = 40;
    /// The letters whose case the other bits hold but one, which tells the number of a spelling
    /// ([`LongSpellings`]).
    const LETTERS: u32 = 64 - Self::HANDLE - Self::FLAGS - 1;
    /// The first number of the spellings that the bits do not hold.
    const LONG: u32 = 1 << Self::LETTERS;
    /// A spelling past the last number of those: LOSAT does not tell whether two of a handle are spelled
    /// alike.
    const UNTOLD: u32 = 2 * Self::LONG - 1;

    /// The id `id` of the scope's key `key`, which holds all of the handle of a name but its type, the name and
    /// the release; `None` where the handle gives back all of it.
    fn of(id: &ParsedSeqId, key: u64, long: &mut LongSpellings) -> Option<Self> {
        let handle = match id.textseq().filter(|_| !long_accession(id)) {
            Some(text) => {
                let name = text.name.as_ref()?;
                let mut handle = FxHasher::default();
                (key, id.alternative(), &text.release).hash(&mut handle);
                for letter in name {
                    handle.write_u8(letter.to_ascii_uppercase());
                }
                handle.finish()
            }
            None if handle_is_own(id) => return None,
            None => exact_handle_key(&general_info_id(id))?,
        };
        // The high bits of a product depend on every bit of the hash.
        let mix = |hash: u64| (hash ^ (hash >> 32)).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        let handle = mix(handle) >> (64 - Self::HANDLE) << (64 - Self::HANDLE);
        let letters = u64::from(Self::spelling(id, long)) << Self::FLAGS;
        let mut named = Self(handle | letters);
        let lines = id.textseq().is_none_or(|text| text.accession.is_none());
        named.set(Self::LINES, lines);
        Some(named)
    }

    /// Which of the letters that the handle of `id` does not give back (`mask_handle::info_letters`) are in
    /// lower case, a bit each from the first (0: none); where one past [`Self::LETTERS`] is, or beside a
    /// patent's document type, the number of that spelling in `long`.
    fn spelling(id: &ParsedSeqId, long: &mut LongSpellings) -> u32 {
        let mut bits = 0;
        let held = info_letters(id).enumerate().all(|(at, lower)| {
            let held = at < Self::LETTERS as usize;
            bits |= if held { u32::from(lower) << at } else { 0 };
            held || !lower
        });
        if held && info_doc_type(id).is_none() {
            return bits;
        }
        let next = Self::LONG + long.len() as u32;
        let spelling = info_spelling(id).unwrap_or_default();
        match long.get(&spelling) {
            Some(&number) => number,
            None if next == Self::UNTOLD => next,
            None => *long.entry(spelling).or_insert(next),
        }
    }

    fn handle(self) -> u64 {
        self.0 >> (64 - Self::HANDLE)
    }

    fn letters(self) -> u32 {
        (self.0 << Self::HANDLE >> (Self::HANDLE + Self::FLAGS)) as u32
    }

    /// Whether its letters are others than those of the first id of its handle, `first`, or LOSAT does not
    /// tell.
    fn is_other(self, first: u32) -> bool {
        match first {
            NamedIds::UPPER => self.letters() != 0,
            first => first != self.letters() || first == Self::UNTOLD,
        }
    }

    fn has(self, flag: u64) -> bool {
        self.0 & flag != 0
    }

    fn set(&mut self, flag: u64, set: bool) {
        self.0 |= if set { flag } else { 0 };
    }
}

/// The number of each spelling that a [`NamedId`]'s bits do not hold, from [`NamedId::LONG`] on in the order
/// read: names of one form share one.
type LongSpellings = FxHashMap<InfoSpelling, u32>;

/// Whether the text id `id` has a name with a lower-case letter.
fn lower_name(id: &ParsedSeqId) -> bool {
    let name = id.textseq().and_then(|text| text.name.as_ref());
    name.is_some_and(|name| name.iter().any(u8::is_ascii_lowercase))
}

/// Whether `id` is a text id whose handle may not hold the case of all letters of its accession.
fn long_accession(id: &ParsedSeqId) -> bool {
    let accession = id.textseq().and_then(|text| text.accession.as_ref());
    accession.is_some_and(|accession| accession.len() > 64)
}

/// Whether the id `id` is listed of a query too ([`NamedIds`]): a name with a lower-case letter, a text id
/// whose accession's letters its handle does not hold all, and every other one.
fn may_be_first(id: &ParsedSeqId) -> bool {
    id.textseq().is_none() || lower_name(id) || long_accession(id)
}

/// A set of keys in 64 KiB, made with its first key: it holds every key inserted, and may hold
/// others.
#[derive(Debug, Default)]
struct KeyBits(Box<[u64]>);

impl KeyBits {
    const WORDS: usize = 1 << 13;

    /// The word and the bit of `key`.
    fn place(key: u64) -> (usize, u64) {
        let bit = key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 45;
        ((bit >> 6) as usize, 1 << (bit & 63))
    }

    fn insert(&mut self, key: u64) {
        if self.0.is_empty() {
            self.0 = vec![0; Self::WORDS].into();
        }
        let (word, bit) = Self::place(key);
        self.0[word] |= bit;
    }

    fn has(&self, key: u64) -> bool {
        let (word, bit) = Self::place(key);
        self.0.get(word).is_some_and(|held| held & bit != 0)
    }
}

/// A query that the scope holds.
#[derive(Clone, Copy, Debug)]
struct QueryRead {
    /// The hashes of the query's best id as it is written, of that id's handle, and of its name in SAM
    /// ([`name_hash`]).
    best: u64,
    best_handle: Option<u64>,
    name: u64,
    shown: ShownQuery,
    /// How many ids it has.
    ids: u32,
    searched: bool,
    repeats: bool,
    /// Its best id, where that may show in the letters of an earlier one ([`NamedIds::shows_first`]).
    best_named: Option<NamedId>,
    /// Whether the best id is an accession with its version, by which SAM names the query.
    named_by_version: bool,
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

/// An id of a [`QueryRead`]: the scope's key of it, and that of its own handle (`exact_handle_key`; 0
/// for an id without one).
#[derive(Clone, Copy, Debug)]
struct IdRead {
    key: u64,
    handle: u64,
}

impl QueryRead {
    /// Whether this is the query `other`, or one whose best id and name are written alike.
    fn is_as(&self, other: &QueryRead) -> bool {
        self.best == other.best && self.name == other.name
    }
}

/// The hash of the name in SAM (`report::seqid::SeqId::sam_name`) of the text Seq-id that names a query
/// of the ids `query` whose best id is no accession with a version (`text_accession`); 0 where it has
/// none. `buffer` holds the name meanwhile.
fn name_hash(query: &BelievedIds, buffer: &mut Vec<u8>) -> u64 {
    let Some(id) = text_accession(&query.ids) else {
        return 0;
    };
    buffer.clear();
    crate::report::seqid::SeqId::Db(id).sam_name(buffer);
    FxBuildHasher.hash_one(&buffer[..]).max(1)
}

impl Noted {
    /// Reads the names noted, then the queries of `unread`: whether a searched one shows another way than
    /// NCBI's.
    fn read(&mut self) {
        use std::collections::hash_map::Entry;
        self.named.read(&mut self.verdict);
        let mut ids = self.unread_ids.drain(..);
        for query in self.unread.drain(..) {
            // The first query that has one of its ids, whether another one has another of them, whether
            // one of its ids is new, whether each that is not has the first one's handle, and whether the
            // description lines show each first one, as LOSAT does, like the first query with the handle of
            // this one's best id, as which NCBI shows it.
            let mut first: Option<QueryRead> = None;
            let (mut one, mut new, mut same) = (true, false, true);
            let mut alike = true;
            for id in ids.by_ref().take(query.ids as usize) {
                if id.handle != 0 {
                    self.handles.entry(id.handle).or_insert(query.shown);
                }
                match self.firsts.entry(id.key) {
                    Entry::Vacant(place) => {
                        place.insert((id.handle, query));
                        new = true;
                    }
                    Entry::Occupied(held) => {
                        let &(handle, held) = held.get();
                        one &= first.is_none_or(|first| first.is_as(&held));
                        same &= handle == id.handle && handle != 0;
                        let best = query.best_handle.and_then(|best| self.handles.get(&best));
                        alike &= best.unwrap_or(&query.shown).is_as(held.shown);
                        first.get_or_insert(held);
                    }
                }
            }
            let verdict = &mut self.verdict;
            match first {
                // LOSAT shows the query as the first one.
                Some(first) if query.repeats => {
                    let other = query.searched && (new || !one || !same);
                    verdict.note(other, new || !alike);
                    // An accession with its version names the query as it is; for another id SAM takes
                    // the text id of the Bioseq that the scope finds for it, the first query's, else the
                    // id as its handle gives it back.
                    let otherwise = || {
                        query
                            .best_named
                            .is_some_and(|id| self.named.shows_first(id))
                    };
                    let named = query.named_by_version || first.name != 0 || !otherwise();
                    verdict.names.sam |= !named;
                }
                first => {
                    let other = first.is_some_and(|first| !same || !one || !first.is_as(&query));
                    verdict.note(query.searched && other, !alike);
                }
            }
        }
    }

    /// Notes the id `id` as NCBI read it, of a query with the scope's key `query` where it has one, or of a
    /// sequence or record (`None`); `repeats`: of a query that repeats an earlier one.
    #[inline]
    fn note_spelling(&mut self, id: &ParsedSeqId, query: Option<Option<u64>>, repeats: bool) {
        let named = match id.textseq() {
            Some(text) => text.name.is_some() || long_accession(id),
            None => !handle_is_own(id),
        };
        if !named {
            // Of the other ids a packed accession's handle alone does not give back what it is asked by.
            if packed_family(id).is_some_and(|family| self.keeps_type(family, id.alternative())) {
                self.verdict.note_spelling(repeats, false);
            }
            return;
        }
        let key = || OwnKeys::of(id).keys().first().copied();
        let Some(key) = query.flatten().or_else(key) else {
            return;
        };
        self.named.note(id, key, query.is_some(), repeats);
        if self.verdict.wrote_find() {
            self.named.read(&mut self.verdict);
        }
    }

    /// Notes the type `read` of an accession of the family `family`; whether the family has another.
    fn keeps_type(&mut self, family: PackedFamily, read: u8) -> bool {
        match self.last {
            Some((last, first)) if last == family => read != first,
            last => {
                self.types.extend(last);
                let first = *self.types.get(&family).unwrap_or(&read);
                self.last = Some((family, first));
                read != first
            }
        }
    }

    /// Notes the ids `ids` of a `-subject` record or a database sequence, which show as they are
    /// written.
    fn note_sequence<'i>(&mut self, ids: impl Iterator<Item = &'i ParsedSeqId>) {
        ids.for_each(|id| self.note_spelling(id, None, false));
    }
}

/// [`ReadAs::contents`] of a query of the title `title` and the letters `letters`.
pub(crate) fn contents_of(title: &[u8], letters: &[u8]) -> u64 {
    FxBuildHasher.hash_one((title, letters)).max(1)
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
    /// Notes how the ids of a query record, its own ones, are spelled that NCBI's reader reads
    /// (`repeats`: that repeats an earlier one, whose id the reports show for it but in the formats of
    /// [`NamesIn`]). `keys`: the scope's keys of its ids, in their order.
    pub(crate) fn note_spellings(&mut self, query: &BelievedIds, repeats: bool, keys: &[u64]) {
        // Not every id has a key.
        let each = keys.len() == query.ids.len();
        for (at, id) in query.ids.iter().enumerate() {
            let key = keys.get(at).filter(|_| each).copied();
            self.0.note_spelling(id, Some(key), repeats);
        }
    }

    /// Notes that LOSAT does not tell how the queries of the scope show.
    pub(crate) fn note_untold(&mut self) {
        self.0.verdict.note(true, true);
    }

    /// Notes the ids of a query record, its own ones, that NCBI's reader adds to its scope, in the order
    /// read. An id of a repeat that the earlier query does not have (`gi|7|gb|X.1|` after `gb|X.1|`) is
    /// shown another way. `keys`: the scope's keys of its ids, in their order.
    pub(crate) fn note(&mut self, query: &BelievedIds, read: ReadAs, keys: &[u64]) {
        let noted = &mut *self.0;
        noted.met |= read.met;
        // Not every id has a key.
        let each = keys.len() == query.ids.len();
        let mut ids = 0;
        for (at, id) in query.ids.iter().enumerate() {
            let key = match each {
                true => Some(keys[at]),
                false => OwnKeys::of(id).keys().first().copied(),
            };
            if let Some(key) = key {
                let handle = exact_handle_key(id).unwrap_or(0);
                noted.unread_ids.push(IdRead { key, handle });
                ids += 1;
            }
        }
        let name = name_hash(query, &mut noted.name);
        let shown = ShownQuery {
            number: noted.count,
            contents: read.contents,
        };
        noted.count += 1;
        let best_key = OwnKeys::of(&query.best).keys().first().copied();
        let long = &mut noted.named.long;
        let best_named = best_key.and_then(|key| NamedId::of(&query.best, key, long));
        noted.unread.push(QueryRead {
            best: FxBuildHasher.hash_one(&query.best),
            best_handle: exact_handle_key(&query.best),
            name,
            shown,
            ids,
            searched: read.searched,
            repeats: read.repeats,
            best_named,
            named_by_version: is_acc_ver(&query.best),
        });
        if noted.verdict.wrote_find() {
            noted.read();
        }
    }
}

impl ShownIds {
    fn noted(&self) -> MutexGuard<'_, Noted> {
        self.noted.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The notes of a batch's queries ([`QueryNotes::note`]).
    pub(crate) fn of_queries(&self) -> QueryNotes<'_> {
        QueryNotes(self.noted())
    }

    /// The scope of the queries noted ends (`query_batch::QueryScopeSpan::Batch`).
    pub(crate) fn end_scope(&self) {
        let mut noted = self.noted();
        if std::mem::take(&mut noted.met) {
            noted.read();
        }
        noted.unread.clear();
        noted.unread_ids.clear();
        noted.firsts.clear();
        noted.handles.clear();
    }

    /// Whether the caller gives the ids of the run's `-subject` records now ([`Self::note_record`]):
    /// once a run.
    pub(crate) fn takes_records(&self) -> bool {
        !std::mem::replace(&mut self.noted().records, true)
    }

    /// Notes the ids `ids` of a `-subject` record.
    pub(crate) fn note_record(&self, ids: &[ParsedSeqId]) {
        self.noted().note_sequence(ids.iter());
    }

    /// Notes the ids `ids` of a database sequence that a report shows, and with `takes_query` that
    /// NCBI shows it for the reporting query, which its scope dropped; which formats are refused there.
    pub(crate) fn note_shown_sequence<'i>(
        &self,
        ids: impl Iterator<Item = &'i ParsedSeqId>,
        takes_query: bool,
    ) -> ShownVerdict {
        let mut noted = self.noted();
        noted.verdict.note(takes_query, true);
        noted.note_sequence(ids);
        noted.verdict
    }

    /// Notes that the reports `of` write a find; which formats are refused there.
    pub(crate) fn note_find(&self, of: RefusedFormats) -> ShownVerdict {
        let mut noted = self.noted();
        match of {
            RefusedFormats::Lines => noted.verdict.found_lines = true,
            RefusedFormats::ButArchive => noted.verdict.found_but_archive = true,
            _ => noted.verdict.found = true,
        }
        noted.read();
        noted.verdict
    }

    /// Whether the run has read an id of the family `family`.
    pub(crate) fn has_read_family(&self, family: &PackedFamily) -> bool {
        let noted = self.noted();
        noted.types.contains_key(family) || noted.last.is_some_and(|(last, _)| last == *family)
    }

    /// Notes that an id shows another way in a report without description lines.
    pub(crate) fn note_otherwise(&self) {
        self.noted().verdict.note(true, false);
    }

    /// The number of queries whose ids are listed.
    #[cfg(test)]
    pub(crate) fn listed(&self) -> usize {
        self.noted().count
    }

    /// What the refusal of a batch whose queries are noted reads.
    pub(crate) fn verdict(&self) -> ShownVerdict {
        self.noted().verdict
    }
}

#[cfg(test)]
#[path = "shown_ids_tests.rs"]
mod tests;
