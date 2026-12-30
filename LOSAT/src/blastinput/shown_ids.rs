//! Whether LOSAT shows the ids of a run under `-parse_deflines` as NCBI does ([`ShownIds`]): the one
//! rule that refuses the finds which LOSAT writes since line RG-XT item qloc-ownid, in a run whose
//! other reports show an id otherwise. Every such find was refused before, so such a run is refused
//! as before.

use std::hash::{BuildHasher, Hash, Hasher};
use std::sync::{Mutex, MutexGuard, PoisonError};

use rustc_hash::{FxBuildHasher, FxHashMap, FxHashSet, FxHasher};

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::query_batch::RefusedFormats;
use crate::seqid::mask_handle::{packed_family, PackedFamily};
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::{exact_handle_key, OwnKeys};

/// The ids of a run that LOSAT shows another way than NCBI, with a find or without:
/// - of a query that LOSAT reads as a repeat of an earlier one of its scope
///   (`query_batch::Meets::Repeat`), by an id of one accession and version (or number) in another
///   handle (`gb|X.1|` after `gb|X.1|NAMEA`), which NCBI's scope holds beside it, or with another
///   best id, which NCBI's messages show;
/// - of a handle that NCBI read before in another spelling, which the handle gives back
///   ([`NamedId`]);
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

#[derive(Debug, Default)]
struct Noted {
    /// Whether a report wrote a find, whether the `-subject` archive did too
    /// ([`RefusedFormats::ButArchive`]), and whether the description lines alone wrote one.
    found: bool,
    found_archive: bool,
    found_lines: bool,
    /// Whether an id shows another way in NCBI's reports, and whether in those with description lines:
    /// not a type, nor the letters of a name beside an accession, which they do not write, nor of two
    /// queries of one title and one sequence.
    misread: bool,
    misread_lines: bool,
    /// Whether the `-subject` records are noted.
    records: bool,
    /// By the scope's key of an id (`seqid::defline_set::scope_keys`), of the first query of the scope with
    /// it: the hash of the id and of the query's best one, as they are written, and the query as LOSAT
    /// shows a later one that repeats it. Of a scope those queries alone are read that have an id of an
    /// earlier one, after the first with it, which each batch is given again
    /// (`query_batch::MetQueries::list`): it is kept for a batch.
    queries: FxHashMap<u64, (u64, ShownQuery)>,
    /// By the key of an id's handle, by which NCBI finds the query, the first query of the scope with it, as
    /// which NCBI shows a later one: where that is the first of the scope's key too, for the batch, else
    /// (another handle of one accession and version, or name) for the scope.
    handles: FxHashMap<u64, ShownQuery>,
    other_handles: FxHashMap<u64, ShownQuery>,
    /// The number of queries read.
    #[cfg(test)]
    count: usize,
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:936-966, 1161-1185
    /// The type (`ParsedSeqId::alternative`) first read of the packed accessions of one tree, prefix,
    /// digit count and version, which keep one (GenBank, EMBL and DDBJ share a tree): of the family last
    /// asked, and of all where the run has several.
    last: Option<(PackedFamily, u8)>,
    types: FxHashMap<PackedFamily, u8>,
    /// The ids read of the other handles that do not give back what they are asked by.
    named: NamedIds,
}

/// The ids of a run whose handle does not give back the letters that it is asked by: a text id with a
/// name, and a patent's. Two text ids of one handle differ in the letter case of the name alone, so one of
/// the two has a lower-case letter: of the queries, most of which no report names again, those alone are
/// listed, 8 bytes each (a name of more than 20 letters 16 or more), and of the others a bit of the key. They
/// are compared once a report writes a find ([`Self::read`]), by their spelling, not by a hash of it
/// ([`NamedId`]).
#[derive(Debug, Default)]
struct NamedIds {
    /// In the order read: the sequences and records, the queries with a lower-case letter
    /// ([`may_be_first`]), and those whose key one of these has, each as [`NamedId::list`] writes it.
    unread: Vec<u64>,
    /// The sequences and records of `unread`, each once.
    shown: FxHashSet<NamedId>,
    /// By handle, the letters of the first id read ([`NamedId`]).
    first: FxHashMap<u64, u32>,
    /// The scope's keys of the ids listed.
    kept: KeyBits,
    /// The scope's keys of the queries' ids that are not listed.
    upper: KeyBits,
    /// The spellings that an id's 21 bits do not hold ([`NamedId::list`]).
    long: LongSpellings,
}

impl NamedIds {
    /// The letters of [`Self::first`] where a query of a bit was the first, of a name without a lower-case
    /// letter.
    const UPPER: u32 = u32::MAX;

    /// Notes the id `id` of the scope's key `key`, of a query or not; `lines`: whether description lines
    /// show its letters.
    fn note(&mut self, id: &ParsedSeqId, key: u64, of_query: bool, lines: bool) {
        let lower = may_be_first(id);
        if !of_query || lower {
            self.kept.insert(key);
        } else {
            self.upper.insert(key);
            if !self.kept.has(key) {
                return;
            }
        }
        // A record in the letters of such a query, noted after the queries, shows as itself.
        let after_upper = lower && id.textseq().is_some() && self.upper.has(key);
        let flag = |set: bool, flag: u64| if set { flag } else { 0 };
        let flags = flag(lower, NamedId::LOWER)
            | flag(after_upper, NamedId::AFTER_UPPER)
            | flag(lines, NamedId::LINES);
        let listed = self.unread.len();
        if !NamedId::list(id, key, flags, &mut self.unread) || of_query {
            return;
        }
        let named = self.long.next(&mut self.unread.drain(listed..));
        let named =
            named.filter(|&named| named.letters() == NamedId::UNTOLD || self.shown.insert(named));
        self.unread.extend(named.map(|named| named.0));
    }

    /// Whether NCBI shows one of the ids noted since the last call in the letters of one read before, or
    /// LOSAT does not tell ([`KeyBits`]: only for one with a lower-case letter), and whether one that
    /// description lines show.
    fn read(&mut self) -> (bool, bool) {
        use std::collections::hash_map::Entry;
        let (mut any, mut lines) = (false, false);
        self.shown.clear();
        let mut unread = self.unread.drain(..);
        while let Some(named) = self.long.next(&mut unread) {
            let misread = match self.first.entry(named.handle()) {
                Entry::Vacant(place) => {
                    let upper = named.has(NamedId::AFTER_UPPER);
                    place.insert(if upper { Self::UPPER } else { named.letters() });
                    upper
                }
                Entry::Occupied(first) if *first.get() == Self::UPPER => named.has(NamedId::LOWER),
                // Two ids of one hash count as one handle: of two that spell alike either may stand for
                // both, and two that do not, or of which one comes after a query of a bit, are refused.
                Entry::Occupied(first) => {
                    *first.get() != named.letters()
                        || named.letters() == NamedId::UNTOLD
                        || named.has(NamedId::AFTER_UPPER)
                }
            };
            any |= misread;
            lines |= misread && named.has(NamedId::LINES);
        }
        (any, lines)
    }
}

// NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:161-170, 193-200, 300-312
// (`m_Variant`, the letter case, which `operator==` does not compare and `GetSeqId` gives back)
/// An id of a name or a patent as [`NamedIds`] lists it: 40 bits of its handle's hash, and in 21 what NCBI
/// shows of it in the spelling of the first id of its handle that its scope read, exactly: the case of the
/// letters of a name, or of a patent's country and number, and a patent's document type ([`Self::list`],
/// [`Spelling`]). So two ids of one handle that are spelled apart never compare alike, whatever the
/// hash: no find is written on a hash taken for equality. Two handles of one hash may be refused as one. A
/// handle keeps the type (`gb`, `emb`, `dbj`) and the release of a name, and gives back the letter case of an
/// accession, a local or general id and a PDB id (NCBI BLAST+ 2.17.0, 2026-12-28).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct NamedId(u64);

impl NamedId {
    /// It has a lower-case letter ([`may_be_first`]).
    const LOWER: u64 = 1;
    /// A query that is not listed has its key, or a key of its bit.
    const AFTER_UPPER: u64 = 2;
    /// Description lines show its letters.
    const LINES: u64 = 4;
    const FLAGS: u32 = 3;
    const HANDLE: u32 = 40;
    const BELOW_HANDLE: u64 = u64::MAX >> Self::HANDLE;
    /// A spelling that the bits do not hold, not numbered yet: its words follow ([`Self::list`]).
    const LONG: u32 = 1 << 20;
    /// The first number of those spellings ([`LongSpellings`]).
    const NUMBERED: u32 = Self::LONG + 1;
    /// A spelling past the last number of those: LOSAT does not tell whether two of a handle are spelled
    /// alike.
    const UNTOLD: u32 = (1 << (64 - Self::HANDLE - Self::FLAGS)) - 1;

    /// Adds to `listed` the id `id` with `flags`, of the scope's key `key`, which holds all of a handle but
    /// the type, the name and the release; `false` for an id without a handle. After an id of more than 20
    /// letters, or a patent with a document type, come the words of its spelling ([`Spelling`]), which
    /// [`LongSpellings::next`] reads: they are numbered only where the ids are compared.
    fn list(id: &ParsedSeqId, key: u64, flags: u64, listed: &mut Vec<u64>) -> bool {
        let place = listed.len();
        listed.push(0);
        let mut spelling = Spelling::new(listed);
        let (handle, is_long) = match (id, id.textseq()) {
            (_, Some(text)) => {
                let name = text.name.as_deref().unwrap_or_default();
                let mut handle = FxHasher::default();
                (key, id.alternative(), &text.release, name.len()).hash(&mut handle);
                spelling.add_letters(name, |step| handle.write_u64(step));
                (Some(handle.finish()), name.len() > 20)
            }
            (ParsedSeqId::Patent(patent), None) => {
                use crate::seqid::model::PatentNumber::{AppNumber, Number};
                let (Number(number) | AppNumber(number)) = &patent.cit.id;
                let letters = [patent.cit.country.as_slice(), number].concat();
                spelling.add_letters(&letters, |_| {});
                if let Some(doc_type) = &patent.cit.doc_type {
                    spelling.end_word(doc_type.len() as u64);
                    for &letter in doc_type {
                        spelling.end_word(u64::from(letter));
                    }
                }
                let is_long = letters.len() > 20 || patent.cit.doc_type.is_some();
                (exact_handle_key(id), is_long)
            }
            _ => (exact_handle_key(id), false),
        };
        let Some(handle) = handle else {
            listed.truncate(place);
            return false;
        };
        let word = spelling.word;
        if is_long {
            listed.push(word);
        }
        // The high bits of a product depend on every bit of the hash, which has 32 on a 32-bit target, and
        // of the key, which has 64 on each.
        let handle = (handle ^ (handle >> 32) ^ key).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        let letters = if is_long { u64::from(Self::LONG) } else { word };
        listed[place] = Self(handle & !Self::BELOW_HANDLE | flags)
            .spelled(letters)
            .0;
        true
    }

    /// This id with the letters `letters` for none.
    fn spelled(self, letters: u64) -> Self {
        Self(self.0 | letters << Self::FLAGS)
    }

    fn handle(self) -> u64 {
        self.0 >> (64 - Self::HANDLE)
    }

    fn letters(self) -> u32 {
        (self.0 << Self::HANDLE >> (Self::HANDLE + Self::FLAGS)) as u32
    }

    fn has(self, flag: u64) -> bool {
        self.0 & flag != 0
    }
}

/// Writes how the letters of an id are spelled, a bit each from the first, 56 a word: the last word is
/// `word`, those before it are added to `listed` with [`Self::MORE`]. The bit is the one in which the two
/// cases of a letter differ. Two ids of one handle have as many letters, which differ in their case alone,
/// so they have the same words where they are spelled alike alone.
struct Spelling<'l> {
    listed: &'l mut Vec<u64>,
    word: u64,
    /// The number of letters in `word`.
    at: u32,
}

impl Spelling<'_> {
    const LETTERS: u32 = 56;
    /// Another word follows.
    const MORE: u64 = 1 << 63;

    /// The spelling of an id of which `listed` holds no word yet.
    fn new(listed: &mut Vec<u64>) -> Spelling<'_> {
        Spelling {
            listed,
            word: 0,
            at: 0,
        }
    }

    /// Adds the letters `letters` of an id, all that it has, and gives them to `each` in one case, 8 a step
    /// ([`Self::add_step`]).
    #[inline]
    fn add_letters(&mut self, letters: &[u8], mut each: impl FnMut(u64)) {
        let (steps, last) = letters.as_chunks::<8>();
        for step in steps {
            each(self.add_step(u64::from_le_bytes(*step)));
        }
        if last.is_empty() {
            return;
        }
        // The last 8 letters, less those of the step before.
        let last = match letters.last_chunk::<8>() {
            Some(step) => u64::from_le_bytes(*step) >> (8 * (8 - last.len())),
            None => (last.iter().rev()).fold(0, |step, &letter| step << 8 | u64::from(letter)),
        };
        each(self.add_step(last));
    }

    /// Ends the word, and goes on with `next`.
    fn end_word(&mut self, next: u64) {
        self.listed.push(self.word | Self::MORE);
        self.word = next;
        self.at = 0;
    }

    /// Adds the 8 letters `letters`, the first in the lowest byte (0 after the last of an id), and gives
    /// them in one case: two steps of two ids of one handle alike.
    #[inline]
    fn add_step(&mut self, letters: u64) -> u64 {
        const CASE: u64 = u64::MAX / 0xff * (b'a' ^ b'A') as u64;
        // The product takes the bit of byte n to bit 56 + n.
        let spelled = ((letters & CASE) >> 5).wrapping_mul(0x0102_0408_1020_4080) >> 56;
        self.word |= spelled << self.at;
        self.at += 8;
        if self.at == Self::LETTERS {
            self.end_word(0);
        }
        letters | CASE
    }
}

/// The numbers of the spellings that a [`NamedId`]'s bits do not hold, from [`NamedId::NUMBERED`] on in the
/// order read. A spelling is numbered in steps, so exactly at any length: by the number so far (0 at the
/// first) and its next word ([`Spelling`]). Names of one form share one number.
#[derive(Debug, Default)]
struct LongSpellings(FxHashMap<(u32, u64), u32>);

impl LongSpellings {
    /// The next id of those `listed` ([`NamedId::list`]), its spelling numbered.
    fn next(&mut self, listed: &mut impl Iterator<Item = u64>) -> Option<NamedId> {
        let named = NamedId(listed.next()?);
        if named.letters() != NamedId::LONG {
            return Some(named);
        }
        let mut number = 0;
        for word in listed {
            number = self.number(number, word);
            if word & Spelling::MORE == 0 {
                break;
            }
        }
        // `LONG` is one bit, which every number has.
        Some(named.spelled(u64::from(number)))
    }

    /// The number of the spelling that `before` numbers and `next` goes on.
    fn number(&mut self, before: u32, next: u64) -> u32 {
        let new = NamedId::NUMBERED + self.0.len() as u32;
        match self.0.get(&(before, next)) {
            _ if before == NamedId::UNTOLD => before,
            Some(&number) => number,
            None if new == NamedId::UNTOLD => new,
            None => *self.0.entry((before, next)).or_insert(new),
        }
    }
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

/// Whether the id `id` is listed of a query too ([`NamedIds`]): a name with a lower-case letter, and every
/// patent, whose handle does not tell its document type either.
fn may_be_first(id: &ParsedSeqId) -> bool {
    let lower = |name: &Vec<u8>| name.iter().any(u8::is_ascii_lowercase);
    id.textseq()
        .is_none_or(|text| text.name.as_ref().is_some_and(lower))
}

/// A query as the description lines show it: its number in the scope, and [`ReadAs::contents`].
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
    /// Reads the names and patents noted ([`NamedIds::read`]).
    fn read_names(&mut self) {
        let (any, lines) = self.named.read();
        self.note_misread(any, lines);
    }

    /// Notes, where `misread`, an id that shows another way, with `lines` in the reports with
    /// description lines too.
    fn note_misread(&mut self, misread: bool, lines: bool) {
        self.misread |= misread;
        self.misread_lines |= misread && lines;
    }

    /// Notes the id `id` as NCBI read it, of a query with the scope's key `key` where it has one, or of a
    /// sequence or record (`None`); `repeats`: of a query that repeats an earlier one, whose spelling
    /// the description lines of LOSAT show for it, as NCBI's do.
    #[inline]
    fn note_spelling(&mut self, id: &ParsedSeqId, query: Option<Option<u64>>, repeats: bool) {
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
        let key = query.flatten();
        let Some(key) = key.or_else(|| OwnKeys::of(id).keys().first().copied()) else {
            return;
        };
        let lines = !repeats && id.textseq().is_none_or(|text| text.accession.is_none());
        self.named.note(id, key, query.is_some(), lines);
        if self.found || self.found_lines {
            self.read_names();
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
    /// Whether it repeats an earlier query of its scope.
    pub(crate) repeats: bool,
}

/// The notes of the queries of a batch ([`ShownIds::of_queries`]).
pub(crate) struct QueryNotes<'s>(MutexGuard<'s, Noted>);

impl QueryNotes<'_> {
    /// Notes how the ids of a query record are spelled that NCBI's reader reads (`repeats`: that repeats
    /// an earlier one). `keys`: the scope's keys of its ids, in their order.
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
        self.0.note_misread(true, true);
    }

    /// Reads the ids of a query record that NCBI's reader adds to its scope with the number `item`, in the
    /// order read: whether one of a searched query has the key of an earlier query's that is written another
    /// way, or is one of a repeat that the earlier query does not have (`gi|7|gb|X.1|` after `gb|X.1|`),
    /// which is shown another way. `keys`: the scope's keys of its ids, in their order.
    pub(crate) fn note(&mut self, item: usize, query: &BelievedIds, read: ReadAs, keys: &[u64]) {
        use std::collections::hash_map::Entry;
        let noted = &mut *self.0;
        #[cfg(test)]
        {
            noted.count += 1;
        }
        let written = FxBuildHasher.hash_one(&query.best);
        let best_handle = exact_handle_key(&query.best);
        let itself = ShownQuery {
            number: item,
            contents: read.contents,
        };
        // Not every id has a key.
        let each = keys.len() == query.ids.len();
        for (at, id) in query.ids.iter().enumerate() {
            let key = match each {
                true => Some(keys[at]),
                false => OwnKeys::of(id).keys().first().copied(),
            };
            let Some(key) = key else {
                continue;
            };
            let written = match query.ids.len() == 1 || *id == query.best {
                true => written,
                false => FxBuildHasher.hash_one((written, id)),
            };
            let first = noted.queries.entry(key);
            if let Some(handle) = exact_handle_key(id) {
                match &first {
                    Entry::Vacant(_) => {
                        noted.handles.entry(handle).or_insert(itself);
                    }
                    Entry::Occupied(_) if noted.handles.contains_key(&handle) => {}
                    Entry::Occupied(_) => {
                        noted.other_handles.entry(handle).or_insert(itself);
                    }
                }
            }
            let (misread, unlike) = match first {
                Entry::Vacant(place) => {
                    place.insert((written, itself));
                    (read.repeats, true)
                }
                Entry::Occupied(first) => {
                    let &(first_written, first) = first.get();
                    let shown = best_handle
                        .and_then(|handle| {
                            (noted.handles.get(&handle))
                                .or_else(|| noted.other_handles.get(&handle))
                        })
                        .unwrap_or(&itself);
                    (first_written != written, !shown.is_as(first))
                }
            };
            noted.note_misread(read.searched && misread, unlike);
        }
    }

    /// Ends the batch of the queries read: the first ones of the scope's keys are given again with a later
    /// batch that meets them.
    pub(crate) fn end_batch(&mut self) {
        self.0.queries = FxHashMap::default();
        self.0.handles = FxHashMap::default();
    }
}

impl ShownIds {
    fn noted(&self) -> MutexGuard<'_, Noted> {
        self.noted.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The notes of a batch of queries ([`QueryNotes::note`]).
    pub(crate) fn of_queries(&self) -> QueryNotes<'_> {
        QueryNotes(self.noted())
    }

    /// The scope of the queries noted ends (`query_batch::QueryScopeSpan::Batch`).
    pub(crate) fn end_scope(&self) {
        let mut notes = self.of_queries();
        notes.end_batch();
        notes.0.other_handles.clear();
    }

    /// Whether the caller gives the ids of the run's `-subject` records now ([`Self::note_record`]):
    /// once a run.
    pub(crate) fn takes_records(&self) -> bool {
        !std::mem::replace(&mut self.noted().records, true)
    }

    /// Notes the ids `ids` of a `-subject` record.
    pub(crate) fn note_record(&self, ids: &[ParsedSeqId]) {
        let mut noted = self.noted();
        ids.iter()
            .for_each(|id| noted.note_spelling(id, None, false));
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
        ids.for_each(|id| noted.note_spelling(id, None, false));
        noted.refused(true)
    }

    /// Notes that the reports `of` write a find; whether they are refused there.
    pub(crate) fn refuses_find(&self, of: RefusedFormats) -> bool {
        let mut noted = self.noted();
        match of {
            RefusedFormats::Lines => noted.found_lines = true,
            _ => {
                noted.found = true;
                noted.found_archive |= of != RefusedFormats::ButArchive;
            }
        }
        noted.read_names();
        noted.refused(true)
    }

    /// Whether the run has read an id of the family `family`.
    pub(crate) fn has_read_family(&self, family: &PackedFamily) -> bool {
        let noted = self.noted();
        noted.types.contains_key(family) || noted.last.is_some_and(|(last, _)| last == *family)
    }

    /// Notes that an id shows another way in a report without description lines.
    pub(crate) fn note_otherwise(&self) {
        self.noted().note_misread(true, false);
    }

    /// The number of queries whose ids were read.
    #[cfg(test)]
    pub(crate) fn listed(&self) -> usize {
        self.noted().count
    }

    /// The reports that are refused at a batch whose queries are noted; `None`: none.
    pub(crate) fn refused_at_batch(&self) -> Option<RefusedFormats> {
        let noted = self.noted();
        let of_every = match noted.found_archive {
            true => RefusedFormats::Every,
            false => RefusedFormats::ButArchive,
        };
        match noted.refused(false) {
            true => Some(of_every),
            false => noted.refused(true).then_some(RefusedFormats::Lines),
        }
    }
}

#[cfg(test)]
#[path = "shown_ids_tests.rs"]
mod tests;
