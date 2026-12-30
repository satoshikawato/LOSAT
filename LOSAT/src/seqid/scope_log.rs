//! NCBI's map of a scope's Seq-id handles to its Bioseqs, played again in the order in which a run
//! asks it ([`ScopeLog`]): the one owner of which record a Seq-id is, where several records of a
//! scope share an accession (line RG-XT item pp-names-distinct-bioseq).
//!
//! - RESOLVE ([`ScopeLog::look_up`]): the first lookup of a handle picks a Bioseq among those held
//!   then, and the map keeps it: a record added later does not change it. The pick: the queries,
//!   then the `-subject` records that a lookup resolved before (NCBI's scope has read those alone;
//!   `report::db_subject::archive_listed`), then the others; in each, a Bioseq with the handle
//!   itself, else NCBI's walk of the handles that the id matches weakly
//!   (`relation::weak_match_choice_of`). Of several with one handle, the first added: the reader
//!   refuses a query that has an earlier one's id beside another, so that none of its repeats is
//!   looked up before that one.
//! - PEEK ([`ScopeLog::peek`]): the same answer, nothing kept.
//! - SYNONYMS ([`ScopeLog::ask_synonyms`]), asked once a Bioseq: each handle that exists and that
//!   an id of the Bioseq reverse-matches (the tree, the accession, the version or none, any name),
//!   and each accession.version without its name, is bound to the Bioseq where nothing resolved it;
//!   resolved to another one, NCBI warns (1202.17, [`FailedBind`]).
//!
//! The log holds the records that share an accession alone ([`ScopeLog::covers`]), and only a run
//! with such records has one. The order in which a report asks is `report::lookup_order`'s. What
//! the log cannot know is [`Answer::Untold`], never a guess:
//! - a handle that packs exists from the moment any accession with its prefix, number of digits and
//!   version (none) was read in the process, not from its own record (`gb|KCW55555|` makes
//!   `gb|KCW99999|`): [`ScopeLog::note_made`] takes those that the run reads and loads,
//!   [`ScopeLog::note_loaded`] those of which it does not know the batch that loaded them;
//! - a report of a batch before may have looked up what a record is, in a run whose caller tells
//!   the log the queries found alone ([`ScopeLog::tell`]; [`ScopeLog::of_run`]).
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057, 1769-1809, 2935-2969, 3136-3205
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-939
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1286-1328, 1581-1628
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:51-110
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1372, 1441-1465

use std::sync::Arc;

use rustc_hash::{FxHashMap, FxHashSet};

use super::mask_handle::{compact_handle_key_into, AccessionForm, PackedInfo};
use super::relation::{
    class_key, class_keys, other_form_id, weak_match_choice_of, weak_match_with, NameBlockers,
};
use super::ParsedSeqId;
use crate::blastinput::fasta_reader::believed::BelievedIds;

/// A record of a scope.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Taken {
    /// The query with this number in the scope.
    Query(usize),
    /// The `-subject` record with this subject index.
    Record(u32),
    /// The loaded database sequence with this ordinal id.
    Sequence(u32),
}

/// What a scope holds of a database sequence that it loads.
#[derive(Clone, Debug)]
pub(crate) struct LoadedIds {
    /// Whether the scope finds a query for its Seq-align id, so that it does not load it.
    pub(crate) found: bool,
    /// Those of its Bioseq: of the definition line that has the Seq-id asked for.
    pub(crate) bioseq: Arc<BelievedIds>,
    /// Those of its other lines, which make their handles alone.
    pub(crate) other: Vec<ParsedSeqId>,
}

impl From<Arc<BelievedIds>> for LoadedIds {
    /// Of a sequence of one definition line.
    fn from(bioseq: Arc<BelievedIds>) -> Self {
        Self {
            found: false,
            bioseq,
            other: Vec::new(),
        }
    }
}

/// A source of a scope's records, in the order in which a lookup asks them ([`SOURCES`]). Two
/// `-subject` records of which one's id finds the other are read for the BLAST archive alone, whose
/// list looks them up one by one: a prefetch, which looks all up at once, finds each as itself.
type Source = fn(&Peer) -> bool;

const SOURCES: [Source; 4] = [
    |peer| matches!(peer.taken, Taken::Query(_)),
    |peer| matches!(peer.taken, Taken::Record(_)) && peer.looked_up,
    |peer| matches!(peer.taken, Taken::Record(_)),
    |peer| matches!(peer.taken, Taken::Sequence(_)),
];

/// What a lookup of a Seq-id finds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Answer {
    Of(Taken),
    /// The log does not know which record.
    Untold,
}

/// Which synonyms of a Bioseq's id a handle is of; the id by its place among the record's ids.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Synonyms {
    /// The id's own handle, and those that it reverse-matches.
    Matching(usize),
    /// The id without its name and release.
    Nameless(usize),
}

/// A synonym of the record `record` that the scope has resolved to another record, `held`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct FailedBind {
    pub(crate) record: Taken,
    pub(crate) of: Synonyms,
    pub(crate) handle: Vec<u8>,
    pub(crate) held: Taken,
}

/// The accession of a handle in whatever tree (`AccessionForm::accession_key`); of an id of no
/// accession, `u8::MAX` and its handle ([`link_key`]).
pub(crate) type AccessionKey = (u8, Vec<u8>);

/// The key by which the handle `form` links the records that share it or its accession.
pub(crate) fn link_key(form: &[u8]) -> AccessionKey {
    let (kind, link) = link_parts(form);
    (kind, link.to_vec())
}

/// The parts of [`link_key`], of `form` itself.
pub(crate) fn link_parts(form: &[u8]) -> (u8, &[u8]) {
    AccessionForm::of(form).map_or((u8::MAX, form), |id| id.link())
}

/// The keys ([`link_key`]) of the ids `ids`, each once.
pub(crate) fn links_of(ids: &[ParsedSeqId]) -> Vec<AccessionKey> {
    let mut links = Vec::new();
    for link in ids.iter().filter_map(form_of).map(|form| link_key(&form)) {
        if !links.contains(&link) {
            links.push(link);
        }
    }
    links
}

/// How a handle was resolved.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum By {
    LookUp,
    Synonyms,
    /// A report found the query for a sequence's id ([`ScopeLog::tell`]).
    Report,
}

/// An entry of the map.
#[derive(Clone, Copy, Debug)]
struct Resolved {
    answer: Answer,
    by: By,
    /// The batch that resolved it.
    since: usize,
    /// Whether the record that it is does not hold the handle itself; whether a report told it.
    beyond: bool,
    told: bool,
}

/// A record of the log.
#[derive(Clone, Debug)]
struct Peer {
    taken: Taken,
    /// `None`: not at hand.
    ids: Option<Arc<BelievedIds>>,
    /// The handle forms of its ids that have one, each with the id's place.
    forms: Vec<(usize, Vec<u8>)>,
    /// Whether a lookup of one of its ids resolved to it.
    looked_up: bool,
    /// Whether its synonyms were asked.
    asked: bool,
    /// Whether NCBI makes a title of its source where a report writes one
    /// (`report::defline::bioseq_title_from_source`), for which it asks for the synonyms.
    untitled: bool,
    /// The letters of a record that is no query ([`ScopeLog::note_letters`]).
    letters: Option<usize>,
    /// The batch that added it (0: a `-subject` record).
    batch: usize,
}

/// A handle that exists, of an accession that the log covers.
#[derive(Clone, Debug)]
struct Held {
    form: Vec<u8>,
    /// The first batch whose query holds it; whether a `-subject` record does.
    query: Option<usize>,
    record: bool,
}

/// The log of one scope (the module's).
#[derive(Clone, Debug, Default)]
pub(crate) struct ScopeLog {
    /// In the order in which they were added.
    peers: Vec<Peer>,
    at: FxHashMap<Taken, usize>,
    /// By handle form (of any id), the peers that hold it, in order.
    holders: FxHashMap<Vec<u8>, Vec<usize>>,
    /// By the accessions and names of their ids (`relation::class_keys`), the peers that an id of
    /// one can match weakly, in order.
    classes: FxHashMap<u64, Vec<usize>>,
    /// The accessions whose every record is in the log, with their handles in order.
    covered: FxHashMap<AccessionKey, Vec<Held>>,
    resolved: FxHashMap<Vec<u8>, Resolved>,
    /// The ids looked up whose handle no record of the log held then (a database sequence's that a
    /// query was found for), in order, and the place of each by its handle.
    strays: Vec<ParsedSeqId>,
    stray_at: FxHashMap<Vec<u8>, usize>,
    /// The infos of the packed handles without a version that exist, by the batch that made them
    /// (0: a `-subject` record).
    made: FxHashMap<PackedInfo, Made>,
    /// The number of the batch being read, from 1; whether batches came before the log's first
    /// (calls before of one run), whether the caller tells what every report asks, and whether an
    /// accession alone that synonyms bound stays untold to the readers ([`Self::takes`]).
    batch: usize,
    after_others: bool,
    reports_told: bool,
    holds_back_versionless: bool,
    /// Whether synonyms were asked of a record.
    binds: bool,
    /// The queries of the finds told ([`Self::tell`]) that the log did not hold then.
    told_queries: Vec<usize>,
    /// The records of another kind that the scope has for a query of the same contents, each with the
    /// first such query, which the readers read as itself ([`Self::note_copy`]).
    copies: FxHashMap<Taken, usize>,
    /// The queries whose synonyms are, or may be, asked after the batch ([`Self::defer`]), each with
    /// the record that its lookup took.
    deferred: Vec<(Option<usize>, Taken)>,
    /// What the synonyms asked since [`Self::take_asked`] did.
    asked: Asked,
    /// The ids that synonyms took without their name, which makes a handle: each by the batch, its
    /// record and its place among the ids.
    nameless: Vec<(usize, Taken, usize)>,
    /// Each lookup (`R`) and each asking for synonyms (`S`), in order, for the tests of the order.
    #[cfg(test)]
    pub(crate) events: Vec<String>,
}

/// Since when the info of a packed handle without a version exists: surely (`usize::MAX`: not), and
/// maybe before.
#[derive(Clone, Copy, Debug)]
struct Made {
    since: usize,
    maybe: usize,
}

/// What asking for synonyms did besides binding them.
#[derive(Clone, Debug, Default)]
pub(crate) struct Asked {
    /// The synonyms resolved to another record, in the order of NCBI's warnings of them.
    pub(crate) failed: Vec<FailedBind>,
    /// Whether a synonym is one of which the log does not know whether a report of a batch before
    /// resolved it to the query that holds it.
    pub(crate) unexplained: bool,
}

/// The handle form of `id`, whatever its kind; `None` for one without a handle of its own.
pub(crate) fn form_of(id: &ParsedSeqId) -> Option<Vec<u8>> {
    let mut form = Vec::new();
    matches!(compact_handle_key_into(id, &mut form), Ok(true)).then_some(form)
}

impl ScopeLog {
    /// The log is of a run whose first batch here comes after other calls where `after_others`, whose
    /// caller tells the log what every report asks where `reports_told`, and of BLASTN where
    /// `blastn`, whose readers refuse the accession alone beside a version of it ([`Self::takes`]).
    pub(crate) fn of_run(&mut self, after_others: bool, reports_told: bool, blastn: bool) {
        self.after_others = after_others;
        self.reports_told = reports_told;
        self.holds_back_versionless = blastn;
    }

    /// The batch `batch` (from 1) is read from now on.
    pub(crate) fn begin_batch(&mut self, batch: usize) {
        self.batch = batch;
    }

    /// The batch being read.
    pub(crate) fn batch(&self) -> usize {
        self.batch
    }

    /// Whether every record of the accession is in the log.
    pub(crate) fn covers(&self, accession: &AccessionKey) -> bool {
        self.covered.contains_key(accession)
    }

    /// The database sequence `taken` with the ids `ids` is loaded: those without a version make
    /// their infos, and the log holds it where it covers an accession of its Bioseq.
    pub(crate) fn load(&mut self, taken: Taken, ids: &LoadedIds) {
        let mut covered = false;
        for form in ids.bioseq.ids.iter().filter_map(form_of) {
            self.note_made(&form, self.batch);
            covered |= self.follows(&form);
        }
        for form in ids.other.iter().filter_map(form_of) {
            self.note_made(&form, self.batch);
            self.exists(&form);
        }
        if covered {
            self.add(taken, &ids.bioseq, false);
        }
    }

    /// Whether the handle `form` is one, or of an accession, that the log covers.
    fn follows(&self, form: &[u8]) -> bool {
        self.covers(&link_key(form))
    }

    /// Whether the log takes note of a database sequence with the ids `ids` ([`Self::load`]).
    pub(crate) fn follows_sequence<'i>(
        &self,
        ids: impl IntoIterator<Item = &'i ParsedSeqId>,
    ) -> bool {
        let is_versionless =
            |form: &[u8]| AccessionForm::of(form).is_some_and(|form| form.is_versionless());
        let mut ids = ids.into_iter();
        ids.any(|id| {
            form_of(id).is_some_and(|form| is_versionless(&form) || self.follows(&form))
                // By a name, a peer of another accession.
                || (id.textseq().into_iter().flat_map(class_keys))
                    .any(|key| self.classes.contains_key(&key))
        })
    }

    /// The log takes every record of the accession from now on; whether it did not before.
    pub(crate) fn cover(&mut self, accession: &AccessionKey) -> bool {
        let new = !self.covers(accession);
        if new {
            self.covered.insert(accession.clone(), Vec::new());
        }
        new
    }

    /// The handle `form` was read by the batch `since` (0: of a `-subject` record), of whatever
    /// accession: one that packs without a version makes its info for every accession like it.
    pub(crate) fn note_made(&mut self, form: &[u8], since: usize) {
        self.note_info(form, since, since);
    }

    /// `note_made` of an id of a database sequence that a batch before the one being read loaded,
    /// the caller does not know which.
    pub(crate) fn note_loaded(&mut self, form: &[u8]) {
        self.note_info(form, self.batch, 1);
    }

    /// `note_made` of an id that a record of a batch before may have, the caller does not know.
    pub(crate) fn may_be_made(&mut self, form: &[u8]) {
        self.note_info(form, usize::MAX, 0);
    }

    fn note_info(&mut self, form: &[u8], since: usize, maybe: usize) {
        let made = AccessionForm::of(form).filter(AccessionForm::is_versionless);
        if let Some(info) = made.and_then(|form| form.versionless_info()) {
            let first = self.made.entry(info).or_insert(Made { since, maybe });
            first.since = since.min(first.since);
            first.maybe = maybe.min(first.maybe);
        }
    }

    /// Adds the record `taken` with the ids `ids`: its handles exist, nothing is resolved. A record
    /// that the log holds stays as it is. `untitled`: whether a report that writes its title asks
    /// for its synonyms ([`Self::title`]).
    pub(crate) fn add(&mut self, taken: Taken, ids: &Arc<BelievedIds>, untitled: bool) {
        let at = self.peers.len();
        if *self.at.entry(taken).or_insert(at) != at {
            return;
        }
        let mut forms = Vec::new();
        for (place, id) in ids.ids.iter().enumerate() {
            let Some(form) = form_of(id) else {
                continue;
            };
            // The log follows the records of the accessions that a query has alone.
            if matches!(taken, Taken::Sequence(_)) && !self.follows(&form) {
                continue;
            }
            Self::note_peer(self.holders.entry(form.clone()).or_default(), at);
            for key in id.textseq().into_iter().flat_map(class_keys) {
                Self::note_peer(self.classes.entry(key).or_default(), at);
            }
            self.hold(&form, taken);
            forms.push((place, form));
        }
        self.peers.push(Peer {
            taken,
            ids: Some(Arc::clone(ids)),
            forms,
            looked_up: false,
            asked: false,
            untitled,
            letters: None,
            batch: self.batch,
        });
    }

    /// The record `taken`, no query, has `letters` letters itself, whatever part of it a range
    /// searches: a query whose Seq-id is resolved to it counts so many
    /// (`query_batch::QueryScope::resolved_letters`).
    pub(crate) fn note_letters(&mut self, taken: Taken, letters: usize) {
        if let Some(&at) = self.at.get(&taken) {
            self.peers[at].letters = Some(letters);
        }
    }

    /// [`Self::note_letters`] of the record `taken`.
    pub(crate) fn letters_of(&self, taken: Taken) -> Option<usize> {
        self.peers[*self.at.get(&taken)?].letters
    }

    /// Adds the record `taken`, which is not at hand but for its handles `forms`: whether its
    /// synonyms were asked is not known, so neither is what became of each that no record holds.
    pub(crate) fn add_unknown(&mut self, taken: Taken, forms: &[Vec<u8>]) {
        let at = self.peers.len();
        if *self.at.entry(taken).or_insert(at) != at {
            return;
        }
        for form in forms {
            Self::note_peer(self.holders.entry(form.clone()).or_default(), at);
            if let Some(id) = AccessionForm::of(form) {
                let key = class_key(&id.accession_key().1);
                Self::note_peer(self.classes.entry(key).or_default(), at);
            }
            self.hold(form, taken);
        }
        self.peers.push(Peer {
            taken,
            ids: None,
            forms: Vec::new(),
            looked_up: false,
            asked: false,
            untitled: false,
            letters: None,
            batch: self.batch,
        });
        for id in forms.iter().filter_map(|form| AccessionForm::of(form)) {
            for form in [id.nameless(), id.versionless()].into_iter().flatten() {
                if !self.holders.contains_key(&form) {
                    self.untold(form);
                }
            }
        }
    }

    /// Adds the peer `at`, the last one added, to `peers`, once.
    fn note_peer(peers: &mut Vec<usize>, at: usize) {
        if peers.last() != Some(&at) {
            peers.push(at);
        }
    }

    /// Whether a synonym bound the handle `form`, which nothing resolved, is not known.
    fn untold(&mut self, form: Vec<u8>) {
        self.resolved.entry(form).or_insert(Resolved {
            answer: Answer::Untold,
            by: By::Synonyms,
            since: self.batch,
            beyond: true,
            told: false,
        });
    }

    /// The handle `form` of an accession that the log covers exists as one of `taken`.
    fn hold(&mut self, form: &[u8], taken: Taken) {
        let Some(id) = AccessionForm::of(form) else {
            return;
        };
        let Some(handles) = self.covered.get_mut(&id.accession_key()) else {
            debug_assert!(false, "the log covers every accession of its records");
            return;
        };
        let at = Self::place_of(handles, form);
        match taken {
            Taken::Query(_) => {
                handles[at].query.get_or_insert(self.batch);
            }
            Taken::Record(_) => handles[at].record = true,
            // Its id is resolved where it is loaded.
            Taken::Sequence(_) => {}
        }
    }

    /// The first record of `source` with the handle `form`.
    fn holder(&self, form: &[u8], source: Source) -> Option<usize> {
        let mut holders = self.holders.get(form)?.iter().copied();
        holders.find(|&at| source(&self.peers[at]))
    }

    /// The pick of a lookup of `id` (`form`: its handle) that nothing resolved.
    fn pick(&self, id: &ParsedSeqId, form: &[u8]) -> Option<Answer> {
        (SOURCES.into_iter()).find_map(|source| match self.holder(form, source) {
            Some(at) => Some(Answer::Of(self.peers[at].taken)),
            None => self.weak_pick(id, source),
        })
    }

    /// The pick among the records of `source` with a handle that `id` matches weakly.
    fn weak_pick(&self, id: &ParsedSeqId, source: Source) -> Option<Answer> {
        if let Some(other) = other_form_id(id) {
            let holder = form_of(&other).and_then(|form| self.holder(&form, source));
            return holder.map(|at| Answer::Of(self.peers[at].taken));
        }
        let classes = class_keys(id.textseq()?).filter_map(|key| self.classes.get(&key));
        let mut peers: Vec<usize> = classes.flatten().copied().collect();
        peers.sort_unstable();
        peers.dedup();
        peers.retain(|&at| source(&self.peers[at]));
        if peers.iter().any(|&at| self.peers[at].ids.is_none()) {
            return Some(Answer::Untold);
        }
        let ids = (peers.iter()).filter_map(|&at| self.peers[at].ids.as_ref());
        let mut seen: FxHashSet<Vec<u8>> = FxHashSet::default();
        let mut held: Vec<(&ParsedSeqId, usize)> = Vec::new();
        let mut sure = Vec::new();
        for of_peer in ids.flat_map(|ids| &ids.ids) {
            let matched = weak_match_with(id, of_peer, NameBlockers::Unknown);
            let Some(form) = (matched != Some(false)).then(|| form_of(of_peer)).flatten() else {
                continue;
            };
            let Some(holder) = self.holder(&form, source) else {
                continue;
            };
            if seen.insert(form) {
                held.push((of_peer, holder));
                sure.push(matched.is_some());
            }
        }
        if held.is_empty() {
            return None;
        }
        let choice = weak_match_choice_of(&held, |at| sure[at]);
        Some(choice.map_or(Answer::Untold, |at| Answer::Of(self.peers[at].taken)))
    }

    /// What a lookup of `id` finds, of which nothing is kept (NCBI's reader takes a record's length
    /// so); `None` where no record of the log is found.
    pub(crate) fn peek(&self, id: &ParsedSeqId) -> Option<Answer> {
        let form = form_of(id)?;
        match self.resolved.get(&form) {
            Some(held) => Some(held.answer),
            None => self.pick(id, &form),
        }
    }

    /// The place among the handles `handles` of an accession of the handle `form`, which exists
    /// from now on.
    fn place_of(handles: &mut Vec<Held>, form: &[u8]) -> usize {
        let at = handles.iter().position(|held| held.form == form);
        at.unwrap_or_else(|| {
            handles.push(Held {
                form: form.to_vec(),
                query: None,
                record: false,
            });
            handles.len() - 1
        })
    }

    /// The handle `form` exists from now on, whoever holds it.
    fn exists(&mut self, form: &[u8]) {
        let accession = AccessionForm::of(form).map(|form| form.accession_key());
        if let Some(handles) = accession.and_then(|key| self.covered.get_mut(&key)) {
            Self::place_of(handles, form);
        }
    }

    /// Resolves `id`: what the lookup finds is kept for the scope.
    pub(crate) fn look_up(&mut self, id: &ParsedSeqId) -> Option<Answer> {
        #[cfg(test)]
        self.note_event('R', id);
        let form = form_of(id)?;
        self.exists(&form);
        self.note_made(&form, self.batch);
        if !self.holders.contains_key(&form) && !self.stray_at.contains_key(&form) {
            self.stray_at.insert(form.clone(), self.strays.len());
            self.strays.push(id.clone());
        }
        let answer = self.peek(id)?;
        if let Answer::Of(taken) = answer {
            if let Some(&at) = self.at.get(&taken) {
                self.peers[at].looked_up = true;
            }
        }
        let beyond = self.beyond(&form, answer);
        self.resolved.entry(form).or_insert(Resolved {
            answer,
            by: By::LookUp,
            since: self.batch,
            beyond,
            told: false,
        });
        Some(answer)
    }

    /// Whether the record that `answer` gives does not hold the handle `form`.
    fn beyond(&self, form: &[u8], answer: Answer) -> bool {
        let Answer::Of(taken) = answer else {
            return true;
        };
        let at = self.at.get(&taken);
        !at.zip(self.holders.get(form))
            .is_some_and(|(at, holders)| holders.contains(at))
    }

    /// The report of a batch found the query `query` for the handle `form`, which stays so; a
    /// handle that something resolved keeps its first.
    pub(crate) fn tell(&mut self, form: Vec<u8>, query: usize) {
        self.exists(&form);
        if !self.holds(Taken::Query(query)) {
            self.told_queries.push(query);
        }
        let told = Resolved {
            answer: Answer::Of(Taken::Query(query)),
            by: By::Report,
            since: self.batch,
            beyond: true,
            told: true,
        };
        let held = self.resolved.entry(form).or_insert(told);
        if held.answer == Answer::Untold {
            *held = told;
        } else if held.answer == told.answer {
            held.told = true;
        }
    }

    /// The query `query` is read as itself, though its lookup took the record `taken`: one of the
    /// same ids, title and letters. Each later query that finds that record is a repeat of it.
    pub(crate) fn note_copy(&mut self, query: usize, taken: Taken) {
        self.copies.entry(taken).or_insert(query);
    }

    /// [`Self::note_copy`] of the query `query` with the ids `ids`, where a `-subject` record of the
    /// log is the same one (`BelievedIds::shared`): its lookup may take the query itself, and a
    /// report before looked the record up by another id.
    pub(crate) fn note_own_record(&mut self, query: usize, ids: &BelievedIds) {
        if ids.shared.is_none() {
            return;
        }
        let holders = form_of(&ids.best).and_then(|form| self.holders.get(&form));
        let record = (holders.into_iter().flatten()).find_map(|&at| {
            let peer = &self.peers[at];
            let same = matches!(peer.taken, Taken::Record(_))
                && peer.ids.as_ref().is_some_and(|of| of.ids == ids.ids);
            same.then_some(peer.taken)
        });
        if let Some(record) = record {
            self.note_copy(query, record);
        }
    }

    /// The query that the readers read for the record `taken`: itself, or the first of
    /// [`Self::note_copy`].
    pub(crate) fn read_as(&self, taken: Taken) -> Option<usize> {
        match taken {
            Taken::Query(query) => Some(query),
            _ => self.copies.get(&taken).copied(),
        }
    }

    /// The queries of the finds told since the last call that the log did not hold: their ids are
    /// those of a record of its accessions.
    pub(crate) fn take_told_queries(&mut self) -> Vec<usize> {
        std::mem::take(&mut self.told_queries)
    }

    /// Asks the scope for the synonyms of the record `of`, once a record: each that nothing
    /// resolved is bound to it.
    pub(crate) fn ask_synonyms(&mut self, of: Taken) {
        let Some(&at) = self.at.get(&of) else {
            return;
        };
        if std::mem::replace(&mut self.peers[at].asked, true) {
            return;
        }
        #[cfg(test)]
        if let Some(ids) = self.peers[at].ids.clone() {
            self.note_event('S', &ids.best);
        }
        self.binds = true;
        let forms = std::mem::take(&mut self.peers[at].forms);
        for &(place, ref form) in &forms {
            let Some(id) = AccessionForm::of(form) else {
                // An id of no accession is its own synonym alone.
                let own = Held {
                    form: form.clone(),
                    query: None,
                    record: false,
                };
                self.bind(&own, of, Synonyms::Matching(place));
                continue;
            };
            let accession = id.accession_key();
            let mut handles = std::mem::take(
                (self.covered.get_mut(&accession)).expect("the log covers its records' accessions"),
            );
            self.make_versionless(&id, &mut handles);
            let nameless = id.nameless();
            for held in &handles {
                // Where nothing resolved it, the id without its name is bound as that, below.
                if nameless.as_ref() == Some(&held.form) && !self.resolved.contains_key(&held.form)
                {
                    continue;
                }
                if AccessionForm::of(&held.form).is_some_and(|other| id.reverse_matches(&other)) {
                    self.bind(held, of, Synonyms::Matching(place));
                }
            }
            if let Some(nameless) = nameless {
                self.nameless.push((self.batch, of, place));
                // A handle from now on, which a later record's ids reverse-match.
                let at = Self::place_of(&mut handles, &nameless);
                self.bind(&handles[at], of, Synonyms::Nameless(place));
            }
            self.covered.insert(accession, handles);
        }
        self.peers[at].forms = forms;
    }

    /// Whether a synonym of the record `of` is resolved to another record: NCBI warns of it where the
    /// synonyms are asked now.
    pub(crate) fn warns_of(&self, of: Taken) -> bool {
        let Some(peer) = self.at.get(&of).map(|&at| &self.peers[at]) else {
            return false;
        };
        let others =
            |form: &[u8]| matches!(self.resolved_to(form), Some(Answer::Of(held)) if held != of);
        !peer.asked
            && peer.forms.iter().any(|(_, form)| {
                let Some(id) = AccessionForm::of(form) else {
                    return others(form);
                };
                let covered =
                    (self.covered.get(&id.accession_key()).into_iter().flatten()).filter(|held| {
                        AccessionForm::of(&held.form)
                            .is_some_and(|other| id.reverse_matches(&other))
                    });
                covered.map(|held| &held.form[..]).any(others)
            })
    }

    /// Whether the synonyms of the record `of`, asked now, decide what the scope finds for a
    /// `-subject` record: the id of one that no query has and that a lookup finds as another record.
    pub(crate) fn decides_record(&self, of: Taken) -> bool {
        let Some(peer) = self.at.get(&of).map(|&at| &self.peers[at]) else {
            return false;
        };
        let decides = |held: &&Held| {
            held.record
                && held.query.is_none()
                && !self.resolved.contains_key(&held.form)
                && (self.first_id_of(&held.form))
                    .is_some_and(|id| self.peek(id) != Some(Answer::Of(of)))
        };
        !peer.asked
            && peer.forms.iter().any(|(_, form)| {
                AccessionForm::of(form).is_some_and(|id| {
                    (self.covered.get(&id.accession_key()).into_iter().flatten())
                        .filter(decides)
                        .any(|held| {
                            AccessionForm::of(&held.form)
                                .is_some_and(|other| id.reverse_matches(&other))
                        })
                })
            })
    }

    /// Adds the packed handle of `id`'s accession without a version to the accession's handles
    /// `handles`, where no record holds it but another accession made its info.
    fn make_versionless(&mut self, id: &AccessionForm<'_>, handles: &mut Vec<Held>) {
        let (Some(form), Some(info)) = (id.versionless(), id.versionless_info()) else {
            return;
        };
        if handles.iter().any(|held| held.form == form) {
            return;
        }
        let made = self.made.get(&info);
        if made.is_some_and(|made| made.since <= self.batch) {
            Self::place_of(handles, &form);
        } else if self.after_others || made.is_some_and(|made| made.maybe <= self.batch) {
            // A record of a call before, or a sequence loaded by then, may have made it.
            self.untold(form);
        }
    }

    /// Whether a report of the run came before the batch being read.
    fn after_reports(&self) -> bool {
        self.after_others || self.batch > 1
    }

    /// Binds `held` to the record `of`, one of the synonyms `synonyms` (`x_AddSynonym`).
    fn bind(&mut self, held: &Held, of: Taken, synonyms: Synonyms) {
        match self
            .resolved
            .get(&held.form)
            .map(|resolved| resolved.answer)
        {
            Some(Answer::Of(other)) => {
                if other != of {
                    self.asked.failed.push(FailedBind {
                        record: of,
                        of: synonyms,
                        handle: held.form.clone(),
                        held: other,
                    });
                }
                return;
            }
            Some(Answer::Untold) => return,
            None => {}
        }
        let answer = match held.query {
            _ if self.reports_told => Answer::Of(of),
            // Another id of a query of a batch before, or a query that its range skipped: a report
            // may have looked it up.
            Some(since) if since < self.batch => {
                self.asked.unexplained = true;
                return;
            }
            // As a report may have looked up a `-subject` record that no query of the batch is. A
            // record of the id without its name is told by the checks of the reports
            // (`report::query_bioseq::check_replaced_queries`).
            None if held.record
                && self.after_reports()
                && matches!(synonyms, Synonyms::Matching(_)) =>
            {
                Answer::Untold
            }
            _ => Answer::Of(of),
        };
        let resolved = Resolved {
            answer,
            by: By::Synonyms,
            since: self.batch,
            beyond: self.beyond(&held.form, answer),
            told: false,
        };
        self.resolved.insert(held.form.clone(), resolved);
    }

    /// A report writes the title of the record `of`: NCBI makes it of the Bioseq's source where the
    /// record has none, for which it asks for the Bioseq's synonyms (`CAnnot_Collector::
    /// x_SearchMaster`). A database sequence's is its definition lines'. `sure`: whether the caller
    /// knows that the report writes it; else what that would bind is not known.
    pub(crate) fn title(&mut self, of: Taken, sure: bool) {
        let asks = |peer: &Peer| peer.untitled && !peer.asked;
        if !(self.at.get(&of)).is_some_and(|&at| asks(&self.peers[at])) {
            return;
        }
        if sure {
            self.ask_synonyms(of);
        } else {
            self.may_ask_synonyms(of);
        }
    }

    /// The synonyms of the record `of` may be asked now: what each handle that nothing resolved and
    /// that they would bind to it is, is not known from now on.
    pub(crate) fn may_ask_synonyms(&mut self, of: Taken) {
        let mut asked = self.clone();
        asked.ask_synonyms(of);
        for (form, held) in &asked.resolved {
            if !self.resolved.contains_key(form) {
                let untold = Resolved {
                    answer: Answer::Untold,
                    ..*held
                };
                self.resolved.insert(form.clone(), untold);
            }
        }
    }

    /// The handle of `id` may be looked up now: where nothing resolved it, what it is, is not known
    /// from now on.
    pub(crate) fn may_look_up(&mut self, id: &ParsedSeqId) {
        if let Some(form) = form_of(id) {
            self.exists(&form);
            self.untold(form);
        }
    }

    /// The accessions of which this log and `other` differ in what a handle is, or in whether the
    /// synonyms of a record with them were asked, each with its handles that both resolved to one
    /// record.
    pub(crate) fn apart(&self, other: &Self) -> FxHashMap<AccessionKey, FxHashSet<Vec<u8>>> {
        let mut apart: FxHashMap<AccessionKey, FxHashSet<Vec<u8>>> = FxHashMap::default();
        let mut note = |form: &[u8]| {
            apart.entry(link_key(form)).or_default();
        };
        for form in self.resolved.keys().chain(other.resolved.keys()) {
            if self.resolved_to(form) != other.resolved_to(form) {
                note(form);
            }
        }
        for peer in &self.peers {
            let of_other = other.at.get(&peer.taken).map(|&at| &other.peers[at]);
            if of_other.is_none_or(|of_other| of_other.asked != peer.asked) {
                peer.forms.iter().for_each(|(_, form)| note(form));
            }
        }
        for form in self.resolved.keys() {
            if self.resolved_to(form) == other.resolved_to(form) {
                if let Some(alike) = apart.get_mut(&link_key(form)) {
                    alike.insert(form.clone());
                }
            }
        }
        apart
    }

    /// What the handle `form` is resolved to.
    pub(crate) fn resolved_to(&self, form: &[u8]) -> Option<Answer> {
        self.resolved.get(form).map(|held| held.answer)
    }

    /// Notes the asking `kind` of `id` for a test.
    #[cfg(test)]
    fn note_event(&mut self, kind: char, id: &ParsedSeqId) {
        let mut line = vec![kind as u8, b' '];
        super::label::fasta(id, &mut line);
        self.events.push(String::from_utf8(line).unwrap());
    }

    /// Whether the log holds the record `taken`.
    pub(crate) fn holds(&self, taken: Taken) -> bool {
        self.at.contains_key(&taken)
    }

    /// Whether the synonyms of the record `of` were asked.
    pub(crate) fn has_asked(&self, of: Taken) -> bool {
        (self.at.get(&of)).is_some_and(|&at| self.peers[at].asked)
    }

    /// The synonyms of the record `taken`, which a query's lookup took, are asked after the batch's
    /// reports ([`Self::take_deferred`]); where `query` names that query, only if they are told
    /// then to be asked of it.
    pub(crate) fn defer(&mut self, query: Option<usize>, taken: Taken) {
        self.deferred.push((query, taken));
    }

    /// Whether a query is deferred.
    pub(crate) fn defers(&self) -> bool {
        !self.deferred.is_empty()
    }

    /// The queries deferred, in order, which are none then.
    pub(crate) fn take_deferred(&mut self) -> Vec<(Option<usize>, Taken)> {
        std::mem::take(&mut self.deferred)
    }

    /// What the synonyms asked since the last call did ([`Asked`]).
    pub(crate) fn take_asked(&mut self) -> Asked {
        std::mem::take(&mut self.asked)
    }

    /// Whether synonyms were asked of a record: only then does the log know more of a query's id
    /// than the scope's keys.
    pub(crate) fn binds(&self) -> bool {
        self.binds
    }

    /// The query that the reader of a later record with the handle `form` takes for it, whichever
    /// queries hold the handle: a synonym of that query, or a find that a report told. The accession
    /// alone (`gb|X|`, of the masked `gb|X.1|NAME`) is not told as a synonym in BLASTN
    /// ([`Self::of_run`]): such a query stays refused beside a version of its accession, as the
    /// description lines and SAM do not ask the log yet what a record's other ids are.
    pub(crate) fn takes(&self, form: &[u8]) -> Option<usize> {
        self.takes_by(form, usize::MAX)
    }

    /// `takes` of what was resolved by the batch `batch`.
    pub(crate) fn takes_by(&self, form: &[u8], batch: usize) -> Option<usize> {
        let held = (self.resolved.get(form)).filter(|held| held.since <= batch)?;
        let held_back = || {
            self.holds_back_versionless
                && AccessionForm::of(form).is_some_and(|form| form.is_versionless())
        };
        match held.answer {
            Answer::Of(taken) if held.told || held.beyond && !held_back() => self.read_as(taken),
            _ => None,
        }
    }

    /// The query that a lookup or a synonym resolved the handle `form` to by the batch `batch`.
    pub(crate) fn resolved_by(&self, form: &[u8], batch: usize) -> Option<usize> {
        let held = (self.resolved.get(form))
            .filter(|held| held.by != By::Report && held.since <= batch)?;
        match held.answer {
            Answer::Of(Taken::Query(query)) => Some(query),
            _ => None,
        }
    }

    /// Whether synonyms bound the handle `form`, or may have.
    pub(crate) fn may_be_bound(&self, form: &[u8]) -> bool {
        (self.resolved.get(form)).is_some_and(|held| held.by == By::Synonyms)
    }

    /// The finds that the reports told ([`Self::tell`]): each handle and its query.
    pub(crate) fn told(&self) -> impl Iterator<Item = (&[u8], usize)> {
        self.resolved
            .iter()
            .filter_map(|(form, held)| match held.answer {
                Answer::Of(Taken::Query(query)) if held.by == By::Report => {
                    Some((form.as_slice(), query))
                }
                _ => None,
            })
    }

    /// Takes the finds told of the accession out of the log, in the order in which they were told
    /// (each with its batch), for its records' history to be played with them.
    pub(crate) fn untell(&mut self, accession: &AccessionKey) -> Vec<(usize, Vec<u8>, usize)> {
        let of_accession = |form: &[u8]| {
            AccessionForm::of(form).is_some_and(|form| form.accession_key() == *accession)
        };
        let mut told: Vec<(usize, Vec<u8>, usize)> = (self.told())
            .filter(|&(form, _)| of_accession(form))
            .map(|(form, query)| (self.resolved[form].since, form.to_vec(), query))
            .collect();
        told.sort();
        for (_, form, _) in &told {
            self.resolved.remove(form);
        }
        told
    }

    /// The ids looked up that no record held then, in order.
    pub(crate) fn strays(&self) -> &[ParsedSeqId] {
        &self.strays
    }

    /// The one of [`Self::strays`] with the handle `form`.
    pub(crate) fn stray(&self, form: &[u8]) -> Option<&ParsedSeqId> {
        self.stray_at.get(form).map(|&at| &self.strays[at])
    }

    /// The ids of the record `taken`, where they are at hand.
    pub(crate) fn ids_of(&self, taken: Taken) -> Option<&BelievedIds> {
        self.peers[*self.at.get(&taken)?].ids.as_deref()
    }

    /// The Seq-id with the handle `form` of the first record at hand that has one: of the
    /// `-subject` records, the queries, then the loaded sequences.
    pub(crate) fn first_id_of(&self, form: &[u8]) -> Option<&ParsedSeqId> {
        let holders = self.holders.get(form)?.iter().map(|&at| &self.peers[at]);
        let first = (holders.filter(|peer| peer.ids.is_some()))
            .min_by_key(|peer| Self::order_of(peer.taken))?;
        let &(place, _) = first.forms.iter().find(|(_, held)| held == form)?;
        first.ids.as_ref()?.ids.get(place)
    }

    /// The place of the record `taken` among those of its batch ([`Self::records`]).
    fn order_of(taken: Taken) -> (u8, usize) {
        match taken {
            Taken::Record(index) => (0, index as usize),
            Taken::Query(number) => (1, number),
            Taken::Sequence(ordinal) => (2, ordinal as usize),
        }
    }

    /// The records of the log at hand with their ids and the batch that added each (0: the `-subject`
    /// records), batch by batch: its queries, then its loaded sequences, each in order.
    pub(crate) fn records(&self) -> Vec<(usize, Taken, &BelievedIds)> {
        let mut records: Vec<(usize, Taken, &BelievedIds)> = (self.peers.iter())
            .filter_map(|peer| Some((peer.batch, peer.taken, peer.ids.as_deref()?)))
            .collect();
        records.sort_by_key(|&(batch, taken, _)| (batch, Self::order_of(taken)));
        records
    }

    /// The ids that synonyms took without their name, batch by batch in the order of the askings: each
    /// by its batch, its record and its place among the record's ids.
    pub(crate) fn nameless(&self) -> Vec<(usize, Taken, usize)> {
        let mut nameless = self.nameless.clone();
        nameless.sort_by_key(|&(batch, ..)| batch);
        nameless
    }
}

#[cfg(test)]
#[path = "scope_log_tests.rs"]
mod tests;
