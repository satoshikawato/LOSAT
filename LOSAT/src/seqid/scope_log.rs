//! NCBI's map of a scope's Seq-id handles to its Bioseqs, played again in the order in which a run
//! asks it ([`ScopeLog`]): the one owner of which record a Seq-id is, where several records of a
//! scope share an accession (line RG-XT item pp-names-distinct-bioseq).
//!
//! - RESOLVE ([`ScopeLog::look_up`]): the first lookup of a handle picks a Bioseq among those held
//!   then, and the map keeps it: a record added later does not change it. The pick: the queries,
//!   then the `-subject` records; in each, a Bioseq with the handle itself, else NCBI's walk of the
//!   handles that the id matches weakly (`relation::weak_match_choice_of`). Of several Bioseqs with
//!   one handle, one that a lookup resolved before goes first, then the first added.
//! - PEEK ([`ScopeLog::peek`]): the same answer, nothing kept.
//! - SYNONYMS ([`ScopeLog::ask_synonyms`]), asked once a Bioseq: each handle that exists and that
//!   an id of the Bioseq reverse-matches (the tree, the accession, the version or none, any name),
//!   and each accession.version without its name, is bound to the Bioseq where nothing resolved it;
//!   resolved to another one, NCBI warns (1202.17, [`FailedBind`]).
//!
//! The log holds the records that share an accession alone ([`ScopeLog::covers`]), and only a run
//! with such records has one. What it cannot know is [`Answer::Untold`], never a guess:
//! - a handle that packs exists from the moment any accession with its prefix, number of digits and
//!   version (none) was read in the process, not from its own record (`gb|KCW55555|` makes
//!   `gb|KCW99999|`): [`ScopeLog::note_made`] takes those that the run reads, the loaded database
//!   sequences' are not known;
//! - a report of a batch before may have looked up what a `-subject` record is, which the callers do
//!   not tell the log but for the queries found ([`ScopeLog::tell`]).
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057, 1769-1809, 2935-2969, 3136-3205
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-939
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1286-1328, 1581-1628

use std::sync::Arc;

use rustc_hash::{FxHashMap, FxHashSet};

use super::mask_handle::{compact_handle_key_into, AccessionForm, PackedInfo};
use super::relation::{
    has_handle, weak_match_choice_of, weak_match_with, with_other_form_handle, NameBlockers,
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
}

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

/// A synonym of the query `record` that the scope has resolved to another record, `held`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct FailedBind {
    pub(crate) record: usize,
    pub(crate) of: Synonyms,
    pub(crate) handle: Vec<u8>,
    pub(crate) held: Taken,
}

/// The tree and the accession of a handle (`AccessionForm::accession_key`).
pub(crate) type AccessionKey = (u8, Vec<u8>);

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
    /// The accessions whose every record is in the log, with their handles in order.
    covered: FxHashMap<AccessionKey, Vec<Held>>,
    resolved: FxHashMap<Vec<u8>, Resolved>,
    /// The infos of the packed handles without a version that exist, by the batch that made them
    /// (0: a `-subject` record).
    made: FxHashMap<PackedInfo, usize>,
    /// The number of the batch being read, from 1; whether batches came before the log's first
    /// (calls before of one run), and whether loaded sequences make handles after each batch.
    batch: usize,
    after_others: bool,
    loads: bool,
    /// Whether synonyms were asked of a record.
    binds: bool,
    /// The queries of the finds told ([`Self::tell`]) that the log did not hold then.
    told_queries: Vec<usize>,
    /// The queries whose synonyms may be asked after the batch ([`Self::defer`]).
    deferred: Vec<usize>,
    /// What the synonyms asked since [`Self::take_asked`] did.
    asked: Asked,
}

/// What asking for synonyms did besides binding them.
#[derive(Clone, Debug, Default)]
pub(crate) struct Asked {
    /// The synonyms resolved to another record, in the order of NCBI's warnings of them.
    pub(crate) failed: Vec<FailedBind>,
    /// The ids taken without their name, in order: each its query and its place among the ids.
    pub(crate) nameless: Vec<(usize, usize)>,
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
    /// The log is of a run whose first batch here comes after other calls where `after_others`, and
    /// whose reports load database sequences into the scope where `loads`.
    pub(crate) fn of_run(&mut self, after_others: bool, loads: bool) {
        (self.after_others, self.loads) = (after_others, loads);
    }

    /// The batch `batch` (from 1) is read from now on.
    pub(crate) fn begin_batch(&mut self, batch: usize) {
        self.batch = batch;
    }

    /// Whether every record of the accession is in the log.
    pub(crate) fn covers(&self, accession: &AccessionKey) -> bool {
        self.covered.contains_key(accession)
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
        let made = AccessionForm::of(form).filter(AccessionForm::is_versionless);
        if let Some(info) = made.and_then(|form| form.versionless_info()) {
            let first = self.made.entry(info).or_insert(since);
            *first = since.min(*first);
        }
    }

    /// Adds the record `taken` with the ids `ids`: its handles exist, nothing is resolved. A record
    /// that the log holds stays as it is.
    pub(crate) fn add(&mut self, taken: Taken, ids: &Arc<BelievedIds>) {
        let at = self.peers.len();
        if *self.at.entry(taken).or_insert(at) != at {
            return;
        }
        let mut forms = Vec::new();
        for (place, id) in ids.ids.iter().enumerate() {
            let Some(form) = form_of(id) else {
                continue;
            };
            let holders = self.holders.entry(form.clone()).or_default();
            if holders.last() != Some(&at) {
                holders.push(at);
            }
            self.hold(&form, taken);
            forms.push((place, form));
        }
        self.push(taken, Some(Arc::clone(ids)), forms);
    }

    fn push(&mut self, taken: Taken, ids: Option<Arc<BelievedIds>>, forms: Vec<(usize, Vec<u8>)>) {
        self.peers.push(Peer {
            taken,
            ids,
            forms,
            looked_up: false,
            asked: false,
        });
    }

    /// Adds the record `taken`, which is not at hand but for its handles `forms`: whether its
    /// synonyms were asked is not known, so neither is what became of each that no record holds.
    pub(crate) fn add_unknown(&mut self, taken: Taken, forms: &[Vec<u8>]) {
        let at = self.peers.len();
        if *self.at.entry(taken).or_insert(at) != at {
            return;
        }
        for form in forms {
            self.holders.entry(form.clone()).or_default().push(at);
            self.hold(form, taken);
        }
        self.push(taken, None, Vec::new());
        for id in forms.iter().filter_map(|form| AccessionForm::of(form)) {
            for form in [id.nameless(), id.versionless()].into_iter().flatten() {
                if !self.holders.contains_key(&form) {
                    self.untold(form);
                }
            }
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
        }
    }

    /// The first record of `source` with the handle `form`: one that a lookup resolved before.
    fn holder(&self, form: &[u8], source: fn(Taken) -> bool) -> Option<usize> {
        let mut holders =
            (self.holders.get(form)?.iter().copied()).filter(|&at| source(self.peers[at].taken));
        let first = holders.next()?;
        if self.peers[first].looked_up {
            return Some(first);
        }
        Some((holders.find(|&at| self.peers[at].looked_up)).unwrap_or(first))
    }

    /// The pick of a lookup of `id` (`form`: its handle) that nothing resolved.
    fn pick(&self, id: &ParsedSeqId, form: &[u8]) -> Option<Answer> {
        let queries = |taken: Taken| matches!(taken, Taken::Query(_));
        let records = |taken: Taken| matches!(taken, Taken::Record(_));
        let sources: [fn(Taken) -> bool; 2] = [queries, records];
        (sources.into_iter()).find_map(|source| match self.holder(form, source) {
            Some(at) => Some(Answer::Of(self.peers[at].taken)),
            None => self.weak_pick(id, source),
        })
    }

    /// The pick among the records of `source` with a handle that `id` matches weakly.
    fn weak_pick(&self, id: &ParsedSeqId, source: fn(Taken) -> bool) -> Option<Answer> {
        let peers = || self.peers.iter().filter(|peer| source(peer.taken));
        let ids = || {
            let ids = peers().filter_map(|peer| Some((peer.taken, peer.ids.as_ref()?)));
            ids.flat_map(|(taken, ids)| ids.ids.iter().map(move |id| (taken, id)))
        };
        let other =
            with_other_form_handle(id, |other| ids().find(|(_, held)| has_handle(held, other)));
        if let Some((taken, _)) = other.flatten() {
            return Some(Answer::Of(taken));
        }
        id.textseq()?;
        if peers().any(|peer| peer.ids.is_none()) {
            return Some(Answer::Untold);
        }
        let mut seen: FxHashSet<Vec<u8>> = FxHashSet::default();
        let mut held: Vec<(&ParsedSeqId, usize)> = Vec::new();
        let mut sure = Vec::new();
        for (_, of_peer) in ids() {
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
        let form = form_of(id)?;
        self.exists(&form);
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
                if let Taken::Query(query) = of {
                    self.asked.nameless.push((query, place));
                }
                // A handle from now on, which a later record's ids reverse-match.
                let at = Self::place_of(&mut handles, &nameless);
                self.bind(&handles[at], of, Synonyms::Nameless(place));
            }
            self.covered.insert(accession, handles);
        }
        self.peers[at].forms = forms;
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
        if self.after_reports() && (self.loads || self.after_others) {
            // A loaded sequence, or a record of a call before, may have made it.
            self.untold(form);
        } else if (self.made.get(&info)).is_some_and(|&since| since <= self.batch) {
            Self::place_of(handles, &form);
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
                if let (true, Taken::Query(record)) = (other != of, of) {
                    self.asked.failed.push(FailedBind {
                        record,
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

    /// Whether the log holds the record `taken`.
    pub(crate) fn holds(&self, taken: Taken) -> bool {
        self.at.contains_key(&taken)
    }

    /// Whether the synonyms of the record `of` were asked.
    pub(crate) fn has_asked(&self, of: Taken) -> bool {
        (self.at.get(&of)).is_some_and(|&at| self.peers[at].asked)
    }

    /// Whether the synonyms of the query `query` are asked is told after the batch's reports
    /// ([`Self::take_deferred`]).
    pub(crate) fn defer(&mut self, query: usize) {
        self.deferred.push(query);
    }

    /// Whether a query is deferred.
    pub(crate) fn defers(&self) -> bool {
        !self.deferred.is_empty()
    }

    /// The queries deferred, in order, which are none then.
    pub(crate) fn take_deferred(&mut self) -> Vec<usize> {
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
    /// alone (`gb|X|`, of the masked `gb|X.1|NAME`) is not told as a synonym: such a query stays
    /// refused beside a version of its accession, as the description lines and SAM do not ask the
    /// log yet what a record's other ids are.
    pub(crate) fn takes(&self, form: &[u8]) -> Option<usize> {
        let held = self.resolved.get(form)?;
        let versionless = || AccessionForm::of(form).is_some_and(|form| form.is_versionless());
        let told = held.told || held.beyond && !versionless();
        match held.answer {
            Answer::Of(Taken::Query(query)) if told => Some(query),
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

    /// The ids of the record `taken`, where they are at hand.
    pub(crate) fn ids_of(&self, taken: Taken) -> Option<&BelievedIds> {
        self.peers[*self.at.get(&taken)?].ids.as_deref()
    }

    /// The Seq-id with the handle `form` of the first record at hand that has one, in the order of
    /// [`Self::records`].
    pub(crate) fn first_id_of(&self, form: &[u8]) -> Option<&ParsedSeqId> {
        let holders = self.holders.get(form)?.iter().map(|&at| &self.peers[at]);
        let first = (holders.filter(|peer| peer.ids.is_some()))
            .min_by_key(|peer| Self::order_of(peer.taken))?;
        let &(place, _) = first.forms.iter().find(|(_, held)| held == form)?;
        first.ids.as_ref()?.ids.get(place)
    }

    /// The place of the record `taken` among [`Self::records`].
    fn order_of(taken: Taken) -> (u8, usize) {
        match taken {
            Taken::Record(index) => (0, index as usize),
            Taken::Query(number) => (1, number),
        }
    }

    /// The records of the log at hand with their ids: the `-subject` records, then the queries,
    /// each in order.
    pub(crate) fn records(&self) -> Vec<(Taken, &BelievedIds)> {
        let mut records: Vec<(Taken, &BelievedIds)> = (self.peers.iter())
            .filter_map(|peer| Some((peer.taken, peer.ids.as_deref()?)))
            .collect();
        records.sort_by_key(|&(taken, _)| Self::order_of(taken));
        records
    }
}

#[cfg(test)]
#[path = "scope_log_tests.rs"]
mod tests;
