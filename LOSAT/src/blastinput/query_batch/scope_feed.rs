//! What the log of a run's scope is told besides the set-up of its batches (`dust_binds`): the
//! records that it follows from the run's first batch on, and what each batch's reports ask of the
//! scope, in NCBI's order (`report::lookup_order`; line RG-XT item pp-names-distinct-bioseq).
//!
//! A report resolves the Seq-id of each hit, and binds the synonyms of each record without a title
//! that it titles: a query of a later batch with such an id is then read as that record, where
//! NCBI keeps the scope for the run (`QueryScopeSpan::Run`). The log has to be told every report
//! from the first on. So it is opened before the first batch, and follows every accession that may
//! decide a query's reading, once the reads of the queries and the `-subject` records met
//! ([`QueryScopes::open_log`]):
//! - a `-subject` record that the scope finds as a query with other contents (`IdScope::differs`);
//! - one without a title of an accession that a query has without a version
//!   (`IdScope::binds_query`);
//! - with the BLAST archive, whose list looks every record up: two records of an accession with
//!   and without a version, of which the one read later is the other
//!   (`report::db_subject::archive_listed`);
//! - two queries of a database search in outfmt 5 of one accession in two forms or versions
//!   (`QueryScopes::with_whole_run_of`).
//!
//! A `-subject` record that is a query (the same defline and letters) is followed only where another
//! record of the run has an accession or an id of it (`own_links`).
//!
//! In any other run a report looks up or titles no record of a query's accession but the queries
//! themselves, whose titles `QueryScopes::catch_up` plays, and `-subject` records that are queries
//! (no two of these have one accession and version: their reader refuses them,
//! `fasta_reader::believed::duplicate_id`): whether the scope has the query or its record shows
//! nowhere. An ordinary run has no log.
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057, 3136-3205
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314

use std::collections::BTreeMap;
use std::sync::Arc;

use rustc_hash::{FxHashMap, FxHashSet};

use super::dust_binds::{DustAsks, EarlierQuery};
use super::{QueryScopeSpan, QueryScopes};
use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::report::lookup_order::{Hit, QueryResult, Reports};
use crate::report::query_bioseq::{Described, HolderRecord};
use crate::seqid::id_scope::subject_find_refusal;
use crate::seqid::mask_handle::compact_handle_key_into;
use crate::seqid::relation::FindsAtPrefetch;
use crate::seqid::scope_log::{
    form_of, link_key, link_parts, links_of, AccessionKey, Answer, LoadedIds, ScopeLog, Taken,
};
use crate::seqid::ParsedSeqId;

/// What the log of the run's scope is fed with besides the batches.
#[derive(Debug, Default)]
pub(super) struct LogFeed {
    /// The `-subject` records that hold each id or accession, by its hash (`link_hash`) and subject
    /// index, sorted.
    subjects: Vec<(u64, u32)>,
    /// The run's reports, by the order in which they ask: the log is told of the first's.
    reports: Vec<Reports>,
    /// The accessions of which the orders of the call's formats have left the scope otherwise, each
    /// with its handles that every order resolved to one record ([`QueryScopes::reads_apart`]).
    apart: FxHashMap<AccessionKey, FxHashSet<Vec<u8>>>,
}

impl LogFeed {
    /// Whether the caller tells the log the run's reports.
    pub(super) fn is_told(&self) -> bool {
        !self.reports.is_empty()
    }

    /// The `-subject` records (by subject index) that hold the id or accession `link`; one whose
    /// link has the same hash may be among them.
    pub(super) fn records_of(&self, link: &AccessionKey) -> impl Iterator<Item = u32> + '_ {
        use std::hash::BuildHasher;
        let hash = rustc_hash::FxBuildHasher.hash_one((link.0, &link.1[..]));
        let from = self.subjects.partition_point(|&(held, _)| held < hash);
        let of_link = self.subjects[from..].iter();
        of_link
            .take_while(move |&&(held, _)| held == hash)
            .map(|&(_, index)| index)
    }
}

/// The results of a batch, or of one round of it, as its reports have them
/// ([`QueryScopes::told_results`], for [`QueryScopes::tell_reports`]).
pub(crate) struct ToldResults {
    pub(crate) results: Vec<ToldQuery>,
    /// The ids of the database sequences of the hits that the log follows, by ordinal id.
    pub(crate) ids: FxHashMap<u32, LoadedIds>,
    /// The run's `PRE_FETCH_SEQS_LIMIT` and the Seq-aligns of the results, which decide whether
    /// they are prefetched.
    pub(crate) prefetch: (Option<i32>, usize),
}

/// The result of the searched query `query` (the run's number).
#[derive(Clone, Debug, Default)]
pub(crate) struct ToldQuery {
    pub(crate) query: usize,
    /// Whether it has a reported hit.
    pub(crate) aligned: bool,
    /// The hits that the log follows ([`QueryScopes::follows_hit`]), in the reports' order.
    pub(crate) hits: Vec<Hit>,
}

/// How many description lines and alignments a report of outfmt 0 to 4 writes of a query's hits,
/// and whether in another order than the search's.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ToldLines {
    pub(crate) descriptions: usize,
    pub(crate) alignments: usize,
    pub(crate) sorted: bool,
}

impl ToldLines {
    /// The hit `subject` at `rank` of the `hits` hits of a query's final list.
    pub(crate) fn hit(self, subject: Taken, rank: usize, hits: usize) -> Hit {
        let written = |most| Described::of((rank, rank), hits, most, self.sorted);
        Hit {
            subject,
            reported: true,
            line: written(self.descriptions),
            aligned: written(self.alignments),
            included: false,
        }
    }
}

/// The reported database sequences of a run whose definition lines were read, by ordinal id
/// (BLASTN's and TBLASTX's `DatabaseTitles`).
type Headers = BTreeMap<u32, crate::algorithm::common::database::ReportedHeader>;

/// The definition lines of the sequence `ordinal`, with its Seq-align id; `None` without parsed
/// Seq-ids.
fn sequence_of(
    headers: &Headers,
    ordinal: u32,
) -> Option<&crate::report::db_subject::ParsedSubject> {
    match headers.get(&ordinal)? {
        crate::algorithm::common::database::ReportedHeader::Parsed(subject) => Some(subject),
        crate::algorithm::common::database::ReportedHeader::Stored(_) => None,
    }
}

/// The ids of the sequence `subject` as a scope that loads it has them (`found`: that finds a query
/// for it).
fn sequence_ids(subject: &crate::report::db_subject::ParsedSubject, found: bool) -> LoadedIds {
    let line = &subject.bioseq_defline().ids;
    let mut other = Vec::new();
    for (at, defline) in subject.deflines().iter().enumerate() {
        if at != subject.bioseq_line() {
            other.extend(defline.ids.iter().cloned());
        }
    }
    let bioseq = BelievedIds::of_sequence(line.clone(), subject.alignment_id().clone());
    LoadedIds {
        found,
        bioseq: Arc::new(bioseq),
        other,
    }
}

/// Whether nine sequences of `headers` have as many ids as NCBI's data loader keeps: it may then have
/// dropped the ids of a sequence while that is still one of its last ten.
fn drops_ids_of_held(headers: &Headers) -> bool {
    use crate::report::db_subject::{BLOBS_KEPT, LOADER_IDS};
    let ids = |&ordinal: &u32| {
        let lines = sequence_of(headers, ordinal)?.deflines().iter();
        Some(lines.map(|line| line.ids.len()).sum::<usize>())
    };
    let mut ids: Vec<usize> = headers.keys().filter_map(ids).collect();
    ids.sort_unstable_by(|a, b| b.cmp(a));
    ids.iter().take(BLOBS_KEPT - 1).sum::<usize>() >= LOADER_IDS
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:186, 271
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:93-95, 2326-2369
/// `DustAsks::loaded` of the reported sequences `headers`: the scope of a batch loads one where it
/// holds no query of its Seq-align id (`FoundShown::has_loaded`). The handle by which it finds a
/// query is that query's, which goes with the batch's queries. `kept`: whether the data loader
/// still holds an id (`LoadsBefore::keeps`: its last 1,000), `None` where the run's one scope does.
/// The loader's last ten sequences hold theirs too: those are among the last 1,000 ids but where
/// [`drops_ids_of_held`].
pub(crate) fn give_loaded(
    headers: &Headers,
    seen: &crate::report::query_bioseq::FoundShown,
    kept: Option<&crate::report::db_subject::LoadsBefore>,
    give: &mut dyn FnMut(&ParsedSeqId, bool),
) {
    let mut unsure = None;
    for &ordinal in headers.keys() {
        let Some(subject) = sequence_of(headers, ordinal) else {
            continue;
        };
        if !seen.has_loaded(ordinal) {
            continue;
        }
        for id in subject.deflines().iter().flat_map(|line| &line.ids) {
            match kept.map(|kept| kept.keeps(id)) {
                None | Some(Some(true)) => give(id, true),
                Some(None) => give(id, false),
                Some(Some(false)) if *unsure.get_or_insert_with(|| drops_ids_of_held(headers)) => {
                    give(id, false);
                }
                Some(Some(false)) => {}
            }
        }
    }
}

/// The hash of the link (`link_key`) of the id `id`, whose handle's form `form` is written over;
/// `None` for one without a handle.
fn link_hash(id: &ParsedSeqId, form: &mut Vec<u8>) -> Option<u64> {
    use std::hash::BuildHasher;
    form.clear();
    matches!(compact_handle_key_into(id, form), Ok(true))
        .then(|| rustc_hash::FxBuildHasher.hash_one(link_parts(form)))
}

/// Whether the record of the ids `ids` is one of a pair of [`own_links`] `own`.
fn of_own(own: &FxHashSet<u64>, ids: &[ParsedSeqId]) -> bool {
    let mut form = Vec::new();
    !own.is_empty()
        && (ids.iter().filter_map(|id| link_hash(id, &mut form))).any(|link| own.contains(&link))
}

/// The links ([`link_hash`]) of the `-subject` records `subjects` that one of the queries is (the
/// same defline and letters, `BelievedIds::shared`), where no other record of the run has one of
/// them: whichever of the two the scope finds, a report shows the same, so that the log needs
/// neither. In a search of a file against itself that is all but the records that differ.
fn own_links(
    subjects: &[FastaRecord],
    queries: impl Iterator<Item = Arc<BelievedIds>>,
) -> FxHashSet<u64> {
    let mut own = FxHashSet::default();
    if subjects.is_empty() {
        return own;
    }
    let mut form = Vec::new();
    // How many ids of the queries and of the `-subject` records have the link, up to two: a query
    // that is no such record counts as two.
    let mut held: FxHashMap<u64, [u8; 2]> = FxHashMap::default();
    let mut hold = |ids: &BelievedIds, role: usize, times: u8| {
        for link in ids.ids.iter().filter_map(|id| link_hash(id, &mut form)) {
            let count = &mut held.entry(link).or_default()[role];
            *count = (*count + times).min(2);
        }
    };
    queries.for_each(|ids| hold(&ids, 0, if ids.shared.is_some() { 1 } else { 2 }));
    let records = || subjects.iter().filter_map(FastaRecord::believed);
    records().for_each(|ids| hold(ids, 1, 1));
    let mut links = Vec::new();
    for ids in records() {
        links.clear();
        links.extend(ids.ids.iter().filter_map(|id| link_hash(id, &mut form)));
        if links.iter().all(|link| held.get(link) == Some(&[1, 1])) {
            own.extend(links.iter().copied());
        }
    }
    own
}

impl QueryScopes {
    /// Opens the log of the run's scope before the set-up of the run's first batch, where a report may
    /// decide how a later batch's query is read (the module's): it follows from then on every record
    /// that shares an id or an accession with such a one. `believed`: the ids of each of the run's
    /// `total` input records, of which the first batch ends at `end`: a run of one batch has a log
    /// only for the warnings of its titles, where the reports title every query or a `-subject`
    /// record has none, and where DUST may bind the id of a record that no query has.
    pub(super) fn open_log(
        &mut self,
        asks: &DustAsks<'_>,
        believed: &dyn Fn(usize) -> Option<Arc<BelievedIds>>,
        (total, end): (usize, usize),
    ) {
        let first = self.batch_starts.is_empty() && self.log_feed.is_none();
        if !first || self.after_calls || asks.orders.is_empty() {
            return;
        }
        let records = || {
            (asks.subjects.records.iter()).filter_map(|record| {
                let ids = record.believed()?;
                Some((&ids.ids[..], !ids.is_untitled(&record.title)))
            })
        };
        let of_records = (asks.id_scope)
            .is_some_and(|scope| scope.differs() || scope.binds_query(records()))
            || (asks.orders.iter()).any(|order| order.asks_every_record())
                && asks.subjects.listed_by_others;
        let asks_synonyms = || {
            (asks.orders.iter()).any(|order| order.titles_queries().is_some())
                || records().any(|(_, titled)| !titled)
        };
        let dust_binds =
            || asks.masks.is_some() && asks.id_scope.is_some_and(|scope| scope.finds_weakly());
        let several_batches = end < total;
        if !(of_records || self.logs_from_start)
            || !(several_batches || asks_synonyms() || dust_binds())
        {
            return;
        }
        // The names that link two ids, one of them without an accession: as keys of their own.
        const NAME: u8 = 1;
        let queries = || (0..total).filter_map(believed);
        let mut names: FxHashSet<Vec<u8>> = FxHashSet::default();
        let mut note_names = |ids: &[ParsedSeqId]| {
            let alone = ids.iter().filter_map(crate::seqid::relation::name_alone);
            names.extend(alone.map(<[u8]>::to_ascii_lowercase));
        };
        records().for_each(|(ids, _)| note_names(ids));
        queries().for_each(|ids| note_names(&ids.ids));
        let links_of_id = |id: &ParsedSeqId| {
            let form = form_of(id);
            let named =
                |name: &[u8]| Some(name.to_ascii_lowercase()).filter(|of| names.contains(of));
            let name = (id.textseq().and_then(|text| text.name.as_deref()))
                .or_else(|| crate::seqid::relation::name_alone(id));
            let link = form.as_deref().map(link_key);
            (link.into_iter())
                .chain(
                    name.filter(|_| !names.is_empty())
                        .and_then(named)
                        .map(|of| (NAME, of)),
                )
                .filter_map(|link| Some((link, form.clone()?)))
                .collect::<Vec<(AccessionKey, Vec<u8>)>>()
        };
        let own = match names.is_empty() {
            true => own_links(asks.subjects.records, queries()),
            false => FxHashSet::default(),
        };
        let mut wanted: FxHashSet<AccessionKey> = FxHashSet::default();
        // The records that link two keys.
        let mut linked: Vec<Vec<AccessionKey>> = Vec::new();
        let mut note_linked = |links: Vec<AccessionKey>| {
            if links.len() > 1 {
                linked.push(links);
            }
        };
        let mut of_subjects: FxHashSet<AccessionKey> = FxHashSet::default();
        for (ids, _) in records().filter(|&(ids, _)| !of_own(&own, ids)) {
            let links: Vec<_> = ids
                .iter()
                .flat_map(links_of_id)
                .map(|link| link.0)
                .collect();
            of_subjects.extend(links.iter().cloned());
            note_linked(links);
        }
        let mut forms: FxHashMap<AccessionKey, Vec<u8>> = FxHashMap::default();
        for ids in queries().filter(|ids| !of_own(&own, &ids.ids)) {
            let links: Vec<_> = ids.ids.iter().flat_map(links_of_id).collect();
            for (link, form) in &links {
                if of_subjects.contains(link)
                    || forms.entry(link.clone()).or_insert_with(|| form.clone()) != form
                {
                    wanted.insert(link.clone());
                }
            }
            note_linked(links.into_iter().map(|link| link.0).collect());
        }
        loop {
            let before = wanted.len();
            for links in &linked {
                if links.iter().any(|link| wanted.contains(link)) {
                    wanted.extend(links.iter().cloned());
                }
            }
            if wanted.len() == before {
                break;
            }
        }
        wanted.retain(|&(kind, _)| kind != NAME);
        if !wanted.is_empty() {
            self.catch_up(wanted.into_iter().collect(), asks);
        }
    }

    /// The log of the run's scope exists, with what made handles before the batch being read.
    pub(super) fn start_feed(&mut self, asks: &DustAsks<'_>) {
        if self.log_feed.is_some() {
            return;
        }
        let mut feed = LogFeed {
            reports: asks.orders.iter().copied().map(Reports::of).collect(),
            ..LogFeed::default()
        };
        let adding = &mut self.adding;
        let log = adding.log.get_or_insert_with(Default::default);
        log.of_run(
            self.after_calls,
            !asks.orders.is_empty(),
            self.program == "BLASTN",
        );
        let mut form = Vec::new();
        for (index, record) in (0u32..).zip(asks.subjects.records) {
            let ids = record.believed().map_or(&[][..], |ids| &ids.ids);
            for id in ids {
                if let Some(link) = link_hash(id, &mut form) {
                    log.note_made(&form, 0);
                    feed.subjects.push((link, index));
                }
            }
        }
        feed.subjects.sort_unstable();
        for (record, form) in adding.handles.each() {
            let batch = (self.batch_starts).partition_point(|&(_, first)| first <= record);
            log.note_made(form, batch);
        }
        log.begin_batch(self.batch_starts.len() + 1);
        (asks.loaded)(&mut |id, sure| {
            if let Some(form) = form_of(id) {
                match sure {
                    true => log.note_loaded(&form),
                    false => log.may_be_made(&form),
                }
            }
        });
        self.log_feed = Some(Box::new(feed));
    }

    /// The log of the scope of one batch exists, with what the sequences loaded for the batches
    /// before made: their infos outlive the scope that loaded them. Beside another format, the
    /// archive of a database search, which loads none, and SAM, whose header keeps the ids of its
    /// queries, do not tell alike what they made: a reported id that this decides is refused
    /// (`dust_unsure`).
    pub(super) fn start_batch_log(&mut self, asks: &DustAsks<'_>) {
        let log = (self.adding.log).get_or_insert_with(Default::default);
        log.of_run(false, true, self.program == "BLASTN");
        log.begin_batch(1);
        let alike = asks.orders.len() < 2
            || !asks.archive && !(asks.orders.iter()).any(|order| order.names_queries());
        (asks.loaded)(&mut |id, sure| {
            if let Some(form) = form_of(id) {
                match sure && alike {
                    true => log.note_made(&form, 0),
                    false => log.may_be_made(&form),
                }
            }
        });
    }

    /// Whether the record `record` of the batch being read, no repeat of a query, is what the log
    /// gives for its Seq-loc id, `taken`: a `-subject` record of the same defline and letters
    /// (`BelievedIds::shared`, of the whole records: a search keeps a record's letters packed, or
    /// cut to a range), or the database sequence of that id, which a report shows only where it is a
    /// later query's own record (`report::query_bioseq::check`).
    pub(super) fn is_record(log: &ScopeLog, taken: Taken, record: &FastaRecord) -> bool {
        let (Some(ids), Some(of)) = (record.believed(), log.ids_of(taken)) else {
            return false;
        };
        match taken {
            Taken::Query(_) => false,
            Taken::Sequence(_) => form_of(&of.best) == form_of(&ids.best),
            // The reader refuses a second `-subject` record of one of the ids.
            Taken::Record(_) => ids.shared.is_some() && ids.ids == of.ids,
        }
    }

    /// Whether the formats of the call read the query of a later batch with the ids `ids` otherwise,
    /// or may: their reports have left the scope otherwise of an accession of it.
    pub(super) fn reads_apart(&self, log: &ScopeLog, ids: &BelievedIds) -> bool {
        let Some(feed) = self
            .log_feed
            .as_deref()
            .filter(|feed| !feed.apart.is_empty())
        else {
            return false;
        };
        let alike = |form: &Vec<u8>| {
            feed.apart.values().any(|alike| alike.contains(form)) && log.resolved_to(form).is_some()
        };
        (links_of(&ids.ids).iter()).any(|link| feed.apart.contains_key(link))
            && !form_of(&ids.best).is_some_and(|form| alike(&form))
    }

    /// The query that outfmt 5 and 13 to 16 show for the searched query `query`, by its number in
    /// the scope.
    fn shown_number(&self, query: usize) -> usize {
        let show = Self::xml_show(Some(self), query);
        self.item_of(HolderRecord::Searched(show.label.unwrap_or(query)))
    }

    /// The searched queries among `queries`, each its number in the run and in the scope.
    fn searched_of<'q>(
        &'q self,
        queries: &'q BTreeMap<usize, Option<EarlierQuery>>,
    ) -> impl Iterator<Item = (usize, usize)> + 'q {
        let queries = (queries.iter()).filter(|&(&number, query)| {
            query.is_some() && self.is_searched(number) && self.follows_query(number)
        });
        queries.filter_map(|(&number, _)| match self.holder_of(number) {
            HolderRecord::Searched(query) => Some((query, number)),
            HolderRecord::Skipped(_) => None,
        })
    }

    /// Whether the reports of the batches before, whichever of the call's formats, resolved the
    /// Seq-id `id` of the `-subject` record of the subject index `index` to that record itself.
    pub(super) fn is_shown_as_itself(&self, index: u32, id: &ParsedSeqId) -> bool {
        let Some(feed) = self.log_feed.as_deref().filter(|feed| feed.is_told()) else {
            return false;
        };
        let record = Taken::Record(index);
        let resolved = |log: &ScopeLog| {
            let id = Some(id).filter(|_| log.holds(record))?;
            log.resolved_to(&form_of(id)?)
        };
        (self.adding.log.as_deref()).and_then(resolved) == Some(Answer::Of(record))
            && !links_of(std::slice::from_ref(id))
                .iter()
                .any(|link| feed.apart.contains_key(link))
    }

    /// Whether the log holds the query `number` of the scope.
    fn follows_query(&self, number: usize) -> bool {
        (self.adding.log.as_deref()).is_none_or(|log| log.holds(Taken::Query(number)))
    }

    /// The batch, from 1, whose reports write the title that the result of the searched query
    /// `query` shows, which they held; `None` where none added has.
    fn made_in(&self, query: usize) -> Option<usize> {
        let searched = self.input_records - self.skipped.len();
        let next =
            (query + 1..searched).find(|&next| !Self::xml_show(Some(self), next).joins_held)?;
        Some((self.batch_starts).partition_point(|&(first, _)| first <= next))
    }

    /// The titles of the queries `queries` of the batches before that the reports of the batch
    /// `batch` wrote (`Lookups::titles_queries`), and what those of SAM may have looked up.
    pub(super) fn play_titles(
        &self,
        log: &mut ScopeLog,
        queries: &BTreeMap<usize, Option<EarlierQuery>>,
        batch: usize,
        asks: &DustAsks<'_>,
    ) {
        let Some(&order) = asks.orders.first() else {
            return;
        };
        let titled: Vec<usize> = (self.searched_of(queries))
            .filter(|&(query, number)| match order.titles_queries() {
                Some(true) => self.made_in(query) == Some(batch),
                Some(false) => self.batch_of(number) == batch,
                None => false,
            })
            .map(|(query, _)| match order.titles_queries() {
                Some(true) => self.shown_number(self.held_first(query)),
                _ => self.shown_number(query),
            })
            .collect();
        for shown in titled {
            let best = log.ids_of(Taken::Query(shown)).map(|ids| ids.best.clone());
            if let Some(Answer::Of(of)) = best.and_then(|best| log.look_up(&best)) {
                log.title(of, true);
            }
        }
        if order.names_queries() {
            let of_batch: Vec<usize> = (self.searched_of(queries))
                .filter(|&(_, number)| self.batch_of(number) == batch)
                .map(|(_, number)| number)
                .collect();
            for number in of_batch {
                let named = log.ids_of(Taken::Query(number)).map(|ids| {
                    crate::report::db_subject::forced_accession(&ids.best, &ids.ids).clone()
                });
                if let Some(named) = named {
                    log.may_look_up(&named);
                }
            }
        }
    }

    /// The query (its number in the scope) that the held report shows which the result of the searched
    /// query `query` joins; `None` where it joins none.
    fn joined(&self, query: usize) -> Option<usize> {
        let joins = Self::xml_show(Some(self), query).joins_held;
        joins.then(|| self.shown_number(self.held_first(query)))
    }

    /// The first searched query of the held report that the result of `query` is in.
    fn held_first(&self, query: usize) -> usize {
        let joins = |&query: &usize| Self::xml_show(Some(self), query).joins_held;
        let mut first = query;
        while first > 0 && joins(&first) {
            first -= 1;
        }
        first
    }

    /// The results of the queries `queries` of the batches before that no report has shown yet are
    /// held (`Reports::hold`). Where the formats of the call do not write their titles alike, their
    /// accessions are read apart from now on.
    pub(super) fn hold_titles(
        &mut self,
        queries: &BTreeMap<usize, Option<EarlierQuery>>,
        asks: &DustAsks<'_>,
    ) {
        let held: Vec<QueryResult> = (self.searched_of(queries))
            .filter(|&(query, _)| self.made_in(query).is_none())
            .map(|(query, number)| QueryResult {
                query: number,
                shown: self.shown_number(query),
                joins: self.joined(query),
                ..QueryResult::default()
            })
            .collect();
        let Some(feed) = self.log_feed.as_deref_mut() else {
            return;
        };
        for reports in &mut feed.reports {
            if reports.lookups().titles_queries() == Some(true) {
                held.iter().for_each(|result| reports.hold(result.clone()));
            }
        }
        let alike = asks.orders.windows(2).all(|orders| {
            orders[0].titles_queries() == orders[1].titles_queries()
                && orders[0].names_queries() == orders[1].names_queries()
        });
        if !alike {
            // Those whose title, or whose name in SAM, asks for more than their Seq-loc id.
            let asks_more = |query: &&EarlierQuery| {
                let ids = &query.ids;
                query.untitled
                    || crate::report::db_subject::forced_accession(&ids.best, &ids.ids) != &ids.best
            };
            for query in queries.values().flatten().filter(asks_more) {
                for link in links_of(&query.ids.ids) {
                    feed.apart.entry(link).or_default();
                }
            }
        }
    }

    /// Whether the scopes follow what the run's reports ask ([`Self::tell_reports`]): none does in an
    /// ordinary run.
    #[inline]
    pub(crate) fn follows_reports(&self) -> bool {
        self.span == QueryScopeSpan::Run && self.log_feed.is_some()
    }

    /// The results `queries`, each searched query of the batch added last with its hits in the
    /// reports' order, the ordinal ids of the database sequences `headers`, or the subject indices of
    /// the `-subject` records (`None`), for [`Self::tell_reports`]. `prefetch`:
    /// [`ToldResults::prefetch`].
    pub(crate) fn told_results(
        &self,
        queries: impl Iterator<Item = (usize, Vec<u32>)>,
        headers: Option<&Headers>,
        lines: ToldLines,
        prefetch: (Option<i32>, usize),
    ) -> ToldResults {
        let mut ids = FxHashMap::default();
        let told = |(query, subjects): (usize, Vec<u32>)| {
            let hits = subjects.iter().enumerate().filter_map(|(rank, &subject)| {
                let (taken, follows) = match headers {
                    Some(headers) => {
                        let taken = Taken::Sequence(subject);
                        let sequence = sequence_of(headers, subject)?;
                        let of_lines = sequence.deflines().iter().flat_map(|line| &line.ids);
                        let follows = self.follows_hit(taken, of_lines);
                        if follows {
                            // The log may not hold the query that the scope finds for it.
                            let finds = |queries: FindsAtPrefetch<'_>| {
                                queries.finds(sequence.reported_keys())
                            };
                            ids.entry(subject).or_insert_with(|| {
                                sequence_ids(sequence, self.at_prefetch(query).is_some_and(finds))
                            });
                        }
                        (taken, follows)
                    }
                    None => {
                        let taken = Taken::Record(subject);
                        (taken, self.follows_hit(taken, []))
                    }
                };
                follows.then(|| lines.hit(taken, rank, subjects.len()))
            });
            ToldQuery {
                query,
                aligned: !subjects.is_empty(),
                hits: hits.collect(),
            }
        };
        let results = queries.map(told).collect();
        ToldResults {
            results,
            ids,
            prefetch,
        }
    }

    /// Whether the log follows the hit `subject`, of a database sequence with the ids `ids`.
    pub(crate) fn follows_hit<'i>(
        &self,
        subject: Taken,
        ids: impl IntoIterator<Item = &'i ParsedSeqId>,
    ) -> bool {
        (self.adding.log.as_deref()).is_some_and(|log| match subject {
            Taken::Sequence(_) => log.follows_sequence(ids),
            _ => log.holds(subject),
        })
    }

    /// Tells the scope's log what the reports of the batch added last asked, whose results are
    /// `told` (one after the other of its rounds): the reader of the next batch reads by it. The
    /// warnings that NCBI's scope writes while they ask for synonyms, or LOSAT's refusal of the batch
    /// (`refuse_past_records`).
    pub(crate) fn tell_reports(
        &mut self,
        asks: &DustAsks<'_>,
        told: &[ToldResults],
    ) -> anyhow::Result<Vec<u8>> {
        if !self.follows_reports() {
            return Ok(Vec::new());
        }
        self.refuse_past_records(told)?;
        if self.defers() {
            // DUST read the batch's queries before its reports.
            self.dust_deferred(asks);
        }
        let results: Vec<Vec<QueryResult>> = (told.iter())
            .map(|told| {
                told.results
                    .iter()
                    .map(|told| self.result_of(told))
                    .collect()
            })
            .collect();
        let mut log = self.adding.log.take().expect("the feed made it");
        let feed = self.log_feed.as_deref_mut().expect("tested above");
        let tell = |reports: &mut Reports, log: &mut ScopeLog| {
            for (told, results) in told.iter().zip(&results) {
                let ids = |ordinal| told.ids.get(&ordinal).cloned();
                reports.report(log, results, &ids, told.prefetch);
            }
        };
        let before = (feed.reports.len() > 1).then(|| log.clone());
        let mut named = Vec::new();
        let mut orders = feed.reports.iter_mut();
        if let Some(first) = orders.next() {
            tell(first, &mut log);
            named.extend(first.take_named());
        }
        for (other, before) in orders.zip(before.iter().cycle()) {
            let mut own = before.clone();
            tell(other, &mut own);
            named.extend(other.take_named());
            for (link, alike) in log.apart(&own) {
                feed.apart.entry(link).or_insert(alike);
            }
        }
        let asked = log.take_asked();
        let warnings = super::dust_binds::report_warnings(&log, asked, self.program);
        for (query, answer) in named {
            let read = self.first_of_repeat(query).unwrap_or(query);
            let (found, letters) = match answer {
                Answer::Of(Taken::Query(found)) => {
                    (Some(found), Some(self.adding.own_letter_count(found)))
                }
                Answer::Of(taken) => (log.read_as(taken), log.letters_of(taken)),
                Answer::Untold => (None, None),
            };
            if found != Some(read) {
                self.note_named(query, letters);
            }
        }
        self.adding.log = Some(log);
        Ok(warnings)
    }

    /// LOSAT's refusal of a query with a hit in `told` that NCBI reads past the end of the `-subject`
    /// record that it is (`past_records`), where it has none.
    fn refuse_past_records(&self, told: &[ToldResults]) -> anyhow::Result<()> {
        let mut aligned = (told.iter().flat_map(|told| &told.results)).filter(|told| told.aligned);
        if self.past_records.is_empty() {
            return Ok(());
        }
        let refused = aligned.find_map(|told| {
            let record = self.item_of(HolderRecord::Searched(told.query));
            (self.past_records.iter()).find(|&&(past, _)| past == record)
        });
        match refused {
            Some((_, id)) => Err(subject_find_refusal(id, self.name)),
            None => Ok(()),
        }
    }

    /// The run ends: its formatter writes the held reports (`Reports::make_held`). The warnings of
    /// its scope then.
    pub(crate) fn end_reports(&mut self) -> Vec<u8> {
        if !self.follows_reports() {
            return Vec::new();
        }
        let (Some(log), Some(feed)) =
            (self.adding.log.as_deref_mut(), self.log_feed.as_deref_mut())
        else {
            return Vec::new();
        };
        if let Some(first) = feed.reports.first_mut() {
            first.make_held(log, &|_| None);
        }
        let asked = log.take_asked();
        super::dust_binds::report_warnings(log, asked, self.program)
    }

    /// `told` by the scope's numbers.
    fn result_of(&self, told: &ToldQuery) -> QueryResult {
        QueryResult {
            query: self.item_of(HolderRecord::Searched(told.query)),
            shown: self.shown_number(told.query),
            joins: self.joined(told.query),
            aligned: told.aligned,
            hits: told.hits.clone(),
        }
    }
}

#[cfg(test)]
#[path = "scope_feed_tests.rs"]
mod tests;
