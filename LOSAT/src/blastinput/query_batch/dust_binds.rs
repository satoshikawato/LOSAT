//! The queries that BLASTN's DUST filter binds to another query of their scope (line RG-XT item
//! pp-names-distinct-bioseq, review RVPPNW G1).
//!
//! NCBI's reader takes each record's length without resolving its Seq-id in the scope, so that a
//! batch's set-up is the first to look the ids of its queries up. DUST reads the batch's queries
//! in order: it resolves each query's own id, and where it masks a letter, its map of the masks to
//! the query's Seq-loc asks the scope for the synonyms of that Bioseq. A later query `gb|X.1|` or
//! `gb|X.1|KCNB` of `gb|X.1|KCNA` is then searched and shown as that one, as an exact repeat is
//! (`RepeatQuery`), in its batch and in every later one of the same scope; a synonym resolved to
//! another Bioseq stays so, and NCBI writes `Warning: (1202.17) [blastn] CScope::GetSynonyms: ...`
//! (`scope_warnings`). What is resolved to what is the scope's log (`seqid::scope_log::ScopeLog`);
//! this module tells it what DUST asks.
//!
//! A scope has a log only once two of its records share an accession in two forms, or in two
//! versions beside an id of an accession alone (`QueryScopes::of_several_versions`), or a
//! `-subject` record is found as a query with other contents or may take a query's Seq-id
//! (`scope_feed`, which opens it before the run's first batch where it can, and tells it what the
//! reports ask). Else the log of a scope of the run is made from the records of the batches before
//! (`QueryScopes::catch_up`): those of one accession, asked for again once, played batch by batch.
//! The reader needs it before its count of the batch, which reads a later query by the letters of
//! the one that it is: a count that meets such a record is made again with the log
//! (`BatchCount::next_dusted_batch`).
//!
//! No other program filters its queries so: `tblastx`, `blastx` and the protein programs mask in
//! the core, and WindowMasker's and the repeat filter's masks are made without such a map. Their
//! scopes have a log for what the titles of their reports bind alone.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/dust_filter.cpp:92-130, 168-190
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1788-1800, 2935-2969, 3136-3205

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use rustc_hash::{FxHashMap, FxHashSet};

use super::{BatchCount, CountedBatch, Meets, QueryScope, QueryScopeSpan, QueryScopes};
use super::{QueryMasks, RecordRead, SetUpRead};
use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::seq_range::Placements;
use crate::report::lookup_order::{self, Dusted, Lookups};
use crate::report::query_bioseq::HolderRecord;
use crate::seqid::id_scope::{match_form, subject_find_refusal, IdScope};
use crate::seqid::mask_handle::AccessionForm;
use crate::seqid::relation::{query_handle_into, OwnKeys, RecordHandles};
use crate::seqid::scope_log::{
    form_of, link_parts, links_of, AccessionKey, Answer, Asked, ScopeLog, Taken,
};
use crate::seqid::ParsedSeqId;
use crate::sequence::packed_subject::PackedNucleotide;

#[path = "scope_warnings.rs"]
mod scope_warnings;

/// What the scopes ask of the caller that reads its query batches after the reports of those before
/// (`QueryScopes::bind_dusted`, `BatchCount::next_dusted_batch`, `QueryScopes::tell_reports`).
pub(crate) struct DustAsks<'r> {
    /// Whether DUST masks a letter of a query's searched interval; `None` where none reads them.
    pub(crate) masks: Option<&'r dyn Fn(&[u8]) -> bool>,
    /// Whether `masks` of a query may wait until its batch is searched: the caller tells the
    /// search's masks then (`QueryScopes::ask_deferred`), or has every record of the batches before
    /// at hand (`earlier`).
    pub(crate) masks_wait: bool,
    /// Whether NCBI wrote the batch's request (`-export_search_strategy`) before its set-up, whose
    /// Bioseqs look each searched query's own id up: DUST then finds each resolved to its own
    /// record.
    pub(crate) requested: bool,
    /// Whether a report of the run is the BLAST archive, which holds the warnings: refused where
    /// NCBI's lines are not determined.
    pub(crate) archive: bool,
    /// The input records of the batches before with these numbers in the run (ascending and
    /// distinct), in that order, each with whether the test given masks its letters (the whole
    /// record's): asked where a batch's records share an accession with them.
    pub(crate) earlier: &'r EarlierQueries<'r>,
    /// The `-subject` records, which NCBI's scope holds before the first query (none of a database
    /// search), and the scope of the reads of both, which tells once the queries are read whether
    /// it finds one of them as a query with other contents (`IdScope::differs`), or may take a
    /// query for one (`IdScope::binds_query`): the caller then tells every report
    /// (`QueryScopes::tell_reports`).
    pub(crate) subjects: ScopeSubjects<'r>,
    pub(crate) id_scope: Option<&'r IdScope>,
    /// What the run's reports ask the scope, by format. Empty where the caller tells none.
    pub(crate) orders: &'r [Lookups],
    /// Gives each Seq-id whose handle outlives the scopes of the batches before (`give_loaded`),
    /// and whether it surely exists still.
    pub(crate) loaded: &'r Loaded<'r>,
}

impl DustAsks<'_> {
    /// Whether the scope may take a query for another one by what the run asks of the queries
    /// alone: DUST's synonyms, or those of a query's title.
    pub(super) fn binds_queries(&self) -> bool {
        self.masks.is_some() || (self.orders.iter()).any(|order| order.titles_queries().is_some())
    }
}

/// The `-subject` records as NCBI's scope has them.
#[derive(Clone, Copy)]
pub(crate) struct ScopeSubjects<'r> {
    /// As the search holds them: cut to a range (`placements`), and without their letters where
    /// `stores` has those.
    pub(crate) records: &'r [FastaRecord],
    pub(crate) placements: &'r Placements,
    pub(crate) stores: Option<&'r [PackedNucleotide]>,
    /// Whether the run's archive resolves an id that finds several of them
    /// (`report::db_subject::ArchiveListing::finds_others`).
    pub(crate) listed_by_others: bool,
}

impl<'r> ScopeSubjects<'r> {
    /// The records `records`, whole and with their letters, of a run without an archive or where no
    /// id finds several.
    pub(crate) const fn of(records: &'r [FastaRecord]) -> Self {
        const WHOLE: &Placements = &Placements(Vec::new());
        Self {
            records,
            placements: WHOLE,
            stores: None,
            listed_by_others: false,
        }
    }

    /// The letters of the record at `index` itself, whatever part of it is searched.
    fn letters(&self, index: usize) -> usize {
        let searched = match self.stores {
            Some(stores) => stores[index].len(),
            None => self.records[index].seq().len(),
        };
        self.placements.length(index, searched)
    }
}

/// `DustAsks::loaded`.
pub(crate) type Loaded<'r> = dyn Fn(&mut dyn FnMut(&ParsedSeqId, bool)) + 'r;

/// `DustAsks::loaded` of a run that loads no database sequence.
pub(crate) fn none_loaded(_: &mut dyn FnMut(&ParsedSeqId, bool)) {}

/// `DustAsks::earlier`.
type EarlierQueries<'r> =
    dyn Fn(&[usize], &dyn Fn(&[u8]) -> bool) -> Vec<Option<EarlierQuery>> + 'r;

/// A query record of a batch before.
pub(crate) struct EarlierQuery {
    pub(crate) ids: Arc<BelievedIds>,
    pub(crate) masked: bool,
    /// `BelievedIds::is_untitled`.
    pub(crate) untitled: bool,
}

impl EarlierQuery {
    /// Of the record `record`, whose letters `masked` reads; `None` for one without ids.
    pub(crate) fn of(record: &FastaRecord, masked: &dyn Fn(&[u8]) -> bool) -> Option<Self> {
        let ids = record.believed_shared()?;
        Some(Self {
            masked: masked(record.seq()),
            untitled: ids.is_untitled(&record.title),
            ids,
        })
    }
}

/// A record of the batch that the log follows.
struct Peer {
    /// Its place in the batch.
    place: usize,
    ids: Arc<BelievedIds>,
    untitled: bool,
    /// Whether it shares an accession with a record that holds it in another form than an earlier
    /// one of its scope (`RecordRead::other_form`).
    of_several: bool,
}

/// Notes in `unfollowed` the handles `handles` of the ids `ids` of a record that a count of the
/// run's scope adds after the records `earlier`: those of an accession that one of them holds in
/// another form and that the scope's log does not cover.
#[cold]
pub(super) fn note_unfollowed(
    unfollowed: &mut Vec<Vec<u8>>,
    earlier: &QueryScope,
    below: usize,
    (ids, handles): (&[ParsedSeqId], &RecordHandles),
) {
    for (id, form) in ids.iter().zip(handles.each()) {
        let Some(form) = form else {
            continue;
        };
        let Some(accession) = AccessionForm::of(form).map(|form| form.accession_key()) else {
            continue;
        };
        if earlier
            .log
            .as_deref()
            .is_some_and(|log| log.covers(&accession))
        {
            continue;
        }
        let own = OwnKeys::of(id);
        let other_kind = crate::seqid::id_scope::version_key(id, false);
        if (own.keys().iter().copied().chain(other_kind))
            .any(|key| super::earlier_holder(Some(earlier), below, key).is_some())
        {
            unfollowed.push(form.to_vec());
        }
    }
}

/// The accessions that the records of `scope` have in several versions.
fn several_versions(scope: &QueryScope) -> FxHashSet<AccessionKey> {
    let mut versions: FxHashMap<&[u8], Option<i32>> = FxHashMap::default();
    let mut several = FxHashSet::default();
    for (_, form) in scope.handles.each() {
        let Some(id) = AccessionForm::of(form) else {
            continue;
        };
        let (accession, version) = id.accession_version();
        if version.is_some() && *versions.entry(accession).or_insert(version) != version {
            several.insert(id.accession_key());
        }
    }
    several
}

impl QueryScopes {
    /// Whether the log of the scopes follows the batches: a scope of the run that no read before
    /// the search filled.
    pub(super) fn follows_batches(&self) -> bool {
        self.span == QueryScopeSpan::Run && !self.read_ahead
    }

    /// What `read` gives of `count` once it has counted a batch, whose log knows then what DUST did
    /// in every batch before with the accessions that the batch's records share.
    pub(super) fn count_dusted<T>(
        &mut self,
        count: &mut BatchCount,
        asks: &DustAsks<'_>,
        mut read: impl FnMut(&mut BatchCount, &Self) -> T,
    ) -> T {
        count.follows = true;
        if self.defers() {
            // The search did not tell DUST's masks (`ask_deferred`).
            self.dust_deferred(asks);
        }
        loop {
            let mark = count.mark();
            let batch = read(count, self);
            if !self.follow_met(std::mem::take(&mut count.unfollowed), asks) {
                return batch;
            }
            count.back_to(mark);
        }
    }

    /// Whether the scope's log is to be told which queries of the batch added last DUST masks
    /// (`walk_batch`), once its reports are written: `ask_deferred`, else the next count.
    pub(crate) fn defers(&self) -> bool {
        self.adding.log.as_deref().is_some_and(ScopeLog::defers)
    }

    /// `ask_deferred` by DUST's reading of the queries.
    pub(super) fn dust_deferred(&mut self, asks: &DustAsks<'_>) {
        let deferred = self.take_deferred();
        let numbers: Vec<usize> = deferred.iter().filter_map(|&(query, _)| query).collect();
        let mut read = self.read_earlier(&numbers, asks).into_iter();
        let mut masked = Vec::new();
        let log = (self.adding.log.as_deref_mut()).expect("a log deferred the queries");
        for (query, taken) in deferred {
            match query.map(|_| read.next().flatten()) {
                None => masked.push(taken),
                Some(Some(read)) if read.masked => masked.push(taken),
                Some(Some(_)) => {}
                Some(None) => log.may_ask_synonyms(taken),
            }
        }
        self.ask_masked(masked.into_iter());
    }

    fn take_deferred(&mut self) -> Vec<(Option<usize>, Taken)> {
        let log = self.adding.log.as_deref_mut();
        log.map_or_else(Vec::new, ScopeLog::take_deferred)
    }

    /// Asks for the synonyms of the queries that the batch added last left for after its reports
    /// (`defers`), of which `masked` tells, by the input record's number, whether DUST masks a
    /// letter: as the search's masks of the batch do.
    pub(crate) fn ask_deferred(&mut self, masked: impl Fn(usize) -> bool) {
        let deferred = self.take_deferred();
        let masked = (deferred.into_iter()).filter(|&(query, _)| query.is_none_or(&masked));
        self.ask_masked(masked.map(|(_, taken)| taken));
    }

    /// Asks the scope's log for the synonyms of the records `masked`, which the queries of the
    /// batch added last were found as.
    fn ask_masked(&mut self, masked: impl Iterator<Item = Taken>) {
        let log = (self.adding.log.as_deref_mut()).expect("a log deferred the queries");
        for taken in masked {
            log.ask_synonyms(taken);
        }
        // Their warnings go with those of the batch's reports, where they are told.
        if !self
            .log_feed
            .as_deref()
            .is_some_and(super::scope_feed::LogFeed::is_told)
        {
            log.take_asked();
        }
    }

    /// The log covers the accessions of the handles `met`, which a count met in another form in a
    /// batch before (`note_unfollowed`). Whether the scope reads one of them as such a query, so
    /// that the batch is to be counted again.
    fn follow_met(&mut self, met: Vec<Vec<u8>>, asks: &DustAsks<'_>) -> bool {
        if met.is_empty() || !asks.binds_queries() {
            return false;
        }
        let accessions = met.iter().filter_map(|form| AccessionForm::of(form));
        self.catch_up(accessions.map(|form| form.accession_key()).collect(), asks);
        let log = self.adding.log.as_deref();
        log.is_some_and(|log| met.iter().any(|form| log.takes(form).is_some()))
    }

    /// The batch, from 1, of the query `number` of the batches added.
    pub(super) fn batch_of(&self, number: usize) -> usize {
        (self.batch_starts).partition_point(|&(_, first)| first <= number)
    }

    /// The earlier query that the query `number` of the batches added is a repeat of.
    pub(super) fn first_of_repeat(&self, number: usize) -> Option<usize> {
        match self.holder_of(number) {
            HolderRecord::Searched(query) => {
                super::find_repeat(&self.repeats, query).map(|repeat| repeat.first_input)
            }
            HolderRecord::Skipped(_) => None,
        }
    }

    /// `DustAsks::earlier` of the queries `numbers`, whose letters in the run's range DUST reads.
    fn read_earlier(&self, numbers: &[usize], asks: &DustAsks<'_>) -> Vec<Option<EarlierQuery>> {
        if numbers.is_empty() {
            // The input may be read again for them.
            return Vec::new();
        }
        let masked = |letters: &[u8]| {
            let (from, to) = self.reading.interval(letters.len());
            from < to && asks.masks.is_some_and(|masks| masks(&letters[from..to]))
        };
        (asks.earlier)(numbers, &masked)
    }

    /// The log holds the queries `numbers` of batches before too: those that a query of the log
    /// repeats by an id of no accession (a GI), or that a report told for one of its handles.
    fn bring(&mut self, mut numbers: Vec<usize>, asks: &DustAsks<'_>) {
        numbers.sort_unstable();
        numbers.dedup();
        numbers.retain(|&number| !self.logs(number));
        if numbers.is_empty() {
            return;
        }
        let read = self.read_earlier(&numbers, asks);
        let links = read.iter().flatten();
        let links = links.flat_map(|query| links_of(&query.ids.ids));
        self.catch_up(links.collect(), asks);
        let queries: BTreeMap<usize, Option<EarlierQuery>> = (numbers.into_iter().zip(read))
            .filter(|&(number, _)| !self.logs(number))
            .collect();
        self.play(&queries, &FxHashMap::default(), &[], asks);
    }

    /// Whether the log holds the query `number`.
    fn logs(&self, number: usize) -> bool {
        (self.adding.log.as_deref()).is_some_and(|log| log.holds(Taken::Query(number)))
    }

    /// The searched queries of the batches added that repeat one of the queries `firsts`.
    fn repeats_of(&self, firsts: &FxHashSet<usize>) -> BTreeSet<usize> {
        if firsts.is_empty() {
            return BTreeSet::new();
        }
        (self.repeats.iter())
            .filter(|(_, repeat)| firsts.contains(&repeat.first_input))
            .map(|&(query, _)| self.item_of(HolderRecord::Searched(query)))
            .collect()
    }

    /// The log covers the accessions `wanted`, and every other of the records that hold them: those
    /// records are played batch by batch, as DUST and the reports asked of them (each query's own
    /// id looked up, the synonyms of a masked one, then the finds that the batch's reports told).
    /// Whether the log did not cover them all before.
    pub(super) fn catch_up(&mut self, mut wanted: Vec<AccessionKey>, asks: &DustAsks<'_>) -> bool {
        self.start_feed(asks);
        let mut log = self.adding.log.take().expect("the feed made it");
        let feed = self.log_feed.as_deref().expect("made above");
        // By number, the earlier queries (`None`: not at hand) with their handles found.
        let mut queries: BTreeMap<usize, Option<EarlierQuery>> = BTreeMap::new();
        let mut forms: FxHashMap<usize, Vec<Vec<u8>>> = FxHashMap::default();
        let mut subjects: BTreeSet<u32> = BTreeSet::new();
        let mut told = Vec::new();
        let mut covered = false;
        loop {
            wanted.retain(|accession| log.cover(accession));
            if wanted.is_empty() {
                break;
            }
            covered = true;
            let new: FxHashSet<AccessionKey> = wanted.drain(..).collect();
            let mut numbers = BTreeSet::new();
            for accession in &new {
                let finds = log.untell(accession);
                numbers.extend(finds.iter().map(|&(_, _, query)| query));
                told.extend(finds);
            }
            let wanted_forms: FxHashSet<(u8, &[u8])> = (new.iter())
                .map(|(kind, accession)| (*kind, &accession[..]))
                .collect();
            for (record, form) in self.adding.handles.each() {
                if wanted_forms.contains(&link_parts(form)) {
                    forms.entry(record).or_default().push(form.to_vec());
                    numbers.insert(record);
                    numbers.extend(self.first_of_repeat(record));
                }
            }
            while !numbers.is_empty() {
                let new: Vec<usize> = (std::mem::take(&mut numbers).into_iter())
                    .filter(|&of| !queries.contains_key(&of) && !log.holds(Taken::Query(of)))
                    .collect();
                let read = self.read_earlier(&new, asks);
                let mut firsts = FxHashSet::default();
                for (number, query) in new.into_iter().zip(read) {
                    // A repeat of such a query may look another of its ids up.
                    if (query.as_ref()).is_none_or(|query| query.ids.ids.len() > 1) {
                        firsts.insert(number);
                    }
                    wanted.extend(query.iter().flat_map(|query| links_of(&query.ids.ids)));
                    queries.insert(number, query);
                }
                numbers = self.repeats_of(&firsts);
            }
            for index in new.iter().flat_map(|key| feed.records_of(key)) {
                let ids = asks.subjects.records[index as usize].believed();
                if let Some(ids) = ids.filter(|_| subjects.insert(index)) {
                    wanted.extend(links_of(&ids.ids));
                }
            }
        }
        if covered {
            log.begin_batch(0);
            for index in subjects {
                let record = &asks.subjects.records[index as usize];
                if let Some(ids) = record.believed_shared() {
                    let taken = Taken::Record(index);
                    log.add(taken, &ids, ids.is_untitled(&record.title));
                    log.note_letters(taken, asks.subjects.letters(index as usize));
                }
            }
        }
        self.adding.log = Some(log);
        if covered {
            told.sort();
            self.play(&queries, &forms, &told, asks);
        }
        covered
    }

    /// Plays the queries `queries` of the batches before, whose handles found are `forms`, in the
    /// log, batch by batch: DUST's reading of them, the titles that the batch's reports wrote of
    /// them, and the finds `told` of its reports.
    fn play(
        &mut self,
        queries: &BTreeMap<usize, Option<EarlierQuery>>,
        forms: &FxHashMap<usize, Vec<Vec<u8>>>,
        told: &[(usize, Vec<u8>, usize)],
        asks: &DustAsks<'_>,
    ) {
        let mut log = self.adding.log.take().expect("the feed made it");
        for batch in 0..=self.batch_starts.len() {
            log.begin_batch(batch);
            if let Some(first) = batch.checked_sub(1).map(|at| self.batch_starts[at].1) {
                let end = (self.batch_starts.get(batch)).map_or(usize::MAX, |next| next.1);
                let of_batch = queries.range(first..end);
                self.play_batch(&mut log, of_batch, forms, asks.requested);
                self.play_titles(&mut log, queries, batch, asks);
            }
            for (_, form, query) in told.iter().filter(|&&(at, ..)| at == batch) {
                log.tell(form.clone(), *query);
            }
        }
        log.take_asked();
        self.adding.log = Some(log);
        self.hold_titles(queries, asks);
    }

    /// Plays the queries `queries` of a batch before in the log: they are added, and DUST reads
    /// those with letters in the run's range (`requested` as `DustAsks::requested`).
    fn play_batch<'q>(
        &self,
        log: &mut ScopeLog,
        queries: impl Iterator<Item = (&'q usize, &'q Option<EarlierQuery>)> + Clone,
        forms: &FxHashMap<usize, Vec<Vec<u8>>>,
        requested: bool,
    ) {
        for (&number, query) in queries.clone() {
            let taken = Taken::Query(number);
            match query {
                Some(query) => log.add(taken, &query.ids, query.untitled),
                None => log.add_unknown(taken, forms.get(&number).map_or(&[], Vec::as_slice)),
            }
        }
        let searched = |number: usize| self.is_searched(number);
        let read = queries
            .clone()
            .filter_map(|(&number, query)| Some((number, query.as_ref()?)))
            .filter(|&(number, _)| searched(number));
        // A repeat that is not at hand looked up an id of the first query, not known which.
        let unread: Vec<usize> = (queries.clone())
            .filter(|(&number, query)| query.is_none() && searched(number))
            .filter_map(|(&number, _)| self.first_of_repeat(number))
            .collect();
        let masked: Vec<usize> = queries
            .filter(|(_, query)| query.as_ref().is_some_and(|query| query.masked))
            .map(|(&number, _)| number)
            .collect();
        // The earlier query that one repeats may not be at hand.
        let queries = read.filter(|&(number, _)| {
            let first = self.first_of_repeat(number).map(Taken::Query);
            first.is_none_or(|first| log.ids_of(first).is_some())
        });
        let queries: Vec<(usize, Arc<BelievedIds>)> = queries
            .map(|(number, query)| (number, Arc::clone(&query.ids)))
            .collect();
        for (number, ids) in &queries {
            log.note_own_record(*number, ids);
        }
        let queries = queries.iter().map(|(number, ids)| (*number, &ids.best));
        for first in unread {
            let ids = log.ids_of(Taken::Query(first)).cloned();
            for ids in ids.iter() {
                let others = ids.ids.iter().filter(|&id| *id != ids.best);
                others.for_each(|id| log.may_look_up(id));
            }
        }
        lookup_order::set_up(log, queries, requested, |_, _, taken| match taken {
            Some(Answer::Of(taken @ Taken::Query(number)))
                if masked.binary_search(&number).is_ok() =>
            {
                Dusted::Masks(taken)
            }
            _ => Dusted::No,
        });
    }

    /// Whether the query `number` of the batches added is searched: its range skips it, or reads no
    /// letter of it, else.
    pub(super) fn is_searched(&self, number: usize) -> bool {
        let (from, to) = (self.reading).interval(self.adding.own_letter_count(number));
        self.skipped.binary_search(&number).is_err()
            && (self.reading.query_range.is_none() || from < to)
    }

    /// Whether DUST of a batch before, or of several queries of the batch's, may have bound the
    /// `-subject` record's id `id` to a masked query.
    pub(super) fn dust_may_bind(&self, id: &ParsedSeqId) -> bool {
        let mut form = Vec::new();
        (self.adding.log.as_deref()).is_some_and(|log| {
            log.binds() && query_handle_into(id, &mut form) && log.may_be_bound(&form)
        })
    }

    /// Reads the queries of the batch `records` (`skipped` as `add_counted_batch`'s) that DUST
    /// binds to another query of their scope as repeats of that one, in what the batch's count read
    /// of them (`counted`), before the scopes take it. The warnings that NCBI's scope writes while
    /// DUST asks for its queries' synonyms: after the batch's request, before its search. No letter
    /// is read in a batch whose records share no accession under two handles, but of the queries
    /// that have a `-subject` record's.
    pub(crate) fn bind_dusted(
        &mut self,
        counted: &mut CountedBatch,
        records: &[FastaRecord],
        skipped: &[bool],
        asks: &DustAsks<'_>,
    ) -> Vec<u8> {
        let handed = self.dust_warnings.take();
        let own = self.bind_batch(counted, records, skipped, asks);
        handed.unwrap_or(own)
    }

    /// `bind_dusted` of the batch as this scope reads it.
    fn bind_batch(
        &mut self,
        counted: &mut CountedBatch,
        records: &[FastaRecord],
        skipped: &[bool],
        asks: &DustAsks<'_>,
    ) -> Vec<u8> {
        let of_run = self.span == QueryScopeSpan::Run;
        // What a title of one batch's scope binds decides nothing of its queries' reading.
        let binds = asks.masks.is_some() || of_run && asks.binds_queries();
        if self.read_ahead || counted.unexplained || !(binds || self.log_feed.is_some()) {
            return Vec::new();
        }
        let versions = match binds {
            true => self.of_several_versions(counted, records, asks),
            false => FxHashSet::default(),
        };
        let several = binds
            && (!versions.is_empty() || counted.reads.iter().any(|(_, read)| read.other_form));
        if !(several || self.log_feed.is_some()) {
            return Vec::new();
        }
        let (batch, before) = match self.span {
            QueryScopeSpan::Batch => (1, 0),
            QueryScopeSpan::Run => (self.batch_starts.len() + 1, self.adding.records),
        };
        let peers = self.follow_batch((counted, &versions), (records, before), asks);
        if of_run {
            let log = self.adding.log.as_deref_mut();
            let mut numbers = log.map_or_else(Vec::new, ScopeLog::take_told_queries);
            let firsts = (peers.iter()).filter_map(|peer| counted.first_of_repeat(peer.place));
            numbers.extend(firsts.filter(|&number| number < before));
            self.bring(numbers, asks);
        }
        let mut log = (self.adding.log.take()).expect("the batch's records are followed");
        log.begin_batch(batch);
        for (_, form) in counted.scope.iter().flat_map(|scope| scope.handles.each()) {
            log.note_made(form, batch);
        }
        for peer in &peers {
            log.add(Taken::Query(before + peer.place), &peer.ids, peer.untitled);
        }
        let place = (peers.iter().find(|peer| peer.of_several)).map(|peer| peer.place);
        let searched = peers.iter().filter(|peer| !skipped[peer.place]);
        let walked = self.walk_batch(&mut log, counted, records, (searched, before), asks);
        let asked = log.take_asked();
        let warnings = walked.and_then(|walked| {
            let texts = scope_warnings::Texts {
                batch: records,
                before,
                log: &log,
                records: Default::default(),
                read_earlier: &|numbers| {
                    let read = (asks.earlier)(numbers, &|_| false).into_iter();
                    read.map(|query| Some(query?.ids)).collect()
                },
                nameless: &asked.nameless,
                first_ids: !of_run && self.starts.is_empty(),
            };
            let mut failed = asked.failed;
            let lines = texts.warnings(&mut failed, self.program);
            if let Some((place, of_record)) = walked.untold {
                counted.refuse_asked(place, of_record, records);
                return None;
            }
            match lines.filter(|_| !asked.unexplained) {
                Some(lines) if !asks.archive || texts.exact(&failed) => Some((walked, lines)),
                _ => {
                    match (place, walked.warned) {
                        (None, Some(place)) => counted.refuse_warned(place, records),
                        _ => counted.refuse_dusted(place.unwrap_or(0), records),
                    }
                    None
                }
            }
        });
        let warnings = warnings.map_or_else(Vec::new, |(walked, lines)| {
            for (place, record) in walked.changed {
                let letters = match record.checked_sub(before) {
                    Some(place) => records[place].seq().len(),
                    None => self.adding.own_letter_count(record),
                };
                counted.read_as(place, (record, letters), records);
            }
            self.note_past_records((&mut *counted, &walked.past_records), records, skipped);
            lines
        });
        if of_run {
            self.adding.log = Some(log);
        } else if log.binds() {
            if asks.orders.iter().any(|order| order.names_queries()) {
                // The reports look the queries up in what DUST left: a sequence comes after them.
                for peer in peers.iter().filter(|peer| !skipped[peer.place]) {
                    let named = lookup_order::named_query(&log, peer.place);
                    let read = counted.first_of_repeat(peer.place).unwrap_or(peer.place);
                    let found = match named {
                        None => continue,
                        Some(Answer::Of(Taken::Query(found))) => Some(found),
                        Some(_) => None,
                    };
                    if found != Some(read) {
                        let letters = found.map(|found| records[found].seq().len());
                        self.note_named(self.input_records + peer.place, letters);
                    }
                }
            }
            self.batch_logs.push((self.starts.len(), log));
        }
        warnings
    }

    /// Notes the records `past` of the batch `records`, by place, that NCBI reads past the end of the
    /// `-subject` record that each is (`past_records`). The batch fails its set-up where no other
    /// searched record has a context: it is refused.
    fn note_past_records(
        &mut self,
        (counted, past): (&mut CountedBatch, &[usize]),
        records: &[FastaRecord],
        skipped: &[bool],
    ) {
        self.past_records.clear();
        let Some(&first) = past.first() else {
            return;
        };
        let has_context = |place: &usize| {
            let meets = counted.read_of(*place).meets;
            let read = (self.reading).read(meets, records[*place].seq().len(), !skipped[*place]);
            matches!(
                read,
                Some(
                    SetUpRead::Own { has_context: true }
                        | SetUpRead::InFirst {
                            has_context: true,
                            ..
                        }
                )
            )
        };
        let mut others = (0..records.len()).filter(|place| !past.contains(place));
        if !others.any(|place| has_context(&place)) {
            counted.refuse_asked(first, true, records);
            return;
        }
        let best = |&place: &usize| {
            let believed = records[place].believed()?;
            Some((self.input_records + place, believed.best.clone()))
        };
        self.past_records = past.iter().filter_map(best).collect();
    }

    /// The forms (`id_scope::match_form`) of the `-subject` records' Seq-ids.
    fn subject_forms(&mut self, asks: &DustAsks<'_>) -> u8 {
        if asks.subjects.records.is_empty() {
            return 0;
        }
        if let Some(scope) = asks.id_scope {
            return scope.subject_forms();
        }
        *self.subject_forms.get_or_insert_with(|| {
            let ids = asks
                .subjects
                .records
                .iter()
                .filter_map(FastaRecord::believed);
            (ids.flat_map(|ids| &ids.ids)).fold(0, |forms, id| forms | match_form(id))
        })
    }

    /// Whether two queries of the run's scope, in whichever batches, may share an accession: known
    /// before the first batch where the reads of the queries told it, but in a call after others of
    /// one run, whose scope holds theirs too.
    fn batches_share(&self, asks: &DustAsks<'_>) -> bool {
        self.span == QueryScopeSpan::Run
            && match (self.whole_run_shares, asks.id_scope) {
                _ if self.after_calls => true,
                (Some(shares), _) => shares,
                (None, Some(scope)) if !asks.subjects.records.is_empty() => scope.queries_share(),
                _ => true,
            }
    }

    /// The accessions that a record of the batch `records` has with another version than an earlier
    /// record of the scope, in a scope with an id of an accession alone (a query's or a `-subject`
    /// record's), which may make the handle of each accession alone (`ScopeLog::note_made`): of two
    /// such records that DUST masks, that is an id of the first (`gb|X|`, a sequence's, of
    /// `gb|X.1|` before `gb|X.2|`, which NCBI's walk of the handles would take for it). In the scope
    /// of one batch, a sequence loaded for an earlier batch may make it too: its info outlives the
    /// scope (the run's scope is followed from its first batch then, `with_whole_run_of`).
    fn of_several_versions(
        &mut self,
        counted: &CountedBatch,
        records: &[FastaRecord],
        asks: &DustAsks<'_>,
    ) -> FxHashSet<AccessionKey> {
        use crate::seqid::id_scope::{version_key, MATCH_FORMS_ACCESSION};
        // Two records of an accession with a version each share its key: none in an ordinary run,
        // whatever forms its ids have.
        let shares = |scope: &QueryScope| scope.index.shares_kinds();
        if !(counted.scope.as_ref().is_some_and(shares) || self.batches_share(asks)) {
            return FxHashSet::default();
        }
        let subject_forms = self.subject_forms(asks);
        let earlier = (self.span == QueryScopeSpan::Run).then_some(&self.adding);
        let forms = counted.scope.as_ref().map_or(0, |scope| scope.forms)
            | earlier.map_or(0, |scope| scope.forms)
            | subject_forms;
        let mut several = FxHashSet::default();
        let loaded_alone = || {
            let mut alone = false;
            (asks.loaded)(&mut |id, _| {
                alone |= AccessionForm::of(&form_of(id).unwrap_or_default())
                    .is_some_and(|form| form.is_versionless());
            });
            alone
        };
        let alone = forms & MATCH_FORMS_ACCESSION == MATCH_FORMS_ACCESSION;
        // Else a sequence that an earlier batch loaded may have the accession alone.
        if !alone && earlier.is_some() {
            return several;
        }
        if earlier.is_some() && self.versions_before.is_none() {
            self.versions_before = Some(several_versions(&self.adding));
        }
        let before = self.versions_before.as_ref();
        let earlier = (self.span == QueryScopeSpan::Run).then_some(&self.adding);
        let mut versions: FxHashMap<AccessionKey, Option<i32>> = FxHashMap::default();
        let mut form = Vec::new();
        for id in (records.iter().filter_map(FastaRecord::believed)).flat_map(|ids| &ids.ids) {
            form.clear();
            let version = id.textseq().and_then(|text| text.version);
            if version.is_none() || !query_handle_into(id, &mut form) {
                continue;
            }
            let Some(accession) = AccessionForm::of(&form).map(|form| form.accession_key()) else {
                continue;
            };
            // Else the accession's first record of the scope has this version where it is the first
            // of the id's own key too: another version came as such a one here.
            let held = earlier.is_some_and(|scope| {
                let first = |key| super::earlier_holder(Some(scope), usize::MAX, key);
                before.is_some_and(|before| before.contains(&accession))
                    || (version_key(id, true).and_then(first)).is_some_and(|of_accession| {
                        !(OwnKeys::of(id).keys().iter())
                            .any(|&key| first(key) == Some(of_accession))
                    })
            });
            let first = *versions.entry(accession.clone()).or_insert(version);
            if held || first != version {
                several.insert(accession);
            }
        }
        // The sequences loaded are asked last: a run may have many.
        if !alone && !several.is_empty() && !loaded_alone() {
            several.clear();
        }
        several
    }

    /// The records of the batch `records` that the scope's log follows, in order: those with an
    /// accession that it covers, or that two records of the scope hold in two forms or with two
    /// versions (`versions`), or that a record so followed holds, and those that such a record
    /// repeats by another id; the log covers them all then.
    fn follow_batch(
        &mut self,
        (counted, versions): (&CountedBatch, &FxHashSet<AccessionKey>),
        (records, before): (&[FastaRecord], usize),
        asks: &DustAsks<'_>,
    ) -> Vec<Peer> {
        let of_run = self.span == QueryScopeSpan::Run;
        let held: Vec<(usize, Vec<AccessionKey>)> = (records.iter().enumerate())
            .filter_map(|(place, record)| Some((place, links_of(&record.believed()?.ids))))
            .collect();
        let several: FxHashSet<&AccessionKey> = (held.iter())
            .filter(|&&(place, _)| counted.read_of(place).other_form)
            .flat_map(|(_, accessions)| accessions)
            .filter(|(tree, _)| *tree != u8::MAX)
            .chain(versions)
            .collect();
        let mut followed: FxHashSet<&AccessionKey> = several.clone();
        loop {
            let known = followed.len();
            for (_, accessions) in &held {
                let follows = |of: &AccessionKey| followed.contains(of) || self.watches_whole(of);
                if accessions.iter().any(follows) {
                    followed.extend(accessions);
                }
            }
            let new: Vec<AccessionKey> = (followed.iter())
                .filter(|accession| !self.watches_whole(accession))
                .map(|&accession| accession.clone())
                .collect();
            // Another accession of an earlier record may be a record's of the batch.
            let covered = match of_run {
                true => self.catch_up(new, asks),
                false => {
                    if self.adding.log.is_none() {
                        self.start_batch_log(asks);
                    }
                    let log = self.adding.log.as_deref_mut().expect("made above");
                    new.iter().for_each(|accession| {
                        log.cover(accession);
                    });
                    false
                }
            };
            if followed.len() == known && !covered {
                break;
            }
        }
        let follows =
            |accessions: &[AccessionKey]| accessions.iter().any(|of| followed.contains(of));
        let firsts: FxHashSet<usize> = (held.iter())
            .filter(|(_, accessions)| follows(accessions))
            .filter_map(|&(place, _)| counted.first_of_repeat(place)?.checked_sub(before))
            .collect();
        (held.iter())
            .filter(|(place, accessions)| follows(accessions) || firsts.contains(place))
            .filter_map(|(place, accessions)| {
                let ids = records[*place].believed_shared()?;
                Some(Peer {
                    place: *place,
                    untitled: ids.is_untitled(&records[*place].title),
                    ids,
                    of_several: accessions.iter().any(|of| several.contains(of)),
                })
            })
            .collect()
    }

    /// Whether the log covers the accession `accession`.
    fn watches_whole(&self, accession: &AccessionKey) -> bool {
        (self.adding.log.as_deref()).is_some_and(|log| log.covers(accession))
    }

    /// DUST reads the searched records `peers` of the batch `records`, whose first is numbered
    /// `before` in the scope: each looks its own id up, and the synonyms of a masked record are
    /// asked. Those of a query that shares its accession with no other query of the scope are asked
    /// after the batch's reports (`ask_deferred`): in its batch, a `-subject` record found as it is
    /// judged as one that no query is known to be yet (`SubjectFinds::resolve`). `None` for a batch
    /// with a record that LOSAT does not follow.
    fn walk_batch<'p>(
        &self,
        log: &mut ScopeLog,
        counted: &CountedBatch,
        records: &[FastaRecord],
        (peers, before): (impl Iterator<Item = &'p Peer> + Clone, usize),
        asks: &DustAsks<'_>,
    ) -> Option<Walked> {
        let mut walked = Walked::default();
        let mut follows = true;
        let queries = peers.map(|peer| (peer, &peer.ids.best));
        lookup_order::set_up(log, queries, asks.requested, |log, peer, taken| {
            let length = records[peer.place].seq().len();
            let own = match counted.read_of(peer.place).meets {
                Meets::New => Some(before + peer.place),
                Meets::Repeat { first } => first.map(|(record, _)| record),
                Meets::Other => None,
            };
            let Some(own) = own else {
                follows &= !peer.of_several;
                return if follows { Dusted::No } else { Dusted::Stops };
            };
            if self.reads_apart(log, &peer.ids) {
                walked.untold.get_or_insert((peer.place, false));
            }
            let own_record = own == before + peer.place;
            if own_record {
                log.note_own_record(own, &peer.ids);
            }
            // The record that the scope has, and the query that it is.
            let (taken, record) = match taken {
                Some(Answer::Of(taken)) if log.read_as(taken).is_some() => {
                    let record = log.read_as(taken).unwrap_or(own);
                    // Else a query that is not at hand, which this one repeats by an id of no
                    // accession.
                    match log.ids_of(Taken::Query(own)).is_some() {
                        true => (taken, record),
                        false => (Taken::Query(own), own),
                    }
                }
                Some(Answer::Of(taken))
                    if own_record && Self::is_record(log, taken, &records[peer.place]) =>
                {
                    log.note_copy(own, taken);
                    (taken, own)
                }
                Some(untold) => {
                    let of_record = matches!(untold, Answer::Of(Taken::Record(_)));
                    let letters = match untold {
                        Answer::Of(taken) => log.letters_of(taken),
                        Answer::Untold => None,
                    };
                    // One read past the end of the record that it is has no hit, of which nothing
                    // is shown: it is searched as itself.
                    let is_unshown = self.query_masks == QueryMasks::None
                        && !asks.orders.iter().any(|order| order.shows_hitless())
                        && letters.is_some_and(|letters| {
                            let first = Some((own, letters));
                            let read = self.reading.read(Meets::Repeat { first }, length, true);
                            matches!(read, Some(SetUpRead::PastFirst { .. }))
                        });
                    match is_unshown {
                        true => walked.past_records.push(peer.place),
                        false => {
                            walked.untold.get_or_insert((peer.place, of_record));
                        }
                    }
                    (Taken::Query(own), own)
                }
                None => (Taken::Query(own), own),
            };
            if record != own {
                walked.changed.push((peer.place, record));
            }
            // An earlier batch's record: its synonyms were asked for there.
            let Some(place) = record.checked_sub(before) else {
                return Dusted::No;
            };
            let letters = records[place].seq();
            let Some(masks) = asks.masks else {
                return Dusted::No;
            };
            let read = Meets::Repeat {
                first: Some((record, letters.len())),
            };
            // A read past the record's end ends DUST, and the batch with it.
            let (from, to) = match self.reading.read(read, length, true) {
                Some(SetUpRead::InFirst { .. }) => self.reading.interval(length),
                Some(SetUpRead::PastFirst { .. }) => return Dusted::Stops,
                _ => return Dusted::No,
            };
            if log.has_asked(taken) {
                return Dusted::No;
            }
            let own = record == before + peer.place;
            // The archive holds the warnings of its batch; and the batch's reports look up a
            // `-subject` record whose id is a synonym.
            let now = peer.of_several
                || own && (log.decides_record(taken) || asks.archive && log.warns_of(taken));
            if !now && own && asks.masks_wait {
                // The search masks the query's letters: DUST is not asked twice of them.
                log.defer(Some(record), taken);
            } else if (now || own) && masks(&letters[from..to]) {
                if now {
                    if !peer.of_several {
                        walked.warned.get_or_insert(peer.place);
                    }
                    return Dusted::Masks(taken);
                }
                log.defer(None, taken);
            }
            Dusted::No
        });
        follows.then_some(walked)
    }

    /// Whether DUST may have bound an id to a query (`dust_bound`).
    #[inline]
    pub(crate) fn dust_binds(&self) -> bool {
        !self.batch_logs.is_empty() || self.adding.log.as_deref().is_some_and(ScopeLog::binds)
    }

    /// The query that DUST bound the reported Seq-id `id` to in the scope of the searched query
    /// `query` before the report of the searched query `first`, the first to look `id` up
    /// (`report::query_bioseq::FirstReports`), or that the set-up of its batch found for it. `None`
    /// where DUST bound none in the scope.
    pub(crate) fn dust_bound(
        &self,
        (query, first): (usize, usize),
        id: &ParsedSeqId,
    ) -> Option<HolderRecord> {
        if !self.dust_binds() {
            return None;
        }
        let of_scope = |starts: &[(usize, usize)], query: usize| {
            starts.partition_point(|&(start, _)| start <= query)
        };
        // The scope's log and first input record, and the batches that count.
        let (log, start, batch) = match self.span {
            QueryScopeSpan::Run => {
                let log = self.adding.log.as_deref()?;
                (log, 0, of_scope(&self.batch_starts, first))
            }
            QueryScopeSpan::Batch => {
                let scope = of_scope(&self.starts, query).checked_sub(1)?;
                let at = (self.batch_logs).binary_search_by_key(&scope, |&(scope, _)| scope);
                (&*self.batch_logs[at.ok()?].1, self.starts[scope].1, 1)
            }
        };
        let mut form = Vec::new();
        if !log.binds() || !query_handle_into(id, &mut form) {
            return None;
        }
        let record = log.resolved_by(&form, batch)?;
        Some(self.holder_of(start + record))
    }

    /// Whether LOSAT does not know if DUST bound the reported Seq-id `id` in the scope of the
    /// batch of the searched query `query`: the infos of the sequences loaded before decide it
    /// (`scope_feed::QueryScopes::start_batch_log`).
    pub(crate) fn dust_unsure(&self, query: usize, id: &ParsedSeqId) -> bool {
        if self.span == QueryScopeSpan::Run || self.batch_logs.is_empty() {
            return false;
        }
        let scope = self.starts.partition_point(|&(start, _)| start <= query);
        let at = (self.batch_logs).binary_search_by_key(&scope, |&(at, _)| at + 1);
        at.is_ok_and(|at| {
            let form = form_of(id);
            form.is_some_and(|form| {
                self.batch_logs[at].1.resolved_to(&form) == Some(Answer::Untold)
            })
        })
    }

    /// The query (its number in the run's scope) that the run's scope has resolved the Seq-id `id`
    /// to: `Some(None)` where that is no query or not known, `None` where nothing resolved it.
    pub(super) fn resolved_query(&self, id: &ParsedSeqId) -> Option<Option<usize>> {
        let log = (self.adding.log.as_deref()).filter(|_| self.span == QueryScopeSpan::Run)?;
        Some(match log.resolved_to(&form_of(id)?)? {
            Answer::Of(taken) => log.read_as(taken),
            Answer::Untold => None,
        })
    }

    /// Whether the run's scope has resolved the Seq-id `id` to another record than the query
    /// `holder`: that query, `None` for one that is no query or not known.
    pub(crate) fn resolved_apart(
        &self,
        id: &ParsedSeqId,
        holder: HolderRecord,
    ) -> Option<Option<HolderRecord>> {
        if !self.adding.log.as_deref().is_some_and(ScopeLog::binds) {
            return None;
        }
        let read = (self.resolved_query(id)?).map(|query| self.holder_of(query));
        (read != Some(holder)).then_some(read)
    }

    /// `dust_bound` of the id `id` to a query of the batch of the searched query `query`, which that
    /// batch's DUST bound before its reports.
    pub(crate) fn dust_bound_in_batch(
        &self,
        query: usize,
        id: &ParsedSeqId,
    ) -> Option<HolderRecord> {
        self.dust_bound((query, query), id)
            .filter(|&bound| self.in_batch_of(query, bound))
    }
}

/// What DUST's reading of a batch found (`QueryScopes::walk_batch`).
#[derive(Default)]
struct Walked {
    /// The records of the batch, by place, that are another record (its number in the scope) than
    /// the count read.
    changed: Vec<(usize, usize)>,
    /// The first record of the batch, by place, that the scope takes for another record than a
    /// query, or of which the log does not know what it takes; whether it takes a `-subject` record.
    untold: Option<(usize, bool)>,
    /// The records of the batch, by place, that are read past the end of the `-subject` record that
    /// each is, in reports that show nothing of them.
    past_records: Vec<usize>,
    /// The first record of the batch, by place, whose masked letters have NCBI warn of a synonym
    /// that is another record than one of the batch's of its accession, into the archive.
    warned: Option<usize>,
}

/// NCBI's warnings of the synonyms that the reports of a batch of the program `program` asked the
/// scope of `log` for (`asked`); none where LOSAT does not have them.
pub(super) fn report_warnings(log: &ScopeLog, asked: Asked, program: &str) -> Vec<u8> {
    let texts = scope_warnings::Texts {
        batch: &[],
        before: usize::MAX,
        log,
        records: Default::default(),
        read_earlier: &|_| Vec::new(),
        nameless: &asked.nameless,
        first_ids: false,
    };
    let mut failed = asked.failed;
    texts.warnings(&mut failed, program).unwrap_or_default()
}

impl CountedBatch {
    /// How the record at `place` met its scope.
    fn read_of(&self, place: usize) -> RecordRead {
        self.reads
            .binary_search_by_key(&place, |&(at, _)| at)
            .map_or(RecordRead::NEW, |at| self.reads[at].1)
    }

    /// The one record (its number in the scope) that the record at `place` repeats.
    fn first_of_repeat(&self, place: usize) -> Option<usize> {
        match self.read_of(place).meets {
            Meets::Repeat { first } => first.map(|(record, _)| record),
            _ => None,
        }
    }

    fn set_read(&mut self, place: usize, meets: Meets) {
        let read = RecordRead {
            meets,
            other_form: true,
            by_key: self.read_of(place).by_key,
        };
        match self.reads.binary_search_by_key(&place, |&(at, _)| at) {
            Ok(at) => self.reads[at].1 = read,
            Err(at) => self.reads.insert(at, (place, read)),
        }
    }

    /// Reads the record at `place` as a repeat of `first` (its number in the scope and its
    /// letters), with the refusal of a repeat that the search does not follow, as `QueryScope::add`
    /// gives it.
    fn read_as(&mut self, place: usize, first: (usize, usize), records: &[FastaRecord]) {
        self.set_read(place, Meets::Repeat { first: Some(first) });
        let message = self.dusted_message(
            place,
            records,
            "NCBI BLAST+ reads the later one as the earlier one where DUST masks that one or a report \
             writes its title",
        );
        self.refusal.get_or_insert(message);
    }

    /// Refuses the batch for the warnings that NCBI writes of its scope, where LOSAT does not
    /// follow them.
    fn refuse_dusted(&mut self, place: usize, records: &[FastaRecord]) {
        self.set_read(place, Meets::Other);
        self.unexplained = true;
        let message = self.dusted_message(
            place,
            records,
            "NCBI BLAST+'s BLASTN writes a warning of its scope where DUST masks one of them",
        );
        // In place of the message of a repeat before it, which the search follows.
        self.refusal = Some(message);
    }

    /// `refuse_dusted` of an archive for its record at `place`, whose synonym is another record's.
    fn refuse_warned(&mut self, place: usize, records: &[FastaRecord]) {
        self.set_read(place, Meets::Other);
        self.unexplained = true;
        let mut id = Vec::new();
        if let Some(believed) = records[place].believed() {
            crate::seqid::label::fasta(&believed.best, &mut id);
        }
        self.refusal = Some(format!(
            "the query record {} has the accession of another record of the run under -parse_deflines \
             with -subject (NCBI BLAST+ writes a warning of its scope into the BLAST archive where \
             DUST masks the query); this is not supported by LOSAT's {}",
            String::from_utf8_lossy(&id),
            self.name
        ));
    }

    /// Refuses the batch for its record at `place`, whose Seq-id the scope of the run has resolved to
    /// a record that is no query (`of_record`: a `-subject` record), or LOSAT does not know to what.
    fn refuse_asked(&mut self, place: usize, of_record: bool, records: &[FastaRecord]) {
        self.set_read(place, Meets::Other);
        self.unexplained = true;
        self.asked = true;
        let mut id = Vec::new();
        if let Some(believed) = records[place].believed() {
            if of_record {
                let refusal = subject_find_refusal(&believed.best, self.name);
                self.refusal = Some(refusal.to_string());
                return;
            }
            crate::seqid::label::fasta(&believed.best, &mut id);
        }
        self.refusal = Some(format!(
            "the query record {} has a Seq-id that the reports of the query batches before may have \
             taken for another record under -parse_deflines with -subject or outfmt 5 (NCBI BLAST+ \
             then reads the query as that record); this is not supported by LOSAT's {}",
            String::from_utf8_lossy(&id),
            self.name
        ));
    }

    fn dusted_message(&self, place: usize, records: &[FastaRecord], why: &str) -> String {
        let mut id = Vec::new();
        if let Some(believed) = records[place].believed() {
            crate::seqid::label::fasta(&believed.best, &mut id);
        }
        format!(
            "two query records have the accession of {} in two forms under -parse_deflines in one \
             query batch, or in any with -subject or outfmt 5 ({why}); this is not supported by \
             LOSAT's {}",
            String::from_utf8_lossy(&id),
            self.name
        )
    }
}

#[cfg(test)]
#[path = "dust_binds_tests.rs"]
mod tests;
