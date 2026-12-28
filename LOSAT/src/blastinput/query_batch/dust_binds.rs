//! The queries that BLASTN's DUST filter binds to another query of their scope (line RG-XT item
//! pp-names-distinct-bioseq, review RVPPNW G1).
//!
//! NCBI's reader takes each record's length without resolving its Seq-id in the scope, so that a
//! batch's set-up is the first to look the ids of its queries up. DUST reads the batch's queries
//! in order: it resolves each query's own id (the first added Bioseq with the handle), and where
//! it masks a letter, its map of the masks to the query's Seq-loc asks the scope for the synonyms
//! of that Bioseq, once a Bioseq: every handle that exists then and that one of the Bioseq's ids
//! reverse-matches (`mask_handle::AccessionForm::reverse_matches`: the accession in the same tree,
//! the version or none, whatever the name), and each id without its name and release. A synonym
//! that nothing has resolved yet is bound to the Bioseq for as long as the scope lasts: a later
//! query `gb|X.1|` or `gb|X.1|KCNB` of `gb|X.1|KCNA` is then searched and shown as that one, as an
//! exact repeat is (`RepeatQuery`). A synonym resolved to another Bioseq stays so, and NCBI
//! writes `Warning: (1202.17) [blastn] CScope::GetSynonyms: ...` (`scope_warnings`).
//!
//! No other program filters its queries so: `tblastx`, `blastx` and the protein programs mask in
//! the core, and WindowMasker's and the repeat filter's masks are made without such a map.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/dust_filter.cpp:92-130, 168-190
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1788-1800, 2935-2969, 3136-3205
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1286-1328, 1581-1628

use rustc_hash::{FxHashMap, FxHashSet};

use super::{CountedBatch, Meets, QueryScope, QueryScopeSpan, QueryScopes, RecordRead, SetUpRead};
use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::report::query_bioseq::HolderRecord;
use crate::seqid::mask_handle::AccessionForm;
use crate::seqid::relation::RecordHandles;

#[path = "scope_warnings.rs"]
mod scope_warnings;
use scope_warnings::{FailedBind, Synonyms};

/// What `QueryScopes::bind_dusted` asks of its caller.
pub(crate) struct DustAsks<'r> {
    /// Whether DUST masks a letter of a query's searched interval.
    pub(crate) masks: &'r dyn Fn(&[u8]) -> bool,
    /// Whether NCBI wrote the batch's request (`-export_search_strategy`) before its set-up, whose
    /// Bioseqs look each searched query's own id up: DUST then finds each resolved to its own
    /// record.
    pub(crate) requested: bool,
    /// Whether a report of the run is the BLAST archive, which holds the warnings: refused where
    /// NCBI's lines are not determined.
    pub(crate) archive: bool,
    /// The Seq-ids of input records of the batches before, by their numbers in the run (ascending
    /// and distinct), in that order: asked once a batch, where its records share an accession
    /// with them.
    pub(crate) earlier: &'r dyn Fn(&[usize]) -> Vec<Option<std::sync::Arc<BelievedIds>>>,
}

/// The Seq-ids of the records of the batches before that share an accession with a batch's.
pub(super) type EarlierIds = FxHashMap<usize, std::sync::Arc<BelievedIds>>;

/// The query that a batch's DUST bound a handle to, for the reports that look a database sequence
/// with that id up (`QueryScopes::dust_bound`), and with the run's span for the later batches'
/// queries of that id (`QueryScope::kept`).
#[derive(Clone, Copy, Debug)]
pub(super) struct Bound {
    /// The scope (`QueryScopes::starts`) and the first searched query of the batch that bound it.
    scope: usize,
    batch: usize,
    /// The query's number in the scope.
    record: usize,
}

/// The records of the run's scope that DUST masked and whose ids may have bound the id without
/// their name (`AccessionForm::nameless`), by their numbers there, a bit a record: a later batch's
/// query of that id is read as the record. Empty in a run without such records.
#[derive(Clone, Debug, Default)]
pub(super) struct MaskedNamed(Vec<u64>);

impl MaskedNamed {
    fn note(&mut self, record: usize) {
        let word = record / 64;
        if self.0.len() <= word {
            self.0.resize(word + 1, 0);
        }
        self.0[word] |= 1 << (record % 64);
    }

    pub(super) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    fn has(&self, record: usize) -> bool {
        self.0
            .get(record / 64)
            .is_some_and(|word| (word >> (record % 64)) & 1 == 1)
    }
}

/// The record of the run's scope `scope` to which DUST bound the handle `handle` in an earlier
/// batch, whose own keys are `own_keys`: the first masked one whose id without its name it is.
pub(super) fn bound_before(scope: &QueryScope, handle: &[u8], own_keys: &[u64]) -> Option<usize> {
    if scope.masked_named.is_empty() {
        return None;
    }
    let first = own_keys
        .iter()
        .find_map(|&key| scope.index.first_holder(key))?;
    let form = AccessionForm::of(handle)?;
    let accession = form.accession_key();
    // A `-subject` record's handle exists before the queries: the first batch's DUST binds it.
    let of_record = is_records(scope, &accession, handle);
    let holder = || {
        let before = crate::seqid::relation::HandlesBefore {
            store: None,
            below: 0,
        };
        scope.handles.first_holder(before, Some(handle), first)
    };
    (scope.handles.held_beside(first, &accession))
        .filter(|&(record, _)| scope.masked_named.has(record))
        .find(|&(record, held)| {
            let Some(held) = AccessionForm::of(held) else {
                return false;
            };
            held.nameless().is_some_and(|nameless| nameless == handle)
                || (of_record
                    && record < scope.first_batch
                    && held.reverse_matches(&form)
                    && holder().is_none_or(|holder| holder > record))
        })
        .map(|(record, _)| record)
}

/// Whether a `-subject` record of the scope `scope` has the handle `handle`, of the accession
/// `accession`.
fn is_records(scope: &QueryScope, accession: &(u8, Vec<u8>), handle: &[u8]) -> bool {
    (scope.record_handles.get(accession))
        .is_some_and(|handles| handles.iter().any(|held| held == handle))
}

/// A record of the batch that shares an accession with another of its scope.
struct Peer {
    /// Its place in the batch.
    place: usize,
    /// The handles of its ids, and of its Seq-loc id (`None`: an id whose own key is its handle,
    /// which nothing of another accession holds).
    forms: Vec<Vec<u8>>,
    best: Option<Vec<u8>>,
}

/// The state of the walk over a batch's queries (`QueryScopes::bind_dusted`).
#[derive(Default)]
struct Walk {
    /// By handle, the record (its number in the scope) that the batch has resolved it to.
    resolved: FxHashMap<Vec<u8>, usize>,
    /// The handles of the batch's accessions that exist from the batches before, with the record
    /// that the scope resolved each to; `None` where LOSAT does not follow whether one did
    /// (`QueryScopes::earlier_handles`).
    earlier: FxHashMap<Vec<u8>, Option<usize>>,
    /// The records whose synonyms the scope has.
    asked: FxHashSet<usize>,
    /// The synonyms resolved to another Bioseq, in the order of NCBI's warnings of them.
    failed: Vec<FailedBind>,
    /// The ids taken without their name, in order (`scope_warnings::Texts::nameless`).
    nameless: Vec<(usize, usize)>,
    /// Whether a synonym is one that LOSAT does not follow.
    unexplained: bool,
}

impl Walk {
    /// Resolves the handle `handle` of an own id: to the record that has it, else to `default`.
    fn resolve(&mut self, handle: &[u8], default: usize) -> usize {
        match self.earlier.get(handle) {
            Some(&Some(held)) => held,
            _ => *self.resolved.entry(handle.to_vec()).or_insert(default),
        }
    }

    /// Adds `handle` to the synonyms of `record` (`x_AddSynonym`), one of the synonyms `of`.
    fn bind(&mut self, handle: &[u8], record: usize, of: Synonyms) {
        let held = match self.earlier.get(handle) {
            Some(&Some(held)) => held,
            Some(None) => {
                self.unexplained = true;
                return;
            }
            None => match self.resolved.get(handle) {
                Some(&held) => held,
                None => {
                    self.resolved.insert(handle.to_vec(), record);
                    return;
                }
            },
        };
        if held != record {
            self.failed.push(FailedBind {
                record,
                of,
                handle: handle.to_vec(),
                held,
            });
        }
    }
}

impl QueryScopes {
    /// Whether the scopes follow the queries that DUST binds in a later batch, for which the
    /// caller tells the masked records of each batch (`note_dusted`): a scope of the run that no
    /// read before the search filled.
    fn follows_dust_of_batches(&self) -> bool {
        self.span == QueryScopeSpan::Run && !self.read_ahead
    }

    /// Notes the searched record `query`, whose number in the run's scope is `record` (its input
    /// record), of a batch that the scopes hold, where DUST masks a letter of its searched interval
    /// (`masked` of that interval, asked only of a record whose ids may bind a later batch's
    /// query, in scopes that follow it): not of a query that the scope reads as another record,
    /// whose synonyms it has.
    pub(crate) fn note_dusted(
        &mut self,
        record: usize,
        query: &FastaRecord,
        masked: impl FnOnce(std::ops::Range<usize>) -> bool,
    ) {
        if !self.follows_dust_of_batches() {
            return;
        }
        let of_record = |id: &crate::seqid::ParsedSeqId| {
            let mut form = Vec::new();
            !self.adding.record_handles.is_empty()
                && crate::seqid::relation::query_handle_into(id, &mut form)
                && AccessionForm::of(&form).is_some_and(|form| {
                    self.adding
                        .record_handles
                        .contains_key(&form.accession_key())
                })
        };
        let binds = query.believed().is_some_and(|believed| {
            (believed.ids.iter())
                .any(|id| binds_nameless(id) && !self.nameless_taken(id, record) || of_record(id))
        });
        let (from, to) = self.reading.interval(query.seq().len());
        if binds && masked(from..to) {
            self.adding.masked_named.note(record);
        }
    }

    /// The `-subject` records' Seq-ids `ids` exist in NCBI's scope before the first query: DUST
    /// binds such a handle too (`bound_before`). For a run where a query has a record's accession.
    pub(crate) fn note_record_handles<'s>(
        &mut self,
        ids: impl Iterator<Item = &'s crate::seqid::ParsedSeqId>,
    ) {
        if !self.follows_dust_of_batches() || !self.adding.record_handles.is_empty() {
            return;
        }
        for id in ids {
            let mut handle = Vec::new();
            if crate::seqid::relation::query_handle_into(id, &mut handle) {
                if let Some(form) = AccessionForm::of(&handle) {
                    let held = (self.adding.record_handles)
                        .entry(form.accession_key())
                        .or_default();
                    held.push(handle);
                }
            }
        }
    }

    /// Whether DUST of a batch after the first may have bound the `-subject` record's id `id`: to
    /// a masked query, unless a report looked the record up before, which LOSAT does not follow.
    pub(super) fn dust_may_bind(&self, id: &crate::seqid::ParsedSeqId) -> bool {
        let mut handle = Vec::new();
        if self.adding.masked_named.is_empty()
            || !crate::seqid::relation::query_handle_into(id, &mut handle)
        {
            return false;
        }
        let own = crate::seqid::relation::OwnKeys::of(id);
        let first = (own.keys().iter()).find_map(|&key| self.adding.index.first_holder(key));
        let (Some(first), Some(form)) = (first, AccessionForm::of(&handle)) else {
            return false;
        };
        (self
            .adding
            .handles
            .held_beside(first, &form.accession_key()))
        .filter(|&(record, _)| self.adding.masked_named.has(record))
        .any(|(_, held)| AccessionForm::of(held).is_some_and(|held| held.reverse_matches(&form)))
    }

    /// Whether the run's scope has the id `id` of the record `record`, without its name, resolved
    /// otherwise than by the synonyms of that record: a record holds it, or the scope keeps it.
    fn nameless_taken(&self, id: &crate::seqid::ParsedSeqId, record: usize) -> bool {
        let mut form = Vec::new();
        crate::seqid::relation::query_handle_into(id, &mut form);
        let Some(nameless) = AccessionForm::of(&form).and_then(|form| form.nameless()) else {
            return false;
        };
        let own = crate::seqid::relation::OwnKeys::of(id);
        self.adding.kept.contains_key(&nameless)
            || (own.keys().iter())
                .filter_map(|&key| self.adding.index.first_holder(key))
                .any(|first| {
                    let before = crate::seqid::relation::HandlesBefore {
                        store: None,
                        below: 0,
                    };
                    (self.adding.handles)
                        .first_holder(before, Some(nameless.as_slice()), first)
                        .is_some_and(|holder| holder != record)
                })
    }

    /// Reads the queries of the batch `records` (`skipped`, `first_searched` as
    /// `add_counted_batch`'s) that DUST binds to another query of their scope as repeats of that
    /// one, in what the batch's count read of them (`counted`), before the scopes take it. The
    /// warnings that NCBI's scope writes while DUST asks for its queries' synonyms: after the
    /// batch's request, before its search. No letter is read in a batch whose records share no
    /// accession under two handles.
    pub(crate) fn bind_dusted(
        &mut self,
        counted: &mut CountedBatch,
        records: &[FastaRecord],
        skipped: &[bool],
        first_searched: usize,
        asks: &DustAsks<'_>,
    ) -> Vec<u8> {
        let handed = self.dust_warnings.take();
        let own = self.bind_batch(counted, records, skipped, first_searched, asks);
        handed.unwrap_or(own)
    }

    /// `bind_dusted` of the batch as this scope reads it.
    fn bind_batch(
        &mut self,
        counted: &mut CountedBatch,
        records: &[FastaRecord],
        skipped: &[bool],
        first_searched: usize,
        asks: &DustAsks<'_>,
    ) -> Vec<u8> {
        if self.read_ahead
            || counted.unexplained
            || !counted.reads.iter().any(|(_, read)| read.other_form)
        {
            return Vec::new();
        }
        let before = match self.span {
            QueryScopeSpan::Batch => 0,
            QueryScopeSpan::Run => self.adding.records,
        };
        let peers = peers_of(counted, records);
        let (existing, earlier) = match self.span {
            QueryScopeSpan::Batch => Default::default(),
            QueryScopeSpan::Run => self.earlier_handles(&peers, records, asks.earlier),
        };
        let mut walk = Walk {
            earlier: existing.iter().cloned().collect(),
            ..Walk::default()
        };
        let own_record = |counted: &CountedBatch, place: usize| match counted.read_of(place).meets {
            Meets::New => Some(before + place),
            Meets::Repeat { first } => first.map(|(record, _)| record),
            Meets::Other => None,
        };
        if asks.requested {
            for peer in peers.iter().filter(|peer| !skipped[peer.place]) {
                if let Some((best, record)) =
                    peer.best.as_ref().zip(own_record(counted, peer.place))
                {
                    walk.resolve(best, record);
                }
            }
        }
        let mut same_accession: FxHashMap<(u8, Vec<u8>), Vec<Vec<u8>>> = FxHashMap::default();
        let of_batch = peers.iter().flat_map(|peer| &peer.forms);
        for held in existing.iter().map(|(form, _)| form).chain(of_batch) {
            if let Some(form) = AccessionForm::of(held) {
                let forms = same_accession.entry(form.accession_key()).or_default();
                if !forms.contains(held) {
                    forms.push(held.clone());
                }
            }
        }
        // The handles of the batch's record at `place` (`peers`: ascending places).
        let forms_at = |place: usize| {
            peers
                .binary_search_by_key(&place, |peer| peer.place)
                .map_or(&[][..], |at| peers[at].forms.as_slice())
        };
        let mut changed = Vec::new();
        for peer in peers.iter().filter(|peer| !skipped[peer.place]) {
            let length = records[peer.place].seq().len();
            let Some(default) = own_record(counted, peer.place) else {
                return Vec::new();
            };
            let record = match &peer.best {
                Some(handle) => walk.resolve(handle, default),
                None => default,
            };
            if record != default {
                changed.push((peer.place, record));
            }
            // An earlier batch's record: its synonyms were asked for there.
            let Some(place) = record.checked_sub(before) else {
                continue;
            };
            let letters = records[place].seq();
            let read = Meets::Repeat {
                first: Some((record, letters.len())),
            };
            // A read past the record's end ends DUST, and the batch with it.
            let (from, to) = match self.reading.read(read, length, true) {
                Some(SetUpRead::InFirst { .. }) => self.reading.interval(length),
                Some(SetUpRead::PastFirst { .. }) => break,
                _ => continue,
            };
            if walk.asked.contains(&record) || !(asks.masks)(&letters[from..to]) {
                continue;
            }
            walk.asked.insert(record);
            let forms = forms_at(place).iter().enumerate();
            for (at, id) in forms.filter_map(|(at, form)| Some((at, AccessionForm::of(form)?))) {
                let accession = id.accession_key();
                for held in same_accession.get(&accession).into_iter().flatten() {
                    if AccessionForm::of(held).is_some_and(|held| id.reverse_matches(&held)) {
                        walk.bind(held, record, Synonyms::Matching(at));
                    }
                }
                if let Some(nameless) = id.nameless() {
                    walk.nameless.push((record, at));
                    walk.bind(&nameless, record, Synonyms::Nameless(at));
                    // A handle from now on, which a later query's ids reverse-match.
                    let forms = same_accession.entry(accession).or_default();
                    if !forms.contains(&nameless) {
                        forms.push(nameless);
                    }
                }
            }
        }
        let texts = scope_warnings::Texts {
            batch: records,
            before,
            earlier: &earlier,
            read_earlier: asks.earlier,
            nameless: &walk.nameless,
            first_ids: self.span == QueryScopeSpan::Batch && self.starts.is_empty(),
        };
        let warnings = match texts.warnings(&mut walk.failed, self.program) {
            Some(lines) if !walk.unexplained && (!asks.archive || texts.exact(&walk.failed)) => {
                lines
            }
            _ => {
                counted.refuse_dusted(peers[0].place, records);
                return Vec::new();
            }
        };
        if changed.is_empty() && walk.asked.is_empty() {
            return warnings;
        }
        for (place, record) in changed {
            let letters = match record.checked_sub(before) {
                Some(place) => records[place].seq().len(),
                None => self.adding.own_letter_count(record),
            };
            counted.read_as(place, (record, letters), records);
        }
        let scope = match self.span {
            QueryScopeSpan::Batch => self.starts.len(),
            QueryScopeSpan::Run => 0,
        };
        for (handle, record) in walk.resolved {
            // Each later batch's query of a handle that its Bioseq does not hold itself is read as
            // that Bioseq too; of one that it holds, as its repeat.
            let holds = record
                .checked_sub(before)
                .is_none_or(|place| forms_at(place).contains(&handle));
            if self.span == QueryScopeSpan::Run && !holds {
                self.adding.keep(handle.clone(), record);
            }
            self.dust_bound.entry(handle).or_default().push(Bound {
                scope,
                batch: first_searched,
                record,
            });
        }
        warnings
    }

    /// The handles of the accessions of `peers` (of the batch `records`) that exist in the run's
    /// scope from the batches before, each once, in the order in which they came, with the record
    /// that the scope resolved each to: the one kept for it, or the record whose own Seq-loc id it
    /// is, which its batch looked up. `None` for another id of a record (`gb|X.1|` of
    /// `gi|7|gb|X.1|`), which nothing may have looked up, and of a record without an interval of
    /// letters under `-query_loc`, which nothing did where the range skips it. And the Seq-ids of those records (`earlier`, `DustAsks::earlier`).
    #[allow(clippy::type_complexity)]
    fn earlier_handles(
        &self,
        peers: &[Peer],
        records: &[FastaRecord],
        earlier: &dyn Fn(&[usize]) -> Vec<Option<std::sync::Arc<BelievedIds>>>,
    ) -> (Vec<(Vec<u8>, Option<usize>)>, EarlierIds) {
        // The record of each handle, and whether it is one that the scope resolved to it.
        let mut found: Vec<(usize, Vec<u8>, bool)> = Vec::new();
        let mut seen: FxHashSet<Vec<u8>> = FxHashSet::default();
        let mut shares: Vec<usize> = Vec::new();
        for id in peers
            .iter()
            .filter_map(|peer| records[peer.place].believed())
            .flat_map(|believed| &believed.ids)
        {
            let mut form = Vec::new();
            crate::seqid::relation::query_handle_into(id, &mut form);
            let Some(accession) = AccessionForm::of(&form).map(|form| form.accession_key()) else {
                continue;
            };
            let own = crate::seqid::relation::OwnKeys::of(id);
            for first in (own.keys().iter()).filter_map(|&key| self.adding.index.first_holder(key))
            {
                for (record, held) in self.adding.handles.held_beside(first, &accession) {
                    let Some(held_form) = AccessionForm::of(held) else {
                        continue;
                    };
                    if held_form.accession_key() != accession {
                        continue;
                    }
                    shares.push(record);
                    if !self.adding.kept.contains_key(held) && seen.insert(held.to_vec()) {
                        found.push((record, held.to_vec(), false));
                    }
                    if !self.adding.masked_named.has(record) {
                        continue;
                    }
                    if let Some(nameless) = held_form.nameless() {
                        // Not where a report resolved it before DUST asked (`kept`, below).
                        if !self.adding.kept.contains_key(&nameless)
                            && seen.insert(nameless.clone())
                        {
                            found.push((record, nameless, true));
                        }
                    }
                }
            }
            for handle in (self.adding.kept_accessions.get(&accession).into_iter()).flatten() {
                if seen.insert(handle.clone()) {
                    let kept = self.adding.kept[handle];
                    shares.push(kept);
                    found.push((kept, handle.clone(), true));
                }
            }
        }
        found.sort_by_key(|&(record, ..)| record);
        shares.sort_unstable();
        shares.dedup();
        let ids: EarlierIds = if shares.is_empty() {
            EarlierIds::default()
        } else {
            (shares.iter().copied().zip(earlier(&shares)))
                .filter_map(|(record, ids)| Some((record, ids?)))
                .collect()
        };
        let searched = |record: usize| {
            let (from, to) = (self.reading).interval(self.adding.own_letter_count(record));
            self.reading.query_range.is_none() || from < to
        };
        let mut best = Vec::new();
        let mut looked_up = |record: usize, handle: &[u8]| {
            best.clear();
            searched(record)
                && ids.get(&record).is_some_and(|ids| {
                    crate::seqid::relation::query_handle_into(&ids.best, &mut best)
                        && best == handle
                })
        };
        let handles = found
            .into_iter()
            .map(|(record, handle, resolved)| {
                let held = (resolved || looked_up(record, &handle)).then_some(record);
                (handle, held)
            })
            .collect();
        (handles, ids)
    }

    /// Whether DUST may have bound an id to a query (`dust_bound`).
    #[inline]
    pub(crate) fn dust_binds(&self) -> bool {
        !self.dust_bound.is_empty() || !self.adding.masked_named.is_empty()
    }

    /// The query that DUST bound the reported Seq-id `id` to in the scope of the searched query
    /// `query` before the report of the searched query `first`, the first to look `id` up
    /// (`report::query_bioseq::FirstReports`). `None` where DUST bound none.
    pub(crate) fn dust_bound(
        &self,
        (query, first): (usize, usize),
        id: &crate::seqid::ParsedSeqId,
    ) -> Option<HolderRecord> {
        if !self.dust_binds() {
            return None;
        }
        let mut handle = Vec::new();
        if !crate::seqid::relation::query_handle_into(id, &mut handle) {
            return None;
        }
        // The scope and the input record of its first record.
        let (scope, start) = match self.span {
            QueryScopeSpan::Run => (0, 0),
            QueryScopeSpan::Batch => {
                let scope = self.starts.partition_point(|&(start, _)| start <= query);
                let scope = scope.saturating_sub(1);
                (scope, self.starts.get(scope).map_or(0, |&(_, input)| input))
            }
        };
        let bound = (self.dust_bound.get(&handle).into_iter().flatten())
            .find(|bound| {
                bound.scope == scope && (self.span == QueryScopeSpan::Batch || bound.batch <= first)
            })
            .map(|bound| start + bound.record);
        let bound = bound.or_else(|| {
            let own = crate::seqid::relation::OwnKeys::of(id);
            let held = self.batch_records_of(first)?.end;
            bound_before(&self.adding, &handle, own.keys()).filter(|&record| record < held)
        });
        bound.map(|record| self.holder_of(record))
    }

    /// `dust_bound` of the id `id` to a query of the batch of the searched query `query`, which that
    /// batch's DUST bound before its reports.
    pub(crate) fn dust_bound_in_batch(
        &self,
        query: usize,
        id: &crate::seqid::ParsedSeqId,
    ) -> Option<HolderRecord> {
        self.dust_bound((query, query), id)
            .filter(|&bound| self.in_batch_of(query, bound))
    }
}

/// Whether the synonyms of a Bioseq with the id `id` hold another id, without its name and
/// release (`AccessionForm::nameless`).
fn binds_nameless(id: &crate::seqid::ParsedSeqId) -> bool {
    id.textseq().is_some_and(|text| {
        text.accession.is_some()
            && text.version.is_some()
            && (text.name.is_some() || text.release.is_some())
    })
}

/// The records of the batch `records` that hold an accession which a record of the batch holds in
/// another form than an earlier one of its scope (`RecordRead::other_form`), in order.
fn peers_of(counted: &CountedBatch, records: &[FastaRecord]) -> Vec<Peer> {
    let mut handles = RecordHandles::default();
    let mut accessions: FxHashSet<(u8, Vec<u8>)> = FxHashSet::default();
    for &(place, read) in &counted.reads {
        let Some(believed) = records[place].believed().filter(|_| read.other_form) else {
            continue;
        };
        handles.make(&believed.ids);
        accessions.extend(
            handles
                .each()
                .flatten()
                .filter_map(|form| AccessionForm::of(form).map(|id| id.accession_key())),
        );
    }
    let mut peers = Vec::new();
    for (place, record) in records.iter().enumerate() {
        let Some(believed) = record.believed() else {
            continue;
        };
        handles.make(&believed.ids);
        let shares = handles.each().flatten().any(|form| {
            AccessionForm::of(form).is_some_and(|id| accessions.contains(&id.accession_key()))
        });
        if !shares {
            continue;
        }
        let best = believed
            .ids
            .iter()
            .position(|id| *id == believed.best)
            .and_then(|at| handles.get(at))
            .map(<[u8]>::to_vec);
        peers.push(Peer {
            place,
            forms: handles.each().flatten().map(<[u8]>::to_vec).collect(),
            best,
        });
    }
    peers
}

impl CountedBatch {
    /// How the record at `place` met its scope.
    fn read_of(&self, place: usize) -> RecordRead {
        self.reads
            .binary_search_by_key(&place, |&(at, _)| at)
            .map_or(RecordRead::NEW, |at| self.reads[at].1)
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
            "NCBI BLAST+'s BLASTN reads the later one as the earlier one, whose letters DUST masks",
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
