//! The record of a GenBank / EMBL / DDBJ family that NCBI's object manager keeps while a handle
//! holds it, and the type a search program prints for the ids of the family.
//!
//! GenBank, EMBL and DDBJ Seq-ids with a packing accession share one `CSeq_id_Textseq_Info` per
//! accession prefix (without case), number of digits and version, made with the type of the id
//! that first made a handle of it (`CSeq_id_Handle::GetHandle`, seq_id_tree.cpp:1161-1185); every
//! handle of the family then gives back that type (`CSeq_id_Handle::GetSeqId`, [`handle_seq_id`]).
//! `qseqid` and `sseqid` of a search program print the handles' Seq-ids, so `emb|AB000014.1|`
//! prints as `gb|AB000014.1|` where a `gb|AB000011.1|` made a handle first (item 6g, probes of
//! 6G-1: F3/tmp/6g). The record lives as long as one handle of it lives: the scope's (a query's
//! Bioseq, a `-subject` Bioseq, a loaded sequence's ids), which `ResetScopeHistory` drops at the
//! end of each query batch against a database and never drops under `-subject`
//! (`CBlastFormat::m_IsBl2Seq`), and the BLAST database loader's `m_Ids` (1,000 handles).
//!
//! [`FamilyRun`] is the one owner of the record: its callers fill it in NCBI's order of handle
//! creation ([`FamilyRun::make_handle`]), drop what a scope reset drops (
//! [`FamilyRun::keep`]) and read it where a handle's id is printed ([`FamilyRun::handle_id`]).
//! A batch that meets none of the three types while the record is empty has no work
//! ([`Kinds`]), and a row reads the record only where a family met two of them
//! ([`FamilyRun::retypes`]); otherwise the printing is the id's own. [`FamilyState`] carries the
//! record across a run's query batches and the calls that write them.
//!
//! NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:825-880, 1161-1185
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314

use std::borrow::Cow;

use rustc_hash::FxHashMap;

use super::mask_handle::{handle_seq_id, mask_info_key};
use super::model::ParsedSeqId;
use crate::report::db_subject::{LoadsBefore, ParsedSubject};

/// Which of GenBank, EMBL and DDBJ a set of ids holds: a bit each. A query batch that meets none
/// while the run's record is empty builds nothing ([`FamilyState::plan`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Kinds(u8);

impl Kinds {
    /// The kind of `id`: none for an id of another alternative.
    #[inline]
    pub(crate) fn of(id: &ParsedSeqId) -> Self {
        match id {
            ParsedSeqId::Genbank(_) => Kinds(1),
            ParsedSeqId::Embl(_) => Kinds(2),
            ParsedSeqId::Ddbj(_) => Kinds(4),
            _ => Kinds(0),
        }
    }

    /// The kinds of both.
    #[inline]
    pub(crate) fn with(self, other: Kinds) -> Self {
        Kinds(self.0 | other.0)
    }

    /// The kinds of `ids`.
    pub(crate) fn of_all<'a>(ids: impl IntoIterator<Item = &'a ParsedSeqId>) -> Self {
        ids.into_iter()
            .fold(Kinds::default(), |kinds, id| kinds.with(Kinds::of(id)))
    }
}

/// The families that handles hold now, each with the Seq-id that made its record, and the Seq-ids
/// of each family that the run's loads registered in the BLAST database data loader's `m_Ids`,
/// whose handles may hold the family past a scope's reset ([`FamilyRun::keep`]).
#[derive(Clone, Debug, Default)]
pub(crate) struct FamilyRun {
    /// By `mask_info_key`: the Seq-id that first made a handle of the family.
    first: FxHashMap<Vec<u8>, ParsedSeqId>,
    /// By `mask_info_key`: the family's Seq-ids that loads registered (`RegisterIds`), each once.
    loaded: FxHashMap<Vec<u8>, Vec<ParsedSeqId>>,
    /// Whether a family has met an id of another of the three types than its first.
    retyped: bool,
}

impl FamilyRun {
    /// What `CSeq_id_Handle::GetHandle` does for `id`: the family of `id` gets its record with
    /// `id` where it has none. An id of another alternative than GenBank, EMBL and DDBJ makes none
    /// (its info is its own). The family's key where `id` has one.
    fn handle_key(&mut self, id: &ParsedSeqId) -> Option<Vec<u8>> {
        if Kinds::of(id) == Kinds::default() {
            return None;
        }
        let Ok(Some(key)) = mask_info_key(id) else {
            return None;
        };
        match self.first.get(&key) {
            Some(first) => {
                if first.alternative() != id.alternative() {
                    self.retyped = true;
                }
            }
            None => {
                self.first.insert(key.clone(), id.clone());
            }
        }
        Some(key)
    }

    /// What `CSeq_id_Handle::GetHandle` does for `id` ([`FamilyRun::handle_key`]).
    pub(crate) fn make_handle(&mut self, id: &ParsedSeqId) {
        self.handle_key(id);
    }

    /// `make_handle` of each id, in order.
    pub(crate) fn make_handles<'a>(&mut self, ids: impl IntoIterator<Item = &'a ParsedSeqId>) {
        for id in ids {
            self.make_handle(id);
        }
    }

    /// A load by the BLAST database data loader of a sequence with the Seq-ids `ids` (every id
    /// of every definition line, `RegisterIds`): a handle of each, which `m_Ids` keeps.
    pub(crate) fn load<'a>(&mut self, ids: impl IntoIterator<Item = &'a ParsedSeqId>) {
        for id in ids {
            if let Some(key) = self.handle_key(id) {
                let loaded = self.loaded.entry(key).or_default();
                if !loaded.contains(id) {
                    loaded.push(id.clone());
                }
            }
        }
    }

    /// Whether some handle of the record has met an id of another type than its family's: only
    /// then does a printed id differ from its own ([`FamilyRun::handle_id`]).
    #[inline]
    pub(crate) fn retypes(&self) -> bool {
        self.retyped
    }

    /// Whether no family has a record.
    fn is_empty(&self) -> bool {
        self.first.is_empty()
    }

    /// The Seq-id of the handle that `GetHandle` gives for `id` (`GetSeqId`): `id` where it is not of
    /// GenBank, EMBL or DDBJ, or its family has no record, or the record's type is its own; else
    /// `id` of the type of the record. The family of an id that no handle has met keeps its own.
    pub(crate) fn handle_id<'a>(&self, id: &'a ParsedSeqId) -> Cow<'a, ParsedSeqId> {
        if !self.retyped || Kinds::of(id) == Kinds::default() {
            return Cow::Borrowed(id);
        }
        let Ok(Some(key)) = mask_info_key(id) else {
            return Cow::Borrowed(id);
        };
        match self.first.get(&key) {
            Some(first) if first.alternative() != id.alternative() => {
                Cow::Owned(handle_seq_id(first, id))
            }
            _ => Cow::Borrowed(id),
        }
    }

    /// `handle_id` of each id of `ids` where some id changes (`None` otherwise, the common case:
    /// no allocation).
    pub(crate) fn retyped_list(&self, ids: &[ParsedSeqId]) -> Option<Vec<ParsedSeqId>> {
        if !self.retyped
            || !ids
                .iter()
                .any(|id| matches!(self.handle_id(id), Cow::Owned(_)))
        {
            return None;
        }
        Some(
            ids.iter()
                .map(|id| self.handle_id(id).into_owned())
                .collect(),
        )
    }

    /// The scope's reset (`ResetScopeHistory`): a family stays where `held` says that the loader's
    /// `m_Ids` still holds a handle of one of its loaded Seq-ids; every other family is gone (the
    /// handles of the scope, the queries' and the loaded Bioseqs', are released).
    pub(crate) fn keep(&mut self, mut held: impl FnMut(&[ParsedSeqId]) -> bool) {
        let loaded = &self.loaded;
        self.first
            .retain(|key, _| loaded.get(key).is_some_and(|ids| held(ids)));
        let first = &self.first;
        self.loaded.retain(|key, _| first.contains_key(key));
    }
}

/// What one query batch gives the record: the batch's queries (file order) and the subjects of
/// its hits, in the order of the rows that print them.
pub(crate) struct BatchFill<'a> {
    /// The batch's query indexes (in the call).
    pub queries: std::ops::Range<usize>,
    /// The subjects of the batch's Seq-aligns in row order (a subject once per row; none for a
    /// `-subject` run, whose records are in the scope already).
    pub hits: Vec<&'a ParsedSubject>,
    /// Whether the batch's prefetch ran ([`crate::algorithm::common::database::prefetch_off`]
    /// not): its Seq-align ids are loaded in `CompareOrdered` order, else each row loads its
    /// subject.
    pub prefetch: bool,
}

/// The run's record across its query batches and the calls that write them (blastn's report
/// stream writes each batch in a call of its own): the one owner of the record of item 6g for a
/// run. [`FamilyState::plan`] fills it batch by batch, in NCBI's order of handle creation, and
/// gives what the batches' rows read.
#[derive(Debug, Default)]
pub(crate) struct FamilyState {
    /// The record after the last batch filled.
    record: FamilyRun,
    /// Whether a batch was filled: the next one begins after its scope's reset.
    begun: bool,
    /// Whether the next call continues the scope of the last, whose reset the run makes itself
    /// ([`FamilyState::continue_scope`], [`FamilyState::reset_scope`]: psiblast's rounds).
    continues: bool,
}

impl FamilyState {
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-316
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:177-200
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:756-778
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// The record of the batches `batches` of a call, filled in NCBI's order: under `-subject`
    /// (`records`: the scope is never reset, `CBlastFormat::m_IsBl2Seq`) the subject Bioseqs
    /// first, at the run's first batch, then each batch's queries as it reads them; against a
    /// database, at each batch after the run's first the scope's reset ([`FamilyRun::keep`] with
    /// `held`: whether the loader's `m_Ids` holds a handle of one of the Seq-ids after the
    /// batches before batch `i` of `batches`), the batch's queries, then the prefetch's handles
    /// of the Seq-align ids in `CompareOrdered` order and its loads in that order, or, where the
    /// prefetch is off, each row's Seq-align id and load. `None` where no record retypes an id
    /// (every id prints as its own); a batch that meets no GenBank, EMBL or DDBJ id while the
    /// record is empty builds nothing.
    fn plan<'a>(
        &mut self,
        query_ids: &dyn Fn(usize) -> Option<&'a [ParsedSeqId]>,
        records: Option<&[&'a ParsedSubject]>,
        batches: &[BatchFill<'a>],
        held: &mut dyn FnMut(usize, &[ParsedSeqId]) -> bool,
    ) -> Option<FamilyPlan> {
        let mut plan = FamilyPlan::default();
        for (at, batch) in batches.iter().enumerate() {
            let first_batch = !self.begun;
            let continues = std::mem::take(&mut self.continues);
            self.begun = true;
            let mut met = Kinds::default();
            for ids in batch.queries.clone().filter_map(query_ids) {
                met = met.with(Kinds::of_all(ids));
            }
            for hit in &batch.hits {
                met = met.with(Kinds::of_all(hit.load_ids()));
            }
            if let (Some(records), true) = (records, first_batch) {
                for subject in records {
                    met = met.with(Kinds::of_all(subject.load_ids()));
                }
            }
            if self.record.is_empty() && met == Kinds::default() {
                plan.runs.push((batch.queries.start, None));
                continue;
            }
            match records {
                Some(records) if first_batch => {
                    for subject in records {
                        self.record.make_handles(subject.load_ids());
                    }
                }
                Some(_) => {}
                None if !first_batch && !continues => self.record.keep(|ids| held(at, ids)),
                None => {}
            }
            for ids in batch.queries.clone().filter_map(query_ids) {
                self.record.make_handles(ids);
            }
            if batch.prefetch {
                let mut seen: rustc_hash::FxHashSet<*const ParsedSubject> = Default::default();
                let mut ordered: Vec<&ParsedSubject> = batch
                    .hits
                    .iter()
                    .copied()
                    .filter(|hit| seen.insert(*hit as *const ParsedSubject))
                    .collect();
                ordered.sort_by(|a, b| {
                    crate::seqid::defline_set::compare_ordered(a.alignment_id(), b.alignment_id())
                        .unwrap_or(std::cmp::Ordering::Equal)
                });
                for hit in &ordered {
                    self.record.make_handle(hit.alignment_id());
                }
                for hit in &ordered {
                    self.record.load(hit.load_ids());
                }
            } else {
                for hit in &batch.hits {
                    self.record.make_handle(hit.alignment_id());
                    self.record.load(hit.load_ids());
                }
            }
            if !self.record.retypes() {
                plan.runs.push((batch.queries.start, None));
                continue;
            }
            // The queries print the handles' ids.
            for q in batch.queries.clone() {
                let Some(retyped) = query_ids(q).and_then(|ids| self.record.retyped_list(ids))
                else {
                    continue;
                };
                let mut out = Vec::new();
                crate::seqid::defline_set::tabular_id(
                    &retyped,
                    crate::seqid::defline_set::TabularId::Full,
                    &mut out,
                );
                if plan.query_ids.len() <= q {
                    plan.query_ids.resize(q + 1, None);
                }
                plan.query_ids[q] = Some(out);
            }
            plan.runs
                .push((batch.queries.start, Some(self.record.clone())));
        }
        plan.runs
            .iter()
            .any(|(_, run)| run.is_some())
            .then_some(plan)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-264
    /// The next call's batch continues the scope of the last call's (a psiblast round of a query
    /// after its first, or a query's first round after [`FamilyState::reset_scope`]): no reset of
    /// the record before it.
    pub(crate) fn continue_scope(&mut self) {
        self.continues = true;
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:513
    /// The reset of the scope after a query's rounds (each round a call of its own): the record
    /// keeps the families of which the loader's `m_Ids` holds a handle (`held`, asked now, after
    /// the rounds' loads and before the next query's).
    pub(crate) fn reset_scope(&mut self, held: impl FnMut(&[ParsedSeqId]) -> bool) {
        self.record.keep(held);
    }

    /// [`FamilyState::plan`] of a call of a `-subject` run: the subject Bioseqs `records` (file
    /// order) and the queries of each batch of `batches`; nothing is ever reset.
    pub(crate) fn plan_records<'a>(
        &mut self,
        query_ids: &dyn Fn(usize) -> Option<&'a [ParsedSeqId]>,
        records: &[&'a ParsedSubject],
        batches: &[std::ops::Range<usize>],
    ) -> Option<FamilyPlan> {
        let fills: Vec<BatchFill<'a>> = batches
            .iter()
            .map(|span| BatchFill {
                queries: span.clone(),
                hits: Vec::new(),
                prefetch: false,
            })
            .collect();
        self.plan(query_ids, Some(records), &fills, &mut |_, _| true)
    }

    /// [`FamilyState::plan`] of a call against a database: what the loader's `m_Ids` holds at the
    /// reset before batch `i` of `fills` is `loads_after` of the subjects that the call's batches
    /// before `i` loaded (`(batch, subject)` in row order; none for the call's first batch, where
    /// `loads_after` answers with the loads before the call), made once for the batch that asks:
    /// the run's one model of `m_Ids` (`report::db_subject::LoaderIds`), with no bound of its own.
    pub(crate) fn plan_loads<'a>(
        &mut self,
        query_ids: &dyn Fn(usize) -> Option<&'a [ParsedSeqId]>,
        fills: &[BatchFill<'a>],
        loads_after: impl Fn(Vec<(usize, &'a ParsedSubject)>) -> LoadsBefore,
    ) -> Option<FamilyPlan> {
        let mut before: Option<(usize, LoadsBefore)> = None;
        let mut held = |at: usize, ids: &[ParsedSeqId]| {
            if before.as_ref().is_none_or(|(made, _)| *made != at) {
                let loads = loads_after(
                    fills[..at]
                        .iter()
                        .enumerate()
                        .flat_map(|(batch, fill)| fill.hits.iter().map(move |hit| (batch, *hit)))
                        .collect(),
                );
                before = Some((at, loads));
            }
            before
                .as_ref()
                .is_some_and(|(_, loads)| loads.holds_any(ids))
        };
        self.plan(query_ids, None, fills, &mut held)
    }
}

/// What the rows of one call read of the run's record ([`FamilyState::plan`]): the record of
/// each batch where it retypes an id, and the `qseqid` of each query that it retypes.
#[derive(Debug, Default)]
pub(crate) struct FamilyPlan {
    /// The first query of each batch, with its record (`None`: no id of the batch's rows changes).
    runs: Vec<(usize, Option<FamilyRun>)>,
    /// The `qseqid` of each query whose id the record retypes (`None`: its own).
    query_ids: Vec<Option<Vec<u8>>>,
}

impl FamilyPlan {
    /// The record that the rows of query `q_idx` read (`None` where no handle of its batch met
    /// two types of a family: every id prints as its own).
    pub(crate) fn run_for(&self, q_idx: usize) -> Option<&FamilyRun> {
        let at = self.runs.partition_point(|(first, _)| *first <= q_idx);
        self.runs.get(at.checked_sub(1)?)?.1.as_ref()
    }

    /// The `qseqid` of query `q_idx` where the record retypes it.
    pub(crate) fn query_id(&self, q_idx: usize) -> Option<&[u8]> {
        self.query_ids.get(q_idx)?.as_deref()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seqid::model::TextseqId;

    fn id(kind: u8, acc: &str, version: i32) -> ParsedSeqId {
        let text = TextseqId {
            accession: Some(acc.as_bytes().to_vec()),
            version: Some(version),
            name: None,
            release: None,
        };
        match kind {
            b'g' => ParsedSeqId::Genbank(text),
            b'e' => ParsedSeqId::Embl(text),
            _ => ParsedSeqId::Ddbj(text),
        }
    }

    fn shown(family: &FamilyRun, id: &ParsedSeqId) -> String {
        let mut out = Vec::new();
        crate::seqid::label::fasta(&family.handle_id(id), &mut out);
        String::from_utf8(out).unwrap()
    }

    #[test]
    fn the_first_handle_of_a_family_gives_its_type() {
        let mut family = FamilyRun::default();
        family.make_handle(&id(b'g', "AB000011", 1));
        family.make_handle(&id(b'e', "AB000014", 1));
        assert!(family.retypes());
        assert_eq!(shown(&family, &id(b'e', "AB000014", 1)), "gb|AB000014.1|");
        assert_eq!(shown(&family, &id(b'd', "AB000015", 1)), "gb|AB000015.1|");
        assert_eq!(shown(&family, &id(b'g', "AB000011", 1)), "gb|AB000011.1|");
    }

    #[test]
    fn a_family_is_prefix_digits_and_version() {
        let mut family = FamilyRun::default();
        family.make_handle(&id(b'g', "AB000011", 1));
        // another version, digit count and prefix are other records
        for other in [
            id(b'e', "AB000011", 2),
            id(b'e', "AB0000111", 1),
            id(b'e', "AC000011", 1),
        ] {
            family.make_handle(&other);
            assert!(!family.retypes());
            assert_eq!(&*family.handle_id(&other), &other);
        }
        family.make_handle(&id(b'e', "ab000099", 1));
        assert!(family.retypes());
    }

    #[test]
    fn an_unmixed_run_prints_its_own_ids() {
        let mut family = FamilyRun::default();
        family.make_handles([&id(b'e', "AB000011", 1), &id(b'e', "AB000012", 1)]);
        assert!(!family.retypes());
        let own = id(b'e', "AB000012", 1);
        assert!(matches!(family.handle_id(&own), Cow::Borrowed(_)));
    }

    #[test]
    fn keep_holds_the_families_of_held_loads() {
        let mut family = FamilyRun::default();
        // A query's handle of one family, a load of another, each first of its family.
        family.make_handle(&id(b'g', "AB000011", 1));
        family.load([&id(b'g', "XY000014", 1)]);
        family.make_handle(&id(b'e', "XY000015", 1));
        assert!(family.retypes());
        let loaded = id(b'g', "XY000014", 1);
        family.keep(|ids| ids.contains(&loaded));
        family.make_handle(&id(b'e', "AB000012", 1));
        // the family of AB000011 is gone with the query: its next handle makes a new record
        assert_eq!(shown(&family, &id(b'g', "AB000011", 1)), "emb|AB000011.1|");
        // the family of XY000014 stays with the loader's handle
        assert_eq!(shown(&family, &id(b'd', "XY000016", 1)), "gb|XY000016.1|");
    }

    #[test]
    fn a_state_carries_held_families_to_the_next_batch() {
        let q = [vec![id(b'g', "AB000011", 1)], vec![id(b'e', "AB000012", 1)]];
        let query_ids = |i: usize| q.get(i).map(Vec::as_slice);
        let batches = [
            BatchFill {
                queries: 0..1,
                hits: Vec::new(),
                prefetch: true,
            },
            BatchFill {
                queries: 1..2,
                hits: Vec::new(),
                prefetch: true,
            },
        ];
        // Nothing loaded: the record of batch 1 dies at the reset, q2 prints its own type.
        let mut state = FamilyState::default();
        assert!(state
            .plan(&query_ids, None, &batches, &mut |_, _| true)
            .is_none());
        // One call: under `-subject` the scope is never reset, q2 prints gb.
        let mut state = FamilyState::default();
        let plan = state
            .plan(&query_ids, Some(&[]), &batches, &mut |_, _| false)
            .unwrap();
        assert_eq!(plan.query_id(1), Some(&b"gb|AB000012.1|"[..]));
        assert_eq!(plan.query_id(0), None);
        assert!(plan.run_for(0).is_none() && plan.run_for(1).is_some());
    }

    #[test]
    fn kinds_tell_the_three_types() {
        let none = Kinds::of_all([&ParsedSeqId::Gi(5)]);
        assert_eq!(none, Kinds::default());
        let two = Kinds::of_all([&id(b'g', "AB000011", 1), &id(b'd', "AB000013", 1)]);
        assert_eq!(two, Kinds(5));
    }
}
