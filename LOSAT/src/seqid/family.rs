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
//! creation ([`FamilyRun::make_handle`]), drop what a scope reset drops ([`FamilyRun::reset`],
//! [`FamilyRun::keep`]) and read it where a handle's id is printed ([`FamilyRun::handle_id`]).
//! A run that never met two of the three types ([`Kinds`]) has no work: the callers skip the
//! record, and the printing is the id's own.
//!
//! NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:825-880, 1161-1185
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314

use std::borrow::Cow;

use rustc_hash::FxHashMap;

use super::mask_handle::{handle_seq_id, mask_info_key};
use super::model::ParsedSeqId;
use crate::report::db_subject::ParsedSubject;

/// Which of GenBank, EMBL and DDBJ a set of ids holds: a bit each. The run needs the record only
/// where two bits are set ([`Kinds::mixed`]); every other run prints each id's own type.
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

    /// Whether two of the three kinds are present.
    #[inline]
    pub(crate) fn mixed(self) -> bool {
        self.0.count_ones() >= 2
    }

    /// The kinds of `ids`.
    pub(crate) fn of_all<'a>(ids: impl IntoIterator<Item = &'a ParsedSeqId>) -> Self {
        ids.into_iter()
            .fold(Kinds::default(), |kinds, id| kinds.with(Kinds::of(id)))
    }
}

/// The families that handles hold now, each with the Seq-id that made its record.
#[derive(Clone, Debug, Default)]
pub(crate) struct FamilyRun {
    /// By `mask_info_key`: the Seq-id that first made a handle of the family.
    first: FxHashMap<Vec<u8>, ParsedSeqId>,
    /// Whether a family has met an id of another of the three types than its first.
    retyped: bool,
}

impl FamilyRun {
    /// `CSeq_id_Handle::GetHandle(id)`: the family of `id` gets its record with `id` where it has
    /// none. An id of another alternative than GenBank, EMBL and DDBJ makes none (its info is its
    /// own).
    pub(crate) fn make_handle(&mut self, id: &ParsedSeqId) {
        if Kinds::of(id) == Kinds::default() {
            return;
        }
        let Ok(Some(key)) = mask_info_key(id) else {
            return;
        };
        match self.first.get(&key) {
            Some(first) => {
                if first.alternative() != id.alternative() {
                    self.retyped = true;
                }
            }
            None => {
                self.first.insert(key, id.clone());
            }
        }
    }

    /// `make_handle` of each id, in order.
    pub(crate) fn make_handles<'a>(&mut self, ids: impl IntoIterator<Item = &'a ParsedSeqId>) {
        for id in ids {
            self.make_handle(id);
        }
    }

    /// Whether some handle of the record has met an id of another type than its family's: only
    /// then does a printed id differ from its own ([`FamilyRun::handle_id`]).
    #[inline]
    pub(crate) fn retypes(&self) -> bool {
        self.retyped
    }

    /// The Seq-id of the handle that `GetHandle(id)` gives (`GetSeqId`): `id` where it is not of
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
        Some(ids.iter().map(|id| self.handle_id(id).into_owned()).collect())
    }

    /// `ResetDataAndHistory`: no handle holds a family any more.
    pub(crate) fn reset(&mut self) {
        self.first.clear();
        self.retyped = false;
    }

    /// The scope's reset where handles of the loader's `m_Ids` still hold some families: the
    /// records whose family `held` says (by its `mask_info_key`) stay, the others are gone.
    pub(crate) fn keep(&mut self, held: impl Fn(&[u8]) -> bool) {
        self.first.retain(|key, _| held(key));
    }

    /// The families of the record by `mask_info_key`, for a caller that asks the loader what it
    /// holds ([`FamilyRun::keep`]).
    pub(crate) fn families(&self) -> impl Iterator<Item = &[u8]> {
        self.first.keys().map(Vec::as_slice)
    }
}

/// What one query batch gives the record: the batch's queries (file order) and the subjects of
/// its hits, in the order of the rows that print them.
pub(crate) struct BatchFill<'a> {
    /// The batch's query indexes.
    pub queries: std::ops::Range<usize>,
    /// The subjects of the batch's Seq-aligns in row order (a subject once per row).
    pub hits: Vec<&'a ParsedSubject>,
    /// Whether the batch's prefetch ran ([`crate::algorithm::common::database::prefetch_off`]
    /// not): its Seq-align ids are loaded in `CompareOrdered` order, else each row loads its
    /// subject.
    pub prefetch: bool,
}

/// The loader's `m_Ids` holds this many handles (bdbloader.cpp:186): a run that loaded no more
/// keeps every handle of its loads.
const LOADER_HANDLES: usize = 1000;

/// The record of the run, by query: one [`FamilyRun`] for a run whose scope is never reset
/// (`-subject`), one for each query batch against a database, and the qseqid that the queries
/// print where it differs from their own ids' (item 6g).
#[derive(Debug, Default)]
pub(crate) struct FamilyPlan {
    /// The first query of each run, with the run.
    runs: Vec<(usize, FamilyRun)>,
    /// The `qseqid` of each query whose id the record retypes (`None`: its own).
    query_ids: Vec<Option<Vec<u8>>>,
}

impl FamilyPlan {
    /// The record that the reports of query `q_idx` read (`None` where no handle of its batch met
    /// two types of a family: every id prints as its own).
    pub(crate) fn run_for(&self, q_idx: usize) -> Option<&FamilyRun> {
        let at = self.runs.partition_point(|(first, _)| *first <= q_idx);
        self.runs
            .get(at.checked_sub(1)?)
            .map(|(_, run)| run)
            .filter(|run| run.retypes())
    }

    /// The `qseqid` of query `q_idx` where the record retypes it.
    pub(crate) fn query_id(&self, q_idx: usize) -> Option<&[u8]> {
        self.query_ids.get(q_idx)?.as_deref()
    }

    /// Whether any record retypes an id.
    fn is_empty(&self) -> bool {
        self.runs.iter().all(|(_, run)| !run.retypes())
    }

    /// Whether the handles of a run with `queries` queries (their ids by index: `None` for one
    /// whose ids `-parse_deflines` did not read) and the subjects `subjects` meet two types of
    /// GenBank, EMBL and DDBJ: the one test of the common path, which builds nothing.
    pub(crate) fn mixed<'a>(
        queries: usize,
        query_ids: &dyn Fn(usize) -> Option<&'a [ParsedSeqId]>,
        subjects: impl Iterator<Item = &'a ParsedSubject>,
    ) -> bool {
        let mut met = Kinds::default();
        for ids in (0..queries).filter_map(query_ids) {
            met = met.with(Kinds::of_all(ids));
        }
        for subject in subjects {
            met = met.with(Kinds::of_all(
                subject.load_ids().chain([subject.alignment_id()]),
            ));
        }
        met.mixed()
    }

    /// The plan of a run (`FamilyPlan::mixed`) whose `-subject` records are `records` (`Some`: the
    /// scope is never reset, the records' ids come first) or whose database batches are
    /// `batches`. `Err` names the case that LOSAT does not follow: a run that loaded more than
    /// 1,000 handles, of which the loader's record of an earlier batch may hold some.
    pub(crate) fn build<'a>(
        queries: usize,
        query_ids: &dyn Fn(usize) -> Option<&'a [ParsedSeqId]>,
        records: Option<&[&'a ParsedSubject]>,
        batches: &[BatchFill<'a>],
    ) -> Result<Option<FamilyPlan>, &'static str> {
        let mut plan = FamilyPlan::default();
        let queries_of = |range: &std::ops::Range<usize>, run: &mut FamilyRun| {
            for ids in range.clone().filter_map(query_ids) {
                run.make_handles(ids);
            }
        };
        if let Some(records) = records {
            // The scope is never reset (`CBlastFormat::m_IsBl2Seq`): the subject Bioseqs, then the
            // queries as each batch reads them.
            let mut run = FamilyRun::default();
            for subject in records {
                run.make_handles(subject.load_ids());
            }
            queries_of(&(0..queries), &mut run);
            plan.runs.push((0, run));
        } else {
            let mut kept: Option<FamilyRun> = None;
            let mut loaded = 0usize;
            let mut loaded_families: rustc_hash::FxHashSet<Vec<u8>> = Default::default();
            for batch in batches {
                let mut run = kept.take().unwrap_or_default();
                queries_of(&batch.queries, &mut run);
                if batch.prefetch {
                    let mut ordered: Vec<&ParsedSubject> = Vec::new();
                    for hit in &batch.hits {
                        if !ordered.iter().any(|seen| std::ptr::eq(*seen, *hit)) {
                            ordered.push(hit);
                        }
                    }
                    ordered.sort_by(|a, b| {
                        crate::seqid::defline_set::compare_ordered(a.alignment_id(), b.alignment_id())
                            .unwrap_or(std::cmp::Ordering::Equal)
                    });
                    for hit in &ordered {
                        run.make_handle(hit.alignment_id());
                    }
                    for hit in &ordered {
                        run.make_handles(hit.load_ids());
                    }
                } else {
                    for hit in &batch.hits {
                        run.make_handle(hit.alignment_id());
                        run.make_handles(hit.load_ids());
                    }
                }
                for hit in &batch.hits {
                    for id in hit.load_ids() {
                        loaded += 1;
                        if let Ok(Some(key)) = mask_info_key(id) {
                            loaded_families.insert(key);
                        }
                    }
                }
                // The scope's reset (`ResetScopeHistory`): only a family that a loaded sequence's
                // handle in the loader's `m_Ids` holds stays.
                if loaded > LOADER_HANDLES && run.retypes() && batch.queries.end < queries {
                    return Err(
                        "more than 1,000 loaded Seq-ids in a run that holds GenBank, EMBL and DDBJ ids of one family under different types, whose records NCBI's loader may keep for the next query batch",
                    );
                }
                plan.runs.push((batch.queries.start, run.clone()));
                run.keep(|key| loaded_families.contains(key));
                kept = Some(run);
            }
        }
        // The queries print the handles' ids.
        plan.query_ids = (0..queries)
            .map(|q| {
                let ids = query_ids(q)?;
                let run = plan.run_for(q)?;
                let retyped = run.retyped_list(ids)?;
                let mut out = Vec::new();
                crate::seqid::defline_set::tabular_id(
                    &retyped,
                    crate::seqid::defline_set::TabularId::Full,
                    &mut out,
                );
                Some(out)
            })
            .collect();
        Ok((!plan.is_empty()).then_some(plan))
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
        for other in [id(b'e', "AB000011", 2), id(b'e', "AB0000111", 1), id(b'e', "AC000011", 1)] {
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
    fn a_reset_drops_the_record_and_keep_holds_the_named_families() {
        let mut family = FamilyRun::default();
        family.make_handles([&id(b'g', "AB000011", 1), &id(b'e', "AB000014", 1)]);
        let held: Vec<Vec<u8>> = family.families().map(<[u8]>::to_vec).collect();
        let mut kept = family.clone();
        kept.keep(|key| held.iter().any(|k| k == key));
        assert_eq!(kept.families().count(), 1);
        kept.make_handle(&id(b'e', "AB000015", 1));
        assert_eq!(shown(&kept, &id(b'e', "AB000015", 1)), "gb|AB000015.1|");
        family.reset();
        family.make_handle(&id(b'e', "AB000015", 1));
        family.make_handle(&id(b'g', "AB000016", 1));
        assert_eq!(shown(&family, &id(b'g', "AB000016", 1)), "emb|AB000016.1|");
    }

    #[test]
    fn kinds_tell_a_mixed_set() {
        let one = Kinds::of_all([&id(b'g', "AB000011", 1), &id(b'g', "AB000012", 1)]);
        assert!(!one.mixed());
        let two = one.with(Kinds::of(&id(b'd', "AB000013", 1)));
        assert!(two.mixed());
    }
}
