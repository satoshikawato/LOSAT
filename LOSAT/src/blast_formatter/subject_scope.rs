//! The order of NCBI's lookups where it decides which `-subject` sequence a Seq-id names.
//!
//! NCBI's scope of an archive object keeps, for each Seq-id handle that it resolved, the Bioseq
//! found (`CScope_Impl::x_FindBioseqInfo`), and a handle not resolved before takes a match among
//! the Bioseqs found so far before it asks the data source of all of them
//! (`CDataSource_ScopeInfo::x_GetSeqMatch`). So where two `-subject` Bioseqs hold one Seq-id, or
//! ids that one Seq-id matches, the Bioseq that a lookup finds depends on the lookups before it.
//! [`SubjectScope`] makes them in NCBI's order for such an object; the lookups of any other object
//! find one Bioseq in any order ([`ids_meet`]).

use rustc_hash::{FxHashMap, FxHashSet, FxHasher};

use super::tabular::{asks_no_server, FoundKey};
use crate::report::archive::read::request::Bioseq;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::seqalign_read::{iter_set, ReadAlign};
use crate::report::tabular::{TabularField, TabularSpec};
use crate::report::tabular_seqalign::{query_coverage_catches, reads_letters, row_scores};
use crate::seqid::defline_set::{compare, match_keys_hashed, ordered_key, Sic};
use crate::seqid::id_scope::Finds;
use crate::seqid::mask_handle::UnpackedAccessions;
use crate::seqid::relation::{weak_match_holds_with, AddedHandles, NameBlockers, RecordPlaces};
use crate::seqid::ParsedSeqId;

/// Whether a Seq-id can match two of the `-subject` Bioseqs `subjects` that are not equal: two of
/// them share a key of `CSeq_id::Match` (an accession, a name, a number), one holds a name
/// alone, which an accession matches too, or one of the ids `asked` that the object looks up has an
/// accession and a name, each of which can match another Bioseq. Elsewhere each lookup finds the one
/// Bioseq that it can match, whatever was found before.
pub(super) fn ids_meet<'i>(
    subjects: &[Bioseq<'_>],
    mut asked: impl Iterator<Item = &'i ParsedSeqId>,
) -> bool {
    if subjects.len() < 2 {
        return false;
    }
    let mut named = false;
    let mut held: FxHashMap<u64, usize> = FxHashMap::default();
    for (at, bioseq) in subjects.iter().enumerate() {
        for id in bioseq.ids() {
            if let Some(text) = id.textseq().filter(|text| text.name.is_some()) {
                named = true;
                if text.accession.is_none() {
                    return true;
                }
            }
            let mut meets = false;
            match_keys_hashed::<FxHasher>(id, |key| {
                let first = *held.entry(key).or_insert(at);
                meets |= subjects[first].value().value != bioseq.value().value;
            });
            if meets {
                return true;
            }
        }
    }
    named
        && asked.any(|id| {
            id.textseq()
                .is_some_and(|text| text.accession.is_some() && text.name.is_some())
        })
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3552-3572
/// Whether two of the Bioseqs `bioseqs` hold one PDB chain, one of them with a release date:
/// NCBI's match of two PDB ids leaves the date out, so its scope can give either.
pub(super) fn dates_mix<'r>(bioseqs: impl Iterator<Item = Bioseq<'r>> + Clone) -> bool {
    let chains = || {
        let ids = (bioseqs.clone().enumerate())
            .flat_map(|(at, bioseq)| bioseq.ids().map(move |id| (at, id)));
        ids.filter(|(_, id)| matches!(id, ParsedSeqId::Pdb(_)))
    };
    let dated = |id: &ParsedSeqId| matches!(id, ParsedSeqId::Pdb(pdb) if pdb.rel.is_some());
    chains()
        .filter(|(_, id)| dated(id))
        .any(|(with, id)| chains().any(|(at, other)| at != with && compare(id, other) == Sic::Yes))
}

/// What LOSAT knows of the order of NCBI's lookups of an object ([`LookupPlan`]).
pub(super) enum LookupOrder<'p, 'a> {
    /// Each lookup finds the same in any order ([`ids_meet`]).
    Any,
    /// The order decides, and is this.
    Of(LookupPlan<'p, 'a>),
    /// The order decides, and LOSAT does not follow it: each lookup is made as if it were the first
    /// ([`dates_mix`]).
    Unknown,
}

/// The lookups of an object's report in NCBI's order ([`SubjectScope::replay`]).
pub(super) struct LookupPlan<'p, 'a> {
    /// The subject ids of every Seq-align that the prefetch read, in order; `None` where no
    /// prefetch runs or one of NCBI's exceptions ended its reads.
    pub(super) prefetched: Option<Vec<&'a ParsedSeqId>>,
    /// The Seq-ids of the query locations, one per result set (none for query Bioseqs).
    pub(super) locations: Vec<&'a ParsedSeqId>,
    pub(super) sets: &'p [std::ops::Range<usize>],
    pub(super) alignments: &'p [V<'a>],
    /// The number of subjects whose Seq-aligns the rows reach (`PruneSeqalign`).
    pub(super) cut: u32,
    pub(super) rows: RowLookups<'p>,
    /// The best ids of the `-subject` Bioseqs that the header of each result set names, in order
    /// (`BL2SEQ_LEGACY`, `x_CreateSubjectBioseq`).
    pub(super) headers: Vec<&'a ParsedSeqId>,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:749-1096
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:86-130
/// The Seq-ids that each tabular row looks up in NCBI's scope, in `CBlastTabularInfo::SetFields`'
/// order ([`Self::walk`]).
#[derive(Clone, Copy)]
pub(super) struct RowLookups<'s> {
    pub(super) spec: &'s TabularSpec,
    /// BLASTN's rows count their identities without the letters (`SetNoFetch`).
    pub(super) blastn: bool,
    /// The rows of an ungapped search are the segments of its Seq-aligns
    /// (`PrepareBlastUngappedSeqalign`).
    pub(super) ungapped: bool,
}

impl RowLookups<'_> {
    /// The lookups of the row of `align`, each made by `look` of its Seq-id, which returns whether
    /// it found a Bioseq: the query block's, the subject block's (a block whose lookup finds no
    /// Bioseq, or whose query coverage throws, ends the row after both), the letters' of both rows
    /// (`CAlnVec`), then the frames' of a Std-seg. `false` where a read of the row throws, at which
    /// the object ends.
    fn walk(self, align: &ReadAlign<'_>, mut look: impl FnMut(&ParsedSeqId) -> bool) -> bool {
        let spec = self.spec;
        let Ok(scores) = row_scores(align, spec) else {
            return false;
        };
        let mut found = true;
        for (row, block) in [(0, spec.reads_query()), (1, spec.reads_subject_bioseq())] {
            if block {
                let Ok(id) = align.seq_id(row) else {
                    return false;
                };
                found &= look(id) && (row == 1 || !query_coverage_catches(align));
            }
        }
        if !found || !spec.opens_counts(&scores.identities()) {
            return true;
        }
        let letters = reads_letters(spec, self.blastn);
        let frame =
            |field| align.variant() == "std" && spec.has_any(&[field, TabularField::Frames]);
        let reads = [
            (0, letters),
            (1, letters),
            (0, frame(TabularField::QueryFrame)),
            (1, frame(TabularField::SubjectFrame)),
        ];
        for (at, (row, reads)) in reads.into_iter().enumerate() {
            if reads {
                let Ok(id) = align.seq_id(row) else {
                    return false;
                };
                // `CAlnVec::GetBioseqHandle` throws where it finds no Bioseq.
                if !look(id) && at < 2 {
                    return false;
                }
            }
        }
        true
    }
}

/// What a lookup of [`SubjectScope`] reads besides its state.
pub(super) struct Request<'h, 'r> {
    pub(super) subjects: &'h [Bioseq<'r>],
    /// Whether a query Bioseq, which NCBI's scope asks for first, answers a Seq-id at the handles'
    /// unpacked accessions of the lookup.
    pub(super) queries_answer: &'h dyn Fn(&ParsedSeqId, NameBlockers<'_>) -> bool,
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1857-1880, 2117-2157, 2195-2229
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-939
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1390-1471
/// The `-subject` Bioseqs of an archive object as NCBI's scope holds them while it makes the
/// object's lookups. Line RG-F3 item WKF-L3.
pub(super) struct SubjectScope {
    /// Every `-subject` Bioseq of each handle, in the order added.
    handles: AddedHandles,
    /// Of the archive's first object, whose records and Bioseqs lie in memory in the order made.
    places: Option<RecordPlaces>,
    /// Of a later object, whose copies of the Bioseqs NCBI adds in the order of their addresses:
    /// the handles that Bioseqs which are not equal hold, with those Bioseqs.
    tied: FxHashMap<FoundKey, Vec<usize>>,
    /// The Bioseqs that a lookup found.
    found: Vec<bool>,
    /// What each handle is bound to: the `-subject` Bioseq found first for it, or several
    /// (`Finds::Several`: NCBI's pick follows memory addresses), or `None`, a query Bioseq.
    bound: FxHashMap<FoundKey, Option<Finds>>,
    /// The unpacked accessions of the handles made so far, where a Bioseq holds a name alone.
    unpacked: Option<UnpackedAccessions>,
}

impl SubjectScope {
    /// The scope before any lookup; `places` of the records of the request's query and `-subject`
    /// Bioseqs in the archive's first object, `unpacked` the handles' unpacked accessions at the
    /// start.
    pub(super) fn new(
        subjects: &[Bioseq<'_>],
        places: Option<RecordPlaces>,
        unpacked: Option<UnpackedAccessions>,
    ) -> Self {
        let mut tied: FxHashMap<FoundKey, Vec<usize>> = FxHashMap::default();
        if places.is_none() {
            for (at, bioseq) in subjects.iter().enumerate() {
                for key in bioseq.ids().filter_map(FoundKey::of) {
                    let holders = tied.entry(key).or_default();
                    let value = |at: usize| subjects[at].value().value;
                    if holders.iter().all(|&held| value(held) != value(at)) {
                        holders.push(at);
                    }
                }
            }
            tied.retain(|_, holders| holders.len() > 1);
        }
        let ids = (subjects.iter().enumerate())
            .flat_map(|(at, bioseq)| bioseq.ids().map(move |id| (at, id)));
        SubjectScope {
            handles: AddedHandles::of_every_holder(ids),
            places,
            tied,
            found: vec![false; subjects.len()],
            bound: FxHashMap::default(),
            unpacked,
        }
    }

    fn blockers(&self) -> NameBlockers<'_> {
        (self.unpacked.as_ref()).map_or(NameBlockers::Unknown, |held| {
            NameBlockers::Known(held, held.now())
        })
    }

    /// What `id` finds among the Bioseqs found before (`before`), or among all.
    fn finds_in(&self, subjects: &[Bioseq<'_>], id: &ParsedSeqId, before: bool) -> Option<Finds> {
        let ids_of = |at: usize| {
            (!before || self.found[at])
                .then(|| subjects[at].ids())
                .into_iter()
                .flatten()
        };
        let found = (self.handles).finds(id, self.blockers(), self.places.as_ref(), ids_of)?;
        let several = matches!(found, Finds::One(at) if self.tied_with(subjects[at], id, before));
        Some(if several { Finds::Several } else { found })
    }

    /// Whether a Bioseq not equal to `bioseq`, which `id` finds, holds the id of it that `id`
    /// matches, among those found before (`before`) or among all: NCBI then takes one of them by
    /// memory addresses.
    fn tied_with(&self, bioseq: Bioseq<'_>, id: &ParsedSeqId, before: bool) -> bool {
        if self.tied.is_empty() {
            return false;
        }
        let key = FoundKey::of(id);
        let matches = |held: &ParsedSeqId, held_key: &FoundKey| {
            key.as_ref() == Some(held_key)
                || compare(id, held) == Sic::Yes
                || weak_match_holds_with(id, held, self.blockers())
        };
        bioseq.ids().any(|held| {
            FoundKey::of(held).is_some_and(|held_key| {
                let holders = self.tied.get(&held_key).into_iter().flatten();
                holders.filter(|&&at| !before || self.found[at]).count() > 1
                    && matches(held, &held_key)
            })
        })
    }

    /// The `-subject` Bioseq or Bioseqs that NCBI's scope finds for `id` now, which no query Bioseq
    /// answers: what its handle is bound to, else among the Bioseqs found before, else among all.
    pub(super) fn finds(&self, subjects: &[Bioseq<'_>], id: &ParsedSeqId) -> Option<Finds> {
        if let Some(bound) = FoundKey::of(id).and_then(|key| self.bound.get(&key)) {
            return *bound;
        }
        (self.finds_in(subjects, id, true)).or_else(|| self.finds_in(subjects, id, false))
    }

    /// Makes the lookup of `id`, whose handle it binds; whether a Bioseq was found. `bulk`: the
    /// prefetch's (`GetBioseqHandles`), which asks the data source alone.
    fn look(&mut self, request: &Request<'_, '_>, id: &ParsedSeqId, bulk: bool) -> bool {
        let key = FoundKey::of(id);
        if key.as_ref().is_some_and(|key| self.bound.contains_key(key)) {
            return true;
        }
        if let Some(unpacked) = &mut self.unpacked {
            unpacked.add_ids([id]);
        }
        let found = if (request.queries_answer)(id, self.blockers()) {
            None
        } else {
            let subjects = request.subjects;
            let before = (!bulk).then(|| self.finds_in(subjects, id, true)).flatten();
            let Some(found) = before.or_else(|| self.finds_in(subjects, id, false)) else {
                return false;
            };
            if let Finds::One(at) = found {
                self.found[at] = true;
            }
            Some(found)
        };
        if let Some(key) = key {
            self.bound.insert(key, found);
        }
        true
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:659-698, 714-788
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:750-767, 811-812
    /// Makes the lookups of `plan` in NCBI's order: the prefetch's, of the first subject id of each
    /// family that `CSeq_id::CompareOrdered` takes as one; then for each result set its query
    /// location's, its header's subject's and those of its rows, up to a read that throws. Returns
    /// what each location found; `None` where NCBI's servers answer one of the prefetch's ids.
    pub(super) fn replay(
        &mut self,
        request: &Request<'_, '_>,
        plan: &LookupPlan<'_, '_>,
    ) -> Option<Vec<Option<Finds>>> {
        if let Some(ids) = &plan.prefetched {
            let mut families = FxHashSet::default();
            let firsts: Vec<&ParsedSeqId> = (ids.iter().copied())
                .filter(|id| families.insert(ordered_key(id)))
                .collect();
            if let Some(unpacked) = &mut self.unpacked {
                unpacked.add_ids(firsts.iter().copied());
            }
            for id in firsts {
                if !self.look(request, id, true) && !asks_no_server(id) {
                    return None;
                }
            }
        }
        let mut located = Vec::with_capacity(plan.locations.len());
        let mut ended = false;
        for at in 0..plan.locations.len().max(plan.sets.len()) {
            if let Some(id) = plan.locations.get(at) {
                self.look(request, id, false);
                located.push(self.finds(request.subjects, id));
            }
            if let Some(id) = plan.headers.get(at) {
                self.look(request, id, false);
            }
            let Some(set) = plan.sets.get(at).filter(|_| !ended) else {
                continue;
            };
            let set = &plan.alignments[set.clone()];
            ended =
                super::archive::prune_seqalign_len(set, plan.cut, |_, _| {}).map_or(true, |kept| {
                    !iter_set(&set[..kept], plan.rows.ungapped)
                        .all(|align| (plan.rows).walk(&align, |id| self.look(request, id, false)))
                });
        }
        Some(located)
    }
}

#[cfg(test)]
#[path = "subject_scope_tests.rs"]
mod subject_scope_tests;
