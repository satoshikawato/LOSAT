//! The order of NCBI's lookups where it decides which `-subject` sequence a Seq-id names.
//!
//! NCBI's scope of an archive object keeps, for each Seq-id handle that it resolved, the Bioseq
//! found (`CScope_Impl::x_FindBioseqInfo`), and a handle not resolved before takes a match among
//! the Bioseqs found so far before it asks the data source of all of them
//! (`CDataSource_ScopeInfo::x_GetSeqMatch`). So where two `-subject` Bioseqs hold one Seq-id, or
//! ids that one Seq-id matches, the Bioseq that a lookup finds depends on the lookups before it.
//! [`SubjectScope`] makes them in NCBI's order for such an object; the lookups of any other object
//! find one Bioseq in any order ([`ids_meet`]).

use std::cell::{OnceCell, RefCell};

use rustc_hash::{FxHashMap, FxHashSet, FxHasher};

use super::tabular::{asks_no_server, take_asked_ids, write_found_key, FoundKey};
use crate::report::archive::read::request::Bioseq;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::seqalign_read::{iter_set, ReadAlign};
use crate::report::tabular::{TabularField, TabularSpec};
use crate::report::tabular_seqalign::{query_coverage_catches, reads_letters, row_scores};
use crate::seqid::defline_set::{compare, match_keys_hashed, Sic};
use crate::seqid::id_scope::Finds;
use crate::seqid::mask_handle::{pdb_normalized, UnpackedAccessions};
use crate::seqid::model::PdbSeqId;
use crate::seqid::relation::{
    weak_match_holds_with, AddedHandles, NameBlockers, RecordPlaces, ScopeIndex,
};
use crate::seqid::ParsedSeqId;

/// The `-subject` Bioseqs of `subjects` that a Seq-id can match with another one that is not
/// equal, `None` where no id can match two: ids of two of them share an accession, a number or a
/// PDB chain; or one holds a name alone, which an accession matches too; or two share the name of
/// two accessions, as a UniProt sequence and its isoform do, and the object asks for an id that is
/// a name alone (`names_asked`). Where a name decides, all of them. Any other lookup finds the one
/// Bioseq that it can match, whatever was found before. `index` is the report's index of these
/// Bioseqs, which knows the few that have a key alike.
pub(super) fn ids_meet(
    subjects: &[Bioseq<'_>],
    index: &ScopeIndex,
    names_asked: impl Fn() -> bool,
) -> Option<Vec<usize>> {
    let meeting = |pairs: &mut dyn Iterator<Item = (usize, usize)>| {
        let mut met = Vec::new();
        let mut names = index.names_of_several_releases();
        for (one, other) in pairs {
            let (at, one, other) = ([one, other], subjects[one], subjects[other]);
            match shared(one, other) {
                Some(Shared::Id) if one.value().value != other.value().value => met.extend(at),
                Some(Shared::Name) => names = true,
                _ => {}
            }
        }
        let all = index.holds_name_alone()
            || (index.holds_dated_pdb() && dates_mix(subjects.iter().copied()))
            || (names && names_asked() && names_repeat(subjects));
        if all {
            return (0..subjects.len()).collect();
        }
        met.sort_unstable();
        met.dedup();
        met
    };
    let ids =
        (subjects.iter().enumerate()).flat_map(|(at, bioseq)| bioseq.ids().map(move |id| (at, id)));
    let met = meeting(&mut index.key_sharers(ids).into_iter());
    let every = || {
        let all = 0..subjects.len();
        meeting(&mut all.flat_map(|other| (0..other).map(move |one| (one, other))))
    };
    debug_assert!(
        subjects.len() > 100 || {
            let every = every();
            // Of Bioseqs that are equal, the first stands for the others.
            let value = |at: usize| subjects[at].value().value;
            (every.iter()).all(|&at| met.iter().any(|&held| value(held) == value(at)))
        }
    );
    (!met.is_empty() && subjects.len() > 1).then_some(met)
}

/// Whether two of the Bioseqs `subjects` have ids of one name, of whatever kinds.
fn names_repeat(subjects: &[Bioseq<'_>]) -> bool {
    let mut held: FxHashMap<Vec<u8>, usize> = FxHashMap::default();
    subjects.iter().enumerate().any(|(at, bioseq)| {
        let mut names = (bioseq.ids()).filter_map(|id| id.textseq()?.name.as_ref());
        names.any(|name| *held.entry(name.to_ascii_uppercase()).or_insert(at) != at)
    })
}

/// What the ids of two Bioseqs have alike.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Shared {
    /// The name of two ids with different accessions, which match an id of that name alone each.
    Name,
    /// What one id with an accession, a number or a tag matches in both.
    Id,
}

/// What the ids of the Bioseqs `one` and `other` have alike, by the keys of `CSeq_id::Match`.
fn shared(one: Bioseq<'_>, other: Bioseq<'_>) -> Option<Shared> {
    let same = |a: &Option<Vec<u8>>, b: &Option<Vec<u8>>| match (a, b) {
        (Some(a), Some(b)) => a.eq_ignore_ascii_case(b),
        _ => false,
    };
    let of_ids = |a: &ParsedSeqId, b: &ParsedSeqId| match (a.textseq(), b.textseq()) {
        (Some(a), Some(b)) if same(&a.accession, &b.accession) => Some(Shared::Id),
        (Some(a), Some(b)) => same(&a.name, &b.name).then_some(Shared::Name),
        (None, None) => {
            let alike = match (a, b) {
                (ParsedSeqId::Pdb(a), ParsedSeqId::Pdb(b)) => pdb_tree_key(a) == pdb_tree_key(b),
                _ => {
                    let mut keys = Vec::new();
                    match_keys_hashed::<FxHasher>(a, |key| keys.push(key));
                    let mut alike = false;
                    match_keys_hashed::<FxHasher>(b, |key| alike |= keys.contains(&key));
                    alike
                }
            };
            alike.then_some(Shared::Id)
        }
        _ => None,
    };
    (one.ids())
        .flat_map(|a| other.ids().filter_map(move |b| of_ids(a, b)))
        .max()
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3466-3481, 3552-3572
/// The key under which NCBI's tree of PDB ids keeps the handle of `pdb` (`x_IdToStrKey`): its
/// molecule without case and its chain. The ids of one key match but for a release date.
fn pdb_tree_key(pdb: &PdbSeqId) -> Vec<u8> {
    let id = pdb_normalized(pdb).unwrap_or_else(|| pdb.clone());
    let chain = (id.chain_id).or_else(|| id.chain.map(|chain| vec![chain as u8]));
    [id.mol, chain.unwrap_or_default()].join(&b'_')
}

/// Whether `id` is a PDB id with a release date.
pub(super) fn dated_pdb(id: &ParsedSeqId) -> bool {
    matches!(id, ParsedSeqId::Pdb(pdb) if pdb.rel.is_some())
}

/// Whether two of the Bioseqs `bioseqs` hold one PDB chain, one of them with a release date that the
/// other's id does not have: NCBI's match of two PDB ids leaves the date out, so its scope can give
/// either (refused).
pub(super) fn dates_mix<'r>(bioseqs: impl Iterator<Item = Bioseq<'r>> + Clone) -> bool {
    let chains = || {
        let ids = (bioseqs.clone().enumerate())
            .flat_map(|(at, bioseq)| bioseq.ids().map(move |id| (at, id)));
        ids.filter_map(|(at, id)| match id {
            ParsedSeqId::Pdb(pdb) => Some((at, pdb)),
            _ => None,
        })
    };
    chains()
        .filter(|(_, pdb)| pdb.rel.is_some())
        .any(|(with, pdb)| {
            let key = pdb_tree_key(pdb);
            chains()
                .any(|(at, other)| at != with && other.rel != pdb.rel && pdb_tree_key(other) == key)
        })
}

/// The lookups of an object's report in NCBI's order ([`SubjectScope::replay`]).
pub(super) struct LookupPlan<'p, 'a> {
    /// The `-subject` Bioseqs that the order of the lookups can decide between ([`ids_meet`]).
    pub(super) members: Vec<usize>,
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
/// The reads of each tabular row by a Seq-id in NCBI's scope, in `CBlastTabularInfo::SetFields`'
/// order ([`Self::walk`]). The taxonomy, title and coverage fields read the Bioseqs of the query
/// and the subject block.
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
    /// The reads of the row of `align`, each made by `look` of its Seq-id, which returns whether
    /// it found a Bioseq: the query block's, the subject block's (a block whose lookup finds no
    /// Bioseq, or whose query coverage throws, ends the row after both), the lengths of `qlen` and
    /// `slen` without the block of their row, the letters' of both rows (`CAlnVec`), then the
    /// frames' of a Std-seg. `false` where a read of the row throws, at which the object ends.
    fn walk(self, align: &ReadAlign<'_>, mut look: impl FnMut(&ParsedSeqId, Read) -> bool) -> bool {
        let spec = self.spec;
        let mut found = true;
        for (row, block) in [(0, spec.reads_query()), (1, spec.reads_subject_bioseq())] {
            if block {
                let Ok(id) = align.seq_id(row) else {
                    return false;
                };
                found &= look(id, Read::Handle) && (row == 1 || !query_coverage_catches(align));
            }
        }
        if !found {
            return true;
        }
        let query_length = spec.has(TabularField::QueryLength) && !spec.reads_query();
        for (row, length) in [(0, query_length), (1, spec.light_length())] {
            if length {
                let Ok(id) = align.seq_id(row) else {
                    return false;
                };
                look(id, Read::Length(row));
            }
        }
        // Only `nident` alone asks the count of identities, and only it opens the block where NCBI
        // leaves it closed (`counted_again`). (A throw at the scores ends the object where the row
        // is made.) Whether the subject's id finds a query, whose letters `nident` alone does not
        // count, is known only after its lookup below, which comes last for that field list.
        let mut counted_again = false;
        if !spec.opens_counts(&0) {
            let opens = spec.shows_counts()
                && row_scores(align, spec).is_ok_and(|row| {
                    counted_again = row.identities() == 0;
                    row.opens_block(align, spec, self.blastn, false)
                });
            if !opens {
                return true;
            }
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
                // `CAlnVec::GetBioseqHandle` throws where it finds no Bioseq; a row that NCBI does
                // not read keeps the Seq-align's count (`tabular_seqalign::row_plan`).
                if !look(id, Read::Handle) && at < 2 {
                    return counted_again;
                }
            }
        }
        true
    }
}

/// How NCBI asks its scope for a Seq-id that the scope has not resolved.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Read {
    /// The prefetch (`GetBioseqHandles`): among all Bioseqs.
    Prefetch,
    /// `GetBioseqHandle`: among the Bioseqs found before, then among all.
    Handle,
    /// `GetSequenceLength` by the Seq-id of a row (0 the query's, 1 the subject's): among all
    /// Bioseqs, and the scope does not keep what it finds.
    Length(usize),
}

/// What a lookup of [`SubjectScope`] reads besides its state.
pub(super) struct Request<'h, 'r> {
    pub(super) subjects: &'h [Bioseq<'r>],
    /// Whether a query Bioseq, which NCBI's scope asks for first, answers a Seq-id at the handles'
    /// unpacked accessions of the lookup.
    pub(super) queries_answer: &'h dyn Fn(&ParsedSeqId, NameBlockers<'_>) -> bool,
    /// What a Seq-id which no member of the scope answers finds among the other `-subject` Bioseqs
    /// ([`LookupPlan::members`]).
    pub(super) others_answer: &'h dyn Fn(&ParsedSeqId, NameBlockers<'_>) -> Option<Finds>,
}

/// The two ids of bound handles that lookups asked last, with what they are bound to: the rows of a
/// query and a hit ask the same two.
#[derive(Default)]
struct Recent {
    held: [Option<(ParsedSeqId, Option<Finds>)>; 2],
    /// The one asked last.
    last: usize,
    /// The key of the id asked.
    key: Vec<u8>,
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1857-1880, 2117-2157, 2195-2229
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-939
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1390-1471
/// The `-subject` Bioseqs of an archive object as NCBI's scope holds them while it makes the
/// object's lookups. Line RG-F3 item WKF-L3.
pub(super) struct SubjectScope {
    /// Every Bioseq of the scope of each handle, in the order added.
    handles: AddedHandles,
    /// The Bioseqs of the scope, but for one equal to an earlier one.
    members: Vec<usize>,
    /// Of the archive's first object, whose records and Bioseqs lie in memory in the order made:
    /// the places of the `-subject` Bioseqs' records, made by the first lookup that asks them.
    places: Option<OnceCell<RecordPlaces>>,
    /// Whether the queries of the archive's object are locations.
    located: bool,
    /// Of a later object, whose copies of the Bioseqs NCBI adds in the order of their addresses:
    /// the handles that Bioseqs which are not equal hold, with those Bioseqs.
    tied: FxHashMap<FoundKey, Vec<usize>>,
    /// The Bioseqs that a lookup found.
    found: Vec<bool>,
    /// The Bioseqs of which one lookup or more found one by a pick that follows memory addresses.
    may_be_found: Vec<usize>,
    /// What each handle is bound to: the `-subject` Bioseq found first for it, or several
    /// (`Finds::Several`: NCBI's pick follows memory addresses), or `None`, a query Bioseq.
    bound: FxHashMap<FoundKey, Option<Finds>>,
    /// The bound handles asked last ([`Self::bound_to`]).
    recent: RefCell<Recent>,
    /// The unpacked accessions of the handles made so far, where a Bioseq holds a name alone.
    unpacked: Option<UnpackedAccessions>,
    /// Of each row read, in order: the `-subject` Bioseqs whose lengths `qlen` and `slen` read by
    /// the Seq-ids (`Read::Length`), `None` where they do not or a query Bioseq answers.
    lengths: Vec<[Option<Finds>; 2]>,
    /// Whether the report may show which of several Bioseqs a lookup found; cleared by a
    /// [`Self::replay`] in which no row and no header found several (a query location that does is
    /// refused).
    pick_shows: bool,
    /// Whether the prefetch of a [`Self::replay`] bound every subject id that it read to one
    /// `-subject` Bioseq or to the queries', which answer it.
    prefetch_bound: bool,
}

impl SubjectScope {
    /// The scope of the Bioseqs `members` of `subjects` ([`LookupPlan::members`]) before any
    /// lookup, in the archive's `first` object or a later one; `unpacked` the handles' unpacked
    /// accessions at the start.
    pub(super) fn new(
        subjects: &[Bioseq<'_>],
        mut members: Vec<usize>,
        first: bool,
        unpacked: Option<UnpackedAccessions>,
    ) -> Self {
        // The Bioseqs of each handle; one equal to an earlier one is that one, as in `scope_index`.
        let mut tied: FxHashMap<FoundKey, Vec<usize>> = FxHashMap::default();
        let value = |at: usize| subjects[at].value().value;
        members.retain(|&at| {
            let keys: Vec<FoundKey> = subjects[at].ids().filter_map(FoundKey::of).collect();
            let mut earlier = keys.iter().filter_map(|key| tied.get(key)).flatten();
            if earlier.any(|&held| value(held) == value(at)) {
                return false;
            }
            for key in keys {
                let holders = tied.entry(key).or_default();
                if holders.last() != Some(&at) {
                    holders.push(at);
                }
            }
            true
        });
        tied.retain(|_, holders| !first && holders.len() > 1);
        let ids = (members.iter()).flat_map(|&at| subjects[at].ids().map(move |id| (at, id)));
        SubjectScope {
            handles: AddedHandles::of_every_holder(ids),
            members,
            places: first.then(OnceCell::new),
            located: false,
            tied,
            found: vec![false; subjects.len()],
            may_be_found: Vec::new(),
            bound: FxHashMap::default(),
            recent: RefCell::default(),
            unpacked,
            lengths: Vec::new(),
            pick_shows: true,
            prefetch_bound: false,
        }
    }

    /// What the handle of `id` is bound to (`None`: not bound).
    fn bound_to(&self, id: &ParsedSeqId) -> Option<Option<Finds>> {
        let recent = &mut *self.recent.borrow_mut();
        let asked =
            |held: &Option<(ParsedSeqId, _)>| held.as_ref().is_some_and(|(held, _)| held == id);
        if let Some(at) = recent.held.iter().position(asked) {
            recent.last = at;
            return recent.held[at].as_ref().map(|&(_, bound)| bound);
        }
        recent.key.clear();
        if !write_found_key(id, &mut recent.key) {
            return None;
        }
        let bound = *self.bound.get(recent.key.as_slice())?;
        recent.last = 1 - recent.last;
        recent.held[recent.last] = Some((id.clone(), bound));
        Some(bound)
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
        let finds = |places| self.handles.finds(id, self.blockers(), places, ids_of);
        let mut found = finds(None)?;
        if let (Finds::Several, Some(places)) = (found, &self.places) {
            // No query Bioseq's record is among those that `id` matches: that Bioseq would answer.
            let ids = subjects.iter().map(|bioseq| bioseq.ids());
            found = finds(Some(places.get_or_init(|| {
                RecordPlaces::of_request(std::iter::empty(), ids, self.located)
            })))?;
        }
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
        bioseq.ids().any(|held| {
            FoundKey::of(held).is_some_and(|key| {
                let holders = self.tied.get(&key).into_iter().flatten();
                holders.filter(|&&at| !before || self.found[at]).count() > 1
                    && self.matches(id, held)
            })
        })
    }

    /// Whether `id` finds a Bioseq by its id `held`.
    fn matches(&self, id: &ParsedSeqId, held: &ParsedSeqId) -> bool {
        FoundKey::of(id).is_some_and(|key| FoundKey::of(held) == Some(key))
            || compare(id, held) == Sic::Yes
            || weak_match_holds_with(id, held, self.blockers())
    }

    /// What a lookup of `id`, whose handle is not bound, finds: among the Bioseqs found before, else
    /// among all. Several where it changes with the Bioseqs that a pick by memory addresses may have
    /// found (`may_be_found`).
    fn finds_unbound(&self, subjects: &[Bioseq<'_>], id: &ParsedSeqId) -> Option<Finds> {
        let before = self.finds_in(subjects, id, true);
        let found = before.or_else(|| self.finds_in(subjects, id, false));
        let picks: Vec<usize> = (self.may_be_found.iter().copied())
            .filter(|&at| !self.found[at] && self.finds_one(subjects[at], id))
            .collect();
        let own = FoundKey::of(id);
        let holds = |&at: &usize| subjects[at].ids().any(|held| FoundKey::of(held) == own);
        let sure = match found {
            // The id's own handle comes before the handles that it matches.
            Some(Finds::One(at)) if before.is_some() => {
                own.is_some() && holds(&at) && !picks.iter().any(holds)
            }
            Some(Finds::One(at)) => picks.iter().all(|&pick| pick == at),
            _ => false,
        };
        if picks.is_empty() || sure {
            found
        } else {
            Some(Finds::Several)
        }
    }

    /// What `found`, the find of an id that finds none of the scope's Bioseqs, is of the others: the
    /// report's index takes some ids for one that are two handles (`app-number` and `number` of a
    /// patent), so it can give a Bioseq of the scope.
    pub(super) fn of_others(&self, found: Option<Finds>) -> Option<Finds> {
        found.filter(
            |found| !matches!(found, Finds::One(at) if self.members.binary_search(at).is_ok()),
        )
    }

    /// Whether `id` can find `bioseq`.
    fn finds_one(&self, bioseq: Bioseq<'_>, id: &ParsedSeqId) -> bool {
        bioseq.ids().any(|held| self.matches(id, held))
    }

    /// The `-subject` Bioseq or Bioseqs that NCBI's scope finds for `id` now, which no query Bioseq
    /// answers: what its handle is bound to, else among the Bioseqs found before, else among all;
    /// `None` also where the Bioseq is none of the scope's (`Request::others_answer`). Of several,
    /// the first that `id` matches where the report does not show which.
    pub(super) fn finds(&self, subjects: &[Bioseq<'_>], id: &ParsedSeqId) -> Option<Finds> {
        let found = match self.bound_to(id) {
            Some(bound) => bound,
            None => self.finds_unbound(subjects, id),
        }?;
        if self.pick_shows || matches!(found, Finds::One(_)) {
            return Some(found);
        }
        let holder = (self.members.iter()).find(|&&at| self.finds_one(subjects[at], id));
        Some(holder.map_or(found, |&at| Finds::One(at)))
    }

    /// Whether every subject id that the prefetch read finds a Bioseq, and none finds several
    /// `-subject` ones.
    pub(super) fn prefetch_bound(&self) -> bool {
        self.prefetch_bound
    }

    /// The Bioseqs whose lengths each row reads ([`Self::lengths`]).
    pub(super) fn lengths(&self) -> &[[Option<Finds>; 2]] {
        &self.lengths
    }

    /// Makes the lookup of `id` for `read`, which binds its handle but for a length. What it
    /// found (`None`: a query Bioseq); `None` where it found no Bioseq.
    fn look(
        &mut self,
        request: &Request<'_, '_>,
        id: &ParsedSeqId,
        read: Read,
    ) -> Option<Option<Finds>> {
        if let Some(bound) = self.bound_to(id) {
            return Some(bound);
        }
        // A length's handle is gone after its read, as the scope keeps none of it.
        let kept = !matches!(read, Read::Length(_));
        if let Some(unpacked) = self.unpacked.as_mut().filter(|_| kept) {
            unpacked.add_ids([id]);
        }
        let found = if (request.queries_answer)(id, self.blockers()) {
            None
        } else {
            Some(
                match read {
                    Read::Handle => self.finds_unbound(request.subjects, id),
                    Read::Prefetch | Read::Length(_) => self.finds_in(request.subjects, id, false),
                }
                .or_else(|| self.of_others((request.others_answer)(id, self.blockers())))?,
            )
        };
        if kept {
            match found {
                Some(Finds::One(at)) => self.found[at] = true,
                Some(Finds::Several) => {
                    let picks: Vec<usize> = (self.members.iter().copied())
                        .filter(|&at| self.finds_one(request.subjects[at], id))
                        .collect();
                    self.may_be_found.extend(picks);
                }
                None => {}
            }
            if let Some(key) = FoundKey::of(id) {
                self.bound.insert(key, found);
            }
        }
        Some(found)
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
        self.located = !plan.locations.is_empty();
        if let Some(ids) = &plan.prefetched {
            let mut firsts = ids.clone();
            take_asked_ids(&mut firsts);
            // Each id is then bound by the lookup of its family.
            let mut bound = std::iter::zip(ids, &firsts).all(|(id, first)| id == first);
            // One reference stands for each family.
            let mut families = FxHashSet::default();
            firsts.retain(|&id| families.insert(std::ptr::from_ref(id)));
            if let Some(unpacked) = &mut self.unpacked {
                unpacked.add_ids(firsts.iter().copied());
            }
            for id in firsts {
                let found = self.look(request, id, Read::Prefetch);
                if found.is_none() && !asks_no_server(id) {
                    return None;
                }
                bound &= found.is_some_and(|found| found != Some(Finds::Several))
                    && self.bound_to(id).is_some();
            }
            self.prefetch_bound = bound;
        }
        let sets = match self.prefetch_bound && self.rows_find_the_bound(request, plan) {
            true => &[],
            false => plan.sets,
        };
        let mut located = Vec::with_capacity(plan.locations.len());
        let mut ended = false;
        let several = |found| found == Some(Some(Finds::Several));
        let mut pick_shows = false;
        for at in 0..plan.locations.len().max(plan.headers.len()).max(sets.len()) {
            if let Some(id) = plan.locations.get(at) {
                located.push(self.look(request, id, Read::Handle).flatten());
            }
            if let Some(id) = plan.headers.get(at) {
                pick_shows |= several(self.look(request, id, Read::Handle));
            }
            let Some(set) = sets.get(at).filter(|_| !ended) else {
                continue;
            };
            let set = &plan.alignments[set.clone()];
            let mut row = |align: ReadAlign<'_>| {
                let mut lengths = [None; 2];
                let reads_on = plan.rows.walk(&align, |id, read| {
                    let found = self.look(request, id, read);
                    match read {
                        Read::Length(row) => lengths[row] = found.flatten(),
                        _ => pick_shows |= several(found),
                    }
                    found.is_some()
                });
                self.lengths.push(lengths);
                reads_on
            };
            ended = super::archive::prune_seqalign_len(set, plan.cut, |_, _| {})
                .map_or(true, |kept| {
                    !iter_set(&set[..kept], plan.rows.ungapped).all(&mut row)
                });
        }
        self.pick_shows = pick_shows;
        Some(located)
    }

    /// Whether no row's lookup can bind a `-subject` Bioseq or find several, where the prefetch
    /// bound every subject id to one: the query ids of the rows find query Bioseqs, and no new
    /// handle changes a match (`unpacked`). The rows then read their own Bioseqs' lengths.
    fn rows_find_the_bound(&self, request: &Request<'_, '_>, plan: &LookupPlan<'_, '_>) -> bool {
        // The pieces of an ungapped search's rows have ids of their own.
        if self.unpacked.is_some() || !plan.locations.is_empty() || plan.rows.ungapped {
            return false;
        }
        plan.sets.iter().all(|set| {
            let mut query = None;
            iter_set(&plan.alignments[set.clone()], false).all(|align| {
                align.seq_id(0).is_ok_and(|id| {
                    query == Some(id) || {
                        query = Some(id);
                        (request.queries_answer)(id, self.blockers())
                    }
                })
            })
        })
    }
}

#[cfg(test)]
#[path = "subject_scope_tests.rs"]
mod subject_scope_tests;
