//! The order of NCBI's lookups where it decides which `-subject` sequence a Seq-id names.
//!
//! NCBI's scope of an archive object keeps, for each Seq-id handle that it resolved, the Bioseq
//! found (`CScope_Impl::x_FindBioseqInfo`), and a handle not resolved before takes a match among
//! the Bioseqs found so far before it asks the data source of all of them
//! (`CDataSource_ScopeInfo::x_GetSeqMatch`). So where two `-subject` Bioseqs hold one Seq-id, or
//! ids that one Seq-id matches, the Bioseq that a lookup finds depends on the lookups before it.
//! [`SubjectScope`] makes them in NCBI's order for such an object; the lookups of any other object
//! find one Bioseq in any order ([`ids_meet`]).

use std::borrow::Cow;
use std::cell::{OnceCell, RefCell};
use std::hash::{Hash, Hasher};

use rustc_hash::{FxHashMap, FxHashSet, FxHasher};

use super::pairwise::ReportOrder;
use super::tabular::{asks_no_server, take_asked_ids, write_found_key, DeflinesField, FoundKey};
use crate::report::archive::read::request::Bioseq;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::seqalign::Strand;
use crate::report::serial::seqalign_read::{iter_set, ListReads, ReadAlign};
use crate::report::tabular::{TabularField, TabularSpec};
use crate::report::tabular_seqalign::{query_coverage_catches, reads_letters, row_scores};
use crate::seqid::defline_set::{compare, match_keys_hashed, Sic};
use crate::seqid::id_scope::Finds;
use crate::seqid::mask_handle::{
    accession_packs, handle_tree, mask_info_key, pdb_stored, pdb_str_key, textseq_packs,
    UnpackedAccessions,
};
use crate::seqid::model::PdbSeqId;
use crate::seqid::relation::{
    weak_match_holds_with, AddedHandles, NameBlockers, RecordPlaces, ScopeIndex,
};
use crate::seqid::ParsedSeqId;
use crate::writedb::asn_defline::TitleAsks;

/// The `-subject` Bioseqs of `subjects` that a Seq-id can match with another one that is not
/// equal, `None` where no id can match two: ids of two of them share an accession, a number or a
/// PDB chain; or one holds a name alone, which an accession matches too; or two share the name of
/// two accessions, as a UniProt sequence and its isoform do, and the object asks for an id that is
/// a name alone (`names_asked`). All of them where one holds a name alone, or where the names' keys
/// do not tell (`ScopeIndex::names_of_several_releases`). Any other lookup finds the one Bioseq
/// that it can match, whatever was found before. `index` is the report's index of these Bioseqs,
/// which knows the few that have a key alike: each with the first that has it, so that two others
/// of a key are both here by their pairs with that one. `reaches`: whether a lookup of the object
/// can find a Bioseq ([`reached_subjects`]), and so those that share an id with it.
pub(super) fn ids_meet(
    subjects: &[Bioseq<'_>],
    index: &ScopeIndex,
    names_asked: impl Fn() -> bool,
    reaches: impl Fn(usize) -> bool,
) -> Option<Vec<usize>> {
    let meeting = |pairs: &mut dyn Iterator<Item = (usize, usize)>| {
        let (mut met, mut named) = (Vec::new(), Vec::new());
        for (one, other) in pairs.filter(|&(one, _)| reaches(one)) {
            let (at, one, other) = ([one, other], subjects[one], subjects[other]);
            match shared(one, other) {
                Some(Shared::Id) if one.value().value != other.value().value => met.extend(at),
                Some(Shared::Name) => named.extend(at),
                _ => {}
            }
        }
        let all = index.holds_name_alone()
            || (index.pdb_kinds() & 2 != 0
                && pdb_keys_mix(subjects.iter().copied(), std::iter::empty()))
            || (index.names_of_several_releases() && names_asked() && names_repeat(subjects));
        if all {
            return (0..subjects.len()).collect();
        }
        if !named.is_empty() && names_asked() {
            met.extend(named);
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

/// The `-subject` Bioseqs of an object of `-outfmt 0` to `4` whose title can bind a Seq-id that a
/// query Bioseq which is not equal answers ([`SubjectScope::title`]), or `Some` of none where only
/// the title of a query Bioseq can bind an id of another one; `None` where no title decides a
/// lookup. `description`: whether the report makes the titles of its description lines alone.
/// `index` is the report's index of the `-subject` Bioseqs `subjects`: few of them have an id of a
/// query's keys, and only of those is it asked what their titles read.
pub(super) fn titles_meet(
    queries: &[Bioseq<'_>],
    (subjects, index): (&[Bioseq<'_>], &ScopeIndex),
    description: bool,
) -> Option<Vec<usize>> {
    let mut near = (index.sharers(queries.iter().flat_map(|query| query.ids())))
        .unwrap_or_else(|| (0..subjects.len()).collect());
    if queries.len() < 2 && near.is_empty() {
        return None;
    }
    // The first query of each key, and whether one that is not equal to it has the key too.
    let mut holders: FxHashMap<u64, (usize, bool)> = FxHashMap::default();
    let query_value = |at: usize| queries[at].value().value;
    let mut several = false;
    for (at, query) in queries.iter().enumerate() {
        for id in query.ids() {
            meeting_keys(id, |key| {
                let (first, other) = holders.entry(key).or_insert((at, false));
                *other = *other || query_value(*first) != query_value(at);
                several |= *other;
            });
        }
    }
    // Whether the title of `bioseq` can bind an id that a query not equal to it answers.
    let binds = |bioseq: Bioseq<'_>| {
        let mut meets = false;
        for id in bioseq.ids() {
            meeting_keys(id, |key| {
                meets = meets
                    || (holders.get(&key)).is_some_and(|&(first, other)| {
                        other || query_value(first) != bioseq.value().value
                    });
            });
        }
        meets && title_asks(bioseq, description) != TitleAsks::Nothing
    };
    near.retain(|&at| binds(subjects[at]));
    let meet = !near.is_empty() || (several && queries.iter().any(|&query| binds(query)));
    meet.then_some(near)
}

/// Which of the `-subject` Bioseqs the lookups of an object can find: those that the Seq-ids `asked`
/// or those of the queries `queries` can, and those that share an id with one of these, by whose
/// ids description lines look their titles up. `None` where the index does not tell
/// ([`ScopeIndex::sharers`]), or where one of these Bioseqs has definition lines, which hold ids of
/// their own.
pub(super) fn reached_subjects<'r>(
    queries: &[Bioseq<'r>],
    (subjects, index): (&[Bioseq<'r>], &ScopeIndex),
    asked: impl Iterator<Item = &'r ParsedSeqId>,
) -> Option<Vec<bool>> {
    let lined = |bioseq: Bioseq<'_>| own_lines(bioseq).is_some();
    if queries.iter().any(|&query| lined(query)) {
        return None;
    }
    let mut reached = vec![false; subjects.len()];
    // The rows of a query and a hit ask the same two.
    let mut previous: [Option<&ParsedSeqId>; 2] = [None; 2];
    let asked = asked.filter(|&id| {
        let again = previous.contains(&Some(id));
        previous = [previous[1], Some(id)];
        !again
    });
    let mut ids: Vec<&ParsedSeqId> = (queries.iter().flat_map(|query| query.ids()))
        .chain(asked)
        .collect();
    while !ids.is_empty() {
        let mut found = index.sharers(ids)?;
        found.retain(|&at| !std::mem::replace(&mut reached[at], true));
        if found.iter().any(|&at| lined(subjects[at])) {
            return None;
        }
        ids = (found.iter()).flat_map(|&at| subjects[at].ids()).collect();
    }
    Some(reached)
}

/// Calls `emit` with the keys of `id`: two ids of which one can find a Bioseq by the other have one
/// alike (ids that have one alike need not match).
fn meeting_keys(id: &ParsedSeqId, mut emit: impl FnMut(u64)) {
    let key = |kind: u8, value: Vec<u8>| {
        let mut hasher = FxHasher::default();
        (kind, value).hash(&mut hasher);
        hasher.finish()
    };
    match (id.textseq(), id) {
        (Some(text), _) => {
            let parts = [&text.accession, &text.name].into_iter().flatten();
            parts.for_each(|part| emit(key(0, part.to_ascii_uppercase())));
        }
        (None, ParsedSeqId::Pdb(pdb)) => emit(key(1, pdb_tree_key(pdb))),
        _ => match_keys_hashed::<FxHasher>(id, emit),
    }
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
/// The key under which NCBI's tree of PDB ids keeps the handle of `pdb`: its normalized molecule
/// and its chain. The ids of one key match, whatever else they hold, but for a release date.
fn pdb_tree_key(pdb: &PdbSeqId) -> Vec<u8> {
    pdb_str_key(&pdb_stored(pdb))
}

/// Whether two of the Bioseqs `bioseqs`, or one of them and an id of `asked` that none of them
/// holds, have PDB ids of one key of NCBI's tree that are not one id: with another release date, or
/// a `chain` beside another `chain-id`. NCBI's scope can then find either by one of them (refused).
pub(super) fn pdb_keys_mix<'r>(
    bioseqs: impl Iterator<Item = Bioseq<'r>>,
    asked: impl Iterator<Item = &'r ParsedSeqId>,
) -> bool {
    struct Held {
        first: usize,
        several: bool,
        ids: Vec<PdbSeqId>,
    }
    let of = |id: &ParsedSeqId| match id {
        ParsedSeqId::Pdb(pdb) => Some(PdbSeqId {
            rel: pdb.rel.clone(),
            ..pdb_stored(pdb)
        }),
        _ => None,
    };
    let mut held: FxHashMap<Vec<u8>, Held> = FxHashMap::default();
    for (at, bioseq) in bioseqs.enumerate() {
        for id in bioseq.ids().filter_map(of) {
            let of_key = held.entry(pdb_str_key(&id)).or_insert_with(|| Held {
                first: at,
                several: false,
                ids: Vec::new(),
            });
            of_key.several |= of_key.first != at;
            if !of_key.ids.contains(&id) {
                of_key.ids.push(id);
            }
        }
    }
    held.values().any(|held| held.several && held.ids.len() > 1)
        || (asked.filter_map(of)).any(|id| {
            let held = held.get(&pdb_str_key(&id));
            // A date finds its own alone.
            let finds = |held: &PdbSeqId| id.rel.is_none() || held.rel == id.rel;
            held.is_some_and(|held| !held.ids.contains(&id) && held.ids.iter().any(finds))
        })
}

/// The lookups of an object's report in NCBI's order ([`SubjectScope::replay`]).
pub(super) struct LookupPlan<'p, 'a> {
    /// The `-subject` Bioseqs that the order of the lookups can decide between ([`ids_meet`]), of
    /// those that they can find ([`reached_subjects`]).
    pub(super) members: Vec<usize>,
    /// The subject ids of every Seq-align that the prefetch read, in order; `None` where no
    /// prefetch runs or one of NCBI's exceptions ended its reads.
    pub(super) prefetched: Option<Vec<&'a ParsedSeqId>>,
    /// The Seq-ids of the query locations, one per result set (none for query Bioseqs).
    pub(super) locations: Vec<&'a ParsedSeqId>,
    /// The Seq-id of the result of each query Bioseq (`QueryEntry::result_id`), where the report
    /// makes titles.
    pub(super) blocks: Vec<&'a ParsedSeqId>,
    pub(super) sets: &'p [std::ops::Range<usize>],
    pub(super) alignments: &'p [V<'a>],
    /// The number of subjects whose Seq-aligns the rows reach (`PruneSeqalign`).
    pub(super) cut: u32,
    pub(super) rows: ScopeRows<'p>,
    /// The best ids of the `-subject` Bioseqs that the header of each result set names, in order
    /// (`BL2SEQ_LEGACY`, `x_CreateSubjectBioseq`).
    pub(super) headers: Vec<&'a ParsedSeqId>,
}

/// The lookups that a report makes of the Seq-aligns of each result set.
#[derive(Clone, Copy)]
pub(super) enum ScopeRows<'s> {
    /// The rows of the tabular formats.
    Fields(RowLookups<'s>),
    /// The description table and the alignments of `-outfmt 0` to `4`.
    Pairwise(PairwiseRows),
}

impl ScopeRows<'_> {
    pub(super) fn ungapped(self) -> bool {
        match self {
            ScopeRows::Fields(rows) => rows.ungapped,
            ScopeRows::Pairwise(rows) => rows.order.ungapped,
        }
    }
}

/// What decides the lookups of `-outfmt 0` to `4` ([`SubjectScope::pairwise_rows`]).
#[derive(Clone, Copy)]
pub(super) struct PairwiseRows {
    pub(super) order: ReportOrder,
    /// The hits of the description table (0 where it does not run) and of the alignments.
    pub(super) descriptions: usize,
    pub(super) alignments: usize,
    /// Whether each alignment has a heading with the subject's title (`-outfmt 0`).
    pub(super) headings: bool,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 459-498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4735-4793
/// The Seq-id by which the description line of a hit looks its title up (`sdl->id`), where the
/// hit's subject id found `bioseq`: the best id of the Bioseq, or of the one of its own definition
/// lines that the hit's first Seq-align chooses (`lines`: both, of a Bioseq that has some). `None`
/// where the lines or the Seq-align's list do not read, which the report refuses.
pub(super) fn line_id<'b>(
    bioseq: Bioseq<'b>,
    lines: Option<(DeflinesField<'b>, &ReadAlign<'_>)>,
) -> Option<Cow<'b, ParsedSeqId>> {
    use crate::report::use_this_seq::shows;
    if let Some((field, align)) = lines {
        let set = (field.and_then(crate::writedb::deflines::decode_request_deflines)).ok()?;
        if !set.deflines.is_empty() {
            let list = match align.gives_hsp_num() {
                true => align.use_this_seq(ListReads::Table).ok()?,
                false => Vec::new(),
            };
            let shown = if list.is_empty() {
                set.display_defline(align.seq_id(1).ok()?)
            } else {
                for line in &set.deflines {
                    shows(&list, line)?;
                }
                set.display_defline_by(|line| shows(&list, line) == Some(true))
            };
            let id = set.deflines[shown?.index].display_id()?;
            return Some(Cow::Owned(id.clone()));
        }
    }
    crate::seqid::rank::find_best(bioseq.ids(), crate::seqid::rank::text_score).map(Cow::Borrowed)
}

/// The definition lines that `bioseq` of the request carries (`ScopeBioseqs::deflines_field`).
fn own_lines(bioseq: Bioseq<'_>) -> Option<DeflinesField<'_>> {
    crate::writedb::deflines::request_deflines_field(bioseq.value().value)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2249-2255, 2266-2275
/// Whether the heading of an alignment of `bioseq` makes its title: it has no definition lines of
/// its own, or one of them has no title.
fn heading_asks_title(bioseq: Bioseq<'_>) -> bool {
    let lines = own_lines(bioseq)
        .and_then(|field| (field.and_then(crate::writedb::deflines::decode_request_deflines)).ok());
    lines.is_none_or(|set| {
        let untitled = |title: &Option<Vec<u8>>| title.as_ref().is_none_or(Vec::is_empty);
        set.deflines.is_empty() || set.deflines.iter().any(|line| untitled(&line.title))
    })
}

/// What NCBI asks of the annotations of `bioseq` as it makes its title for a description line
/// (`description`) or for the heading of an alignment.
fn title_asks(bioseq: Bioseq<'_>, description: bool) -> TitleAsks {
    crate::writedb::asn_source::lone_title_asks(bioseq.value().value, bioseq.ids(), description)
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
        // Only `nident` alone asks the count of identities. (A throw at the scores ends the object
        // where the row is made.)
        let counts = || row_scores(align, spec).is_ok_and(|row| row.identities() > 0);
        if !(spec.opens_counts(&0) || spec.opens_counts(&1) && counts()) {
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
                if !look(id, Read::Handle) && at < 2 {
                    return false;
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
    /// The query Bioseqs of the request, by query (none for query locations).
    pub(super) queries: &'h [Option<Bioseq<'r>>],
    /// The query Bioseqs, which NCBI's scope asks for first, that answer a Seq-id at the handles'
    /// unpacked accessions of the lookup.
    pub(super) queries_answer: &'h dyn Fn(&ParsedSeqId, NameBlockers<'_>) -> Option<Finds>,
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
    /// The Bioseqs whose titles the report has made of their annotations.
    titled: FxHashSet<TitleSource>,
    /// The Seq-ids of the request's Bioseqs, which have handles before the first lookup, that are
    /// not packed and that a title can bind, made by the first title and taken as titles bind them.
    unbound: Option<FxHashMap<AccessionKey, Vec<ParsedSeqId>>>,
    /// The keys of the infos ([`mask_info_key`]) of the packed handles without a version made so
    /// far, those of the request's Bioseqs from the first title on ([`unversioned_info`]).
    unversioned: FxHashSet<Vec<u8>>,
    /// Of a later object: the first two of `titled` that hold an id which matches one of the key.
    titled_ids: FxHashMap<AccessionKey, [Option<TitleSource>; 2]>,
    /// What a title bound where the lookups of the report, which ask the queries first, give
    /// another Bioseq ([`Self::taken`]).
    taken: FxHashMap<FoundKey, TitleSource>,
    /// What a title may have bound ([`TitleAsks::Unknown`]).
    unsure: FxHashMap<FoundKey, TitleSource>,
    /// Whether a lookup of the report may find what a title bound, which LOSAT does not know
    /// ([`Self::find_unsure`]).
    find_unsure: bool,
}

/// A Bioseq of the request whose title a report makes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) enum TitleSource {
    /// The `-subject` Bioseq at this index.
    Subject(usize),
    /// The query Bioseq of this query.
    Query(usize),
}

impl TitleSource {
    fn bioseq<'r>(self, request: &Request<'_, 'r>) -> Option<Bioseq<'r>> {
        match self {
            TitleSource::Subject(at) => Some(request.subjects[at]),
            TitleSource::Query(at) => request.queries[at],
        }
    }
}

/// The tree of a text Seq-id's handle, its accession without case and its version, by which one
/// handle matches another in reverse: that of the same version, or of none.
type AccessionKey = (u8, Vec<u8>, Option<i32>);

/// The [`AccessionKey`] of `id`; `None` of an id without an accession.
fn accession_key(id: &ParsedSeqId) -> Option<AccessionKey> {
    let text = id.textseq()?;
    let accession = text.accession.as_ref()?.to_ascii_uppercase();
    Some((handle_tree(id), accession, text.version))
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1161-1185, 1299-1321
/// The key of the info ([`mask_info_key`]) of the handle of `id`, where it is a packed accession
/// without a version: NCBI has one info for all of them that have the prefix and the number of
/// digits, and once it has it, it finds the handle of any such accession in reverse, asked for
/// before or not.
fn unversioned_info(id: &ParsedSeqId) -> Option<Vec<u8>> {
    (id.textseq()).filter(|text| text.version.is_none() && textseq_packs(text))?;
    mask_info_key(id).ok().flatten()
}

/// The keys of the ids that `id` of the key `key` matches in reverse.
fn reverse_keys(key: &AccessionKey) -> impl Iterator<Item = AccessionKey> + '_ {
    let alone = key.2.is_some().then(|| (key.0, key.1.clone(), None));
    alone.into_iter().chain([key.clone()])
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
            titled: FxHashSet::default(),
            unbound: None,
            unversioned: FxHashSet::default(),
            titled_ids: FxHashMap::default(),
            taken: FxHashMap::default(),
            unsure: FxHashMap::default(),
            find_unsure: false,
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

    /// Whether `id` finds a Bioseq by its id `held`: `CSeq_id::Match` is wider for a PDB id (a
    /// `chain` matches any `chain-id`) and for a text one (a version matches none).
    fn matches(&self, id: &ParsedSeqId, held: &ParsedSeqId) -> bool {
        FoundKey::of(id).is_some_and(|key| FoundKey::of(held) == Some(key))
            || match (id, held) {
                (ParsedSeqId::Pdb(id), ParsedSeqId::Pdb(held)) => {
                    pdb_tree_key(id) == pdb_tree_key(held)
                }
                _ if id.textseq().is_some() => weak_match_holds_with(id, held, self.blockers()),
                _ => compare(id, held) == Sic::Yes,
            }
    }

    /// What a lookup of `id`, whose handle is not bound, finds: among the Bioseqs found before, else
    /// among all. Several where it changes with the Bioseqs that a pick by memory addresses may have
    /// found (`may_be_found`).
    fn finds_unbound(&self, subjects: &[Bioseq<'_>], id: &ParsedSeqId) -> Option<Finds> {
        let all = self.finds_in(subjects, id, false)?;
        let before = self.finds_in(subjects, id, true);
        let found = before.or(Some(all));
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
        self.unversioned
            .extend(unversioned_info(id).filter(|_| kept));
        let found = if (request.queries_answer)(id, self.blockers()).is_some() {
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
            self.find_unsure |= self.title_may_bind(request, id, found);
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
        // The description lines then find among the Bioseqs that the prefetch found, in any order.
        let mut pick_shows =
            sets.len() < plan.sets.len() && matches!(plan.rows, ScopeRows::Pairwise(_));
        for at in 0..plan.locations.len().max(plan.headers.len()).max(sets.len()) {
            if let Some(id) = plan.locations.get(at) {
                located.push(self.look(request, id, Read::Handle).flatten());
            }
            if let Some(id) = plan.blocks.get(at).filter(|_| !sets.is_empty()) {
                self.look(request, id, Read::Handle);
            }
            if let Some(id) = plan.headers.get(at) {
                pick_shows |= several(self.look(request, id, Read::Handle));
            }
            let Some(set) = sets.get(at).filter(|_| !ended) else {
                continue;
            };
            let set = &plan.alignments[set.clone()];
            let rows = match plan.rows {
                ScopeRows::Fields(rows) => rows,
                ScopeRows::Pairwise(rows) => {
                    let read = self.pairwise_rows(request, set, rows, &mut pick_shows);
                    ended = read.is_none();
                    continue;
                }
            };
            let mut row = |align: ReadAlign<'_>| {
                let mut lengths = [None; 2];
                let reads_on = rows.walk(&align, |id, read| {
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
                    !iter_set(&set[..kept], rows.ungapped).all(&mut row)
                });
        }
        self.pick_shows = pick_shows;
        Some(located)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1517-1560
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1051-1131, 1577-1590
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:413-426, 1941-2104
    /// The lookups of `-outfmt 0` to `4` for the result set `set`, in the order of the report's
    /// sort. The description table, where it runs (not for a first Seq-align of `type global`):
    /// the query id of the first Seq-align, then for each hit its subject id and the id of its
    /// description line ([`line_id`]). Then the alignments of the first hits (`PruneSeqalign`): the
    /// subject id of each Seq-align, then its query id (the letters of its rows); the
    /// query-anchored formats look up every subject id before the query ids (`CAlnMix`). `None`
    /// where a read throws, at which the report ends. `several` is set where a lookup finds several.
    fn pairwise_rows(
        &mut self,
        request: &Request<'_, '_>,
        set: &[V<'_>],
        rows: PairwiseRows,
        several: &mut bool,
    ) -> Option<()> {
        let aligns = rows.order.of_set(set)?;
        let mut look = |scope: &mut Self, id: &ParsedSeqId| {
            let found = scope.look(request, id, Read::Handle);
            *several |= found == Some(Some(Finds::Several));
            found
        };
        let global = aligns.first().is_some_and(ReadAlign::is_global);
        if rows.descriptions > 0 && !global {
            let mut described: Vec<(&ParsedSeqId, &ReadAlign<'_>)> = Vec::new();
            let mut previous: Option<&ParsedSeqId> = None;
            for (at, align) in aligns.iter().enumerate() {
                if described.len() >= rows.descriptions {
                    break;
                }
                if at == 0 {
                    look(self, align.seq_id(0).ok()?);
                }
                let id = align.seq_id(1).ok()?;
                if previous.is_none_or(|previous| compare(id, previous) != Sic::Yes) {
                    described.push((id, align));
                }
                previous = Some(id);
            }
            for (id, align) in described {
                let found = look(self, id);
                let Some((source, bioseq)) = self.found_bioseq(request, id, found) else {
                    continue;
                };
                let line = line_id(bioseq, own_lines(bioseq).map(|field| (field, align)));
                let source = match line.filter(|line| **line != *id) {
                    Some(line) => {
                        let found = look(self, &line);
                        (self.found_bioseq(request, &line, found)).map(|(source, _)| source)
                    }
                    None => Some(source),
                };
                if let Some(source) = source {
                    self.title(request, source, true);
                }
            }
        }
        let cut = u32::try_from(rows.alignments).unwrap_or(u32::MAX);
        let kept = super::archive::prune_seqalign_len(&aligns, cut, |_, _| {}).ok()?;
        let mut previous: Option<&ParsedSeqId> = None;
        let mut shown = Vec::new();
        for align in &aligns[..kept] {
            let id = align.seq_id(1).ok()?;
            // The display goes on past an alignment without a Bioseq.
            let Some(found) = look(self, id) else {
                continue;
            };
            if !rows.headings {
                // The frame of a translated query's row on the minus strand reads its length.
                if align.variant() == "std" && matches!(align.std_strand(0), Ok(Strand::Minus)) {
                    look(self, align.seq_id(0).ok()?);
                }
                shown.push(align);
                continue;
            }
            look(self, align.seq_id(0).ok()?);
            let heads = previous.is_none_or(|previous| compare(id, previous) != Sic::Yes);
            previous = Some(id);
            if !heads {
                continue;
            }
            let shown = self.found_bioseq(request, id, Some(found));
            if let Some((source, _)) = shown.filter(|&(_, bioseq)| heading_asks_title(bioseq)) {
                self.title(request, source, false);
            }
        }
        for align in shown {
            look(self, align.seq_id(0).ok()?);
        }
        Some(())
    }

    /// The Bioseq of the request that the lookup of `id` found (`found`, as [`Self::look`] tells
    /// it); `None` where it found none, or one of several.
    fn found_bioseq<'r>(
        &self,
        request: &Request<'_, 'r>,
        id: &ParsedSeqId,
        found: Option<Option<Finds>>,
    ) -> Option<(TitleSource, Bioseq<'r>)> {
        if let Some(source) = self.taken(id) {
            return Some((source, source.bioseq(request)?));
        }
        match found? {
            Some(Finds::One(at)) => Some((TitleSource::Subject(at), request.subjects[at])),
            Some(Finds::Several) => None,
            None => match (request.queries_answer)(id, self.blockers())? {
                Finds::One(at) => Some((TitleSource::Query(at), request.queries[at]?)),
                Finds::Several => None,
            },
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3138-3205
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1295-1350, 1581-1626
    /// The title of the Bioseq `source`, which the report makes for a description line
    /// (`description`) or a heading. Where NCBI makes it of the annotations ([`title_asks`]) it
    /// asks the Bioseq's synonyms (`GetSynonyms`), which binds to the Bioseq each handle that is
    /// not bound yet and is one of its ids', or is of the tree and the accession of one, with its
    /// version or none; the accession alone also where nothing asked for it ([`unversioned_info`]);
    /// and the accession and version alone of an id with a name or a release. No other Bioseq has an
    /// id that the title of a `-subject` Bioseq which is none of the scope's binds.
    fn title(&mut self, request: &Request<'_, '_>, source: TitleSource, description: bool) {
        let Some(bioseq) = source.bioseq(request) else {
            return;
        };
        let alone =
            matches!(source, TitleSource::Subject(at) if self.members.binary_search(&at).is_err());
        if alone || self.titled.contains(&source) {
            return;
        }
        let sure = match title_asks(bioseq, description) {
            TitleAsks::Nothing => return,
            TitleAsks::Features => self.titled.insert(source),
            TitleAsks::Unknown => false,
        };
        let mut unbound = self.unbound.take().unwrap_or_else(|| {
            let mut unbound: FxHashMap<_, Vec<ParsedSeqId>> = FxHashMap::default();
            let queries = request.queries.iter().flatten();
            for id in (request.subjects.iter().chain(queries)).flat_map(|bioseq| bioseq.ids()) {
                if id.textseq().is_some_and(textseq_packs) {
                    self.unversioned.extend(unversioned_info(id));
                } else if let Some(key) = accession_key(id) {
                    unbound.entry(key).or_default().push(id.clone());
                }
            }
            unbound
        });
        for id in bioseq.ids() {
            self.bind(request, id, source, sure);
            let Some(key) = accession_key(id) else {
                continue;
            };
            for matched in reverse_keys(&key) {
                for other in unbound.get(&matched).into_iter().flatten() {
                    self.bind(request, other, source, sure);
                }
                if sure {
                    unbound.remove(&matched);
                }
                if sure && self.places.is_none() {
                    match self.titled_ids.entry(matched).or_default() {
                        [first @ None, _] => *first = Some(source),
                        [Some(first), other @ None] if *first != source => *other = Some(source),
                        _ => {}
                    }
                }
            }
            let mut alone = id.clone();
            let Some(text) = alone.textseq_mut() else {
                continue;
            };
            let more = text.name.take().is_some() | text.release.take().is_some();
            if more && text.version.is_some() {
                self.bind(request, &alone, source, sure);
            }
            if accession_packs(id) {
                if let Some(text) = alone.textseq_mut() {
                    text.version = None;
                }
                if unversioned_info(&alone).is_some_and(|info| self.unversioned.contains(&info)) {
                    self.bind(request, &alone, source, sure);
                }
            }
        }
        self.unbound = Some(unbound);
    }

    /// Binds the handle of `id`, if none is bound yet, to the Bioseq `source`; notes it where NCBI
    /// may not bind it (`sure` false).
    fn bind(
        &mut self,
        request: &Request<'_, '_>,
        id: &ParsedSeqId,
        source: TitleSource,
        sure: bool,
    ) {
        let Some(key) = FoundKey::of(id).filter(|key| !self.bound.contains_key(key)) else {
            return;
        };
        if !sure {
            self.unsure.insert(key, source);
            return;
        }
        let answers = (request.queries_answer)(id, self.blockers());
        let (bound, given) = match source {
            TitleSource::Subject(at) => (Some(Finds::One(at)), answers.is_none()),
            TitleSource::Query(at) => (None, answers == Some(Finds::One(at))),
        };
        if !given {
            self.taken.insert(key.clone(), source);
        }
        self.bound.insert(key, bound);
    }

    /// The Bioseq that a title bound the Seq-id `id` to, where a lookup that asks the queries
    /// first gives another one.
    pub(super) fn taken(&self, id: &ParsedSeqId) -> Option<TitleSource> {
        if self.taken.is_empty() {
            return None;
        }
        self.taken.get(&FoundKey::of(id)?).copied()
    }

    /// Whether a title may have bound the Seq-id `id` to another Bioseq than the one that its
    /// lookup `found`: one that LOSAT does not know to bind it (`unsure`), or, where no Bioseq of
    /// the request holds `id`, one in a later object of the archive, where an earlier one can have
    /// made its handle. In the first object it had none before.
    fn title_may_bind(
        &self,
        request: &Request<'_, '_>,
        id: &ParsedSeqId,
        found: Option<Finds>,
    ) -> bool {
        if self.titled_ids.is_empty() && self.unsure.is_empty() {
            return false;
        }
        let of_later = accession_key(id).and_then(|key| self.titled_ids.get(&key));
        let unsure = FoundKey::of(id).and_then(|key| self.unsure.get(&key));
        let mut binding = (of_later.into_iter().flatten().flatten()).chain(unsure);
        let source = (self.found_bioseq(request, id, Some(found))).map(|(source, _)| source);
        binding.any(|&titled| Some(titled) != source)
    }

    /// Whether the report looks up a Seq-id that a title may have bound to another Bioseq of the
    /// request, which LOSAT refuses.
    pub(super) fn find_unsure(&self) -> bool {
        self.find_unsure
    }

    /// Whether no row's lookup can bind a `-subject` Bioseq or find several, where the prefetch
    /// bound every subject id to one: the query ids of the rows find query Bioseqs, and no new
    /// handle changes a match (`unpacked`). The rows then read their own Bioseqs' lengths, and the
    /// description lines find among the Bioseqs found.
    fn rows_find_the_bound(&self, request: &Request<'_, '_>, plan: &LookupPlan<'_, '_>) -> bool {
        // The pieces of an ungapped search's rows have ids of their own.
        if self.unpacked.is_some() || !plan.locations.is_empty() || plan.rows.ungapped() {
            return false;
        }
        let titles_bind = match plan.rows {
            ScopeRows::Pairwise(rows) => {
                let asks =
                    |bioseq: Bioseq<'_>| title_asks(bioseq, !rows.headings) != TitleAsks::Nothing;
                (self.members.iter()).any(|&at| asks(request.subjects[at]))
                    || plan.blocks.len() > 1
                        && (request.queries.iter().flatten()).any(|&query| asks(query))
            }
            ScopeRows::Fields(_) => false,
        };
        if titles_bind {
            return false;
        }
        plan.sets.iter().all(|set| {
            let mut query = None;
            iter_set(&plan.alignments[set.clone()], false).all(|align| {
                align.seq_id(0).is_ok_and(|id| {
                    query == Some(id) || {
                        query = Some(id);
                        (request.queries_answer)(id, self.blockers()).is_some()
                    }
                })
            })
        })
    }
}

#[cfg(test)]
#[path = "subject_scope_tests.rs"]
mod subject_scope_tests;
