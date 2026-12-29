//! Typed ASN.1 Bioseq descriptor/extension extraction and compact TSE feature index for
//! `CDeflineGenerator` in `losat makeblastdb -input_type asn1_txt|asn1_bin`.
//!
//! NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:612-1434,1916-2096,2578-2645,3928-4107
//! NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:103-248,586-776,2106-2142,2731-3340
//! NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1060-1275,2548-2589
//! NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:88-115,300-513,1653-1850
//! NCBI reference (598d8ae6): c++/include/objmgr/impl/tse_info.hpp:335-346
//! NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:1514-1531,1644-1654
//! NCBI reference (598d8ae6): c++/src/objmgr/seq_annot_info.cpp:1177-1253
//! NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:219-292,1359-1435

use std::cell::{Cell, RefCell};
use std::collections::HashMap;
use std::hash::{Hash, Hasher};

use rustc_hash::{FxHashMap, FxHasher};

use super::asn_autodef::{
    build_autodef_bioseq_input, find_autodef_options_user, resolve_gene_for_feature, AutoDefTseData,
};
use super::asn_source::{FeatureTables, LoneTitleEnd};
use super::fasta_source::{post_seq_id_warning, Warn};
use super::WriteDbError;
use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::report::defline::autodef::{generate_autodef_title_with, AutoDefError};
use crate::report::defline::flags::{
    apply_keyword_clauses, apply_molinfo_tech, compute_use_pdb_compound, genome, orgmod, seq_repr,
    subsource, topology, unreviewed_prefix_from_unannotated, unverified_prefix_from_types,
    CdsForProductInfo, DeflineFeatures, DeflineInput, GeneViaCdsInfo, ProteinFeatInfo,
    SegSeqCdsInfo,
};
use crate::report::defline::titles::cds_except_is_low_quality;
use crate::report::defline::{classify_seq_ids_full, generate_defline_core};
use crate::report::serial::asn_types::table::member;
use crate::report::serial::asn_types::Value;
use crate::report::serial::object_frame::UNASSIGNED_MEMBER;
use crate::seqid::defline_set::{cmp_nocase, compare, object_id_number, Sic};
use crate::seqid::label;
use crate::seqid::mask_handle::{
    handle_tree, mask_handle_key, pdb_normalized, textseq_pack_prefix, unpacked_accession,
    GiimTree, TreeHandle, UnpackedAccessions,
};
use crate::seqid::model::{Date, Dbtag, ObjectId, ParsedSeqId, PdbSeqId, TextseqId};
use crate::seqid::relation::weak_match_ends;

pub(super) fn as_choice(val: &Value) -> Option<(usize, &Value)> {
    match val {
        Value::Choice(c, inner) => Some((usize::from(*c), inner.as_ref())),
        _ => None,
    }
}

pub(super) fn as_list(val: &Value) -> Option<&[Value]> {
    match val {
        Value::List(items) => Some(items.as_slice()),
        _ => None,
    }
}

#[inline]
pub(super) fn idx_u32(n: usize) -> u32 {
    u32::try_from(n).expect("TSE index fits in u32")
}

/// `CObject_id` key (`id` or `str`) for `CTSE_Info` local Feat-id lookup.
///
/// NCBI reference (598d8ae6): c++/include/objmgr/impl/tse_info.hpp:335-346
/// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:1514-1531,1644-1654
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(super) enum FeatObjId {
    Id(i32),
    Str(Vec<u8>),
}

fn feat_obj_id(val: &Value) -> Option<FeatObjId> {
    match as_choice(val) {
        Some((c, Value::Int(n))) if c == member::object_id::ID.index() => {
            Some(FeatObjId::Id(*n as i32))
        }
        Some((c, Value::Str(b))) if c == member::object_id::STR.index() => {
            Some(FeatObjId::Str(b.clone()))
        }
        _ => None,
    }
}

pub(super) fn local_feat_id(val: &Value) -> Option<FeatObjId> {
    as_choice(val)
        .filter(|(c, _)| *c == member::feat_id::LOCAL.index())
        .and_then(|(_, v)| feat_obj_id(v))
}

/// The local Feat-ids of a feature: its `id`, then its `ids`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_annot_info.cpp:1234-1241
fn local_feat_ids(feat: &Value) -> Vec<FeatObjId> {
    let mut out: Vec<FeatObjId> = feat
        .member(member::seq_feat::ID.index())
        .and_then(local_feat_id)
        .into_iter()
        .collect();
    if let Some(ids) = feat.member(member::seq_feat::IDS.index()).and_then(as_list) {
        out.extend(ids.iter().filter_map(local_feat_id));
    }
    out
}

/// Whether a `User-object` value has a string `type` matching `"AutodefOptions"` (ASCII
/// case-insensitive).
///
/// NCBI reference (598d8ae6): c++/src/objects/general/User_object.cpp:625-644
#[inline(always)]
pub(super) fn is_autodef_options_user(user: &Value) -> bool {
    user.member(member::user_object::TYPE.index())
        .and_then(obj_id_str)
        .is_some_and(|ty| ty.len() == 14 && ty.eq_ignore_ascii_case(b"AutodefOptions"))
}

pub(super) fn obj_id_str(val: &Value) -> Option<&[u8]> {
    match as_choice(val) {
        Some((c, Value::Str(b))) if c == member::object_id::STR.index() => Some(b),
        _ => None,
    }
}

fn obj_id_int(val: &Value) -> Option<i32> {
    match as_choice(val) {
        Some((c, Value::Int(n))) if c == member::object_id::ID.index() => Some(*n as i32),
        _ => None,
    }
}

/// `CSeq_id_Handle` identity key shared between duplicate checks and TSE feature resolution.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) enum HandleKey {
    Bytes(Vec<u8>),
    Giim(i32, usize),
}

/// Index of a Seq-id of the TSE's feature and segment locations in `SeqIdInterner`.
pub(super) type IdRef = u32;

/// No `IdRef`: the end of a `SeqIdInterner::same_hash` chain, the `id` of a literal `MapPiece`.
const NO_ID: IdRef = IdRef::MAX;

/// The Seq-ids of the TSE's feature and segment locations with their `CSeq_id_Handle` keys
/// (`None` for a Textseq-id with neither accession nor name). One entry per distinct Seq-id; a
/// `giim` id or one without a key gets an entry per occurrence, since every
/// `CSeq_id_Handle::GetHandle` call may give it another handle (`mask_handle_key`, `GiimTree`).
#[derive(Default)]
pub(crate) struct SeqIdInterner {
    giim: GiimTree,
    ids: Vec<ParsedSeqId>,
    keys: Vec<Option<HandleKey>>,
    /// The latest entry by the hash of its Seq-id, and per entry the one before it with that
    /// hash (`NO_ID` at the end), so that each Seq-id is held once; cleared in `build_indices`.
    by_hash: FxHashMap<u64, IdRef>,
    same_hash: Vec<IdRef>,
    last: Option<IdRef>,
    /// The Seq-ids of the location being extracted, in `CSeq_loc_CI` order (kept for reuse).
    ci: Vec<IdRef>,
}

impl SeqIdInterner {
    fn key_only(&mut self, id: &ParsedSeqId) -> Option<HandleKey> {
        match mask_handle_key(id) {
            Ok(Some(key)) => Some(HandleKey::Bytes(key)),
            Ok(None) => None,
            Err(TreeHandle::Giim { id: num }) => {
                let ParsedSeqId::Giim(g) = id else {
                    unreachable!("TreeHandle::Giim only comes from ParsedSeqId::Giim");
                };
                let (h, _) = self.giim.find_or_create(g);
                Some(HandleKey::Giim(num, h))
            }
        }
    }

    pub(crate) fn giim_find_or_create(
        &mut self,
        g: &crate::seqid::model::GiimportId,
        num: i32,
    ) -> (usize, ParsedSeqId) {
        let (h, _) = self.giim.find_or_create(g);
        let first = ParsedSeqId::Giim(self.giim.made_from(num, h).clone());
        (h, first)
    }

    /// The entry of `id`, made on its first occurrence (its handle key then taken in the order
    /// NCBI's object manager takes it while it indexes the TSE).
    pub(super) fn intern(&mut self, id: &ParsedSeqId) -> IdRef {
        if let Some(last) = self.last {
            let at = last as usize;
            if matches!(self.keys[at], Some(HandleKey::Bytes(_))) && self.ids[at] == *id {
                return last;
            }
        }
        let hash = (!matches!(id, ParsedSeqId::Giim(_))).then(|| {
            let mut hasher = FxHasher::default();
            id.hash(&mut hasher);
            hasher.finish()
        });
        if let Some(&head) = hash.and_then(|h| self.by_hash.get(&h)) {
            let mut at = head;
            while at != NO_ID {
                if self.ids[at as usize] == *id {
                    self.last = Some(at);
                    return at;
                }
                at = self.same_hash[at as usize];
            }
        }
        let key = self.key_only(id);
        let new = IdRef::try_from(self.ids.len())
            .ok()
            .filter(|&n| n != NO_ID)
            .expect("fewer than 2^32 - 1 Seq-ids in one TSE");
        let before = match (hash, &key) {
            (Some(h), Some(HandleKey::Bytes(_))) => self.by_hash.insert(h, new).unwrap_or(NO_ID),
            _ => NO_ID,
        };
        self.same_hash.push(before);
        self.ids.push(id.clone());
        self.keys.push(key);
        self.last = Some(new);
        new
    }

    fn id(&self, r: IdRef) -> &ParsedSeqId {
        &self.ids[r as usize]
    }

    fn key(&self, r: IdRef) -> Option<&HandleKey> {
        self.keys[r as usize].as_ref()
    }

    /// `CSeq_id::Equals` (`CSeq_loc::GetId` compares every Seq-id with the first so).
    fn equals(&self, a: IdRef, b: IdRef) -> bool {
        a == b || self.id(a) == self.id(b)
    }

    /// `IsSameBioseq` without a scope: `CSeq_id::Match`, or one `CSeq_id_Handle`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:300-321
    fn same_free(&self, a: IdRef, b: IdRef) -> bool {
        let key = self.key(a);
        (a == b && key.is_some())
            || compare(self.id(a), self.id(b)) == Sic::Yes
            || (key.is_some() && key == self.key(b))
    }

    /// Whether `s_GetId` (or `CSeq_loc::GetId`) without a scope finds one Bioseq for the Seq-ids
    /// `ids` of a location in `CSeq_loc_CI` order: `IsOneBioseq` with no scope.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:325-357,385-389
    fn one_free(&self, ids: &[IdRef]) -> bool {
        let Some((&first, rest)) = ids.split_first() else {
            return false;
        };
        rest.iter().all(|&x| self.equals(first, x))
            || rest.iter().all(|&x| self.same_free(first, x))
    }

    /// `CSeq_loc::GetId` and `s_GetId` of a location whose Seq-ids in `CSeq_loc_CI` order are
    /// `ids`: the first Seq-id, whether every Seq-id `Equals` it, and the Seq-ids that only the
    /// scope can find on its Bioseq.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:325-357
    /// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:3541-3630
    fn loc_ids(&self, ids: &[IdRef]) -> (Option<IdRef>, bool, LocIds) {
        let Some((&first, rest)) = ids.split_first() else {
            return (None, false, LocIds::None);
        };
        let mut exact = true;
        let mut scoped: Vec<IdRef> = Vec::new();
        for &x in rest {
            exact = exact && self.equals(first, x);
            if !self.same_free(first, x) {
                scoped.push(x);
            }
        }
        let form = if scoped.is_empty() {
            LocIds::Free
        } else {
            LocIds::Scoped(Box::new(ScopedIds {
                strand: 0,
                ids: scoped.into_boxed_slice(),
            }))
        };
        (Some(first), exact, form)
    }
}

/// One interval/whole/point piece of a `Seq-loc`.
#[derive(Clone, Debug)]
pub(super) struct LocPiece {
    pub(super) id: Option<IdRef>,
    from: u64,
    /// Exclusive upper bound (`to + 1`) when `is_whole` is false.
    to_open: u64,
    is_whole: bool,
    /// `ENa_strand` (0 unknown, 1 plus, 2 minus, 3 both, 4 both-rev, 255 other).
    strand: i32,
}

/// A step of a location's walk into a feature iterator's map of ranges that makes no piece
/// (`loc_walk`): an `empty` sub-location, which adds its Seq-id with the empty range, or the
/// start of an `equiv` member after the first, which no link to the Seq-id before it crosses.
#[derive(Clone, Copy, Debug)]
struct LocMark {
    /// The number of the location's pieces before the mark.
    at: u32,
    /// The `empty` sub-location's Seq-id; `None` for the start of an `equiv` member.
    empty: Option<IdRef>,
}

impl LocPiece {
    /// The piece's range, a `whole` one 0..2^32-1.
    fn range(&self) -> (u64, u64) {
        if self.is_whole {
            (0, WHOLE_TO_OPEN)
        } else {
            (self.from, self.to_open)
        }
    }
}

/// The empty range of `TSeqPos` ranges in `TRange`.
const EMPTY_RANGE: (u64, u64) = (WHOLE_TO_OPEN, WHOLE_TO_OPEN);

/// `CSeq_loc::GetStrand` of a location with one Seq-id, then its `GetStart` and `GetStop` with
/// `eExtreme_Biological`, which `CFeatTree` reads in that order to split a range over the
/// origin of a circular Bioseq. `GetStrand` gives `other` for a sub-location of a `mix` with no
/// Seq-id and for a `feat` inside a `mix`; it throws for a top-level `equiv` or `feat` and for an
/// `equiv` with a Seq-id that the fold of a `mix` reaches; when it gives neither, the ends throw
/// for none. A `mix` starts at its first sub-location that is not `null` and stops
/// at its last one; a minus `int` starts at `to`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:882-1008
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc_mix.cpp:57-117,219-273
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Packed_seqint.cpp:78-89,190-235
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_interval.cpp:56-59,230-241
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum BioEnds {
    /// `GetStrand` throws.
    Throws,
    /// `GetStrand` gives `other`: NCBI reads no ends.
    #[default]
    Other,
    /// The start and stop (`kInvalidSeqPos` = u32::MAX for `null`, `empty` and empty lists),
    /// and whether `GetStrand` is reverse (minus or both-rev).
    Ends {
        start: u32,
        stop: u32,
        reverse: bool,
    },
}

impl BioEnds {
    /// The ends of a location whose `GetStrand` is `strand` (`None`: it throws) and whose first
    /// and last sub-locations that are not `null` start and stop at `ends`.
    fn of(strand: Option<i32>, ends: (u32, u32)) -> BioEnds {
        match strand {
            None => BioEnds::Throws,
            Some(255) => BioEnds::Other,
            Some(s) => BioEnds::Ends {
                start: ends.0,
                stop: ends.1,
                reverse: s == 2 || s == 4,
            },
        }
    }
}

/// The `GetStart` and `GetStop` with `eExtreme_Biological` of a location of kind `choice` with
/// no nested locations, from its pieces `leaf` (`BioEnds`).
fn leaf_bio_ends(choice: usize, leaf: &[LocPiece]) -> (u32, u32) {
    let pos = |v: u64| u32::try_from(v).unwrap_or(u32::MAX);
    let reverse = |p: &LocPiece| p.strand == 2 || p.strand == 4;
    let start = |p: &LocPiece| {
        if reverse(p) {
            p.to_open.saturating_sub(1)
        } else {
            p.from
        }
    };
    let stop = |p: &LocPiece| {
        if reverse(p) {
            p.from
        } else {
            p.to_open.saturating_sub(1)
        }
    };
    let (Some(first), Some(last)) = (leaf.first(), leaf.last()) else {
        return (u32::MAX, u32::MAX);
    };
    if choice == member::seq_loc::WHOLE.index() {
        (0, u32::MAX - 1)
    } else if choice == member::seq_loc::INT.index()
        || choice == member::seq_loc::PACKED_INT.index()
    {
        (pos(start(first)), pos(stop(last)))
    } else if choice == member::seq_loc::BOND.index() {
        let (a, b) = (first.from, last.from);
        (pos(a.min(b)), pos(a.max(b)))
    } else {
        (pos(first.from), pos(last.from))
    }
}

/// How `s_GetId` finds the Seq-ids of a location on one Bioseq.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:300-357
#[derive(Clone, Debug, Default)]
enum LocIds {
    /// The location has no Seq-id (`s_GetId` finds none).
    #[default]
    None,
    /// Every Seq-id `Match`es the first or has its handle: one Bioseq without a scope.
    Free,
    /// Some Seq-ids only the scope can find on the first one's Bioseq (`build_indices`).
    Scoped(Box<ScopedIds>),
}

/// The Seq-ids of a location that neither `Match` its first Seq-id nor have its handle, and the
/// `s_GetStrand` that `GetStrand` gives when the scope finds them on its Bioseq.
#[derive(Clone, Debug)]
struct ScopedIds {
    strand: i32,
    ids: Box<[IdRef]>,
}

/// Compact representation of a `Seq-loc` extracted during the TSE walk.
#[derive(Clone, Debug, Default)]
pub(crate) struct CompactLoc {
    pub(super) pieces: Vec<LocPiece>,
    /// What the location adds to a feature iterator's map of ranges between its pieces
    /// (`loc_walk`), in `CSeq_loc_CI` order.
    marks: Vec<LocMark>,
    /// `sequence::GetStrand` with the TSE scope (`s_GetCdregionLabel` ORF strand); set in
    /// `build_indices` for `LocIds::Scoped`.
    strand: i32,
    /// Whether the top-level `Seq-loc` is `mix` or `packed-int` (`CAnnotObjectType_Less`).
    pub(super) is_complex: bool,
    /// What `CFeatTree` reads of the location to split a range over the origin of a circular
    /// Bioseq (`TseFeatureIndex::cfeat_tree_entries`).
    bio_ends: BioEnds,
    /// The total range of each sub-location of a top-level `mix`, in order, when one of them is
    /// not the range of one piece of its own (`CompactLoc::sub_loc_ranges`).
    sub_ranges: Option<Box<[(u64, u64)]>>,
    /// Whether every Seq-id `Equals` the first (`CSeq_loc::GetId` is set).
    exact: bool,
    /// Whether a piece of the location is a reference to a feature (the choice `feat`), which
    /// has no Seq-id and no range of its own here.
    feat_ref: bool,
    /// The first Seq-id in `CSeq_loc_CI` order, `empty` sub-locations included (`s_GetId`).
    pub(super) first_id: Option<IdRef>,
    ids: LocIds,
    /// Whether `strand` waits for the picks of ties (`TseFeatureIndex::loc_strand`).
    deferred: Deferred,
    /// Whether `sequence::GetLength` throws for the location (`LocReads`).
    length_unknown: bool,
    /// Whether `GetReverseComplement` throws for the location (`LocReads`).
    revcomp_unsupported: bool,
    /// What `GetOverlappingFeatures` reads of the location and of its reverse complement
    /// (`query_reads`, `overlap_query`).
    query: [QueryReads; 2],
    /// The except text of a feature's location, which changes what the annotation index adds
    /// of its map of ranges (`handle_range_map`).
    except: ExceptMode,
}

/// What `GetOverlappingFeatures` reads of a location before it makes its feature iterator
/// (`TseFeatureIndex::overlap_query`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:979-998
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum QueryReads {
    /// A top level that gives the empty range: `bond`, `empty`, `null` or `feat`.
    #[default]
    Other,
    /// An `equiv` top level, which gives the empty range too; NCBI finds none of the features
    /// of a feature iterator on it that a bond finds (`e25_q_equiv`), for a reason LOSAT does
    /// not model.
    Equiv,
    /// A `whole` top level: the whole range on the unknown strand.
    Whole,
    /// An `int`, `pnt`, `packed-int`, `mix` or `packed-pnt` top level: its start and its stop
    /// at their positional extremes (`LocReads`) and its strand where set.
    At { start: u32, stop: u32, strand: i32 },
    /// Reading the start, the stop or the strand throws (`LocReads`).
    Throws(LocThrow),
}

/// What throws in a read of `QueryReads`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum LocThrow {
    /// `CSeqLocException` `eUnsupported` of `CSeq_loc::GetStrand` on an `equiv`.
    EquivStrand,
    /// `CSeqLocException` `eUnsupported` of `CSeq_loc::GetStop` on an `equiv`.
    EquivStop,
    /// A read LOSAT does not model (`QUERY_THROWS`): a location with a `feat` part, which NCBI
    /// does not search on one range, a `mix` of `null` parts only, `packed-pnt` without points,
    /// or `GetStart` on an `equiv`.
    Unmodeled,
}

/// One step of NCBI's `AddLocation` on a location (`CompactLoc::adds`).
enum LocAdd<'a> {
    Piece(&'a LocPiece),
    /// An `empty` sub-location's Seq-id.
    Empty(IdRef),
    /// The start of an `equiv` member after the first.
    Member,
}

/// The except text that makes the annotation index add a location without `MoreBefore` and
/// `MoreAfter` (trans-splicing), or without the circular test as well (circular RNA).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_object.cpp:432-441
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum ExceptMode {
    #[default]
    None,
    TransSplicing,
    CircularRna,
}

impl ExceptMode {
    /// The mode of a feature's except text (substrings, case-sensitive).
    fn of(text: Option<&[u8]>) -> ExceptMode {
        let has = |t: &[u8], w: &[u8]| t.windows(w.len()).any(|x| x == w);
        match text {
            Some(t) if has(t, b"trans-splicing") => ExceptMode::TransSplicing,
            Some(t) if has(t, b"circular RNA") => ExceptMode::CircularRna,
            _ => ExceptMode::None,
        }
    }
}

/// The open end of the whole range, and both ends of the empty range, of `TSeqPos` ranges in
/// `TRange`.
const WHOLE_TO_OPEN: u64 = u32::MAX as u64;

/// `CHandleRange::GetOverlappingRange` of a location's handles on one Bioseq
/// (`TseFeatureIndex::handle_range_on`): the union, and whether LOSAT orders the location as
/// NCBI does (`odd` names the form when it does not).
#[derive(Clone, Copy, Debug, Default)]
struct HandleRangeOn {
    range: Option<(u64, u64)>,
    /// The range by which `CFeat_CI` orders the feature (`AnnotView::range`): `range`, or for
    /// one circular handle `HandleRange::circular_ref_range`.
    view: Option<(u64, u64)>,
    /// A handle on the Bioseq is circular (`HandleRange::circular`).
    circular: bool,
    /// A circular handle whose `view` LOSAT does not model.
    circular_odd: bool,
    /// More than one handle of the location is on the Bioseq.
    multi: bool,
    /// A piece of the location is a reference to a feature (`CompactLoc::feat_ref`).
    feat_ref: bool,
}

impl HandleRangeOn {
    /// What LOSAT does not model when this feature is one of several that NCBI orders by
    /// their ranges.
    fn odd(&self) -> Option<&'static str> {
        if self.multi {
            Some(FEAT_MULTI_HANDLE)
        } else if self.circular_odd {
            Some(FEAT_CIRCULAR)
        } else if self.feat_ref {
            Some(FEAT_LOC_REF)
        } else {
            None
        }
    }

    /// What LOSAT does not model of a search for features by this location: the ranges NCBI
    /// searches for a circular one, and the key of each handle of several.
    fn query_odd(&self) -> Option<&'static str> {
        if self.circular {
            Some(FEAT_CIRCULAR)
        } else if self.multi {
            Some(FEAT_MULTI_HANDLE)
        } else if self.feat_ref {
            Some(FEAT_LOC_REF)
        } else {
            None
        }
    }
}

/// The ranges `CFeatTree` gives a feature location on one Bioseq
/// (`TseFeatureIndex::cfeat_tree_entries`): none, one, or two for a location split at the origin
/// of a circular Bioseq.
#[derive(Clone, Copy, Debug, Default)]
struct TreeEntries {
    ranges: [(u64, u64); 2],
    len: u8,
    /// What LOSAT does not model when this feature is one of several that NCBI orders by
    /// their ranges.
    odd: Option<&'static str>,
}

impl TreeEntries {
    /// No range or one.
    fn of(range: Option<(u64, u64)>, odd: Option<&'static str>) -> TreeEntries {
        TreeEntries {
            ranges: [range.unwrap_or_default(); 2],
            len: u8::from(range.is_some()),
            odd,
        }
    }

    fn ranges(&self) -> &[(u64, u64)] {
        &self.ranges[..usize::from(self.len)]
    }
}

impl CompactLoc {
    /// The pieces and marks of the location in `CSeq_loc_CI` order, as NCBI's `AddLocation`
    /// adds them to a map of ranges (`BioseqFeatureView::loc_walk`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:91-208
    fn adds(&self) -> impl Iterator<Item = LocAdd<'_>> {
        let mut marks = self.marks.iter().peekable();
        let mut pieces = self.pieces.iter().enumerate().peekable();
        std::iter::from_fn(move || {
            let next = pieces.peek().map_or(u32::MAX, |&(i, _)| idx_u32(i));
            if let Some(m) = marks.next_if(|m| m.at <= next) {
                return Some(m.empty.map_or(LocAdd::Member, LocAdd::Empty));
            }
            pieces.next().map(|(_, p)| LocAdd::Piece(p))
        })
    }

    /// `sequence::GetStrand` without a scope (`s_TestForOverlapEx`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:481-513,1874-1891
    pub(super) fn strand_free(&self) -> i32 {
        if !self.exact && matches!(self.ids, LocIds::Scoped(_)) {
            0
        } else {
            self.strand
        }
    }

    /// The total range of each sub-location of a top-level `mix` (`sub_ranges`, else the range
    /// of each piece) or of each interval of a top-level `packed-int`, which `CompareSubLoc`
    /// compares; none for any other location.
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:688-858
    pub(super) fn sub_loc_ranges(&self) -> impl Iterator<Item = (u64, u64)> + '_ {
        let (stored, pieces): (&[(u64, u64)], &[LocPiece]) = match &self.sub_ranges {
            Some(ranges) => (ranges, &[]),
            None if self.is_complex => (&[], &self.pieces),
            None => (&[], &[]),
        };
        stored
            .iter()
            .copied()
            .chain(pieces.iter().map(LocPiece::range))
    }
}

#[derive(Clone, Debug, Default)]
struct CompactGeneRef {
    locus: Option<Vec<u8>>,
    desc: Option<Vec<u8>>,
    locus_tag: Option<Vec<u8>>,
    first_syn: Option<Vec<u8>>,
    first_db_label: Option<Vec<u8>>,
    maploc: Option<Vec<u8>>,
}

impl CompactGeneRef {
    /// `CGene_ref::GetLabel`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Gene_ref.cpp:57-72
    fn get_label(&self) -> Vec<u8> {
        if let Some(v) = &self.locus {
            return v.clone();
        }
        if let Some(v) = &self.desc {
            return v.clone();
        }
        if let Some(v) = &self.locus_tag {
            return v.clone();
        }
        if let Some(v) = &self.first_syn {
            return v.clone();
        }
        if let Some(v) = &self.first_db_label {
            return v.clone();
        }
        if let Some(v) = &self.maploc {
            return v.clone();
        }
        Vec::new()
    }
}

#[derive(Clone, Debug)]
struct ProtFeature {
    seq_order: usize,
    loc: CompactLoc,
    names: Vec<Vec<u8>>,
    desc: Option<Vec<u8>>,
    first_activity: Option<Vec<u8>>,
    first_db_label: Option<Vec<u8>>,
    processed: i32,
    annot: AnnotKey,
}

impl ProtFeature {
    /// `CProt_ref::GetLabel`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Prot_ref.cpp:62-71
    fn get_label(&self) -> Vec<u8> {
        if let Some(first) = self.names.first() {
            return first.clone();
        }
        if let Some(desc) = &self.desc {
            return desc.clone();
        }
        if let Some(db) = &self.first_db_label {
            return db.clone();
        }
        Vec::new()
    }
}

/// A feature that a CDS may name by Feat-id as its parent in `CFeatTree` (`best_gene_for_cds`):
/// an RNA feature of type mRNA, or an imported feature of the key `C_region`, `V_segment`,
/// `D_segment` or `J_segment`.
#[derive(Clone, Debug)]
struct MrnaFeature {
    /// Whether it is one of the imported keys, which rank below an mRNA as a parent.
    segment: bool,
    loc: CompactLoc,
    /// The local Feat-ids its cross-references name.
    feat_id_xrefs: Vec<FeatObjId>,
    /// The Gene-ref its first cross-reference with gene data gives.
    gene_ref: Option<CompactGeneRef>,
    /// Whether a cross-reference of it has data that is not a Gene-ref.
    other_xref: bool,
    /// Whether its exception text names trans-splicing.
    trans_splicing: bool,
}

/// RNA-ref.type mRNA.
const RNA_TYPE_MRNA: i32 = 2;
/// The keys of the imported features a CDS may name as its parent (`MrnaFeature`).
const SEGMENT_KEYS: [&[u8]; 4] = [b"C_region", b"V_segment", b"D_segment", b"J_segment"];

/// Whether a feature of the data `fchoice` (its value `fval`) is one a CDS may name as its parent
/// by Feat-id (`MrnaFeature`): an imported key of an immunoglobulin segment (`segment`), or an RNA
/// of type mRNA.
fn parent_kind(fchoice: usize, fval: &Value) -> (bool, bool) {
    let segment = fchoice == member::seqfeatdata::IMP.index()
        && matches!(
            fval.member(member::imp_feat::KEY.index()),
            Some(Value::Str(k)) if SEGMENT_KEYS.contains(&k.as_slice())
        );
    let mrna = fchoice == member::seqfeatdata::RNA.index()
        && matches!(
            fval.member(member::rna_ref::TYPE.index()),
            Some(Value::Enum(RNA_TYPE_MRNA))
        );
    (segment, mrna)
}

/// Whether `TseFeatureIndex::extract_feature` records a feature of the data `fchoice` (its value
/// `fval`), which a title may read: a parent a CDS may name (`parent_kind`), a Prot-ref, a gene, a
/// CDS or a BioSource. Of every other feature it notes the Seq-ids alone.
fn recorded_kind(fchoice: usize, fval: &Value) -> bool {
    let (segment, mrna) = parent_kind(fchoice, fval);
    segment || mrna || feature_kind(fchoice)
}

/// Whether a feature of the data `fchoice` is a Prot-ref, a gene, a CDS or a BioSource, which
/// `TseFeatureIndex::extract_feature` records with its location.
fn feature_kind(fchoice: usize) -> bool {
    fchoice == member::seqfeatdata::PROT.index()
        || fchoice == member::seqfeatdata::GENE.index()
        || fchoice == member::seqfeatdata::CDREGION.index()
        || fchoice == member::seqfeatdata::BIOSRC.index()
}

/// Whether the Seq-annots `annots` of a Bioseq hold a feature that the TSE feature index records
/// (`recorded_kind`), in a feature table: no other annotation adds to the index but Seq-ids
/// (`TseFeatureIndex::scan_annots`), which a title reads only to find the Bioseq of a recorded
/// feature's location or of a sequence map's piece.
pub(crate) fn annots_record_features(annots: &[Value]) -> bool {
    annots.iter().any(|annot| {
        match annot
            .member(member::seq_annot::DATA.index())
            .and_then(as_choice)
        {
            Some((choice, feats)) if choice == member::seq_annot::data::FTABLE.index() => {
                as_list(feats).unwrap_or_default().iter().any(|feat| {
                    feat.member(member::seq_feat::DATA.index())
                        .and_then(as_choice)
                        .is_some_and(|(fchoice, fval)| recorded_kind(fchoice, fval))
                })
            }
            _ => false,
        }
    })
}

/// Whether the Seq-annots `annots` of a Bioseq hold a CDS with a product in a feature table: what
/// a CDS that `GetCDSForProduct` may find for the Bioseq needs, read before the TSE feature index
/// tells whether that product is the Bioseq (`TseFeatureIndex::has_cds_for_product`,
/// `asn_source::TableRows`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:2558-2580
pub(crate) fn annots_hold_product_cds(annots: &[Value]) -> bool {
    annots.iter().any(|annot| {
        match annot
            .member(member::seq_annot::DATA.index())
            .and_then(as_choice)
        {
            Some((choice, feats)) if choice == member::seq_annot::data::FTABLE.index() => {
                as_list(feats).unwrap_or_default().iter().any(|feat| {
                    feat.member(member::seq_feat::PRODUCT.index()).is_some()
                        && feat
                            .member(member::seq_feat::DATA.index())
                            .and_then(as_choice)
                            .is_some_and(|(fchoice, _)| {
                                fchoice == member::seqfeatdata::CDREGION.index()
                            })
                })
            }
            _ => false,
        }
    })
}

/// The feature whose gene `overlap_gene` picks: a CDS, or the parent it names. Its address names
/// the feature in the keys of the order ties.
struct PickChild<'a> {
    addr: usize,
    loc: &'a CompactLoc,
    trans_splicing: bool,
}

/// What the chain from a CDS through the parent it names (an mRNA or a segment) gives
/// (`mrna_chain`).
enum MrnaChain {
    /// The gene (an index of `genes`) the parent names.
    Gene(usize),
    /// The CDS has no gene: the parent names a gene that is not among those of the tree, or
    /// suppresses its gene with an empty Gene-ref.
    NoGene,
    /// The gene of the overlap scan of the parent (an index of `mrnas`).
    Mrna(usize),
    /// The gene the CDS has by itself.
    Own,
    /// The gene the CDS has by itself, when no gene other than it touches the CDS or the parent
    /// (an index of `mrnas`).
    OwnIfAlone(usize),
}

#[derive(Clone, Debug)]
struct GeneFeature {
    seq_order: usize,
    feat_ids: Vec<FeatObjId>,
    loc: CompactLoc,
    gene: CompactGeneRef,
    qual_comment_fallback: Vec<u8>,
    annot: AnnotKey,
}

impl GeneFeature {
    /// `feature::GetLabel` with `fFGL_Content` for a `Gene` feature.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:598-600,710-776
    fn content_label(&self) -> Vec<u8> {
        let lbl = self.gene.get_label();
        if !lbl.is_empty() {
            return lbl;
        }
        if !self.qual_comment_fallback.is_empty() {
            return self.qual_comment_fallback.clone();
        }
        b"Gene".to_vec()
    }
}

#[derive(Clone, Debug)]
struct CdsFeature {
    seq_order: usize,
    loc: CompactLoc,
    product: Option<CompactLoc>,
    partial_is_set: bool,
    low_quality_except: bool,
    trans_splicing: bool,
    orf: bool,
    frame: i32,
    xref_prot_label: Option<Vec<u8>>,
    xref_gene: Option<CompactGeneRef>,
    feat_id_xrefs: Vec<FeatObjId>,
    qual_comment_fallback: Vec<u8>,
    annot: AnnotKey,
}

#[derive(Clone, Debug)]
struct BiosrcFeature {
    seq_order: usize,
    loc: CompactLoc,
    taxname: Option<Vec<u8>>,
    has_clone: bool,
    annot: AnnotKey,
}

/// What `CAnnotObjectType_Less` reads of a feature besides its location and data: the
/// `AsFastaString` of its product's Seq-id (`None`: no product; empty: `GetId` of the product
/// is null) and `CCreateFeat::GetFeatLabel` (empty: `HasFeatLabel` is false).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:909-969,1130-1164
#[derive(Clone, Debug, Default)]
struct AnnotKey {
    product: Option<Box<[u8]>>,
    label: Box<[u8]>,
}

impl AnnotKey {
    /// The key of the feature `feat`, whose product is `product` with its Seq-ids interned in
    /// `interner`. Its label joins the quals, the first after `/` and the others after a space,
    /// then the comment after `; `.
    fn of(feat: &Value, product: Option<&CompactLoc>, interner: &SeqIdInterner) -> AnnotKey {
        let product = product.map(|p| {
            let mut fasta = Vec::new();
            if let (true, Some(id)) = (p.exact, p.first_id) {
                label::fasta(interner.id(id), &mut fasta);
            }
            fasta.into_boxed_slice()
        });
        let mut label = Vec::new();
        for q in feat
            .member(member::seq_feat::QUAL.index())
            .and_then(as_list)
            .unwrap_or_default()
        {
            label.push(if label.is_empty() { b'/' } else { b' ' });
            if let Some(Value::Str(name)) = q.member(member::gb_qual::QUAL.index()) {
                label.extend_from_slice(name);
            }
            if let Some(Value::Str(val)) = q.member(member::gb_qual::VAL.index()) {
                if !val.is_empty() {
                    label.push(b'=');
                    label.extend_from_slice(val);
                }
            }
        }
        if let Some(Value::Str(comment)) = feat.member(member::seq_feat::COMMENT.index()) {
            if !label.is_empty() {
                label.extend_from_slice(b"; ");
            }
            label.extend_from_slice(comment);
        }
        AnnotKey {
            product,
            label: label.into_boxed_slice(),
        }
    }

    /// `of` for a feature whose product LOSAT does not index (its Seq-ids are interned apart).
    fn of_unindexed(feat: &Value) -> AnnotKey {
        let mut interner = SeqIdInterner::default();
        let product = feat
            .member(member::seq_feat::PRODUCT.index())
            .map(|p| extract_loc(p, &mut interner));
        AnnotKey::of(feat, product.as_ref(), &interner)
    }
}

/// The feature data `CAnnotObjectType_Less` compares.
#[derive(Clone, Copy)]
enum AnnotData<'a> {
    Gene(&'a CompactGeneRef),
    Cdregion { frame: i32 },
    Prot { processed: i32 },
    Biosrc,
}

impl AnnotData<'_> {
    /// `CSeqFeatData::GetSubtype`.
    ///
    /// NCBI reference (598d8ae6): c++/include/objects/seqfeat/SeqFeatData.hpp:128-139,225,236
    /// NCBI reference (598d8ae6): c++/src/objects/seqfeat/SeqFeatData.cpp:185-197
    fn subtype(self) -> u8 {
        match self {
            AnnotData::Gene(_) => 1,
            AnnotData::Cdregion { .. } => 3,
            AnnotData::Prot { processed } => match processed {
                1 => 5,
                2 => 6,
                3 => 7,
                4 => 8,
                5 => 105,
                _ => 4,
            },
            AnnotData::Biosrc => 94,
        }
    }
}

/// A feature that a `CFeat_CI` finds on one Bioseq, as `CAnnotObject_Less` orders it
/// (`AnnotView::cfeat_ci_cmp`).
#[derive(Clone, Copy)]
struct AnnotView<'a> {
    /// The range of its index key on the Bioseq (`TseFeatureIndex::handle_range_on`).
    range: (u64, u64),
    loc: &'a CompactLoc,
    data: AnnotData<'a>,
    annot: &'a AnnotKey,
    seq_order: usize,
    /// The feature is found by its product (`SetByProduct`): `loc` is the product, and the
    /// order has no step by the product's Seq-id.
    by_product: bool,
}

impl AnnotView<'_> {
    /// `CAnnotObject_Less`: a circular range (from at or past its end) first, then the smallest
    /// start and the longest range; then `CAnnotObjectType_Less`: the minus strand of
    /// `CSeq_loc::GetStrand` last (`strand_free` is reverse just when it is); a `mix` or `packed-int` after a simple location on the plus
    /// strand and before it on the minus strand, two of them by `CompareSubLoc` (`compare_sub_loc`);
    /// the subtype; the frame of a CDS (not set as one), the locus and then the description of a
    /// gene without case; the product (none first, then no Seq-id, then its Seq-id without case);
    /// the label (none first, then without case); and the order in the TSE.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:820-827,1031-1183,1360-1383
    fn cfeat_ci_cmp(&self, y: &AnnotView<'_>) -> std::cmp::Ordering {
        let x = self;
        let circular = |r: (u64, u64)| r.0 >= r.1;
        let minus = is_reverse_strand(x.loc.strand_free());
        circular(y.range)
            .cmp(&circular(x.range))
            .then(x.range.0.cmp(&y.range.0))
            .then(y.range.1.cmp(&x.range.1))
            .then(minus.cmp(&is_reverse_strand(y.loc.strand_free())))
            .then((x.loc.is_complex ^ minus).cmp(&(y.loc.is_complex ^ minus)))
            .then_with(|| {
                if x.loc.is_complex {
                    compare_sub_loc(x.loc.sub_loc_ranges(), y.loc.sub_loc_ranges(), minus)
                } else {
                    std::cmp::Ordering::Equal
                }
            })
            .then(x.data.subtype().cmp(&y.data.subtype()))
            .then_with(|| match (x.data, y.data) {
                (AnnotData::Cdregion { frame: a }, AnnotData::Cdregion { frame: b }) => {
                    let order = |f: i32| if f == 0 { 1 } else { f };
                    order(a).cmp(&order(b))
                }
                (AnnotData::Gene(a), AnnotData::Gene(b)) => {
                    fn text(v: &Option<Vec<u8>>) -> &[u8] {
                        v.as_deref().unwrap_or_default()
                    }
                    cmp_nocase(text(&a.locus), text(&b.locus))
                        .then_with(|| cmp_nocase(text(&a.desc), text(&b.desc)))
                }
                _ => std::cmp::Ordering::Equal,
            })
            .then_with(|| match (&x.annot.product, &y.annot.product) {
                _ if x.by_product => std::cmp::Ordering::Equal,
                (Some(a), Some(b)) => (!a.is_empty())
                    .cmp(&!b.is_empty())
                    .then_with(|| cmp_nocase(a, b)),
                (a, b) => a.is_some().cmp(&b.is_some()),
            })
            .then_with(|| {
                let (a, b) = (&x.annot.label, &y.annot.label);
                (!a.is_empty())
                    .cmp(&!b.is_empty())
                    .then_with(|| cmp_nocase(a, b))
            })
            .then(x.seq_order.cmp(&y.seq_order))
    }
}

impl GeneFeature {
    /// The feature with the range `range` of its index key on a Bioseq (`AnnotView`).
    fn annot_view(&self, range: (u64, u64)) -> AnnotView<'_> {
        AnnotView {
            range,
            loc: &self.loc,
            data: AnnotData::Gene(&self.gene),
            annot: &self.annot,
            seq_order: self.seq_order,
            by_product: false,
        }
    }
}

impl CdsFeature {
    /// The feature with the range `range` of its index key on a Bioseq (`AnnotView`).
    fn annot_view(&self, range: (u64, u64)) -> AnnotView<'_> {
        AnnotView {
            range,
            loc: &self.loc,
            data: AnnotData::Cdregion { frame: self.frame },
            annot: &self.annot,
            seq_order: self.seq_order,
            by_product: false,
        }
    }
}

impl CdsFeature {
    /// The CDS as a feature iterator by product finds it on a Bioseq, with the range `range`
    /// of its product's index key there; `None` for a CDS with no product.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:745-747,1031-1183
    fn product_view(&self, range: (u64, u64)) -> Option<AnnotView<'_>> {
        Some(AnnotView {
            range,
            loc: self.product.as_ref()?,
            data: AnnotData::Cdregion { frame: self.frame },
            annot: &self.annot,
            seq_order: self.seq_order,
            by_product: true,
        })
    }
}

impl ProtFeature {
    /// The feature with the range `range` of its index key on a Bioseq (`AnnotView`).
    fn annot_view(&self, range: (u64, u64)) -> AnnotView<'_> {
        AnnotView {
            range,
            loc: &self.loc,
            data: AnnotData::Prot {
                processed: self.processed,
            },
            annot: &self.annot,
            seq_order: self.seq_order,
            by_product: false,
        }
    }
}

impl BiosrcFeature {
    /// The feature with the range `range` of its index key on a Bioseq (`AnnotView`).
    fn annot_view(&self, range: (u64, u64)) -> AnnotView<'_> {
        AnnotView {
            range,
            loc: &self.loc,
            data: AnnotData::Biosrc,
            annot: &self.annot,
            seq_order: self.seq_order,
            by_product: false,
        }
    }
}

/// `CSeq_loc::CompareSubLoc` of two `mix` or `packed-int` locations by the total ranges of
/// their sub-locations in order: on the plus strand the smallest start and then the longest
/// first, on the minus strand the smallest end and then the shortest first; then the location
/// with fewer sub-locations.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:722-858
pub(super) fn compare_sub_loc(
    mut x: impl Iterator<Item = (u64, u64)>,
    mut y: impl Iterator<Item = (u64, u64)>,
    minus: bool,
) -> std::cmp::Ordering {
    loop {
        let (a, b) = match (x.next(), y.next()) {
            (Some(a), Some(b)) => (a, b),
            (a, b) => return a.is_some().cmp(&b.is_some()),
        };
        let diff = if minus {
            a.1.cmp(&b.1).then(b.0.cmp(&a.0))
        } else {
            a.0.cmp(&b.0).then(b.1.cmp(&a.1))
        };
        if diff.is_ne() {
            return diff;
        }
    }
}

/// Sorted interval index per Bioseq enabling `O(log N + k)` covering-feature lookup
/// (matching NCBI `CFeatTree` / `CFeat_CI` interval-tree complexity rather than `O(N^2)`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:2731-2920
#[derive(Default)]
struct SpanIndex {
    entries: Vec<SpanEntry>,
}

struct SpanEntry {
    min_from: u64,
    max_to: u64,
    prefix_max_to: u64,
    idx: usize,
}

impl SpanIndex {
    fn from_spans(mut entries: Vec<SpanEntry>) -> Self {
        entries.sort_unstable_by_key(|e| (e.min_from, e.idx));
        let mut running_max = 0u64;
        for e in &mut entries {
            if e.max_to > running_max {
                running_max = e.max_to;
            }
            e.prefix_max_to = running_max;
        }
        Self { entries }
    }

    fn iter_ids(&self) -> impl Iterator<Item = usize> + '_ {
        self.entries.iter().map(|e| e.idx)
    }

    /// Calls `f(feat_idx)` for every indexed feature whose total span on this Bioseq
    /// contains `[from, to_open)`.
    fn for_each_covering(&self, from: u64, to_open: u64, mut f: impl FnMut(usize)) {
        let end = self.entries.partition_point(|e| e.min_from <= from);
        for e in self.entries[..end].iter().rev() {
            if e.prefix_max_to < to_open {
                break;
            }
            if e.max_to >= to_open {
                f(e.idx);
            }
        }
    }

    /// Calls `f(feat_idx)` for every indexed feature whose total span on this Bioseq
    /// intersects `[from, to_open)`.
    fn for_each_overlapping(&self, from: u64, to_open: u64, mut f: impl FnMut(usize)) {
        let end = self.entries.partition_point(|e| e.min_from < to_open);
        for e in self.entries[..end].iter().rev() {
            if e.prefix_max_to <= from {
                break;
            }
            if e.max_to > from {
                f(e.idx);
            }
        }
    }
}

/// Compact per-TSE index of Bioseqs and defline-relevant features (`Prot`, `Cdregion`, `Gene`,
/// `Biosrc`), dropping all raw `Seq-annot` `Value` trees immediately during `collect_tree`.
#[derive(Default)]
pub(crate) struct TseFeatureIndex {
    pub(crate) interner: SeqIdInterner,
    pub(crate) id_to_bioseq: HashMap<HandleKey, usize>,
    pub(crate) bioseq_lengths: Vec<Option<u64>>,
    pub(crate) bioseq_seg_locs: HashMap<usize, CompactLoc>,
    next_order: usize,
    prots: Vec<ProtFeature>,
    genes: Vec<GeneFeature>,
    cds: Vec<CdsFeature>,
    biosrcs: Vec<BiosrcFeature>,
    prots_by_bioseq: HashMap<usize, Vec<usize>>,
    genes_by_bioseq: HashMap<usize, SpanIndex>,
    /// Whether `GetStrand` throws for a gene location under one Seq-id (`best_gene_for_cds`).
    gene_loc_throws: bool,
    cds_by_bioseq: HashMap<usize, Vec<usize>>,
    cds_by_product: HashMap<usize, Vec<usize>>,
    biosrcs_by_bioseq: HashMap<usize, SpanIndex>,
    gene_by_feat_id: HashMap<FeatObjId, Vec<usize>>,
    /// The features a CDS may name as its parent (`MrnaFeature`), and by their local Feat-ids
    /// (`mrna_chain`).
    mrnas: Vec<MrnaFeature>,
    mrna_by_feat_id: HashMap<FeatObjId, Vec<usize>>,
    /// The number of Bioseqs of the TSE (keys of unresolved Seq-ids in `seq_key` follow them).
    n_bioseqs: usize,
    /// Per interned Seq-id: the Bioseq the scope finds for it (`resolve_ids`).
    bio_of: Vec<Option<u32>>,
    /// Per interned Seq-id: the Bioseqs whose features include a location on it, as a range of
    /// `attach_bios` (`attach_start[r]..attach_start[r + 1]`).
    attach_start: Vec<u32>,
    attach_bios: Vec<u32>,
    /// Per interned Seq-id: the first Seq-id with its handle (its key when the scope finds none).
    unresolved_key: Vec<u32>,
    /// The interned Seq-ids for which NCBI's scope may find one of several Bioseqs, or none, by
    /// Seq-id, with what it may find (`resolve_ids`).
    ties: Vec<Tie>,
    /// The pick of every tie that a title is made with, and the ties it read (`Scope::bio`).
    tie_state: RefCell<TieState>,
    /// Whether the TSE has Seq-ids that NCBI's object manager holds handles for and LOSAT does
    /// not read: those of `Seq-annot`s other than feature tables (`resolve_ids`).
    unindexed_ids: bool,
    /// The trees and upper-case accessions of the text Seq-ids that are not packed in the
    /// locations and products of the TSE's features of every kind (`accession_name_match`).
    feature_text_ids: Vec<(u8, Box<[u8]>)>,
    /// The same of the segments and references of `seg`, `delta` and `ref` Bioseqs, whose
    /// handles NCBI makes while it makes titles (`MapTextId`).
    map_text_ids: Vec<MapTextId>,
    /// Per Bioseq with a sequence map built from its ext: the pieces of the map in order
    /// (`record_bioseq`, `BioseqFeatureView::walk`).
    map_pieces: HashMap<usize, Box<[MapPiece]>>,
    /// Per Bioseq whose `CSeqMap` NCBI cannot build: the throw of every use of its map
    /// (`record_bioseq`, `BioseqFeatureView::seq_map`).
    map_throws: HashMap<usize, MapThrow>,
    /// Per Bioseq whose `CSeqMap` is built from its `seq-data`: the map's one piece's length
    /// (its `inst` length; `record_bioseq`, `BioseqFeatureView::zero_frame`).
    data_lengths: HashMap<usize, u64>,
    /// Per `ref` Bioseq whose reference has one Seq-id (`CSeq_loc::GetId`): that Seq-id, which
    /// `CSeqdesc_CI` resolves at the start of each of its titles; by the Bioseq's index, up to
    /// the last such Bioseq (`ref_of`).
    ref_ids: Vec<Option<IdRef>>,
    /// Per repr `seg` Bioseq: its ext as `x_GetSegSeqInfoViaCDS` reads it.
    seg_ext: HashMap<usize, SegExt>,
    /// The Bioseqs whose `inst` topology is circular (`record_bioseq`, `overlap_query`).
    circular: Vec<usize>,
    /// The `pir` and `prf` Seq-ids whose name matches the titles made before decide
    /// (`DynamicName`), in `ties` order.
    dynamic: Vec<DynamicName>,
    /// What the titles made so far did that later titles depend on (`begin_title`, `end_title`).
    progress: RefCell<Progress>,
    /// The TSE's segmented-set master (`note_segset_master`).
    segset_master: Option<usize>,
    /// The master's segments as the annotation index knows them (`master_segments`).
    master_segs: MasterSegs,
    /// AutoDef full-feature index, allocated only when an `AutodefOptions` descriptor exists.
    autodef: Option<Box<AutoDefTseData>>,
}

/// The `whole` pieces of the master's map with the Seq-id of each and whether the TSE finds
/// its Bioseq when the entry starts (`Scope::found_at_start`).
fn whole_pieces_at_start<'a>(
    scope: &'a Scope<'_>,
    pieces: &'a [MapPiece],
) -> impl Iterator<Item = (usize, IdRef, Option<bool>)> + 'a {
    pieces
        .iter()
        .enumerate()
        .filter(|(_, p)| p.whole)
        .map(|(i, p)| (i, p.id, scope.found_at_start(p.id)))
}

/// A segment of the segmented-set master as NCBI's `CMasterSeqSegments` holds it: the Seq-id of
/// the reference, whether it is on the minus strand, and the Bioseq the TSE finds for it.
struct MasterSeg {
    id: IdRef,
    minus: bool,
    bio: Option<u32>,
}

/// The segments of the segmented-set master (`CMasterSeqSegments`), in the order of the map's
/// top-level references: empty where NCBI has none (no master, a map from data or one that
/// throws, a segment the TSE does not find), `tied` when a segment's Seq-id is a tie.
#[derive(Default)]
struct MasterSegs {
    segs: Vec<MasterSeg>,
    tied: bool,
}

/// A segment of a Bioseq's sequence map as NCBI's `CSeqMap` builds it (`record_bioseq`): a
/// reference to the Seq-id `id` from `start`, on the minus strand or not, whose length `len` is
/// known except for a `whole` reference (the walks resolve it, `Progress::kept`); or a segment
/// with no range (`empty`): an `empty`, `null` or unset location, a literal (whose `id` is
/// `NO_ID`, as for `null`), or a reference of length zero (`zero_ref`, an interval that ends
/// before it starts), which is still a reference for `HasSegmentOfType` and the walks
/// (`is_ref`). A `gap` is a segment of no range that is not data: a literal without data or
/// with gap data, or an `empty`, `null` or unset location (a gap of length zero).
/// One mapped segment slice from a part Bioseq into a master Bioseq (`CSeqMap`).
#[derive(Clone, Copy)]
pub(super) struct SegMapping {
    pub(super) seg_bio: usize,
    pub(super) seg_from: u64,
    pub(super) seg_to_open: u64,
    pub(super) master_offset: u64,
    pub(super) minus: bool,
}

/// `MapPiece` is one piece of a Bioseq's sequence map (`CSeqMap`): a reference to a Seq-id
/// (`is_ref`), or a gap/literal.
#[derive(Clone, Copy)]
struct MapPiece {
    id: IdRef,
    whole: bool,
    empty: bool,
    zero_ref: bool,
    gap: bool,
    minus: bool,
    start: u64,
    len: Option<u64>,
}

impl MapPiece {
    /// Whether `CSeqMap` made this piece a reference (with a range or of length zero).
    fn is_ref(&self) -> bool {
        !self.empty || self.zero_ref
    }
}

/// The ext of a repr `seg` Bioseq for `x_GetSegSeqInfoViaCDS`: a `seg` ext with the Seq-ids
/// its feature iterator looks up (every Seq-id of the locations but points without any point),
/// or the name of another ext choice (empty when unset), whose `GetSeg` throws.
enum SegExt {
    Seg(Box<[IdRef]>),
    Other(&'static str),
}

/// A Seq-id of a location, or a `null` or unset location (`for_each_loc_seq_id`): whether it is
/// `whole`; whether its range is empty (`empty`, `null` or unset location, an interval that ends
/// before it starts, points without any point); whether it is an interval that ends before it
/// starts (`zero_ref`: a sequence map reference of length zero); whether it is points without
/// any point (no entry in `CHandleRangeMap`); its strand and its start and length (`None` for
/// `whole`); for points with at least one point, the `points` of the `Packed-seqpnt` (its start
/// and length are then those of the first point), of which `CSeqMap` makes one reference each.
#[derive(Clone, Copy)]
struct LocSeg<'a> {
    whole: bool,
    empty: bool,
    zero_ref: bool,
    no_points: bool,
    minus: bool,
    start: u64,
    len: Option<u64>,
    points: Option<&'a Value>,
}

/// A text Seq-id that is not packed in the sequence map of the Bioseq `bio`, by its tree and
/// upper-case accession. NCBI makes its handle only as a title or the entry's start does
/// (`Progress`): `MapKind` says which.
struct MapTextId {
    bio: u32,
    kind: MapKind,
    id: IdRef,
    tree: u8,
    accession: Box<[u8]>,
}

/// How NCBI comes to hold the handle of a `MapTextId` (`Progress`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum MapKind {
    /// The one Seq-id of a `ref` Bioseq's reference: `CSeqdesc_CI` resolves it at the start of
    /// every title of the Bioseq (and of a `ref` Bioseq whose reference finds it).
    RefDesc,
    /// A piece with a range of a sequence map: a feature iterator's walk keeps it when the TSE
    /// finds its Bioseq, `x_GetSegSeqInfoViaCDS` keeps it in any case, and the segmented-set
    /// master's segments are held from the entry's start (`start_entry`).
    Piece,
}

/// A `MapTextId` of a tree of a `DynamicName`.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct MapEvent {
    bio: u32,
    kind: MapKind,
    id: IdRef,
}

/// The name matches of one Seq-id tree of a `DynamicName` and the `MapEvent`s of that tree that
/// may stop them.
type NameTree = (Vec<KeptCandidate>, Vec<MapEvent>);

/// Whether NCBI holds a handle: after every title before that could make it, or after some.
#[derive(Clone, Copy, PartialEq)]
enum Made {
    Maybe,
    Yes,
}

/// A packed `pir` or `prf` accession alone whose name matches (`accession_name_match`) depend on
/// the handles of segments and references that the titles before make: the scope resolves it
/// once, at the first title that reads it, and keeps that Bioseq.
struct DynamicName {
    /// The Bioseqs the scope finds for it whatever the name matches.
    cands: Vec<KeptCandidate>,
    /// The name matches of each tree that no handle the entry starts with blocks, with the
    /// segments and references (`MapTextId`) of its tree with an accession of its prefix.
    trees: Vec<NameTree>,
}

/// What the titles made so far did that later titles depend on.
///
/// The Seq-id handles NCBI's object manager holds on makeblastdb's ASN.1 path, by where it makes
/// them; a handle the scope keeps lasts for the entry. Each source is modeled exactly, or its
/// handles are noted as `Made::Maybe` (an unsure name match: refused only where the outcomes
/// differ):
///
/// - The Bioseqs' Seq-ids, and every feature's location and product, graph location and `locs`
///   region of the entry, from the start of the entry (`held_accessions`, `note_indexed_ids`);
///   the Seq-ids of alignments and Seq-tables, which LOSAT does not read, make every name match
///   unsure (`unindexed_ids`).
/// - The segments with a range of the segmented-set master, from the start of the entry, unless
///   building them fails (`start_entry`).
/// - The reference of a `ref` Bioseq, at the start of each of its titles, and through a reference
///   that is itself a `ref` Bioseq, those that follow (`begin_title`, `resolve_references`).
/// - The walks of the sequence maps by feature iterators (`BioseqFeatureView::walk`: on the
///   Bioseq, by product, on a CDS product in `GetLabel`, on a location in `loc_walk`), level
///   by level: each piece with a range the TSE finds at any depth, and a `whole` piece whose
///   length no walk kept (`kept`) that the TSE does not find, before the throw.
/// - `x_GetSegSeqInfoViaCDS`: every Seq-id of the ext's locations, found or not
///   (`segseq_info_via_cds`), then its location walk.
/// - The suffix's gap walk: only a `whole` piece the TSE does not find, before the throw; the
///   TSE's own lookups keep nothing (`gap_walk`).
/// - The handles a title's own walks may make before it resolves a name: `Maybe` for that title
///   (`title_reach`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:219-246,953-960,1704-1716
/// NCBI reference (598d8ae6): c++/src/objmgr/bioseq_base_info.cpp:175-182
/// NCBI reference (598d8ae6): c++/src/objmgr/seqdesc_ci.cpp:84-96,258-283
/// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1749-1760,1920-1969,2236-2285,3432-3449
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:319-372
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:412-470
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:179-197
#[derive(Default)]
struct Progress {
    /// The Seq-ids of `MapTextId`s whose handles the entry's start or the titles made so far
    /// made.
    handles: HashMap<IdRef, Made>,
    /// Per `DynamicName`: whether a title has read it, which fixes its picks.
    fixed: Vec<Fixed>,
    /// The `whole` segments (Bioseq, index in its `map_pieces`) whose length a walk of the
    /// entry's start or of the titles so far resolved: `CSeqMap` keeps it, so later walks of
    /// the map do not look it up again.
    kept: HashMap<(u32, u32), Made>,
    /// For a segment of `kept` whose Seq-id is a `DynamicName`, the length it was kept with
    /// (`None`: titles or passes kept different ones): what the scope finds for that Seq-id
    /// changes with the titles, the kept length does not. Any other Seq-id finds the same
    /// Bioseq every time, so its length is looked up again.
    kept_lens: HashMap<(u32, u32), Option<u64>>,
    /// Per Bioseq of unset `inst` length: whether the entry's start or the titles so far built
    /// its `CSeqMap`, which its own turn then asks for the length (`unset_length_turn`), and
    /// whether they resolved the map's length (`None`: no walk did).
    maps: HashMap<u32, (Made, Option<Made>)>,
}

/// Whether the scope has resolved a `DynamicName` and keeps what it found.
#[derive(Clone, Copy, PartialEq)]
enum Fixed {
    /// No title has read it.
    No,
    /// A title read it at some picks of the ties it read and not at others: the scope may keep
    /// one of the picks it had then.
    Maybe,
    /// A title read it at every pick: the scope keeps one of the picks it had then.
    Yes,
}

/// What NCBI's scope finds for a Seq-id that no Bioseq of the TSE has.
enum Found {
    None,
    One(u32),
    /// Any of these (`None`: no Bioseq), by an order or a state LOSAT does not know.
    Picks(Vec<Option<u32>>),
    /// What the titles before decide (`DynamicName`, by its index).
    Dynamic(usize),
}

/// A Seq-id for which NCBI's scope may find any of `picks` (`None`: no Bioseq); for a
/// `DynamicName`, its index, whose picks are those of the title being made (`TieState`).
struct Tie {
    id: IdRef,
    picks: Box<[Option<u32>]>,
    dynamic: Option<usize>,
}

/// The pick of every tie (an index into its picks) and whether the title being made read it; the
/// picks of each `DynamicName` for the title being made, whether the pass being made read it, and
/// in how many of the title's `passes` (one per combination of picks) it was read.
#[derive(Default)]
struct TieState {
    pick: Vec<usize>,
    read: Vec<bool>,
    dynamic_picks: Vec<Box<[Option<u32>]>>,
    dynamic_read: Vec<bool>,
    dynamic_passes: Vec<u32>,
    passes: u32,
    /// The Seq-ids whose handles the pass being made made (`note_made`), and in how many passes
    /// of the title each was made.
    made: Vec<IdRef>,
    made_passes: HashMap<IdRef, u32>,
    /// The `whole` segments whose length the pass being made resolved (`Progress::kept`), with
    /// the length for a `DynamicName`'s Seq-id, and in how many passes of the title each was,
    /// with the length those passes kept (`Progress::kept_lens`).
    kept: Vec<((u32, u32), Option<u64>)>,
    kept_passes: HashMap<(u32, u32), u32>,
    kept_lens: HashMap<(u32, u32), Option<u64>>,
    /// The order ties the title being made met (`TseFeatureIndex::order_pick`): tie
    /// `ties.len() + i` of `pick` and `read` is `order[i]`.
    order: Vec<OrderTie>,
}

/// A pick among the features of a lookup (`key`) that NCBI orders in a way LOSAT does not model
/// (`code`): the title is made at each of its `n` picks (`TseFeatureIndex::order_pick`).
struct OrderTie {
    key: Vec<usize>,
    n: usize,
    code: &'static str,
}

impl TieState {
    /// The picks of the tie `t`.
    fn picks<'a>(&'a self, ties: &'a [Tie], t: usize) -> &'a [Option<u32>] {
        match ties[t].dynamic {
            None => &ties[t].picks,
            Some(d) => &self.dynamic_picks[d],
        }
    }

    /// The number of picks of the tie `t`: a Seq-id's (`ties`) or an order tie's.
    fn n_picks(&self, ties: &[Tie], t: usize) -> usize {
        match t.checked_sub(ties.len()) {
            Some(o) => self.order[o].n,
            None => self.picks(ties, t).len(),
        }
    }

    /// The code of the tie `t` when it is an order tie.
    fn order_code(&self, ties: &[Tie], t: usize) -> Option<&'static str> {
        t.checked_sub(ties.len()).map(|o| self.order[o].code)
    }

    /// Counts the pass just made, the `DynamicName`s it read and the handles it made.
    fn end_pass(&mut self) {
        self.passes += 1;
        for (read, passes) in self.dynamic_read.iter_mut().zip(&mut self.dynamic_passes) {
            if std::mem::take(read) {
                *passes += 1;
            }
        }
        let mut made = std::mem::take(&mut self.made);
        made.sort_unstable();
        made.dedup();
        for r in made {
            *self.made_passes.entry(r).or_insert(0) += 1;
        }
        for (k, len) in std::mem::take(&mut self.kept) {
            *self.kept_passes.entry(k).or_insert(0) += 1;
            merge_kept_len(&mut self.kept_lens, k, len);
        }
    }
}

/// The two posts of a segmented-set master's `CMasterSeqSegments` that threw with `message`
/// (`TseFeatureIndex::start_entry`). In LOSAT's words: the exception's class and code that NCBI
/// writes before the message in both lines are left out (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES
/// exception 12). `<< exc` posts the exception as a message of its own, past the diagnostic
/// stream: its text stays where an earlier post left the stream failed; the catch's line that the
/// stream makes then has its header alone.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:803-821
/// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:7859-7942
fn push_segment_set_posts(posts: &mut Vec<Vec<u8>>, message: &[u8]) {
    posts.push(crate::ncbi_exception::post_text_in(
        b"Error: [makeblastdb] ",
        message,
        false,
    ));
    posts.push(crate::ncbi_exception::post_text(
        b"Error: [makeblastdb] ",
        &[b"Segment set cannot be initialized: ".as_slice(), message].concat(),
    ));
}

/// Adds a length piece `k` was kept with to `lens` (`Progress::kept_lens`): `None` once two differ.
fn merge_kept_len(lens: &mut HashMap<(u32, u32), Option<u64>>, k: (u32, u32), len: Option<u64>) {
    let held = lens.entry(k).or_insert(len);
    if *held != len {
        *held = None;
    }
}

/// What the titles made at every pick of the ties they read have in common
/// (`TseFeatureIndex::same_at_every_pick`).
enum Picks<T> {
    /// Every pick gives this title.
    Same(T),
    /// The picks give titles that differ only in what the caller's `same_rest` ignores: the
    /// title of the first pick, the other titles, and the code of the first order tie whose
    /// picks gave another title (`None`: the ties of Seq-ids did).
    TextDiffers(T, Vec<T>, Option<&'static str>),
    /// The picks give titles that differ otherwise, with the code of the order tie whose pick
    /// did (`None`: a tie of Seq-ids).
    Differ(Option<&'static str>),
}

/// Whether the `GetStrand` with the scope of a location waits for the picks of its ties
/// (`Scope::apply_strand`), and whether it is then reversed (`reverse_loc`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Deferred {
    #[default]
    No,
    Strand,
    Reversed,
}

/// A Bioseq Seq-id that NCBI's scope finds for another Seq-id (`GetMatchingHandles`), a handle of
/// its walk (`relation::weak_match_ends`), and its Bioseq.
#[derive(Clone, Copy)]
struct Candidate<'a> {
    bio: u32,
    id: &'a ParsedSeqId,
}

impl Candidate<'_> {
    /// The tree of its handle (`handle_tree`).
    fn tree(&self) -> u8 {
        handle_tree(self.id)
    }
}

/// A `Candidate` that the index keeps past `resolve_ids` (of a `DynamicName`), with its Seq-id.
struct KeptCandidate {
    bio: u32,
    id: ParsedSeqId,
}

impl KeptCandidate {
    fn of(cand: &Candidate<'_>) -> Self {
        KeptCandidate {
            bio: cand.bio,
            id: cand.id.clone(),
        }
    }

    fn candidate(&self) -> Candidate<'_> {
        Candidate {
            bio: self.bio,
            id: &self.id,
        }
    }
}

/// Bioseq Seq-ids by the upper-case hash of a text field (accession or name), for the lookups of
/// `resolve_ids`.
struct FieldIndex<'a> {
    entries: Vec<(u64, u32, &'a ParsedSeqId)>,
}

impl<'a> FieldIndex<'a> {
    fn new(bioseq_ids: &[&'a [ParsedSeqId]], field: fn(&TextseqId) -> Option<&[u8]>) -> Self {
        let mut entries = Vec::new();
        for (bio, ids) in bioseq_ids.iter().enumerate() {
            let bio = u32::try_from(bio).expect("fewer than 2^32 Bioseqs in one TSE");
            for id in ids.iter() {
                if let Some(text) = id.textseq().and_then(field) {
                    entries.push((fold_hash(text), bio, id));
                }
            }
        }
        entries.sort_unstable_by_key(|e| (e.0, e.1));
        Self { entries }
    }

    /// The Bioseq Seq-ids whose field is `text` in any letter case.
    fn find<'s>(
        &'s self,
        text: &'s [u8],
        field: fn(&TextseqId) -> Option<&[u8]>,
    ) -> impl Iterator<Item = (u32, &'a ParsedSeqId)> + 's {
        let hash = fold_hash(text);
        let start = self.entries.partition_point(|e| e.0 < hash);
        self.entries[start..]
            .iter()
            .take_while(move |e| e.0 == hash)
            .filter(move |e| {
                e.2.textseq()
                    .and_then(field)
                    .is_some_and(|t| t.eq_ignore_ascii_case(text))
            })
            .map(|e| (e.1, e.2))
    }
}

/// The unpacked accessions of the text handles which NCBI's object manager holds while it makes
/// the entry's titles (`UnpackedAccessions`): of the Bioseqs, and of the locations and products of
/// the features `feature_text_ids`.
fn held_accessions(
    bioseq_ids: &[&[ParsedSeqId]],
    feature_text_ids: &[(u8, Box<[u8]>)],
) -> UnpackedAccessions {
    UnpackedAccessions::of(
        bioseq_ids
            .iter()
            .flat_map(|ids| ids.iter())
            .filter_map(unpacked_accession)
            .chain(feature_text_ids.iter().cloned()),
    )
}

fn text_accession(text: &TextseqId) -> Option<&[u8]> {
    text.accession.as_deref()
}

fn text_name(text: &TextseqId) -> Option<&[u8]> {
    text.name.as_deref()
}

/// A hash of `bytes` in upper case.
fn fold_hash(bytes: &[u8]) -> u64 {
    let mut hasher = FxHasher::default();
    for &c in bytes {
        hasher.write_u8(c.to_ascii_uppercase());
    }
    hasher.finish()
}

impl TseFeatureIndex {
    /// Registers a Bioseq's length, its sequence map and the locations of its `seg` ext during
    /// `collect_tree`. NCBI's `CSeqMap` is built from `seq-data` when it is set and from the ext
    /// otherwise, whatever the repr, or throws (`map_throw`: no pieces then); `CSeqdesc_CI`
    /// follows the reference of a repr `ref` Bioseq only; `x_GetSegSeqInfoViaCDS` reads the ext
    /// of a repr `seg` Bioseq as `seg` (`SegExt`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:200-290,1286-1435
    /// NCBI reference (598d8ae6): c++/src/objmgr/seqdesc_ci.cpp:84-96
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:735-737,2588-2593
    pub(crate) fn record_bioseq(&mut self, bio_idx: usize, length: Option<u64>, inst: &Value) {
        if self.bioseq_lengths.len() <= bio_idx {
            self.bioseq_lengths.resize(bio_idx + 1, None);
        }
        self.bioseq_lengths[bio_idx] = length;
        if let Some(&Value::Enum(topology::CIRCULAR)) =
            inst.member(member::seq_inst::TOPOLOGY.index())
        {
            self.circular.push(bio_idx);
        }
        let repr = match inst.member(member::seq_inst::REPR.index()) {
            Some(Value::Enum(v)) => *v,
            _ => 0,
        };
        let ext = inst
            .member(member::seq_inst::EXT.index())
            .and_then(as_choice);
        let from_data = inst.member(member::seq_inst::SEQ_DATA.index()).is_some();
        if let Some(t) = map_throw(from_data, ext, repr, length) {
            self.map_throws.insert(bio_idx, t);
        } else if let (true, Some(n)) = (from_data, length) {
            self.data_lengths.insert(bio_idx, n);
        }
        if repr == seq_repr::SEG {
            let other = match ext {
                Some((c, _)) if c == member::seq_ext::SEG.index() => None,
                Some((c, _)) if c == member::seq_ext::REF.index() => Some("ref"),
                Some((c, _)) if c == member::seq_ext::DELTA.index() => Some("delta"),
                Some((c, _)) if c == member::seq_ext::MAP.index() => Some("map"),
                _ => Some(""),
            };
            if let Some(other) = other {
                self.seg_ext.insert(bio_idx, SegExt::Other(other));
            }
        }
        let Some((ext_c, ext_v)) = ext else {
            return;
        };
        let bio = u32::try_from(bio_idx).expect("fewer than 2^32 Bioseqs in one TSE");
        let is_seg = ext_c == member::seq_ext::SEG.index();
        let is_ref = ext_c == member::seq_ext::REF.index();
        // The ext's locations, and for `delta` the literals between them (`None`, with their
        // length and whether they are gaps).
        let items: Vec<(Option<&Value>, u64, bool)> = if is_seg {
            as_list(ext_v)
                .unwrap_or_default()
                .iter()
                .map(|l| (Some(l), 0, false))
                .collect()
        } else if is_ref {
            vec![(Some(ext_v), 0, false)]
        } else if ext_c == member::seq_ext::DELTA.index() {
            as_list(ext_v)
                .unwrap_or_default()
                .iter()
                .filter_map(as_choice)
                .map(|(c, v)| {
                    if c == member::delta_seq::LOC.index() {
                        (Some(v), 0, false)
                    } else {
                        let len = match v.member(member::seq_literal::LENGTH.index()) {
                            Some(Value::Int(n)) => (*n).max(0) as u64,
                            _ => 0,
                        };
                        (None, len, literal_is_gap(v))
                    }
                })
                .collect()
        } else {
            return;
        };
        let mut map = Vec::new();
        let mut ids = Vec::new();
        // Every Seq-id of the ext's locations, points without any point included.
        let mut loc_ids = Vec::new();
        let mut texts = Vec::new();
        let interner = &mut self.interner;
        for &(loc, literal_len, literal_gap) in &items {
            let Some(loc) = loc else {
                map.push(MapPiece {
                    id: NO_ID,
                    whole: false,
                    empty: true,
                    zero_ref: false,
                    gap: literal_gap,
                    minus: false,
                    start: 0,
                    len: Some(literal_len),
                });
                continue;
            };
            for_each_loc_seq_id(loc, &mut |id, seg| {
                let r = id.map_or(NO_ID, |id| interner.intern(id));
                let piece = MapPiece {
                    id: r,
                    whole: seg.whole,
                    empty: seg.empty,
                    zero_ref: seg.zero_ref,
                    gap: seg.empty && !seg.zero_ref,
                    minus: seg.minus,
                    start: seg.start,
                    len: seg.len,
                };
                match seg.points {
                    // `CSeqMap` makes a reference of length 1 for each point of points, and no
                    // segment of points without any point.
                    // NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:1328-1336
                    Some(points) => {
                        for_each_packed_point(points, |pt| {
                            map.push(MapPiece {
                                start: pt.max(0) as u64,
                                ..piece
                            });
                        });
                    }
                    None if seg.no_points => {}
                    None => map.push(piece),
                }
                let Some(id) = id else {
                    return;
                };
                loc_ids.push(r);
                if !seg.no_points {
                    ids.push(r);
                    if let Some(text) = unpacked_accession(id) {
                        texts.push((r, text));
                    }
                }
            });
        }
        // `CSeq_loc::GetId`: one Seq-id for the whole reference, of `empty` parts and points
        // without any point too; `null` and unset parts have none.
        // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:3541-3590
        if is_ref && repr == seq_repr::REF {
            let mut refs = loc_ids.iter().copied();
            if let Some(first) = refs.next() {
                if refs.all(|r| r == first) {
                    if self.ref_ids.len() <= bio_idx {
                        self.ref_ids.resize(bio_idx + 1, None);
                    }
                    self.ref_ids[bio_idx] = Some(first);
                }
            }
        }
        for (r, (tree, accession)) in texts {
            if is_ref && self.ref_of(bio_idx) == Some(r) {
                self.map_text_ids.push(MapTextId {
                    bio,
                    kind: MapKind::RefDesc,
                    id: r,
                    tree,
                    accession: accession.clone(),
                });
            }
            self.map_text_ids.push(MapTextId {
                bio,
                kind: MapKind::Piece,
                id: r,
                tree,
                accession,
            });
        }
        if is_seg {
            // The `mix` of the ext's locations, `empty` ones included (`segseq_info_via_cds`).
            let mut seg_loc = CompactLoc::default();
            for loc in items.iter().filter_map(|(loc, _, _)| *loc) {
                let one = extract_loc(loc, &mut self.interner);
                let at = idx_u32(seg_loc.pieces.len());
                seg_loc.pieces.extend(one.pieces);
                seg_loc.marks.extend(
                    one.marks
                        .into_iter()
                        .map(|m| LocMark { at: m.at + at, ..m }),
                );
            }
            if !seg_loc.pieces.is_empty() || !seg_loc.marks.is_empty() {
                self.bioseq_seg_locs.insert(bio_idx, seg_loc);
            }
            if repr == seq_repr::SEG {
                self.seg_ext
                    .insert(bio_idx, SegExt::Seg(ids.into_boxed_slice()));
            }
        }
        if !from_data && !map.is_empty() && !self.map_throws.contains_key(&bio_idx) {
            self.map_pieces.insert(bio_idx, map.into_boxed_slice());
        }
    }

    /// Notes the TSE's segmented-set master (the first Bioseq of the `segset` that NCBI's
    /// `GetSegSetMaster` reaches from the top through the first entries), whose sequence map
    /// the entry's start builds (`start_entry`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:783-800
    pub(crate) fn note_segset_master(&mut self, master: usize) {
        self.segset_master = Some(master);
    }

    /// What NCBI's scope does when it takes the entry (`AddTopLevelSeqEntry`), before any title:
    /// it indexes the annotations of the whole TSE, and with them builds `CMasterSeqSegments` of
    /// the segmented-set master, which holds the handles of all the master's segments with a
    /// range for the TSE's life. Building it resolves each `whole` segment's length in the TSE
    /// by its matching Seq-ids; at the first the TSE cannot find, it falls back to a lookup
    /// without a scope, which throws: the exception's post and the post of the code that catches
    /// it give two lines, and the half-built object goes with its handles. A master's map that
    /// cannot be built (`MapThrow`) gives the two lines with that throw. The map, once built,
    /// stays with the master: of unset `inst` length, it has resolved the map's length unless a
    /// segment threw (`Progress::maps`). Gives those posts.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:219-246,953-960
    /// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:803-821,822-843
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:359-370,428-433
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:319-332,343-369
    pub(crate) fn start_entry(&self) -> Result<Vec<Vec<u8>>, WriteDbError> {
        let mut posts = Vec::new();
        let Some(master) = self.segset_master else {
            return Ok(posts);
        };
        // NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:803-821
        if let Some(&t) = self.map_throws.get(&master) {
            let message = match Thrown::SeqMap(t).into_error() {
                WriteDbError::Exception(e) => e.text(),
                _ => unreachable!("a map throw is an exception"),
            };
            push_segment_set_posts(&mut posts, &message);
            return Ok(posts);
        }
        let scope = self.scope();
        let mut unknown = None;
        let mut kept = Vec::new();
        let pieces = self.map_pieces.get(&master).map_or(&[][..], |m| &**m);
        for (i, r, found) in whole_pieces_at_start(&scope, pieces) {
            match found {
                Some(true) => kept.push((idx_u32(master), idx_u32(i))),
                Some(false) => {
                    unknown = Some(r);
                    break;
                }
                None => {
                    return Err(WriteDbError::Unsupported(
                        "a segmented set whose master has a whole segment that a pir or prf \
                         accession alone names (NCBI finds it by a name match, which LOSAT does \
                         not decide when the entry starts) is not supported by LOSAT's makeblastdb"
                            .to_string(),
                    ));
                }
            }
        }
        if self.master_segs.tied && self.master_tied_switch() {
            return Err(WriteDbError::Unsupported(
                "a segmented set whose master has a segment named by an accession that more \
                 than one Bioseq of the entry matches, with a feature location that goes from \
                 one segment to a farther one, is not supported by LOSAT's makeblastdb (NCBI adds \
                 the segments between to the feature's ranges by the Bioseq it picks)"
                    .to_string(),
            ));
        }
        if let Some(r) = unknown {
            let mut message = b"Cannot resolve ".to_vec();
            label::fasta(self.interner.id(r), &mut message);
            message.extend_from_slice(b": null scope pointer");
            push_segment_set_posts(&mut posts, &message);
        }
        // The map keeps the lengths it resolved before a throw too.
        // NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:343-372
        let mut progress = self.progress.borrow_mut();
        for k in kept {
            progress.kept.insert(k, Made::Yes);
        }
        if unknown.is_none() {
            for p in pieces.iter().filter(|p| !p.empty) {
                progress.handles.insert(p.id, Made::Yes);
            }
        }
        // The iterator asks the map of a master of unset length for its length first.
        // NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:237-246
        if self.bioseq_lengths.get(master).copied().flatten().is_none() {
            let resolved = unknown.is_none().then_some(Made::Yes);
            progress.maps.insert(idx_u32(master), (Made::Yes, resolved));
        }
        Ok(posts)
    }

    /// The master's segments as NCBI's `CMasterSeqSegments` holds them, for the annotation index
    /// (`handle_range_map` adds the segments a feature's location skips): the top-level
    /// references of the master's map in order, with the Bioseq the TSE finds for each. None
    /// where NCBI has none: no master, a map from data (no references) or one that throws, or a
    /// `whole` segment the TSE does not find (`start_entry`: the construction throws and its
    /// handler drops the object).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:803-821
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:359-370,402-433
    fn master_segments(&self) -> MasterSegs {
        let Some(master) = self.segset_master else {
            return MasterSegs::default();
        };
        let Some(pieces) = self
            .map_pieces
            .get(&master)
            .filter(|_| !self.map_throws.contains_key(&master))
        else {
            return MasterSegs::default();
        };
        let scope = self.scope();
        if whole_pieces_at_start(&scope, pieces).any(|(_, _, found)| found != Some(true)) {
            return MasterSegs::default();
        }
        // The iterator over the map stops at the master's length: a segment that starts at or past
        // it is no segment of the master (a length that is unset or a segment whose length is
        // not known keeps the rest).
        // NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:237-252
        let master_len = self.bioseq_lengths.get(master).copied().flatten();
        let mut at = Some(0u64);
        let mut out = MasterSegs::default();
        for p in pieces {
            if let (Some(pos), Some(len)) = (at, master_len) {
                if pos >= len {
                    break;
                }
            }
            at = at
                .zip(self.piece_length(p))
                .map(|(a, l)| a.saturating_add(l));
            if p.empty || p.id == NO_ID || p.len == Some(0) {
                continue;
            }
            out.tied |= scope.tie(p.id).is_some();
            out.segs.push(MasterSeg {
                id: p.id,
                minus: p.minus,
                bio: self.bio_of[p.id as usize],
            });
        }
        out
    }

    /// The length of a map piece as far as the index knows it: its own, or for a `whole` one the
    /// length of the Bioseq it names.
    fn piece_length(&self, p: &MapPiece) -> Option<u64> {
        p.len.or_else(|| {
            let bio = self.bio_of.get(p.id as usize).copied().flatten()?;
            self.bioseq_lengths.get(bio as usize).copied().flatten()
        })
    }

    /// The segment `CMasterSeqSegments::FindSeg` finds for the Seq-id `q`: the last one that
    /// names it, else the last one whose Bioseq has it among its Seq-ids (the Seq-ids of each
    /// segment's Bioseq are added after all the segments' own).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:359-433
    fn master_seg_of(&self, q: IdRef) -> Option<usize> {
        let segs = &self.master_segs.segs;
        let own = self
            .interner
            .key(q)
            .and_then(|k| self.id_to_bioseq.get(k))
            .map(|&b| idx_u32(b));
        own.and_then(|own| segs.iter().rposition(|s| s.bio == Some(own)))
            .or_else(|| segs.iter().rposition(|s| self.same_handle(s.id, q)))
    }

    /// Whether a feature location under the master's segments goes from one to another that is
    /// not its neighbour in either direction, with the segments tied (`start_entry` refuses
    /// it).
    fn master_tied_switch(&self) -> bool {
        let locs = self.prots.iter().map(|f| &f.loc);
        let locs = locs.chain(self.genes.iter().map(|f| &f.loc));
        let locs = locs.chain(self.biosrcs.iter().map(|f| &f.loc));
        let mut locs = locs.chain(
            self.cds
                .iter()
                .flat_map(|f| [Some(&f.loc), f.product.as_ref()])
                .flatten(),
        );
        locs.any(|loc| {
            let mut ids = loc.adds().filter_map(|a| match a {
                LocAdd::Empty(r) => Some(r),
                LocAdd::Piece(p) => p.id,
                LocAdd::Member => None,
            });
            let mut prev = ids.next();
            ids.any(|r| {
                let far = prev.is_some_and(|q| {
                    !self.same_handle(q, r)
                        && match (self.master_seg_of(q), self.master_seg_of(r)) {
                            (Some(a), Some(b)) => a.abs_diff(b) > 1,
                            _ => false,
                        }
                });
                prev = Some(r);
                far
            })
        })
    }

    /// Scans one `Seq-annot` list and extracts only the four feature types read by
    /// `CDeflineGenerator`. `join_scope` has already stopped on any `NULL` annotation or feature.
    pub(crate) fn scan_annots(&mut self, val: &Value) {
        let Some(annots) = as_list(val) else {
            return;
        };
        for annot in annots {
            let Some((choice, inner)) = annot
                .member(member::seq_annot::DATA.index())
                .and_then(as_choice)
            else {
                continue;
            };
            if choice != member::seq_annot::data::FTABLE.index() {
                self.scan_other_annot(annot, choice, inner);
                continue;
            }
            let Some(feats) = as_list(inner) else {
                continue;
            };
            for feat in feats {
                self.extract_feature(feat);
            }
        }
    }

    /// Notes the Seq-ids that NCBI's object manager indexes a `Seq-annot` other than a feature
    /// table by: each graph's location; the `region` of a `locs` annotation of one location (no
    /// key otherwise); none for `ids`. LOSAT does not read those of alignments and Seq-tables
    /// (`unindexed_ids`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_annot_info.cpp:639-668,795-830,940-986
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_object.cpp:376-421,449-457
    fn scan_other_annot(&mut self, annot: &Value, choice: usize, inner: &Value) {
        if choice == member::seq_annot::data::GRAPH.index() {
            for graph in as_list(inner).unwrap_or_default() {
                if let Some(loc) = graph.member(member::seq_graph::LOC.index()) {
                    self.note_indexed_ids(loc);
                }
            }
        } else if choice == member::seq_annot::data::LOCS.index() {
            if as_list(inner).is_some_and(|locs| locs.len() == 1) {
                let region = annot
                    .member(member::seq_annot::DESC.index())
                    .and_then(as_list)
                    .unwrap_or_default()
                    .iter()
                    .filter_map(as_choice)
                    .find(|(c, _)| *c == member::annotdesc::REGION.index());
                if let Some((_, region)) = region {
                    self.note_indexed_ids(region);
                }
            }
        } else if choice != member::seq_annot::data::IDS.index() {
            self.unindexed_ids = true;
        }
    }

    /// Notes the text Seq-ids of `loc` whose handles NCBI's annotation index keeps: those with a
    /// range that is not empty there (`for_each_loc_seq_id`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_annot_info.cpp:820-830
    fn note_indexed_ids(&mut self, loc: &Value) {
        for_each_loc_seq_id(loc, &mut |id, seg| {
            if let Some(id) = id.filter(|_| !seg.empty) {
                self.feature_text_ids.extend(unpacked_accession(id));
            }
        });
    }

    fn extract_feature(&mut self, feat: &Value) {
        let Some((fchoice, fval)) = feat
            .member(member::seq_feat::DATA.index())
            .and_then(as_choice)
        else {
            self.unindexed_ids = true;
            return;
        };
        // NCBI's object manager indexes every feature by the Seq-ids of its location and product.
        // NCBI reference (598d8ae6): c++/src/objmgr/seq_annot_info.cpp:720-760
        // NCBI reference (598d8ae6): c++/src/objmgr/annot_object.cpp:425-445
        for loc in [
            member::seq_feat::LOCATION.index(),
            member::seq_feat::PRODUCT.index(),
        ] {
            if let Some(loc) = feat.member(loc) {
                self.note_indexed_ids(loc);
            }
        }
        // The parents NCBI lets a CDS name by Feat-id: an RNA feature of type mRNA, and the
        // imported keys of the immunoglobulin segments; a cross-reference to any other feature
        // (another RNA type, another imported key) leaves the gene to the overlap.
        // NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1138-1157
        // NCBI reference (598d8ae6): c++/src/objects/seqfeat/SeqFeatData.cpp:311-327
        let (segment, mrna) = parent_kind(fchoice, fval);
        if segment || mrna {
            let loc = feat
                .member(member::seq_feat::LOCATION.index())
                .map(|l| extract_loc(l, &mut self.interner))
                .unwrap_or_default();
            let mut feat_id_xrefs = Vec::new();
            let mut other_xref = false;
            let mut gene_ref = None;
            for xr in feat
                .member(member::seq_feat::XREF.index())
                .and_then(as_list)
                .unwrap_or_default()
            {
                let data = xr
                    .member(member::seqfeatxref::DATA.index())
                    .and_then(as_choice);
                match xr
                    .member(member::seqfeatxref::ID.index())
                    .and_then(local_feat_id)
                {
                    Some(fid) => feat_id_xrefs.push(fid),
                    None => other_xref |= data.is_none(),
                }
                match data {
                    Some((dc, dv)) if dc == member::seqfeatdata::GENE.index() => {
                        gene_ref.get_or_insert_with(|| extract_gene_ref(dv));
                    }
                    Some(_) => other_xref = true,
                    None => {}
                }
            }
            let trans_splicing = match feat.member(member::seq_feat::EXCEPT_TEXT.index()) {
                Some(Value::Str(t)) => contains_bytes(t, b"trans-splicing"),
                _ => false,
            };
            let at = self.mrnas.len();
            for fid in local_feat_ids(feat) {
                self.mrna_by_feat_id.entry(fid).or_default().push(at);
            }
            self.mrnas.push(MrnaFeature {
                segment,
                loc,
                feat_id_xrefs,
                gene_ref,
                other_xref,
                trans_splicing,
            });
        }
        if !feature_kind(fchoice) {
            return;
        }
        let seq_order = self.next_order;
        self.next_order += 1;
        // NCBI reference (598d8ae6): c++/src/objmgr/annot_object.cpp:425-447
        let except = ExceptMode::of(match feat.member(member::seq_feat::EXCEPT_TEXT.index()) {
            Some(Value::Str(t)) => Some(t.as_slice()),
            _ => None,
        });
        let with_except = |mut loc: CompactLoc| {
            loc.except = except;
            loc
        };
        let loc = feat
            .member(member::seq_feat::LOCATION.index())
            .map(|l| with_except(extract_loc(l, &mut self.interner)))
            .unwrap_or_default();

        if fchoice == member::seqfeatdata::PROT.index() {
            let names = fval
                .member(member::prot_ref::NAME.index())
                .and_then(as_list)
                .map(|list| {
                    list.iter()
                        .filter_map(|v| match v {
                            Value::Str(b) => Some(b.clone()),
                            _ => None,
                        })
                        .collect()
                })
                .unwrap_or_default();
            let desc = match fval.member(member::prot_ref::DESC.index()) {
                Some(Value::Str(b)) => Some(b.clone()),
                _ => None,
            };
            let first_activity = fval
                .member(member::prot_ref::ACTIVITY.index())
                .and_then(as_list)
                .and_then(|list| list.first())
                .and_then(|v| match v {
                    Value::Str(b) => Some(b.clone()),
                    _ => None,
                });
            let first_db_label = fval
                .member(member::prot_ref::DB.index())
                .and_then(as_list)
                .and_then(|list| list.first())
                .and_then(dbtag_label);
            let processed = match fval.member(member::prot_ref::PROCESSED.index()) {
                Some(Value::Enum(v)) => *v,
                _ => 0,
            };
            self.prots.push(ProtFeature {
                seq_order,
                loc,
                names,
                desc,
                first_activity,
                first_db_label,
                processed,
                annot: AnnotKey::of_unindexed(feat),
            });
        } else if fchoice == member::seqfeatdata::GENE.index() {
            // NCBI reference (598d8ae6): c++/src/objmgr/seq_annot_info.cpp:1234-1241
            let feat_ids = local_feat_ids(feat);
            let gene = extract_gene_ref(fval);
            let qual_comment_fallback = extract_qual_comment_fallback(feat);
            self.genes.push(GeneFeature {
                seq_order,
                feat_ids,
                loc,
                gene,
                qual_comment_fallback,
                annot: AnnotKey::of_unindexed(feat),
            });
        } else if fchoice == member::seqfeatdata::CDREGION.index() {
            let product = feat
                .member(member::seq_feat::PRODUCT.index())
                .map(|p| with_except(extract_loc(p, &mut self.interner)));
            let partial_is_set = feat.member(member::seq_feat::PARTIAL.index()).is_some();
            let is_except = matches!(
                feat.member(member::seq_feat::EXCEPT.index()),
                Some(Value::Bool(true))
            );
            let except_text = match feat.member(member::seq_feat::EXCEPT_TEXT.index()) {
                Some(Value::Str(t)) => Some(t.as_slice()),
                _ => None,
            };
            let low_quality_except =
                is_except && except_text.is_some_and(cds_except_is_low_quality);
            let trans_splicing = except_text.is_some_and(|t| contains_bytes(t, b"trans-splicing"));
            let orf = matches!(
                fval.member(member::cdregion::ORF.index()),
                Some(Value::Bool(true))
            );
            let frame = match fval.member(member::cdregion::FRAME.index()) {
                Some(Value::Enum(v)) => *v,
                _ => 0,
            };
            let mut xref_prot_label = None;
            let mut xref_gene = None;
            let mut feat_id_xrefs = Vec::new();
            if let Some(xrefs) = feat
                .member(member::seq_feat::XREF.index())
                .and_then(as_list)
            {
                for xr in xrefs {
                    if let Some(fid) = xr
                        .member(member::seqfeatxref::ID.index())
                        .and_then(local_feat_id)
                    {
                        feat_id_xrefs.push(fid);
                    }
                    if let Some((dc, dv)) = xr
                        .member(member::seqfeatxref::DATA.index())
                        .and_then(as_choice)
                    {
                        if dc == member::seqfeatdata::PROT.index() {
                            xref_prot_label = Some(prot_ref_label(dv));
                        } else if dc == member::seqfeatdata::GENE.index() {
                            xref_gene = Some(extract_gene_ref(dv));
                        }
                    }
                }
            }
            let qual_comment_fallback = extract_qual_comment_fallback(feat);
            let annot = AnnotKey::of(feat, product.as_ref(), &self.interner);
            self.cds.push(CdsFeature {
                seq_order,
                loc,
                product,
                partial_is_set,
                low_quality_except,
                trans_splicing,
                orf,
                frame,
                xref_prot_label,
                xref_gene,
                feat_id_xrefs,
                qual_comment_fallback,
                annot,
            });
        } else if fchoice == member::seqfeatdata::BIOSRC.index() {
            let taxname = fval
                .member(member::biosource::ORG.index())
                .and_then(|o| o.member(member::org_ref::TAXNAME.index()))
                .and_then(|v| match v {
                    Value::Str(b) => Some(b.clone()),
                    _ => None,
                });
            let has_clone = fval
                .member(member::biosource::SUBTYPE.index())
                .and_then(as_list)
                .is_some_and(|subs| {
                    subs.iter().any(|sbs| {
                        matches!(
                            sbs.member(member::subsource::SUBTYPE.index()),
                            Some(Value::Enum(subsource::CLONE))
                        ) && sbs.member(member::subsource::NAME.index()).is_some()
                    })
                });
            self.biosrcs.push(BiosrcFeature {
                seq_order,
                loc,
                taxname,
                has_clone,
                annot: AnnotKey::of_unindexed(feat),
            });
        }
    }

    /// Finds for every interned Seq-id the Bioseq that NCBI's scope finds (`x_GetSeqMatch`: the
    /// Bioseq with its handle, else the best of `GetMatchingHandles` with weak matching) and the
    /// Bioseqs whose features include a location on it (`GetTSESetWithAnnots`: the reverse
    /// matches of each Bioseq Seq-id in its own tree).
    ///
    /// The scope finds for a text Seq-id X that no Bioseq has, in every text tree: the Bioseq
    /// Seq-ids Y with the accession of X in any letter case and, when X has a version, that
    /// version; when X has a name, the Y with that name in any letter case (not when both have an
    /// accession) and, when X has a release, that release (a `swissprot` Y without one also for
    /// `reviewed` and `unreviewed`); when X is a `pir` or `prf` accession alone, the Y that are
    /// that text as a name alone, in a tree with no handle of an accession that is not packed and
    /// starts with the prefix of X when X is packed. A PDB X finds the Y of its molecule and
    /// chain, those with its release date when X has one. Of several Bioseqs, the scope walks the
    /// handles of their Y in order, the packed ones before the others, and skips one that the one
    /// it took is better than (`IsBetter`: a version over none or a higher one, within one tree;
    /// `relation::weak_match_ends`); where the order of handles in memory decides, each Bioseq
    /// the walk may end at is a pick of a tie (`ties`), as are both outcomes of a packed `pir` or
    /// `prf` X where Seq-ids LOSAT does not intern could hold such an accession
    /// (`unindexed_ids`). A `local` Seq-id finds the integer of its number string and the reverse,
    /// a `general` one the same within its database.
    ///
    /// A feature location on a text Seq-id X is under a Bioseq Seq-id Y of the tree of X with its
    /// accession in any letter case when X has no version or the version of Y; on a PDB Seq-id
    /// without a release date, under a Y of its molecule and chain with one; on another Seq-id,
    /// under the Bioseq with its handle.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
    /// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_mapper.cpp:186-211,301-311
    /// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1161-1200,1245-1295
    /// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1355-1394,1438-1510
    /// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1564-1625,1845-1890,2034-2058
    /// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:2696-2760,3467-3481,3552-3615
    /// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.hpp:440-442
    /// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1019-1056
    fn resolve_ids(&mut self, bioseq_ids: &[&[ParsedSeqId]]) {
        self.n_bioseqs = bioseq_ids.len();
        let n = self.interner.ids.len();
        if n == 0 {
            return;
        }
        let accessions = FieldIndex::new(bioseq_ids, text_accession);
        let mut names: Option<FieldIndex<'_>> = None;
        let mut pdbs: Option<PdbIndex<'_>> = None;
        let mut bio_of = Vec::with_capacity(n);
        let mut attach_start = Vec::with_capacity(n + 1);
        let mut attach_bios = Vec::with_capacity(n);
        let mut first_with_key: FxHashMap<&HandleKey, u32> = FxHashMap::default();
        let mut unresolved_key = Vec::with_capacity(n);
        let mut ties = Vec::new();
        let mut dynamic = Vec::new();
        let mut blockers: Option<UnpackedAccessions> = None;
        self.map_text_ids.sort_unstable_by(|a, b| {
            (a.tree, &a.accession, a.bio).cmp(&(b.tree, &b.accession, b.bio))
        });
        let mut cands: Vec<Candidate<'_>> = Vec::new();
        let mut name_cands: Vec<Candidate<'_>> = Vec::new();
        let bio_with_id = |id: &ParsedSeqId| match mask_handle_key(id) {
            Ok(Some(key)) => self
                .id_to_bioseq
                .get(&HandleKey::Bytes(key))
                .map(|&b| idx_u32(b)),
            _ => None,
        };
        for (r, id) in self.interner.ids.iter().enumerate() {
            let r32 = idx_u32(r);
            let key = self.interner.keys[r].as_ref();
            let own = key
                .and_then(|k| self.id_to_bioseq.get(k))
                .map(|&b| idx_u32(b));
            unresolved_key.push(match key {
                Some(k) => *first_with_key.entry(k).or_insert(r32),
                None => r32,
            });
            let start = attach_bios.len();
            attach_start.push(idx_u32(start));
            attach_bios.extend(own);
            cands.clear();
            let found = match id {
                ParsedSeqId::Local(tag) => Found::of(own.or_else(|| {
                    let other = match tag {
                        ObjectId::Id(number) => ObjectId::Str(number.to_string().into_bytes()),
                        ObjectId::Str(_) => {
                            ObjectId::Id(object_id_number(tag).and_then(|v| i32::try_from(v).ok())?)
                        }
                    };
                    bio_with_id(&ParsedSeqId::Local(other))
                })),
                ParsedSeqId::General(dbtag) => Found::of(own.or_else(|| {
                    let other = match &dbtag.tag {
                        ObjectId::Id(number) if *number >= 0 => {
                            ObjectId::Str(number.to_string().into_bytes())
                        }
                        ObjectId::Id(_) => return None,
                        ObjectId::Str(text) => ObjectId::Id(canonical_non_negative(text)?),
                    };
                    bio_with_id(&ParsedSeqId::General(Dbtag {
                        db: dbtag.db.clone(),
                        tag: other,
                    }))
                })),
                ParsedSeqId::Pdb(pdb) => {
                    let pdbs = pdbs.get_or_insert_with(|| PdbIndex::new(bioseq_ids));
                    let stored = pdb_stored(pdb);
                    if stored.rel.is_none() {
                        for &bio in pdbs.dated.get(&pdb_str_key(&stored)).into_iter().flatten() {
                            if !attach_bios[start..].contains(&bio) {
                                attach_bios.push(bio);
                            }
                        }
                    }
                    match own {
                        Some(bio) => Found::One(bio),
                        None => {
                            for &(bio, ref rel, y) in
                                pdbs.stored.get(&pdb_str_key(pdb)).into_iter().flatten()
                            {
                                if pdb.rel.is_none() || (rel.is_some() && *rel == pdb.rel) {
                                    cands.push(Candidate { bio, id: y });
                                }
                            }
                            pick_candidate(&cands)
                        }
                    }
                }
                _ => match id.textseq() {
                    None => Found::of(own),
                    Some(text) => {
                        let tree = handle_tree(id);
                        if let Some(acc) = text.accession.as_deref() {
                            for (bio, y) in accessions.find(acc, text_accession) {
                                let y_text = y.textseq().expect("a text Seq-id");
                                if text.version.is_some() && text.version != y_text.version {
                                    continue;
                                }
                                let y_tree = handle_tree(y);
                                if y_tree == tree && !attach_bios[start..].contains(&bio) {
                                    attach_bios.push(bio);
                                }
                                cands.push(Candidate { bio, id: y });
                            }
                        }
                        if let Some(bio) = own {
                            Found::One(bio)
                        } else {
                            if let Some(name) = text.name.as_deref() {
                                let names = names
                                    .get_or_insert_with(|| FieldIndex::new(bioseq_ids, text_name));
                                for (bio, y) in names.find(name, text_name) {
                                    let y_text = y.textseq().expect("a text Seq-id");
                                    if text.accession.is_some() && y_text.accession.is_some() {
                                        continue;
                                    }
                                    if let Some(rel) = &text.release {
                                        let default_swissprot = y_text.release.is_none()
                                            && matches!(y, ParsedSeqId::Swissprot(_))
                                            && matches!(
                                                rel.as_slice(),
                                                b"reviewed" | b"unreviewed"
                                            );
                                        if !default_swissprot
                                            && y_text.release.as_ref() != Some(rel)
                                        {
                                            continue;
                                        }
                                    }
                                    cands.push(Candidate { bio, id: y });
                                }
                            }
                            name_cands.clear();
                            if let (
                                ParsedSeqId::Pir(_) | ParsedSeqId::Prf(_),
                                Some(acc),
                                None,
                                None,
                                None,
                            ) = (id, &text.accession, text.version, &text.name, &text.release)
                            {
                                let names = names
                                    .get_or_insert_with(|| FieldIndex::new(bioseq_ids, text_name));
                                for (bio, y) in names.find(acc, text_name) {
                                    let y_text = y.textseq().expect("a text Seq-id");
                                    if y_text.accession.is_none()
                                        && y_text.version.is_none()
                                        && y_text.release.is_none()
                                    {
                                        name_cands.push(Candidate { bio, id: y });
                                    }
                                }
                            }
                            match textseq_pack_prefix(text) {
                                Some(prefix) if !name_cands.is_empty() => {
                                    let blockers = blockers.get_or_insert_with(|| {
                                        held_accessions(bioseq_ids, &self.feature_text_ids)
                                    });
                                    let (unsure, trees) = self.accession_name_match(
                                        blockers,
                                        prefix,
                                        &mut name_cands,
                                    );
                                    cands.append(&mut name_cands);
                                    if trees.is_empty() {
                                        pick_candidate_unsure(&cands, &unsure)
                                    } else {
                                        dynamic.push(DynamicName {
                                            cands: cands.iter().map(KeptCandidate::of).collect(),
                                            trees,
                                        });
                                        Found::Dynamic(dynamic.len() - 1)
                                    }
                                }
                                _ => {
                                    cands.append(&mut name_cands);
                                    pick_candidate(&cands)
                                }
                            }
                        }
                    }
                },
            };
            match found {
                Found::None => bio_of.push(None),
                Found::One(bio) => bio_of.push(Some(bio)),
                Found::Picks(picks) => {
                    bio_of.push(picks[0]);
                    ties.push(Tie {
                        id: r32,
                        picks: picks.into_boxed_slice(),
                        dynamic: None,
                    });
                }
                Found::Dynamic(d) => {
                    bio_of.push(None);
                    ties.push(Tie {
                        id: r32,
                        picks: Box::default(),
                        dynamic: Some(d),
                    });
                }
            }
        }
        attach_start.push(idx_u32(attach_bios.len()));
        self.attach_start = attach_start;
        self.attach_bios = attach_bios;
        self.unresolved_key = unresolved_key;
        self.drop_symmetric_ties(&mut ties, &mut bio_of, &dynamic);
        self.bio_of = bio_of;
        let n_ties = ties.len();
        let n_dynamic = dynamic.len();
        self.ties = ties;
        self.dynamic = dynamic;
        self.progress.get_mut().fixed = vec![Fixed::No; n_dynamic];
        // Before any title, no segment or reference has a handle: every tree's name matches count.
        let dynamic_picks = self
            .dynamic
            .iter()
            .map(|d| {
                let named = d.trees.iter().flat_map(|(cands, _)| cands);
                let all: Vec<Candidate<'_>> = d
                    .cands
                    .iter()
                    .chain(named)
                    .map(KeptCandidate::candidate)
                    .collect();
                found_picks(pick_candidate(&all))
            })
            .collect();
        self.tie_state = RefCell::new(TieState {
            pick: vec![0; n_ties],
            read: vec![false; n_ties],
            dynamic_picks,
            dynamic_read: vec![false; n_dynamic],
            dynamic_passes: vec![0; n_dynamic],
            passes: 0,
            made: Vec::new(),
            made_passes: HashMap::new(),
            kept: Vec::new(),
            kept_passes: HashMap::new(),
            kept_lens: HashMap::new(),
            order: Vec::new(),
        });
    }

    /// Fixes at its first pick every tie whose picks no title can tell apart: Bioseqs (not
    /// `None`) of one length that no feature is on (`attached`), that are not segmented, that no
    /// other Seq-id finds and that no other tie may pick. Swapping two such Bioseqs everywhere
    /// changes nothing a title reads (their features, lengths, the Bioseqs other Seq-ids find,
    /// and which Seq-ids find one Bioseq), so every pick of the tie gives the same title.
    fn drop_symmetric_ties(
        &self,
        ties: &mut Vec<Tie>,
        bio_of: &mut [Option<u32>],
        dynamic: &[DynamicName],
    ) {
        if ties.is_empty() {
            return;
        }
        // How many times each Bioseq may be found: by a Seq-id that is not a tie, or as a pick.
        let mut uses = vec![0u32; self.n_bioseqs];
        let mut is_tie = vec![false; bio_of.len()];
        for t in ties.iter() {
            is_tie[t.id as usize] = true;
            for &bio in t.picks.iter().flatten() {
                uses[bio as usize] += 1;
            }
        }
        for (r, bio) in bio_of.iter().enumerate() {
            if let (false, Some(bio)) = (is_tie[r], bio) {
                uses[*bio as usize] += 2;
            }
        }
        for d in dynamic {
            let named = d.trees.iter().flat_map(|(cands, _)| cands);
            for c in d.cands.iter().chain(named) {
                uses[c.bio as usize] += 2;
            }
        }
        let mut featured = vec![false; self.n_bioseqs];
        for &bio in &self.attach_bios {
            featured[bio as usize] = true;
        }
        let interchangeable = |bio: Option<u32>, length: Option<u64>| {
            bio.is_some_and(|bio| {
                let b = bio as usize;
                uses[b] == 1
                    && !featured[b]
                    && !self.bioseq_seg_locs.contains_key(&b)
                    && !self.map_pieces.contains_key(&b)
                    && !self.map_throws.contains_key(&b)
                    && self.bioseq_lengths.get(b).copied().flatten() == length
            })
        };
        ties.retain(|t| {
            let Some(&Some(first)) = t.picks.first() else {
                return true;
            };
            let length = self.bioseq_lengths.get(first as usize).copied().flatten();
            if t.dynamic.is_none() && t.picks.iter().all(|&b| interchangeable(b, length)) {
                bio_of[t.id as usize] = Some(first);
                false
            } else {
                true
            }
        });
    }

    /// Keeps of the name matches `name_cands` of a packed `pir` or `prf` accession with the
    /// prefix `prefix` those that NCBI's `FindMatch` takes: in a tree where no handle has an
    /// accession that is not packed and starts with `prefix` in any letter case
    /// (`UnpackedAccessions::blocks`: the first such accession at or after `prefix` sends the
    /// search to the accessions). `held` are the
    /// accessions of the handles the entry holds from the start (`held_accessions`). Moves out
    /// and gives the name matches that stay unsure, all of them where Seq-ids LOSAT does not read
    /// may hold such an accession (`unindexed_ids`), and, by tree, those of the trees where
    /// sequence maps hold one whose handle the entry's start or a title may make (`MapTextId`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1161-1200,1438-1490
    fn accession_name_match<'a>(
        &self,
        held: &UnpackedAccessions,
        prefix: &[u8],
        name_cands: &mut Vec<Candidate<'a>>,
    ) -> (Vec<Candidate<'a>>, Vec<NameTree>) {
        let prefix = prefix.to_ascii_uppercase();
        let mut open_trees: Vec<u8> = name_cands.iter().map(Candidate::tree).collect();
        open_trees.sort_unstable();
        open_trees.dedup();
        open_trees.retain(|&tree| !held.blocks(tree, &prefix));
        name_cands.retain(|c| open_trees.contains(&c.tree()));
        if self.unindexed_ids {
            return (std::mem::take(name_cands), Vec::new());
        }
        let map = &self.map_text_ids;
        let mut trees = Vec::new();
        for tree in open_trees {
            let at = map.partition_point(|m| (m.tree, &m.accession[..]) < (tree, &prefix[..]));
            let mut events: Vec<MapEvent> = map[at..]
                .iter()
                .take_while(|m| m.tree == tree && m.accession.starts_with(&prefix))
                .map(|m| MapEvent {
                    bio: m.bio,
                    kind: m.kind,
                    id: m.id,
                })
                .collect();
            if events.is_empty() {
                continue;
            }
            events.sort_unstable();
            events.dedup();
            let (in_tree, rest): (Vec<Candidate<'a>>, Vec<Candidate<'a>>) =
                name_cands.drain(..).partition(|c| c.tree() == tree);
            *name_cands = rest;
            trees.push((in_tree.iter().map(KeptCandidate::of).collect(), events));
        }
        (Vec::new(), trees)
    }

    /// The Bioseqs whose features include a location on the interned Seq-id `r`.
    fn attached(&self, r: IdRef) -> &[u32] {
        let r = r as usize;
        &self.attach_bios[self.attach_start[r] as usize..self.attach_start[r + 1] as usize]
    }

    /// The Bioseq the scope finds for the interned Seq-id `r` (`Scope::bio`).
    fn bio_of(&self, r: IdRef) -> Option<usize> {
        self.scope().bio(r).map(|b| b as usize)
    }

    /// `GetStrand` of `loc` with the scope (`Scope::strand`).
    fn loc_strand(&self, loc: &CompactLoc) -> i32 {
        self.scope().strand(loc)
    }

    /// Makes a title with `make` at the first pick of every tie and, when it read ties (of
    /// Seq-ids or order ties, `order_pick`), again at every combination of the picks of the ties
    /// it read; gives the first title and whether all are the same (NCBI makes one of them,
    /// `Picks::Same`), differ only where `same_rest` holds (`Picks::TextDiffers`: the passes go
    /// on, so what they make stays complete), or differ otherwise (`Picks::Differ`).
    fn same_at_every_pick<T: PartialEq>(
        &self,
        mut make: impl FnMut() -> T,
        same_rest: impl Fn(&T, &T) -> bool,
    ) -> Picks<T> {
        let n_ties = self.ties.len();
        {
            let mut state = self.tie_state.borrow_mut();
            state.order.clear();
            state.pick.truncate(n_ties);
            state.read.truncate(n_ties);
        }
        let set_picks = |read: &[usize], digits: &[usize]| {
            let mut state = self.tie_state.borrow_mut();
            state.pick.iter_mut().for_each(|p| *p = 0);
            state.read.iter_mut().for_each(|r| *r = false);
            for (&t, &d) in read.iter().zip(digits) {
                state.pick[t] = d;
            }
        };
        let newly_read = |read: &[usize]| -> Vec<usize> {
            let state = self.tie_state.borrow();
            (0..state.read.len())
                .filter(|t| state.read[*t] && !read.contains(t))
                .collect()
        };
        set_picks(&[], &[]);
        let first = make();
        self.tie_state.borrow_mut().end_pass();
        let mut read = newly_read(&[]);
        let mut same = true;
        let mut others: Vec<T> = Vec::new();
        let mut reason = None;
        'restart: while !read.is_empty() {
            let mut digits = vec![0usize; read.len()];
            loop {
                let mut k = 0;
                loop {
                    if k == digits.len() {
                        break 'restart;
                    }
                    digits[k] += 1;
                    let n_picks = self.tie_state.borrow().n_picks(&self.ties, read[k]);
                    if digits[k] < n_picks {
                        break;
                    }
                    digits[k] = 0;
                    k += 1;
                }
                set_picks(&read, &digits);
                let title = make();
                self.tie_state.borrow_mut().end_pass();
                if title != first {
                    let code = {
                        let state = self.tie_state.borrow();
                        read.iter()
                            .zip(&digits)
                            .filter(|&(_, &d)| d > 0)
                            .find_map(|(&t, _)| state.order_code(&self.ties, t))
                    };
                    if !same_rest(&title, &first) {
                        reason = code.or(reason);
                        same = false;
                        break 'restart;
                    }
                    reason = reason.or(code);
                    if !others.contains(&title) {
                        others.push(title);
                    }
                }
                let new = newly_read(&read);
                if !new.is_empty() {
                    read.extend(new);
                    continue 'restart;
                }
            }
        }
        set_picks(&[], &[]);
        match (same, others.is_empty()) {
            (false, _) => Picks::Differ(reason),
            (true, false) => Picks::TextDiffers(first, others, reason),
            (true, true) => Picks::Same(first),
        }
    }

    /// The pick that the title is made with of the order tie of the lookup `key` with `n` picks
    /// (`OrderTie`, with `code`), noting that the title read it (`same_at_every_pick` then makes
    /// the title at each of them).
    fn order_pick(&self, key: Vec<usize>, n: usize, code: &'static str) -> usize {
        let mut state = self.tie_state.borrow_mut();
        let o = match state.order.iter().position(|o| o.key == key && o.n == n) {
            Some(o) => o,
            None => {
                state.order.push(OrderTie { key, n, code });
                state.pick.push(0);
                state.read.push(false);
                state.order.len() - 1
            }
        };
        let t = self.ties.len() + o;
        state.read[t] = true;
        state.pick[t]
    }

    /// What `choose` gives for the `odd.len()` candidates of a lookup (`key`) in the order NCBI
    /// puts them in, where `choose` takes an order (indices into the candidates, which come in
    /// LOSAT's order) and gives the first of the least in it (of those it can pick at all) under
    /// a strict weak order of values that each candidate has alone. When LOSAT does not model the
    /// place of some candidates (`odd`, with `code`), NCBI may put each of them anywhere, and
    /// LOSAT's value of such a candidate may be other than NCBI's too: the picks are the choice
    /// among the other candidates (among all when every one is odd) and each odd candidate alone,
    /// and the title is made at each (`order_pick`).
    /// That set holds NCBI's pick in every such order: when it is an odd candidate it is one of
    /// the picks, and when it is another candidate, its value is the least of all and so of the
    /// others, and every other before it in NCBI's order (which keeps the others' order) has a
    /// greater value, so it is the choice among the others. An odd candidate never changes which
    /// of the others wins, since the order of values does not depend on the candidates beside
    /// them. Where NCBI's order of values may not be strict weak, every candidate is odd
    /// (`label_sort_odd`).
    fn odd_order_pick<R: PartialEq>(
        &self,
        mut key: Vec<usize>,
        code: Option<&'static str>,
        odd: &[bool],
        choose: impl Fn(&[usize]) -> R,
    ) -> R {
        let n = odd.len();
        let code = match code {
            Some(code) if n > 1 && odd.contains(&true) => code,
            _ => return choose(&(0..n).collect::<Vec<_>>()),
        };
        let mut others: Vec<usize> = (0..n).filter(|&i| !odd[i]).collect();
        if others.is_empty() {
            others = (0..n).collect();
        }
        let mut picks = vec![choose(&others)];
        for c in (0..n).filter(|&i| odd[i]) {
            let pick = choose(&[c]);
            if !picks.contains(&pick) {
                picks.push(pick);
            }
        }
        if picks.len() == 1 {
            return picks.swap_remove(0);
        }
        key.push(n);
        let p = self.order_pick(key, picks.len(), code);
        picks.swap_remove(p)
    }

    /// Sets the picks of every `DynamicName` for the title of Bioseq `bio_idx`: those of the
    /// title that first read it at every pick (the scope keeps what it found), else what the
    /// scope finds now (with those it may have kept, `Fixed::Maybe`).
    /// In a tree whose sequence maps hold an accession of its prefix (`MapEvent`), the name
    /// matches count while no such handle exists (`Progress::handles`). A `ref` Bioseq's title
    /// makes the handle of its reference before it reads anything; the handles this title's own
    /// walks may make before it resolves a name (`title_reach`) leave both outcomes.
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1161-1200,1438-1490
    /// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
    /// NCBI reference (598d8ae6): c++/src/objmgr/seqdesc_ci.cpp:84-96,129-138
    fn begin_title(&self, bio_idx: usize) {
        if self.dynamic.is_empty() {
            return;
        }
        let mut progress = self.progress.borrow_mut();
        if let Some(r) = self.ref_of(bio_idx) {
            progress.handles.insert(r, Made::Yes);
        }
        let own = self.title_reach(bio_idx);
        let mut state = self.tie_state.borrow_mut();
        state.passes = 0;
        state.dynamic_read.fill(false);
        state.dynamic_passes.fill(0);
        state.made.clear();
        state.made_passes.clear();
        state.kept.clear();
        state.kept_passes.clear();
        state.kept_lens.clear();
        for (d, name) in self.dynamic.iter().enumerate() {
            if progress.fixed[d] == Fixed::Yes {
                continue;
            }
            let mut taken: Vec<Candidate<'_>> =
                name.cands.iter().map(KeptCandidate::candidate).collect();
            let mut unsure = Vec::new();
            for (cands, events) in &name.trees {
                let made = events
                    .iter()
                    .map(|e| match progress.handles.get(&e.id) {
                        Some(Made::Yes) => 2,
                        Some(Made::Maybe) => 1,
                        None if own.contains(&e.id) => 1,
                        None => 0,
                    })
                    .max()
                    .unwrap_or(0);
                let cands = cands.iter().map(KeptCandidate::candidate);
                match made {
                    2 => {}
                    1 => unsure.extend(cands),
                    _ => taken.extend(cands),
                }
            }
            let now = found_picks(pick_candidate_unsure(&taken, &unsure));
            state.dynamic_picks[d] = if progress.fixed[d] == Fixed::Maybe {
                let mut picks = state.dynamic_picks[d].to_vec();
                now.iter().for_each(|p| {
                    if !picks.contains(p) {
                        picks.push(*p);
                    }
                });
                picks.into_boxed_slice()
            } else {
                now
            };
        }
    }

    /// Notes what the title just made did that later titles depend on: the handles its passes
    /// made (in every pass, or in some) and the `DynamicName`s it read, whose picks the scope
    /// keeps.
    fn end_title(&self) {
        if self.dynamic.is_empty() {
            return;
        }
        let mut progress = self.progress.borrow_mut();
        let state = self.tie_state.borrow();
        for (&r, &n) in &state.made_passes {
            let made = if n == state.passes {
                Made::Yes
            } else {
                Made::Maybe
            };
            let held = progress.handles.entry(r).or_insert(made);
            if made == Made::Yes {
                *held = Made::Yes;
            }
        }
        for (&k, &n) in &state.kept_passes {
            let kept = if n == state.passes {
                Made::Yes
            } else {
                Made::Maybe
            };
            let held = progress.kept.entry(k).or_insert(kept);
            if kept == Made::Yes {
                *held = Made::Yes;
            }
        }
        for (&k, &len) in &state.kept_lens {
            merge_kept_len(&mut progress.kept_lens, k, len);
        }
        for (d, &read) in state.dynamic_passes.iter().enumerate() {
            if read == 0 || progress.fixed[d] == Fixed::Yes {
                continue;
            }
            progress.fixed[d] = if read == state.passes {
                Fixed::Yes
            } else {
                Fixed::Maybe
            };
        }
    }

    /// Notes the maps of Bioseqs of unset `inst` length that the passes of the title just made
    /// built, and whether they resolved the map's length (`Progress::maps`): in every pass
    /// (`Made::Yes`) or in some. `CBioseq_Info` keeps a map once built, and the map keeps its
    /// length once resolved, whatever the title.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:1245-1253
    fn note_maps(&self, passes: &[Vec<(u32, bool)>]) {
        let n = passes.len();
        let mut counts: HashMap<u32, (usize, usize)> = HashMap::new();
        for pass in passes {
            let mut seen: Vec<(u32, bool)> = Vec::new();
            for &(b, resolved) in pass {
                match seen.iter_mut().find(|(x, _)| *x == b) {
                    Some((_, r)) => *r |= resolved,
                    None => seen.push((b, resolved)),
                }
            }
            for (b, resolved) in seen {
                let c = counts.entry(b).or_insert((0, 0));
                c.0 += 1;
                c.1 += usize::from(resolved);
            }
        }
        let of = |k: usize| if k == n { Made::Yes } else { Made::Maybe };
        let mut progress = self.progress.borrow_mut();
        for (b, (built, resolved)) in counts {
            let now = (of(built), (resolved > 0).then(|| of(resolved)));
            let held = progress.maps.entry(b).or_insert(now);
            if now.0 == Made::Yes {
                held.0 = Made::Yes;
            }
            if held.1 != Some(Made::Yes) && now.1.is_some() {
                held.1 = now.1;
            }
        }
    }

    /// What NCBI does at the turn of Bioseq `bio_idx`, whose `inst` length is unset, where
    /// `x_SetFlags` asks for the length (`GetInst_Length`): without a map of it built before
    /// (`Progress::maps`), the `CUnassignedMember` of the `inst` (`Ok(None)`); with one, the
    /// map's length, which it resolves without a scope where no walk did: each `whole` piece
    /// by its length in the TSE, or `Cannot resolve <id>: null scope pointer` for one the TSE
    /// does not find (`Thrown::NullScope`). With the length (`Ok(Some)`), NCBI makes the title,
    /// and `AddSequences` then throws the `CUnassignedMember` of the `inst` for a Bioseq of the
    /// database's molecule type (`AsnBioseq::unset_length`). A map that some passes built, a
    /// length that some resolved, a piece whose Seq-id two Bioseqs match alike and a length the
    /// TSE does not hold are refused.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:676-685
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:319-372
    /// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:859-866
    pub(crate) fn unset_length_turn(&self, bio_idx: usize) -> Result<Option<u64>, WriteDbError> {
        let refusal = || {
            WriteDbError::Unsupported(
                "a Bioseq of unset length whose sequence map the titles before may or may not \
                 have built or resolved, or whose map's length NCBI resolves through a whole \
                 segment that two Bioseqs match alike or that has unset length, is not supported \
                 by LOSAT's makeblastdb"
                    .to_string(),
            )
        };
        let bio = idx_u32(bio_idx);
        let Some(&(built, resolved)) = self.progress.borrow().maps.get(&bio) else {
            return Ok(None);
        };
        if built == Made::Maybe || resolved == Some(Made::Maybe) {
            return Err(refusal());
        }
        let scope = self.scope();
        let mut sum = 0u64;
        let pieces = self.map_pieces.get(&bio_idx).map_or(&[][..], |m| &**m);
        for (i, p) in pieces.iter().enumerate() {
            if let Some(len) = p.len {
                sum = sum.saturating_add(len);
                continue;
            }
            if scope.tie(p.id).is_some()
                || self.progress.borrow().kept.get(&(bio, idx_u32(i))) == Some(&Made::Maybe)
            {
                return Err(refusal());
            }
            if let Some(b) = self.bio_of[p.id as usize] {
                let len = self.bioseq_lengths.get(b as usize).copied().flatten();
                sum = sum.saturating_add(len.ok_or_else(refusal)?);
                continue;
            }
            let mut msg = b"Cannot resolve ".to_vec();
            label::fasta(self.interner.id(p.id), &mut msg);
            msg.extend_from_slice(b": null scope pointer");
            return Err(Thrown::NullScope(msg).into_error());
        }
        Ok(Some(sum))
    }

    /// Notes that the pass being made made the handle of the interned Seq-id `r` (`Progress`).
    fn note_made(&self, r: IdRef) {
        if self.dynamic.is_empty() {
            return;
        }
        self.tie_state.borrow_mut().made.push(r);
    }

    /// Notes that the pass being made resolved the length of `whole` piece `k` (Bioseq, index),
    /// `len` for a `DynamicName`'s Seq-id (`Progress::kept`, `Progress::kept_lens`).
    fn note_kept(&self, k: (u32, u32), len: Option<u64>) {
        if self.dynamic.is_empty() {
            return;
        }
        self.tie_state.borrow_mut().kept.push((k, len));
    }

    /// Whether the length of `whole` piece `i` of Bioseq `bio` is kept: by every pass of the
    /// titles before (or at the entry's start), or by the pass being made.
    fn length_kept(&self, bio: u32, i: usize) -> bool {
        let k = (bio, idx_u32(i));
        self.progress.borrow().kept.get(&k) == Some(&Made::Yes)
            || self.tie_state.borrow().kept.iter().any(|&(x, _)| x == k)
    }

    /// The length piece `k` with a `DynamicName`'s Seq-id was kept with: by the pass being
    /// made, else by the titles before (`Progress::kept_lens`); `None` when they kept
    /// different ones or none.
    fn kept_len(&self, k: (u32, u32)) -> Option<u64> {
        if let Some(&(_, len)) = self.tie_state.borrow().kept.iter().find(|&&(x, _)| x == k) {
            return len;
        }
        self.progress.borrow().kept_lens.get(&k).copied().flatten()
    }

    /// The Seq-ids whose handles the title of Bioseq `k` may make: the references of its sequence
    /// map (`MapPiece::is_ref`) and its reference, and what a walk into the Bioseqs they may find
    /// reaches.
    fn title_reach(&self, k: usize) -> Vec<IdRef> {
        let mut out = Vec::new();
        let mut seen = vec![idx_u32(k)];
        if let Some(r) = self.ref_of(k) {
            self.reach_from(r, &mut out, &mut seen);
        }
        for p in self.map_pieces.get(&k).into_iter().flatten() {
            if p.is_ref() {
                out.push(p.id);
                self.reach_from(p.id, &mut out, &mut seen);
            }
        }
        out
    }

    /// Adds to `out` the references and the sequence map references (`MapPiece::is_ref`) of every
    /// Bioseq the interned Seq-id `r` may find (`all_bios`), and so on from those, skipping the
    /// Bioseqs in `seen`.
    fn reach_from(&self, r: IdRef, out: &mut Vec<IdRef>, seen: &mut Vec<u32>) {
        let mut stack = vec![r];
        while let Some(r) = stack.pop() {
            for b in self.all_bios(r) {
                if seen.contains(&b) {
                    continue;
                }
                seen.push(b);
                let b = b as usize;
                if let Some(rr) = self.ref_of(b) {
                    out.push(rr);
                    stack.push(rr);
                }
                for p in self.map_pieces.get(&b).into_iter().flatten() {
                    if p.is_ref() {
                        out.push(p.id);
                        stack.push(p.id);
                    }
                }
            }
        }
    }

    /// Every Bioseq the scope may find for the interned Seq-id `r`, at any pick, without reading
    /// it.
    fn all_bios(&self, r: IdRef) -> Vec<u32> {
        let scope = self.scope();
        let Some(t) = scope.tie(r) else {
            return self.bio_of[r as usize].into_iter().collect();
        };
        let mut bios: Vec<u32> = self.ties[t].picks.iter().flatten().copied().collect();
        if let Some(d) = self.ties[t].dynamic {
            let name = &self.dynamic[d];
            bios.extend(name.cands.iter().map(|c| c.bio));
            for (cands, _) in &name.trees {
                bios.extend(cands.iter().map(|c| c.bio));
            }
        }
        bios
    }

    /// The key of the sequence of the interned Seq-id `r` in `TestForOverlap64`'s ranges
    /// (`s_GetSynHandle`): its Bioseq, or after the Bioseqs its handle where the scope finds none.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:985-1003
    fn seq_key(&self, r: IdRef) -> usize {
        match self.bio_of(r) {
            Some(bio) => bio,
            None => self.n_bioseqs + self.unresolved_key[r as usize] as usize,
        }
    }

    /// `IsSameBioseq` and `GetId` with the TSE scope.
    fn scope(&self) -> Scope<'_> {
        Scope {
            interner: &self.interner,
            bio_of: &self.bio_of,
            ties: &self.ties,
            tie_state: &self.tie_state,
        }
    }

    /// Finalizes inverted indices once all Bioseq IDs are mapped in `id_to_bioseq`; `bioseq_ids`
    /// are the Seq-ids of each Bioseq of the TSE in order.
    pub(crate) fn build_indices(&mut self, bioseq_ids: &[&[ParsedSeqId]]) {
        self.interner.by_hash = FxHashMap::default();
        self.interner.same_hash = Vec::new();
        self.resolve_ids(bioseq_ids);
        if self.autodef.is_some() {
            self.build_autodef_indices();
        }
        if self.prots.is_empty()
            && self.genes.is_empty()
            && self.cds.is_empty()
            && self.biosrcs.is_empty()
        {
            return;
        }
        self.master_segs = self.master_segments();
        let scope = Scope {
            interner: &self.interner,
            bio_of: &self.bio_of,
            ties: &self.ties,
            tie_state: &self.tie_state,
        };
        let locs = self.genes.iter_mut().map(|g| &mut g.loc);
        let locs = locs.chain(self.cds.iter_mut().map(|c| &mut c.loc));
        let locs = locs.chain(self.mrnas.iter_mut().map(|m| &mut m.loc));
        for loc in locs.chain(self.biosrcs.iter_mut().map(|b| &mut b.loc)) {
            scope.apply_strand(loc);
        }
        for (idx, feat) in self.prots.iter().enumerate() {
            index_loc_bioseqs(
                &feat.loc,
                &self.attach_start,
                &self.attach_bios,
                &mut self.prots_by_bioseq,
                idx,
            );
        }
        let mut raw_genes: HashMap<usize, Vec<usize>> = HashMap::new();
        for (idx, feat) in self.genes.iter().enumerate() {
            for fid in &feat.feat_ids {
                self.gene_by_feat_id
                    .entry(fid.clone())
                    .or_default()
                    .push(idx);
            }
            index_loc_bioseqs(
                &feat.loc,
                &self.attach_start,
                &self.attach_bios,
                &mut raw_genes,
                idx,
            );
            // The index also lists the gene under the segments of the master that its
            // location skips (`handle_range_map`), with an empty range.
            if !self.master_segs.segs.is_empty() {
                for (r, _) in self.handle_range_map(&feat.loc, true) {
                    for &bio in self.attached(r) {
                        let list = raw_genes.entry(bio as usize).or_default();
                        if list.last() != Some(&idx) {
                            list.push(idx);
                        }
                    }
                }
            }
        }
        self.gene_loc_throws = self
            .genes
            .iter()
            .any(|g| g.loc.exact && g.loc.bio_ends == BioEnds::Throws);
        for (bi, ids) in raw_genes {
            // The annotation index keys each feature by its handle ranges, and has no key
            // for an empty one.
            let entries = ids
                .into_iter()
                .filter_map(|idx| {
                    let (min_from, max_to) =
                        self.handle_range_on(&self.genes[idx].loc, bi, true).range?;
                    Some(SpanEntry {
                        min_from,
                        max_to,
                        prefix_max_to: 0,
                        idx,
                    })
                })
                .collect();
            self.genes_by_bioseq
                .insert(bi, SpanIndex::from_spans(entries));
        }
        for (idx, feat) in self.cds.iter().enumerate() {
            index_loc_bioseqs(
                &feat.loc,
                &self.attach_start,
                &self.attach_bios,
                &mut self.cds_by_bioseq,
                idx,
            );
            if let Some(prod) = &feat.product {
                index_loc_bioseqs(
                    prod,
                    &self.attach_start,
                    &self.attach_bios,
                    &mut self.cds_by_product,
                    idx,
                );
            }
        }
        let mut raw_biosrcs: HashMap<usize, Vec<usize>> = HashMap::new();
        for (idx, feat) in self.biosrcs.iter().enumerate() {
            index_loc_bioseqs(
                &feat.loc,
                &self.attach_start,
                &self.attach_bios,
                &mut raw_biosrcs,
                idx,
            );
        }
        for (bi, ids) in raw_biosrcs {
            // The annotation index keys each feature by its handle ranges, and has no key
            // for an empty one.
            let entries = ids
                .into_iter()
                .filter_map(|idx| {
                    let (min_from, max_to) = self
                        .handle_range_on(&self.biosrcs[idx].loc, bi, true)
                        .range?;
                    Some(SpanEntry {
                        min_from,
                        max_to,
                        prefix_max_to: 0,
                        idx,
                    })
                })
                .collect();
            self.biosrcs_by_bioseq
                .insert(bi, SpanIndex::from_spans(entries));
        }
    }

    #[cold]
    #[inline(never)]
    fn build_autodef_indices(&mut self) {
        if let Some(mut ad) = self.autodef.take() {
            ad.build_indices(self);
            self.autodef = Some(ad);
        }
    }

    pub(crate) fn has_autodef(&self) -> bool {
        self.autodef.is_some()
    }

    /// The Bioseqs whose descriptors `CSeqdesc_CI` reads after those of Bioseq `bio_idx` and of
    /// its sets, in order: the Bioseq of the TSE that its reference finds (`ref_ids`), then the
    /// one that this Bioseq's reference finds, and so on, up to a Bioseq without a reference or
    /// whose reference finds no Bioseq of the TSE. `Err(RefChainEnd::Cycle)` where the chain
    /// comes back to a Bioseq (NCBI's iterator never ends; `resolve_references` refuses it),
    /// `Err(RefChainEnd::Tie)` where a reference's Seq-id is a tie of the scope, whose Bioseq
    /// each pass of a title picks (`BioseqFeatureView::resolve_references`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seqdesc_ci.cpp:84-96,258-283
    #[inline]
    pub(crate) fn ref_chain(&self, bio_idx: usize) -> Result<Vec<usize>, RefChainEnd> {
        let chain = self.walk_ref_chain(bio_idx, &[], |_, r| {
            if self.scope().tie(r).is_some() {
                return Err(RefChainEnd::Tie);
            }
            Ok(self.bio_of[r as usize].map(|b| b as usize))
        })?;
        Ok(chain.unwrap_or_default())
    }

    /// The reference chain of Bioseq `bio_idx` (`ref_chain`), each reference's Bioseq as `find`
    /// gives it (from the Bioseq that holds the reference and its Seq-id); `None` where it is
    /// `known` (a chain walked before), which the walk compares as it goes (`ChainWalk`). Its
    /// first step, which ends the walk of a Bioseq without a reference, is read in place.
    #[inline]
    fn walk_ref_chain(
        &self,
        bio_idx: usize,
        known: &[usize],
        find: impl FnMut(usize, IdRef) -> Result<Option<usize>, RefChainEnd>,
    ) -> Result<Option<Vec<usize>>, RefChainEnd> {
        match self.ref_of(bio_idx) {
            // The chain reaches no Bioseq: it is `known` only where that is empty.
            None => Ok((!known.is_empty()).then(Vec::new)),
            Some(r) => self.walk_ref_chain_from(bio_idx, r, known, find),
        }
    }

    /// `walk_ref_chain` of Bioseq `bio_idx`, whose reference's Seq-id is `r`.
    #[inline(never)]
    fn walk_ref_chain_from(
        &self,
        bio_idx: usize,
        r: IdRef,
        known: &[usize],
        mut find: impl FnMut(usize, IdRef) -> Result<Option<usize>, RefChainEnd>,
    ) -> Result<Option<Vec<usize>>, RefChainEnd> {
        let mut walk = ChainWalk::new(bio_idx, known);
        let (mut at, mut r) = (bio_idx, r);
        while let Some(next) = find(at, r)? {
            walk.reach(next)?;
            at = next;
            let Some(next_ref) = self.ref_of(at) else {
                break;
            };
            r = next_ref;
        }
        Ok(walk.end())
    }

    /// The Seq-id of the reference of Bioseq `bio_idx` (`ref_ids`).
    #[inline]
    fn ref_of(&self, bio_idx: usize) -> Option<IdRef> {
        self.ref_ids.get(bio_idx).copied().flatten()
    }

    /// The Bioseqs of the TSE that the reference chain of some Bioseq may reach (`ref_chain`):
    /// those whose descriptors a title of another Bioseq reads; every Bioseq where a chain meets
    /// a tie, whose picks the titles make.
    pub(crate) fn ref_targets(&self) -> std::collections::HashSet<usize> {
        let mut targets = std::collections::HashSet::new();
        let refs = self.ref_ids.iter().enumerate();
        for bio_idx in refs.filter_map(|(bio_idx, r)| r.map(|_| bio_idx)) {
            match self.ref_chain(bio_idx) {
                Ok(chain) => targets.extend(chain),
                Err(RefChainEnd::Cycle) => {}
                Err(RefChainEnd::Tie) => return (0..self.n_bioseqs).collect(),
            }
        }
        targets
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:2558-2580
    /// Whether a CDS of the TSE has a product on the Bioseq `bio_idx`: one that `GetCDSForProduct`
    /// may find for it (`first_cds_by_product` picks among them).
    pub(crate) fn has_cds_for_product(&self, bio_idx: usize) -> bool {
        self.cds_by_product.contains_key(&bio_idx)
    }

    /// Whether a source feature of the TSE names the taxname of its organism, which
    /// `x_GetSourceFeatViaCDS` may give a protein's title (`source_taxname_via_cds`).
    pub(crate) fn has_source_taxname(&self) -> bool {
        self.biosrcs.iter().any(|src| src.taxname.is_some())
    }

    pub(crate) fn enable_autodef(&mut self) {
        if self.autodef.is_none() {
            self.autodef = Some(Box::default());
        }
    }

    pub(crate) fn record_autodef_set(&mut self, parent: Option<usize>, class: i32) {
        if let Some(ad) = self.autodef.as_deref_mut() {
            ad.record_set(parent, class);
        }
    }

    pub(crate) fn record_autodef_bioseq(
        &mut self,
        bio_idx: usize,
        parent_set: Option<usize>,
        repr: i32,
        bio_len: u64,
    ) {
        if let Some(ad) = self.autodef.as_deref_mut() {
            ad.record_bioseq(bio_idx, parent_set, repr, bio_len);
        }
    }

    pub(crate) fn scan_autodef_annots(
        &mut self,
        annot_val: &Value,
        owner_bio: Option<usize>,
        owner_set: Option<usize>,
    ) {
        if let Some(mut ad) = self.autodef.take() {
            ad.scan_annots(annot_val, owner_bio, owner_set, &mut self.interner);
            self.autodef = Some(ad);
        }
    }

    pub(super) fn bioseq_of_id_ref(&self, id_ref: IdRef) -> Option<usize> {
        self.bio_of(id_ref)
    }

    pub(super) fn autodef_range_on(&self, loc: &CompactLoc, bio_idx: usize) -> (u64, u64) {
        self.handle_range_on(loc, bio_idx, true)
            .view
            .unwrap_or(EMPTY_RANGE)
    }

    /// Maps segment slices of `bio_idx` (from `CSeqMap`, `map_pieces`) into `bio_idx` coordinates.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:1300-1370
    pub(super) fn seg_mappings(&self, bio_idx: usize) -> Vec<SegMapping> {
        let Some(pieces) = self.map_pieces.get(&bio_idx) else {
            return Vec::new();
        };
        let mut out = Vec::new();
        let mut master_offset = 0u64;
        for p in pieces.iter() {
            let piece_len = match p.len {
                Some(len) => len,
                None if p.whole => self
                    .bio_of(p.id)
                    .and_then(|bi| self.bioseq_lengths.get(bi).copied().flatten())
                    .unwrap_or(0),
                None => 0,
            };
            if p.is_ref() && piece_len > 0 {
                if let Some(seg_bio) = self.bio_of(p.id) {
                    out.push(SegMapping {
                        seg_bio,
                        seg_from: p.start,
                        seg_to_open: p.start.saturating_add(piece_len),
                        master_offset,
                        minus: p.minus,
                    });
                }
            }
            master_offset = master_offset.saturating_add(piece_len);
        }
        out
    }

    /// Resolves the ordered list of Bioseq indices targeted by `bio_idx` (itself, plus any
    /// segment Bioseqs of a segmented Bioseq, found through the scope).
    pub(super) fn target_bioseqs(&self, bio_idx: usize) -> Vec<usize> {
        let mut out = vec![bio_idx];
        let seg_loc = self
            .bioseq_seg_locs
            .get(&bio_idx)
            .filter(|_| self.map_pieces.contains_key(&bio_idx));
        if let Some(seg_loc) = seg_loc {
            for p in &seg_loc.pieces {
                if let Some(seg_bio) = p.id.and_then(|r| self.bio_of(r)) {
                    if !out.contains(&seg_bio) {
                        out.push(seg_bio);
                    }
                }
            }
        }
        out
    }

    /// `sequence::GetLength`: a `whole` piece has the length of the Bioseq the scope finds.
    fn loc_length(&self, loc: &CompactLoc) -> u64 {
        let mut total = 0u64;
        for p in &loc.pieces {
            if p.is_whole {
                if let Some(len) =
                    p.id.and_then(|r| self.bio_of(r))
                        .and_then(|bi| self.bioseq_lengths.get(bi).copied().flatten())
                {
                    total = total.saturating_add(len);
                }
            } else {
                total = total.saturating_add(p.to_open.saturating_sub(p.from));
            }
        }
        total
    }

    /// The total range on Bioseq `bio_idx` of the pieces of `loc` whose Seq-id `on` takes.
    fn loc_total_range_by(
        &self,
        loc: &CompactLoc,
        bio_idx: usize,
        on: impl Fn(IdRef) -> bool,
    ) -> Option<(u64, u64)> {
        let mut min_from = u64::MAX;
        let mut max_to = 0u64;
        let mut any = false;
        for p in &loc.pieces {
            let Some(r) = p.id else { continue };
            if !on(r) {
                continue;
            }
            let (from, to_open) = if p.is_whole {
                let len = self
                    .bioseq_lengths
                    .get(bio_idx)
                    .copied()
                    .flatten()
                    .unwrap_or(0);
                (0, len)
            } else {
                (p.from, p.to_open)
            };
            min_from = min_from.min(from);
            max_to = max_to.max(to_open);
            any = true;
        }
        any.then_some((min_from, max_to))
    }

    /// The total range of a feature location `loc` among the features of Bioseq `bio_idx`
    /// (`CFeat_CI`): its pieces under that Bioseq's Seq-ids.
    fn loc_total_range_on(&self, loc: &CompactLoc, bio_idx: usize) -> Option<(u64, u64)> {
        self.loc_total_range_by(loc, bio_idx, |r| {
            self.attached(r).contains(&idx_u32(bio_idx))
        })
    }

    /// `CHandleRange::GetOverlappingRange` of the handles of `loc` (`handle_range_map`) on Bioseq
    /// `bio_idx`, as the annotation index keys the feature (`collector`, which keeps the
    /// except-text mode) or as `CFeatTree` ranges a location under more than one Seq-id
    /// (`cfeat_tree_entries`). `whole` pieces end at 2^32-1 and empty ranges add nothing. `None`
    /// when the union is empty: the index then has no key for the feature on that Bioseq.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:331-374
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_annot_info.cpp:752-763
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1728-1739,1810-1821
    /// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:446-451
    fn handle_range_on(&self, loc: &CompactLoc, bio_idx: usize, collector: bool) -> HandleRangeOn {
        let on = |r: IdRef| self.attached(r).contains(&idx_u32(bio_idx));
        if loc.pieces.len() < 2 && loc.marks.is_empty() {
            // One Seq-id, one range: no flag and no turn back.
            let range = self.pieces_union_on(loc, bio_idx);
            return HandleRangeOn {
                range,
                view: range,
                feat_ref: loc.feat_ref,
                ..HandleRangeOn::default()
            };
        }
        let mut out = HandleRangeOn::default();
        let (mut handles, mut circular) = (0, false);
        let (mut circular_view, mut circular_odd) = (None, false);
        for (_, h) in self
            .handle_range_map(loc, collector)
            .iter()
            .filter(|h| on(h.0))
        {
            handles += 1;
            let range = if h.circular {
                circular = true;
                circular_view = h.circular_ref_range();
                circular_odd |= circular_view.is_none();
                RANGE_WHOLE
            } else {
                h.overlapping()
            };
            if range.1 > range.0 {
                let range = (range.0, range.1.min(WHOLE_TO_OPEN));
                out.range = Some(
                    out.range
                        .map_or(range, |(f, t)| (f.min(range.0), t.max(range.1))),
                );
            }
        }
        out.circular = circular;
        out.circular_odd = circular_odd;
        out.feat_ref = loc.feat_ref;
        out.multi = handles > 1;
        out.view = match circular_view {
            Some(view) if !out.multi && out.range.is_some() => Some(view),
            _ => out.range,
        };
        out
    }

    /// The union of the ranges that are not empty of the pieces of `loc` under the Seq-ids of
    /// Bioseq `bio_idx` (`whole` ones 0..2^32-1).
    fn pieces_union_on(&self, loc: &CompactLoc, bio_idx: usize) -> Option<(u64, u64)> {
        loc.pieces
            .iter()
            .filter(|p| {
                p.id.is_some_and(|r| self.attached(r).contains(&idx_u32(bio_idx)))
            })
            .map(LocPiece::range)
            .filter(|&(from, to_open)| to_open > from)
            .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
    }

    /// `sx_GetCircularLength`: the length of Bioseq `bio_idx` when its inst topology is
    /// circular, `Some(None)` when its inst has no length (NCBI then takes the length of its
    /// sequence map).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1290-1305
    fn circular_len(&self, bio_idx: usize) -> Option<Option<u64>> {
        self.circular
            .contains(&bio_idx)
            .then(|| self.bioseq_lengths.get(bio_idx).copied().flatten())
    }

    /// The ranges `CFeatTree` gives the location `loc` of a feature on Bioseq `bio_idx`. Under
    /// one Seq-id: its total range, which a circular Bioseq splits in two when the location
    /// starts after it stops on its strand (from the total range's start to the stop, and from
    /// the start to the total range's end). Under more than one: the overlapping range of its
    /// handles (`handle_range_on`). A location under one Seq-id whose `GetStrand` throws is not
    /// split here (`best_gene_for_cds` names no gene for it). LOSAT refuses (`FEAT_CIRCULAR`)
    /// one that NCBI splits on a circular Bioseq whose inst has no length.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1706-1739,1762-1821
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1855-1875,2515-2529
    fn cfeat_tree_entries(&self, loc: &CompactLoc, bio_idx: usize) -> Result<TreeEntries, Thrown> {
        if !loc.exact {
            let h = self.handle_range_on(loc, bio_idx, false);
            let odd = h
                .multi
                .then_some(FEAT_MULTI_HANDLE)
                .or(h.feat_ref.then_some(FEAT_LOC_REF));
            return Ok(TreeEntries::of(h.range, odd));
        }
        let circular = self.circular_len(bio_idx);
        let Some((from, to_open)) = self.pieces_union_on(loc, bio_idx) else {
            return Ok(TreeEntries::default());
        };
        let split = match loc.bio_ends {
            BioEnds::Ends {
                start,
                stop,
                reverse,
            } => {
                let (start, stop) = if reverse {
                    (stop, start)
                } else {
                    (start, stop)
                };
                (start > stop).then_some((u64::from(start), u64::from(stop)))
            }
            BioEnds::Throws | BioEnds::Other => None,
        };
        match (split, circular) {
            (Some((start, stop)), Some(Some(_))) => Ok(TreeEntries {
                ranges: [(from, stop + 1), (start, to_open)],
                len: 2,
                odd: None,
            }),
            (Some(_), Some(None)) => Err(Thrown::Unmodeled(FEAT_CIRCULAR)),
            _ => Ok(TreeEntries::of(
                Some((from, to_open)),
                loc.feat_ref.then_some(FEAT_LOC_REF),
            )),
        }
    }

    /// The ranges of `loc` by sequence (`seq_key`) and orientation for `TestForOverlap64`; all on
    /// one sequence when `single` (`s_TestForOverlapEx` keys both locations with the first
    /// location's Seq-id when both have one).
    fn loc_ranges_by_rev(&self, loc: &CompactLoc, single: bool) -> Vec<(usize, bool, u64, u64)> {
        let mut out = Vec::with_capacity(loc.pieces.len());
        for p in &loc.pieces {
            let Some(r) = p.id else { continue };
            let (from, to_open) = self.piece_range(p, r);
            let key = if single { 0 } else { self.seq_key(r) };
            out.push((key, is_reverse_strand(p.strand), from, to_open));
        }
        out
    }

    /// The range of the piece `p` on its Seq-id `r` for `TestForOverlap64`: a `whole` piece
    /// covers the length of its Seq-id (`whole_len`; 0 for a Bioseq whose inst has no length).
    fn piece_range(&self, p: &LocPiece, r: IdRef) -> (u64, u64) {
        if p.is_whole {
            (0, self.whole_len(r).unwrap_or(0))
        } else {
            (p.from, p.to_open)
        }
    }

    /// `sequence::GetLength` of the Seq-id `r` with the scope (`GetSequenceLength`): the length
    /// of its Bioseq, or the invalid position when the scope finds no Bioseq, which makes a
    /// `whole` range that holds every range (`WHOLE_TO_OPEN`). `None` for a Bioseq whose inst
    /// has no length (NCBI computes one from its ext, or throws).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:71-84,1325-1330
    /// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2968
    /// NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:704-712
    fn whole_len(&self, r: IdRef) -> Option<u64> {
        match self.bio_of(r) {
            None => Some(WHOLE_TO_OPEN),
            Some(bi) => self.bioseq_lengths.get(bi).copied().flatten(),
        }
    }

    /// Whether `loc` has a `whole` piece on a Bioseq whose inst has no length (`whole_len`).
    fn whole_len_unset(&self, loc: &CompactLoc) -> bool {
        loc.pieces
            .iter()
            .any(|p| p.is_whole && p.id.is_some_and(|r| self.whole_len(r).is_none()))
    }

    /// `sequence::GetCoverage` of `loc`: `None` where it throws, which is where `GetLength`
    /// throws (`CompactLoc::length_unknown`: an `equiv`, `feat` or unset location, also inside
    /// a `mix`); else the length of the union of the ranges under each Seq-id handle apart (two
    /// Seq-ids of one Bioseq are not merged), on both strands, summed as a `TSeqPos`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:117-247
    fn coverage(&self, loc: &CompactLoc) -> Option<u32> {
        if loc.length_unknown {
            return None;
        }
        let ranges: Vec<(usize, bool, u64, u64)> = loc
            .pieces
            .iter()
            .filter_map(|p| {
                let r = p.id?;
                let (from, to_open) = self.piece_range(p, r);
                let handle = self.unresolved_key[r as usize] as usize;
                Some((handle, false, from, to_open))
            })
            .collect();
        // The sum of `TSeqPos` lengths wraps at 2^32.
        Some(coverage_len(&ranges) as u32)
    }

    /// The feature that `pick` finds for a location with each Bioseq the scope finds for its
    /// pieces (`ranges`) as the one NCBI searches first; `None` when the scope finds none.
    /// `CFeat_CI` searches the location's handles, and `CFeatTree` scans the ranges, in the
    /// order of the Seq-id handles in memory: a feature under more than one handle keeps the
    /// index key of the first handle that finds it, and `CFeatTree` tests a pair of such
    /// features once, on the first Seq-id where both have a range. A feature that holds the
    /// location has a piece on each of its Bioseqs, so the first Bioseq alone decides. LOSAT
    /// does not know that order: a pick that changes with it is an order tie of the lookup
    /// `key` (`FEAT_HANDLE_ORDER`, `order_pick`) among the picks of the first Bioseqs.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:2924-2925,3352-3366,3432-3442
    /// NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:201-208
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:2531-2580,2613-2617
    fn pick_on_each_first_bio(
        &self,
        key: Vec<usize>,
        ranges: &[(usize, bool, u64, u64)],
        mut pick: impl FnMut(usize) -> Result<Option<usize>, Thrown>,
    ) -> Result<Option<usize>, Thrown> {
        let mut picks: Vec<Option<usize>> = Vec::new();
        for bi in self.range_bios(ranges) {
            let found = pick(bi)?;
            if !picks.contains(&found) {
                picks.push(found);
            }
        }
        if picks.len() < 2 {
            return Ok(picks.first().copied().flatten());
        }
        let mut key = key;
        key.extend(picks.iter().map(|p| p.map_or(usize::MAX, |i| i)));
        let p = self.order_pick(key, picks.len(), FEAT_HANDLE_ORDER);
        Ok(picks[p])
    }

    /// The Bioseqs of the ranges `ranges` (`loc_ranges_by_rev`), each once, in order.
    fn range_bios(&self, ranges: &[(usize, bool, u64, u64)]) -> Vec<usize> {
        let mut bios: Vec<usize> = Vec::new();
        for key in ranges.iter().map(|r| r.0) {
            if key < self.n_bioseqs && !bios.contains(&key) {
                bios.push(key);
            }
        }
        bios
    }

    /// `s_SeqLocToTotalRangesInfoMapByStrand`: collapses consecutive same-Bioseq, same-orientation,
    /// properly-ordered pieces into total ranges per `(bio_idx, is_reverse)`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:1385-1476
    fn total_ranges_by_rev(&self, loc: &CompactLoc, single: bool) -> Vec<(usize, bool, u64, u64)> {
        let pieces = self.loc_ranges_by_rev(loc, single);
        if pieces.is_empty() {
            return Vec::new();
        }
        let mut out = Vec::new();
        let (mut last_bi, mut last_rev, mut cur_from, mut cur_to) = pieces[0];
        let mut last_from = cur_from;
        for &(bi, rev, from, to_open) in &pieces[1..] {
            let break_range = bi != last_bi || rev != last_rev;
            let bad_order = !break_range
                && if rev {
                    from > last_from
                } else {
                    from < last_from
                };
            if break_range || bad_order {
                out.push((last_bi, last_rev, cur_from, cur_to));
                last_bi = bi;
                last_rev = rev;
                cur_from = from;
                cur_to = to_open;
            } else {
                cur_from = cur_from.min(from);
                cur_to = cur_to.max(to_open);
            }
            last_from = from;
        }
        out.push((last_bi, last_rev, cur_from, cur_to));
        out.sort_unstable();
        out
    }

    /// The start of `s_TestForOverlapEx`: `None` (no overlap) when both locations have one Seq-id
    /// (`CSeq_loc::GetId`) that `IsSameBioseq` with the scope tells apart, or when they are on one
    /// sequence and their strands (`GetStrand` without a scope) cannot overlap; else whether both
    /// have one Seq-id (one sequence). With `circ` (the query location has one Seq-id whose
    /// Bioseq is circular, `circular_query`), a location with several Seq-ids makes
    /// `TestForOverlap64` throw for the types but `eOverlap_Subset`, which
    /// `GetOverlappingFeatures` catches: no overlap.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:1831-1891
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1190-1193
    fn overlap_start(&self, outer: &CompactLoc, inner: &CompactLoc, circ: bool) -> Option<bool> {
        let single = outer.exact && inner.exact;
        if circ && !single {
            return None;
        }
        if single {
            if let (Some(a), Some(b)) = (outer.first_id, inner.first_id) {
                if !self.scope().same(a, b) {
                    return None;
                }
            }
        }
        let (s1, s2) = (outer.strand_free(), inner.strand_free());
        if single && !test_strands(s1, s2) && s1 != 255 && s2 != 255 {
            return None;
        }
        Some(single)
    }

    /// `TestForOverlap64` under `eOverlap_Subset` (also used by `eOverlap_SubsetRev` after
    /// swapping arguments): the coverage of `outer` less that of `inner` (`coverage`) when
    /// `outer` holds `inner`. A difference below 0 is no overlap, and so is a coverage that
    /// throws: `GetOverlappingFeatures` and `CFeatTree` both catch that throw and skip the
    /// candidate.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:1535-1589,1874-1909
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1179-1181,1193-1196
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:2627-2645
    fn test_for_overlap_subset(
        &self,
        outer: &CompactLoc,
        inner: &CompactLoc,
        circ: bool,
    ) -> Option<u64> {
        let single = self.overlap_start(outer, inner, circ)?;
        let o_ranges = self.loc_ranges_by_rev(outer, single);
        let i_ranges = self.loc_ranges_by_rev(inner, single);
        if !ranges_contain_all(&o_ranges, &i_ranges) {
            return None;
        }
        let diff = i64::from(self.coverage(outer)?) - i64::from(self.coverage(inner)?);
        u64::try_from(diff).ok()
    }

    /// `TestForOverlap64` under `eOverlap_Contained` plus the `Compare` (`fCompareOverlapping`)
    /// guard in `GetOverlappingFeatures`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:1036-1150,1655-1755,1874-1902
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1144-1189
    fn test_for_overlap_contained(
        &self,
        outer: &CompactLoc,
        inner: &CompactLoc,
        circ: bool,
    ) -> Option<u64> {
        let single = self.overlap_start(outer, inner, circ)?;
        let o_tot = self.total_ranges_by_rev(outer, single);
        let i_tot = self.total_ranges_by_rev(inner, single);
        if !ranges_contain_all(&o_tot, &i_tot) {
            return None;
        }
        // `Compare` with `fCompareOverlapping` requires `eContains` or `eSame`: every individual
        // interval of `inner` must be contained in some interval of `outer` on the same Bioseq.
        let o_int = self.loc_ranges_by_rev(outer, false);
        let i_int = self.loc_ranges_by_rev(inner, false);
        for &(bi, _, from, to_open) in &i_int {
            let contained = o_int
                .iter()
                .any(|&(obi, _, ofrom, oto)| obi == bi && ofrom <= from && oto >= to_open);
            if !contained {
                return None;
            }
        }
        Some(uncovered_len_by_rev(&o_tot, &i_tot))
    }

    /// The intervals of `loc` (Bioseq, from, to) in sorted order: `sequence::Compare` with
    /// `fCompareOverlapping` returns `eSame` for two locations exactly when theirs are equal.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:1045-1072
    fn sorted_bioseq_intervals(&self, loc: &CompactLoc) -> Vec<(usize, u64, u64)> {
        let mut out: Vec<(usize, u64, u64)> = self
            .loc_ranges_by_rev(loc, false)
            .into_iter()
            .map(|(bi, _, from, to)| (bi, from, to))
            .collect();
        out.sort_unstable();
        out
    }

    /// Whether a feature iterator whose map of ranges is `query` collects the feature at `feat`.
    /// The feature is indexed under each Seq-id of its own map of ranges with that handle
    /// range's keys (`HandleRange::keys`); the iterator looks, for each Seq-id of `query` the
    /// scope finds, at the features indexed under the Seq-ids of that Bioseq whose key meets
    /// one of the Seq-id's ranges, and takes one whose strands match: with `intervals`
    /// (`SetOverlapIntervals`) the feature's handle range meets the query's (`has_gaps`), else
    /// the query's ranges meet its key on the strand its strands flag gives (unknown for both);
    /// without (`SetOverlapTotalRange`) their strands flags share a strand. A Seq-id of `query`
    /// the scope does not find is looked at only with `unresolved` (`SetSearchUnresolved`), at
    /// the features indexed under that Seq-id's handle (`unresolved_key`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_annot_info.cpp:757-785
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:2696-2745,3132-3137,3294-3296,3432-3470
    #[inline(always)]
    fn feat_ci_collects(
        &self,
        query: &[(IdRef, HandleRange)],
        feat: &CompactLoc,
        intervals: bool,
        unresolved: bool,
    ) -> bool {
        self.feat_ci_collects_impl::<false>(query, feat, intervals, unresolved)
    }

    fn feat_ci_collects_impl<const IGNORE_STRAND: bool>(
        &self,
        query: &[(IdRef, HandleRange)],
        feat: &CompactLoc,
        intervals: bool,
        unresolved: bool,
    ) -> bool {
        let feat_map = self.handle_range_map(feat, true);
        query.iter().any(|(q, hr)| {
            let bio = self.bio_of(*q);
            if bio.is_none() && !unresolved {
                return false;
            }
            feat_map
                .iter()
                .filter(|(f, _)| match bio {
                    Some(bi) => self.attached(*f).contains(&idx_u32(bi)),
                    None => {
                        self.bio_of(*f).is_none()
                            && self.unresolved_key[*f as usize] == self.unresolved_key[*q as usize]
                    }
                })
                .any(|(_, fhr)| {
                    fhr.keys().into_iter().any(|key| {
                        let meets = hr.ranges.iter().any(|&(r, _)| ranges_meet(r, key));
                        meets
                            && if !intervals {
                                IGNORE_STRAND || hr.strands_flag() & fhr.strands_flag() != 0
                            } else if fhr.has_gaps() {
                                hr.intersecting_with(fhr)
                            } else {
                                let strand = match fhr.strands_flag() {
                                    1 => 1,
                                    2 => 2,
                                    _ => 0,
                                };
                                hr.intersecting_range(key, strand)
                            }
                    })
                })
        })
    }

    /// The map of ranges of the feature iterator `GetOverlappingFeatures` makes for `loc`, and
    /// whether it searches Seq-ids the scope does not resolve (`SetSearchUnresolved`). On one
    /// Seq-id (`CSeq_loc::GetId`): the whole range for a `whole`; else one range from the
    /// location's start to its stop on its strand where set (`QueryReads`), a range whose stop
    /// comes before its start being empty. With the stop before the start and a Bioseq of
    /// circular topology, or none, the iterator searches the two ranges the origin splits it
    /// into (`crange_pos`): from the start to the Bioseq's end, and from 0 to the stop, the
    /// start's first on a reverse strand (minus or both-rev); with no Bioseq the second is empty
    /// (no length). The ranges keep the location's strand also where the search ignores strands
    /// (`IGNORE_STRAND`, the gene of an automatic title): so on minus the two ranges do not go
    /// back, and on both-rev they do. Ignoring strands tests candidates without their strands
    /// (`feat_ci_collects_impl`), and on a Bioseq that is not circular it swaps the ends of a
    /// range whose stop comes before its start.
    /// Without a Bioseq the iterator searches the unresolved Seq-ids with the location's own
    /// map (`handle_range_map`). A top level that reads no range (`QueryReads::Other`, a bond)
    /// on one Seq-id searches the whole range on the location's strand; an `equiv` is refused. Gives the throw of a read (`LocThrow`); refuses an empty range
    /// on a Bioseq whose map has a reference, whose walk LOSAT does not model.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:979-998,1001-1062,1085-1097
    /// NCBI reference (598d8ae6): c++/include/util/range.hpp:140-156,255-300
    #[inline(always)]
    fn overlap_query(&self, loc: &CompactLoc) -> Result<OverlapQuery, Thrown> {
        self.overlap_query_impl::<false>(loc)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:979-1097
    #[inline(always)]
    fn overlap_query_impl<const IGNORE_STRAND: bool>(
        &self,
        loc: &CompactLoc,
    ) -> Result<OverlapQuery, Thrown> {
        if matches!(loc.query[0], QueryReads::Equiv) {
            return Err(Thrown::Unmodeled(QUERY_TOP_LEVEL));
        }
        let Some(r) = loc.first_id.filter(|_| loc.exact) else {
            return Ok(OverlapQuery {
                handles: self.handle_range_map(loc, false),
                unresolved: true,
            });
        };
        let bio = self.bio_of(r);
        let unresolved = bio.is_none();
        let mut hr = HandleRange::new();
        match loc.query[0] {
            QueryReads::Throws(LocThrow::Unmodeled) => return Err(Thrown::Unmodeled(QUERY_THROWS)),
            QueryReads::Throws(t) => return Err(Thrown::Loc(t)),
            QueryReads::Whole => hr.add(RANGE_WHOLE, 0, true, false),
            QueryReads::At {
                start,
                stop,
                strand,
            } if start > stop && bio.is_none_or(|b| self.circular.contains(&b)) => {
                let len = match bio {
                    Some(b) => match self.bioseq_lengths.get(b).copied().flatten() {
                        Some(len) => len,
                        None => return Err(Thrown::Unmodeled(QUERY_CIRCULAR_LEN)),
                    },
                    None => 0,
                };
                let first = (0, crange_pos(stop.wrapping_add(1)));
                let second = (crange_pos(start), len);
                if is_reverse_strand(strand) {
                    hr.add(second, strand, true, false);
                    hr.add(first, strand, true, false);
                } else {
                    hr.add(first, strand, true, false);
                    hr.add(second, strand, true, false);
                }
            }
            QueryReads::At { .. } if bio.is_none() => {
                return Ok(OverlapQuery {
                    handles: self.handle_range_map(loc, false),
                    unresolved: true,
                });
            }
            QueryReads::At {
                start,
                stop,
                strand,
            } => {
                let (s, e) = if IGNORE_STRAND && start > stop {
                    (stop, start)
                } else {
                    (start, stop)
                };
                let range = (crange_pos(s), crange_pos(e.wrapping_add(1)));
                let has_ref = bio.is_some_and(|b| {
                    self.map_pieces
                        .get(&b)
                        .is_some_and(|m| m.iter().any(MapPiece::is_ref))
                });
                if range.0 >= range.1 && has_ref {
                    return Err(Thrown::Unmodeled(QUERY_EMPTY_WALK));
                }
                hr.add(range, strand, true, false);
            }
            QueryReads::Other | QueryReads::Equiv => {
                hr.add(RANGE_WHOLE, self.loc_strand(loc), true, false)
            }
        }
        Ok(OverlapQuery {
            handles: vec![(r, hr)],
            unresolved,
        })
    }

    /// What LOSAT does not model of the search of the feature iterator `query` on Bioseq `bi`
    /// (`HandleRangeOn::query_odd`), from the handles of its map of ranges there: the map of
    /// `loc`, the location searched, when it is under more than one Seq-id; else one range, or
    /// the two that a location over the origin of a circular Bioseq splits into, which go back
    /// only on both-rev (`overlap_query`). The ranges of
    /// the candidates order them as such.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1034-1097
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:3343-3384
    fn query_odd_on(
        &self,
        query: &OverlapQuery,
        loc: &CompactLoc,
        bi: usize,
    ) -> Option<&'static str> {
        let on: Vec<&HandleRange> = query
            .handles
            .iter()
            .filter(|(q, _)| self.attached(*q).contains(&idx_u32(bi)))
            .map(|(_, h)| h)
            .collect();
        HandleRangeOn {
            circular: on.iter().any(|h| h.circular),
            multi: on.len() > 1,
            feat_ref: loc.feat_ref,
            ..HandleRangeOn::default()
        }
        .query_odd()
    }

    /// Whether `CFeat_CI` with `SetOverlapTotalRange` collects `cand_loc` for the feature
    /// iterator on `query_loc` (`AddGenesForCds`, `feat_ci_collects`).
    fn cfeat_tree_collects(&self, query_loc: &CompactLoc, cand_loc: &CompactLoc) -> bool {
        let query = self.handle_range_map(query_loc, false);
        self.feat_ci_collects(&query, cand_loc, false, false)
    }

    /// `CHandleRange::GetStrandsFlag` of all the handles of `loc`.
    fn loc_strands_flag(&self, loc: &CompactLoc) -> u8 {
        self.handle_range_map(loc, false)
            .iter()
            .fold(0, |flags, (_, h)| flags | h.strands_flag())
    }

    /// `s_GetCdregionLabel` + `feature::GetLabel` (`fFGL_Content`) for a `Cdregion` feature: the
    /// product's protein name comes from the Bioseq the scope finds for the product's `GetId`
    /// with the scope, whose protein features a feature iterator reads (`product_walk` is given
    /// that Bioseq first).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:139-247,710-776
    fn cdregion_content_label(
        &self,
        cds: &CdsFeature,
        warn: Warn<'_>,
        product_walk: &mut dyn FnMut(usize),
    ) -> Vec<u8> {
        let mut tlabel = Vec::new();
        if let Some(prot_lbl) = &cds.xref_prot_label {
            tlabel.extend_from_slice(prot_lbl);
        } else {
            let mut found_from_product = false;
            if let Some(id) = cds.product.as_ref().and_then(|p| self.scope().loc_id(p)) {
                if let Some(prod_bio) = self.bio_of(id) {
                    product_walk(prod_bio);
                    if let Some(prot_ids) = self.prots_by_bioseq.get(&prod_bio) {
                        // `CFeat_CI` order of the index keys; a feature with none is not found.
                        let mut sorted: Vec<_> = prot_ids
                            .iter()
                            .filter_map(|&pi| {
                                let key = self.handle_range_on(&self.prots[pi].loc, prod_bio, true);
                                Some((key.view?, pi, key.odd()))
                            })
                            .collect();
                        sorted.sort_by(|a, b| {
                            self.prots[a.1]
                                .annot_view(a.0)
                                .cfeat_ci_cmp(&self.prots[b.1].annot_view(b.0))
                        });
                        let odd: Vec<bool> = sorted.iter().map(|c| c.2.is_some()).collect();
                        let pis: Vec<usize> = sorted.iter().map(|c| c.1).collect();
                        let first = self.odd_order_pick(
                            OrderLookup::ProductProt.of(prod_bio, &pis),
                            sorted.iter().find_map(|c| c.2),
                            &odd,
                            |order| order.first().copied(),
                        );
                        if let Some(i) = first {
                            tlabel.extend_from_slice(&self.prots[pis[i]].get_label());
                            found_from_product = true;
                        }
                    }
                } else {
                    let mut body = b"cannot find sequence: ".to_vec();
                    label::fasta(self.interner.id(id), &mut body);
                    warn(&crate::ncbi_exception::post_text(
                        b"Error: [makeblastdb] ",
                        &body,
                    ));
                }
            }
            if !found_from_product {
                if let Some(gref) = &cds.xref_gene {
                    tlabel.extend_from_slice(&gref.get_label());
                }
                if cds.orf {
                    tlabel.extend_from_slice(b"open reading frame: ");
                    let frame_str: &[u8] = match cds.frame {
                        1 => b"frame 1; ",
                        2 => b"frame 2; ",
                        3 => b"frame 3; ",
                        _ => b"frame not set; ",
                    };
                    tlabel.extend_from_slice(frame_str);
                    let strand_str: &[u8] = match self.loc_strand(&cds.loc) {
                        1 => b"positive strand",
                        2 => b"negative strand",
                        3 => b"both strands",
                        4 => b"both strands (reverse)",
                        _ => b"strand unknown",
                    };
                    tlabel.extend_from_slice(strand_str);
                }
            }
        }
        if !tlabel.is_empty() {
            return tlabel;
        }
        if !cds.qual_comment_fallback.is_empty() {
            return cds.qual_comment_fallback.clone();
        }
        b"CDS".to_vec()
    }

    /// `CFeatTree::GetBestGene` for a `Cdregion` feature (`AddGenesForCds`, `x_LookupParentByRef`
    /// and `s_CollectBestOverlaps`) on the first Bioseq (`pick_on_each_first_bio`): the scan of
    /// the CDS's ranges against the gene ranges with the fast check and strict `CheckBest`;
    /// genes whose best pairs are equal go in `CFeat_CI` order (`AnnotView::cfeat_ci_cmp`).
    /// Such a tie among more than 16 gene ranges of the tree (`FEAT_SORT_ORDER`) or with a gene
    /// whose place LOSAT does not model (`HandleRangeOn::odd`), and pairs LOSAT does not model,
    /// make an order tie (`least_pair_gene`, `order_pick`). No gene when `GetStrand` of a location under
    /// one Seq-id in the tree throws (create_defline catches it).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1647-1663,1741-1759,1762-1806,1850-1877
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:2106-2142,2234-2250,2488-2491,2531-2700
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:3127-3143,3250-3256,3321-3337
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:2106-2142,2174-2232
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2025-2033
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1054-1183,1375-1386,2737-2740
    fn best_gene_for_cds(&self, cds: &CdsFeature) -> Result<Option<&GeneFeature>, Thrown> {
        let chain = self.mrna_chain(cds)?;
        let mi = match chain {
            MrnaChain::Gene(gi) => return Ok(Some(&self.genes[gi])),
            MrnaChain::NoGene => return Ok(None),
            MrnaChain::Mrna(mi) => {
                let m = &self.mrnas[mi];
                let child = PickChild {
                    addr: m as *const MrnaFeature as usize,
                    loc: &m.loc,
                    trans_splicing: m.trans_splicing,
                };
                return self.overlap_gene(cds, &child);
            }
            MrnaChain::Own => return self.own_gene_for_cds(cds),
            MrnaChain::OwnIfAlone(mi) => mi,
        };
        let own = self.own_gene_for_cds(cds)?;
        // The gene through the parent is the gene that holds it or one that names it, which
        // LOSAT does not pick among: it is the CDS's own when it is the only candidate.
        let m = &self.mrnas[mi];
        let mut alone = true;
        for g in &self.genes {
            if own.is_some_and(|o| std::ptr::eq(o, g)) {
                continue;
            }
            if self.cfeat_tree_collects(&cds.loc, &g.loc)
                || self.cfeat_tree_collects(&m.loc, &g.loc)
            {
                alone = false;
                break;
            }
        }
        if !alone || cds.trans_splicing || m.trans_splicing {
            return Err(Thrown::Unmodeled(FEAT_MRNA_REF));
        }
        // The parent has no gene that does not hold it (`t7_mm_n`): the CDS has none then,
        // whatever gene holds the CDS.
        if own.is_some_and(|o| {
            self.test_for_overlap_subset(&o.loc, &m.loc, false)
                .is_none()
        }) {
            return Ok(None);
        }
        Ok(own)
    }

    /// The feature (`MrnaFeature`) a CDS names by Feat-id that `CFeatTree` makes its parent
    /// (`None`: none): of those the tree of the CDS holds, an mRNA ahead of a segment, and of
    /// those alike the first in the order of the CDS's cross-references; a gene the CDS names
    /// ranks below both. Two alike under one Feat-id, which NCBI takes in the order of its
    /// index of Feat-ids, refuse (`FEAT_MRNA_REF`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1068-1124,1138-1157
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1459-1508,2106-2142,3171-3208
    fn named_mrna(&self, cds: &CdsFeature) -> Result<Option<usize>, Thrown> {
        // (an mRNA, its index, another alike under the same Feat-id)
        let mut best: Option<(bool, usize, bool)> = None;
        for fid in &cds.feat_id_xrefs {
            let mut here: Option<(bool, usize, bool)> = None;
            for &mi in self.mrna_by_feat_id.get(fid).into_iter().flatten() {
                let m = &self.mrnas[mi];
                let rank = !m.segment;
                if best.is_some_and(|b| b.0 || !rank)
                    || here.is_some_and(|h| (h.0 && !rank) || h.1 == mi)
                    || !self.cfeat_tree_collects(&cds.loc, &m.loc)
                {
                    continue;
                }
                here = Some(match here {
                    Some(h) if h.0 == rank => (rank, h.1, true),
                    _ => (rank, mi, false),
                });
            }
            if here.is_some() {
                best = here;
            }
        }
        match best {
            Some((_, _, true)) => Err(Thrown::Unmodeled(FEAT_MRNA_REF)),
            b => Ok(b.map(|b| b.1)),
        }
    }

    /// A Feat-id cross-reference to an mRNA or a segment (`named_mrna`) makes it the CDS's
    /// parent, and the gene the parent has (`t7_mx_*`, `t7_mm_*`, `t7e_*`) the CDS's, ahead of
    /// a gene the CDS names itself. The genes are those of the tree of the CDS
    /// (`cds_tree_genes`). The parent's gene is the one it names by Feat-id; else the first of
    /// those a Gene-ref of it names by locus tag and locus (none, also for a Gene-ref with
    /// neither, which suppresses the gene: the CDS has no gene); else the gene of the overlap
    /// scan of the parent's own ranges (`overlap_gene`), which is none when no gene holds it.
    /// The scan of a parent with the range and trans-splicing of the CDS is the CDS's own.
    /// LOSAT refuses two parents alike under one Feat-id (`named_mrna`), a Gene-ref that names
    /// several genes of the tree, an mRNA that names a segment of the tree, and a parent it does
    /// not scan (its strand or place differs from the CDS's, the CDS is not inside it, LOSAT does
    /// not read its ends, or it has cross-references with other data) where the CDS names a
    /// gene, the CDS or the parent is trans-spliced, or another gene touches them
    /// (`best_gene_for_cds`). Else such a parent gives the CDS its own gene where that gene holds
    /// the parent, and no gene where it does not.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1408-1426,1493-1560
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:2059,2106-2232,2737-2759
    /// NCBI reference (598d8ae6): c++/src/objmgr/tse_handle.cpp:890-948
    fn mrna_chain(&self, cds: &CdsFeature) -> Result<MrnaChain, Thrown> {
        let Some(mi) = self.named_mrna(cds)? else {
            return Ok(MrnaChain::Own);
        };
        let m = &self.mrnas[mi];
        // An mRNA that names a segment of the tree has that segment as its parent, ahead of a
        // gene it names, which LOSAT does not follow.
        if !m.segment {
            for fid in &m.feat_id_xrefs {
                for &si in self.mrna_by_feat_id.get(fid).into_iter().flatten() {
                    let seg = &self.mrnas[si];
                    if seg.segment && self.cfeat_tree_collects(&cds.loc, &seg.loc) {
                        return Err(Thrown::Unmodeled(FEAT_MRNA_REF));
                    }
                }
            }
        }
        for fid in &m.feat_id_xrefs {
            for &gi in self.gene_by_feat_id.get(fid).into_iter().flatten() {
                let g = &self.genes[gi];
                if self.cfeat_tree_collects(&m.loc, &g.loc)
                    && self.cfeat_tree_collects(&cds.loc, &g.loc)
                {
                    return Ok(MrnaChain::Gene(gi));
                }
            }
        }
        let cds_bios = self.range_bios(&self.loc_ranges_by_rev(&cds.loc, false));
        if let Some(r) = &m.gene_ref {
            let named: Vec<usize> = self
                .cds_tree_genes(cds, &cds_bios)
                .into_iter()
                .filter(|&gi| {
                    let g = &self.genes[gi].gene;
                    (r.locus_tag.is_some() && g.locus_tag == r.locus_tag)
                        || (r.locus.is_some() && g.locus == r.locus)
                })
                .collect();
            return match named[..] {
                [] => Ok(MrnaChain::NoGene),
                [one] => Ok(MrnaChain::Gene(one)),
                _ => Err(Thrown::Unmodeled(FEAT_MRNA_REF)),
            };
        }
        let plain = |l: &CompactLoc| l.exact && !l.feat_ref;
        let names_gene = cds
            .feat_id_xrefs
            .iter()
            .any(|fid| self.gene_by_feat_id.contains_key(fid));
        let same_range = !m.other_xref
            && m.trans_splicing == cds.trans_splicing
            && plain(&m.loc)
            && plain(&cds.loc)
            && self.loc_strands_flag(&m.loc) == self.loc_strands_flag(&cds.loc)
            && self.loc_ranges_by_rev(&m.loc, false) == self.loc_ranges_by_rev(&cds.loc, false);
        if same_range && !names_gene {
            return Ok(MrnaChain::Own);
        }
        let throws = |loc: &CompactLoc| loc.exact && loc.bio_ends == BioEnds::Throws;
        let scanned = !m.other_xref
            && !throws(&m.loc)
            && self
                .test_for_overlap_subset(&m.loc, &cds.loc, false)
                .is_some()
            && self.range_bios(&self.loc_ranges_by_rev(&m.loc, false)) == cds_bios;
        if scanned {
            return Ok(MrnaChain::Mrna(mi));
        }
        // A gene the CDS names itself comes second in NCBI's order, which LOSAT does not follow.
        if names_gene {
            return Err(Thrown::Unmodeled(FEAT_MRNA_REF));
        }
        Ok(MrnaChain::OwnIfAlone(mi))
    }

    fn own_gene_for_cds(&self, cds: &CdsFeature) -> Result<Option<&GeneFeature>, Thrown> {
        // Explicit Feat-id xref only matches a gene that `AddGenesForCds` collected into `m_InfoMap`.
        let cds_map = self.handle_range_map(&cds.loc, false);
        for fid in &cds.feat_id_xrefs {
            if let Some(gis) = self.gene_by_feat_id.get(fid) {
                for &gi in gis {
                    let g = &self.genes[gi];
                    if self.feat_ci_collects(&cds_map, &g.loc, false, false) {
                        return Ok(Some(g));
                    }
                }
            }
        }
        let child = PickChild {
            addr: cds as *const CdsFeature as usize,
            loc: &cds.loc,
            trans_splicing: cds.trans_splicing,
        };
        self.overlap_gene(cds, &child)
    }

    /// The gene `CFeatTree` gives the feature `child` (a CDS, or the parent it names) by the
    /// overlap scan of its ranges against the genes of the tree of the CDS `cds`.
    fn overlap_gene(
        &self,
        cds: &CdsFeature,
        child: &PickChild<'_>,
    ) -> Result<Option<&GeneFeature>, Thrown> {
        let cds_ranges = self.loc_ranges_by_rev(child.loc, false);
        // `CFeatTree` reads `GetStrand` of each location under one Seq-id in the tree: the CDS's
        // and that of every gene `AddGenesForCds` collected. When one throws, so does the lookup,
        // which the title catches: it names no gene.
        let throws = |loc: &CompactLoc| loc.exact && loc.bio_ends == BioEnds::Throws;
        if throws(&cds.loc) || throws(child.loc) {
            return Ok(None);
        }
        let bios = self.range_bios(&cds_ranges);
        if self.gene_loc_throws
            && self
                .cds_tree_genes(cds, &bios)
                .iter()
                .any(|&gi| throws(&self.genes[gi].loc))
        {
            return Ok(None);
        }
        let cds_map = self.handle_range_map(child.loc, false);
        // The genes are those of the tree of the CDS also for the scan of its parent: one that
        // holds a trans-spliced parent on one strand need not share a strand with the CDS.
        let tree_map =
            (!std::ptr::eq(child.loc, &cds.loc)).then(|| self.handle_range_map(&cds.loc, false));
        let first_bio = OrderLookup::FirstBio.of(child.addr, &[OrderLookup::GenePair as usize]);
        let best = self.pick_on_each_first_bio(first_bio, &cds_ranges, |bi| {
            let (Some(gene_index), Some((cds_from, cds_to))) = (
                self.genes_by_bioseq.get(&bi),
                ranges_span_on(&cds_ranges, bi),
            ) else {
                return Ok(None);
            };
            // The scan goes through the CDS's ranges by start (`PLessByStart`), and for each
            // through the gene ranges that intersect it by end (`PLessByEnd`). `CheckBest` keeps
            // the first of equal scores, so the best pair of a gene is its least (quality,
            // overlap, child rank, range end, range start), and the gene of the least pair wins.
            let cds_entries = self.cfeat_tree_entries(child.loc, bi)?;
            let mut children = cds_entries.ranges().to_vec();
            children.sort_unstable();
            let mut refused = None;
            let mut passed: GenePairs = Vec::new();
            gene_index.for_each_covering(cds_from, cds_to, |gi| {
                let g = &self.genes[gi];
                if refused.is_some()
                    || !self.feat_ci_collects(&cds_map, &g.loc, false, false)
                    || tree_map
                        .as_ref()
                        .is_some_and(|t| !self.feat_ci_collects(t, &g.loc, false, false))
                {
                    return;
                }
                let entries = match self.cfeat_tree_entries(&g.loc, bi) {
                    Ok(entries) => entries,
                    Err(t) => {
                        refused = Some(t);
                        return;
                    }
                };
                // Both tests give the same answer for every pair of the gene.
                let (mut subset, mut forced) = (None, None);
                let mut best = None;
                for (rank, c) in children.iter().enumerate() {
                    for p in entries.ranges() {
                        if c.0.max(p.0) >= c.1.min(p.1) {
                            continue;
                        }
                        // The fast check: a CDS range that is not a subrange of the gene's
                        // fails the subset test without the full one.
                        let full = (p.0 <= c.0 && c.1 <= p.1)
                            .then(|| {
                                *subset.get_or_insert_with(|| {
                                    self.test_for_overlap_subset(&g.loc, child.loc, false)
                                })
                            })
                            .flatten();
                        let (neg_quality, diff) = match full {
                            Some(d) => (0i8, d),
                            None => match *forced
                                .get_or_insert_with(|| self.trans_splicing_subset(child, g))
                            {
                                Some(d) => (1i8, d),
                                None => continue,
                            },
                        };
                        let pair = (neg_quality, diff, rank, p.1, p.0);
                        if best.is_none_or(|b| pair < b) {
                            best = Some(pair);
                        }
                    }
                }
                if let Some(pair) = best {
                    passed.push((pair, gi, entries.odd));
                }
            });
            if let Some(t) = refused {
                return Err(t);
            }
            // The pairs of a gene whose ranges (or the CDS's) are the union of its handles'
            // (`odd`) may be other: of two or more genes, each such gene may be the one, else
            // the gene of the others (an order tie).
            let odd = |p: &(GenePair, usize, Option<&'static str>)| cds_entries.odd.or(p.2);
            let known: GenePairs = passed
                .iter()
                .filter(|p| odd(p).is_none())
                .copied()
                .collect();
            let found = self.least_pair_gene(
                cds,
                child.addr,
                bi,
                &bios,
                if known.is_empty() { &passed } else { &known },
            );
            let code = passed.iter().find_map(odd);
            let (Some(code), true) = (code, passed.len() > 1) else {
                return Ok(found);
            };
            let mut picks = vec![found];
            for p in passed.iter().filter(|p| odd(p).is_some()) {
                if !picks.contains(&Some(p.1)) {
                    picks.push(Some(p.1));
                }
            }
            if picks.len() < 2 {
                return Ok(found);
            }
            let gis: Vec<usize> = passed.iter().map(|p| p.1).collect();
            let key = OrderLookup::GenePair.of(child.addr, &[&[bi][..], &gis[..]].concat());
            Ok(picks[self.order_pick(key, picks.len(), code)])
        })?;
        Ok(best.map(|gi| &self.genes[gi]))
    }

    /// The gene of the least pair among `passed` (`best_gene_for_cds` on Bioseq `bi`): genes
    /// of equal pairs go in `CFeat_CI` order (`AnnotView::cfeat_ci_cmp`), where each may be
    /// first (an order tie, `odd_order_pick`) when the tree sorts more than 16 gene ranges
    /// (`FEAT_SORT_ORDER`), and each whose place LOSAT does not model may be when one is
    /// (`HandleRangeOn::odd`).
    fn least_pair_gene(
        &self,
        cds: &CdsFeature,
        child_addr: usize,
        bi: usize,
        bios: &[usize],
        passed: &[(GenePair, usize, Option<&'static str>)],
    ) -> Option<usize> {
        let least = passed.iter().map(|p| p.0).min()?;
        let tied: Vec<usize> = passed
            .iter()
            .filter(|p| p.0 == least)
            .map(|p| p.1)
            .collect();
        if let [only] = tied[..] {
            return Some(only);
        }
        let mut views: Vec<(usize, AnnotView<'_>, Option<&'static str>)> = tied
            .iter()
            .map(|&gi| {
                let key = self.handle_range_on(&self.genes[gi].loc, bi, true);
                let view = self.genes[gi].annot_view(key.view.unwrap_or((0, 0)));
                (gi, view, key.odd())
            })
            .collect();
        views.sort_by(|a, b| a.1.cfeat_ci_cmp(&b.1));
        // Gene ranges with equal ends keep the order the tree got them in (`CFeat_CI`'s) while
        // the sort of all of them is an insertion sort: NCBI BLAST+ 2.17.0 keeps it for 16
        // ranges and not for 17 (impl/fix7/tie4/gen t5a_sort16 and t5a_sort17 of PR #1675's
        // records).
        let (code, odd): (_, Vec<bool>) =
            if self.tree_range_count(&self.cds_tree_genes(cds, bios)) > 16 {
                (Some(FEAT_SORT_ORDER), vec![true; views.len()])
            } else {
                let odd: Vec<bool> = views.iter().map(|v| v.2.is_some()).collect();
                (views.iter().find_map(|v| v.2), odd)
            };
        let gis: Vec<usize> = views.iter().map(|v| v.0).collect();
        let key = OrderLookup::GeneTie.of(child_addr, &[&[bi][..], &gis[..]].concat());
        self.odd_order_pick(key, code, &odd, |order| order.first().map(|&i| gis[i]))
    }

    /// The feature of the least diff among `cands` (diff, range, feature, what LOSAT does not
    /// model of its place) in `CFeat_CI` order, NCBI's first of them: an order tie of the
    /// lookup `key` (`odd_order_pick`) when a place is not modelled.
    fn least_diff_pick(
        &self,
        mut key: Vec<usize>,
        cands: &[(u64, (u64, u64), usize, Option<&'static str>)],
    ) -> Option<usize> {
        let odd: Vec<bool> = cands.iter().map(|c| c.3.is_some()).collect();
        key.extend(cands.iter().map(|c| c.2));
        self.odd_order_pick(key, cands.iter().find_map(|c| c.3), &odd, |order| {
            order
                .iter()
                .min_by_key(|&&i| cands[i].0)
                .map(|&i| cands[i].2)
        })
    }

    /// The overlap `CFeatTree` gives a gene and a trans-spliced CDS whose own test failed: with
    /// the CDS on the gene's strand (`plus` for an unset one), when both are under one Seq-id,
    /// the gene's strand is not mixed and the CDS's is.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:2234-2250,2654-2700
    fn trans_splicing_subset(&self, child: &PickChild<'_>, g: &GeneFeature) -> Option<u64> {
        if !(child.trans_splicing
            && child.loc.exact
            && g.loc.exact
            && child.loc.strand_free() == 255)
        {
            return None;
        }
        let g_strand = self.loc_strand(&g.loc);
        if g_strand == 255 {
            return None;
        }
        let pstrand = if g_strand == 0 { 1 } else { g_strand };
        self.test_for_overlap_subset(&g.loc, &force_loc_strand(child.loc, pstrand), false)
    }

    /// The genes `AddGenesForCds` puts in the tree of a CDS on the Bioseqs `bios`: those the
    /// annotation index finds under each range of the CDS on one of them
    /// (`SetOverlapTotalRange`, `cfeat_tree_collects`), each once.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:3171-3209,3250-3256
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:2696-2745,3129-3137
    fn cds_tree_genes(&self, cds: &CdsFeature, bios: &[usize]) -> Vec<usize> {
        let query = self.handle_range_map(&cds.loc, false);
        let mut out = Vec::new();
        for &bi in bios {
            let Some(index) = self.genes_by_bioseq.get(&bi) else {
                continue;
            };
            for (_, hr) in query
                .iter()
                .filter(|(q, _)| self.attached(*q).contains(&idx_u32(bi)))
            {
                for &(range, _) in hr.ranges.iter().filter(|(r, _)| r.0 < r.1) {
                    index.for_each_overlapping(range.0, range.1, |gi| out.push(gi));
                }
            }
        }
        out.sort_unstable();
        out.dedup();
        out.retain(|&gi| self.feat_ci_collects(&query, &self.genes[gi].loc, false, false));
        out
    }

    /// The genes an interval search of all of Bioseq `bi` finds: those listed under it
    /// (`genes_by_bioseq`) with a range on it, not only an empty one that the index adds for
    /// a segment of the master that their location skips.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:219-258
    fn interval_genes(&self, bi: usize) -> impl Iterator<Item = usize> + '_ {
        self.genes_by_bioseq
            .get(&bi)
            .into_iter()
            .flat_map(|ids| ids.iter_ids())
            .filter(move |&gi| self.pieces_union_on(&self.genes[gi].loc, bi).is_some())
    }

    /// The number of gene ranges `CFeatTree` sorts at once for the genes `tree`: one per handle
    /// of a location under more than one Seq-id, and for one under a single Seq-id its ranges
    /// (`cfeat_tree_entries`; two when the location is split, and at least one). LOSAT counts
    /// two for a location it refuses to split.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:1706-1739,1762-1823,1850-1877
    fn tree_range_count(&self, tree: &[usize]) -> usize {
        tree.iter()
            .map(|&gi| {
                let loc = &self.genes[gi].loc;
                if !loc.exact {
                    let mut ids: Vec<IdRef> = loc.pieces.iter().filter_map(|p| p.id).collect();
                    ids.sort_unstable();
                    ids.dedup();
                    let handles = self.handle_range_map(loc, false).len();
                    return handles.max(ids.len()).max(1);
                }
                loc.first_id.and_then(|r| self.bio_of(r)).map_or(1, |bi| {
                    self.cfeat_tree_entries(loc, bi)
                        .map_or(2, |e| usize::from(e.len.max(1)))
                })
            })
            .sum()
    }

    /// Whether the query location `target` has one Seq-id whose Bioseq the scope finds circular
    /// (`TestForOverlap64` is then given a circular length).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1001-1032
    fn circular_query(&self, target: &CompactLoc) -> bool {
        target.exact
            && target
                .first_id
                .and_then(|r| self.bio_of(r))
                .is_some_and(|b| self.circular.contains(&b))
    }

    /// The features of one type (`index`, `locs` their locations) a feature iterator on the
    /// CDS's Bioseq `cds_bio` may take: those whose total span there covers the CDS's range,
    /// and, for a query that searches unresolved Seq-ids, those with a part on an unresolved
    /// Seq-id of the same handle as one of the query's (`feat_ci_collects` tests each).
    fn collect_candidates<'a>(
        &self,
        query: &OverlapQuery,
        cds_ranges: &[(usize, bool, u64, u64)],
        cds_bio: Option<usize>,
        index: &HashMap<usize, SpanIndex>,
        locs: impl Iterator<Item = &'a CompactLoc>,
    ) -> Vec<usize> {
        let mut out = Vec::new();
        if let Some(b) = cds_bio {
            if let (Some(index), Some((from, to))) = (index.get(&b), ranges_span_on(cds_ranges, b))
            {
                index.for_each_covering(from, to, |i| out.push(i));
            }
        }
        if query.unresolved {
            let keys: Vec<u32> = query
                .handles
                .iter()
                .filter(|(q, _)| self.bio_of(*q).is_none())
                .map(|(q, _)| self.unresolved_key[*q as usize])
                .collect();
            let before = out.len();
            for (i, loc) in locs.enumerate() {
                let hit = self.handle_range_map(loc, true).iter().any(|(f, _)| {
                    self.bio_of(*f).is_none() && keys.contains(&self.unresolved_key[*f as usize])
                });
                if hit {
                    out.push(i);
                }
            }
            if out.len() > before {
                out.sort_unstable();
                out.dedup();
            }
        }
        out
    }

    /// Best overlapping `Biosrc` feature under `eOverlap_SubsetRev` (`GetBestOverlappingFeat`)
    /// for `target`, the CDS's location or its reverse complement, among the features its
    /// iterator on `query` (`overlap_query`) collects (`source_taxname_via_cds`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2044-2096
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:908-943,964-974,1092,1158-1205
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1054-1183,1375-1386,2700-2735
    fn biosrc_overlapping(
        &self,
        cds: &CdsFeature,
        target: &CompactLoc,
        query: &OverlapQuery,
    ) -> Result<Option<&BiosrcFeature>, Thrown> {
        let cds_ranges = self.loc_ranges_by_rev(&cds.loc, false);
        let circ = self.circular_query(target);
        let rev = !std::ptr::eq(target, &cds.loc);
        // The best of the candidates of the iterator's search on `bio` (none: only the
        // unresolved Seq-ids of `query`).
        let pick = |bio: Option<usize>| -> Result<Option<usize>, Thrown> {
            let found = self.collect_candidates(
                query,
                &cds_ranges,
                bio,
                &self.biosrcs_by_bioseq,
                self.biosrcs.iter().map(|s| &s.loc),
            );
            // `CFeat_CI` orders the candidates by their index keys; the first of the least diff
            // wins.
            let cds_odd = bio.and_then(|bi| self.query_odd_on(query, target, bi));
            let mut cands: Vec<(u64, (u64, u64), usize, Option<&'static str>)> = Vec::new();
            for si in found {
                let src = &self.biosrcs[si];
                if !self.feat_ci_collects(&query.handles, &src.loc, true, query.unresolved) {
                    continue;
                }
                // `GetLength` of a Bioseq whose inst has no length throws an exception that ends
                // the iterator's loop, or gives a length LOSAT does not compute.
                if (self.whole_len_unset(&src.loc) || self.whole_len_unset(target))
                    && self.overlap_start(&src.loc, target, circ).is_some()
                {
                    return Err(Thrown::Unmodeled(SUBSET_WHOLE_UNSET));
                }
                let Some(diff) = self.test_for_overlap_subset(&src.loc, target, circ) else {
                    continue;
                };
                let key = bio
                    .map(|bi| self.handle_range_on(&src.loc, bi, true))
                    .unwrap_or_default();
                cands.push((diff, key.view.unwrap_or((0, 0)), si, cds_odd.or(key.odd())));
            }
            cands.sort_by(|a, b| {
                self.biosrcs[a.2]
                    .annot_view(a.1)
                    .cfeat_ci_cmp(&self.biosrcs[b.2].annot_view(b.1))
            });
            let key =
                OrderLookup::Biosrc.of_feature(cds, &[bio.unwrap_or(usize::MAX), usize::from(rev)]);
            Ok(self.least_diff_pick(key, &cands))
        };
        let first_bio = OrderLookup::FirstBio
            .of_feature(cds, &[OrderLookup::Biosrc as usize, usize::from(rev)]);
        let best = if self.range_bios(&cds_ranges).is_empty() {
            pick(None)?
        } else {
            self.pick_on_each_first_bio(first_bio, &cds_ranges, |bi| pick(Some(bi)))?
        };
        Ok(best.map(|si| &self.biosrcs[si]))
    }

    /// Best overlapping `Gene` feature under `eOverlap_Contained` (`GetBestOverlappingFeat`,
    /// `x_GetSegSeqInfoViaCDS`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2621-2638
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:908-943,958-962,1144-1205
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1054-1183,1375-1386,2737-2740
    fn best_contained_gene(
        &self,
        cds: &CdsFeature,
        query: &OverlapQuery,
    ) -> Result<Option<&GeneFeature>, Thrown> {
        Ok(self
            .best_contained_gene_idx::<false>(&cds.loc, cds as *const CdsFeature as usize, query)?
            .map(|gi| &self.genes[gi]))
    }

    /// Unified `sequence::GetBestOverlappingFeat` (`eSubtype_gene`, `eOverlap_Contained`) for both
    /// `x_GetSegSeqInfoViaCDS` (`IGNORE_STRAND = false`) and `CAutoDef`'s `GetOverlappingGene`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:896-943,950-1205
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1054-1183,1375-1386,2737-2740
    fn best_contained_gene_idx<const IGNORE_STRAND: bool>(
        &self,
        loc: &CompactLoc,
        feat_addr: usize,
        query: &OverlapQuery,
    ) -> Result<Option<usize>, Thrown> {
        let cds_ranges = self.loc_ranges_by_rev(loc, false);
        let circ = if IGNORE_STRAND {
            false
        } else {
            self.circular_query(loc)
        };
        let q_plus = if IGNORE_STRAND {
            Some(loc_with_strand_plus(loc))
        } else {
            None
        };
        let q_ref = q_plus.as_ref().unwrap_or(loc);
        // The best of the candidates of the iterator's search on `bio` (none: only the
        // unresolved Seq-ids of `query`).
        let pick = |bio: Option<usize>| -> Result<Option<usize>, Thrown> {
            let found = self.collect_candidates(
                query,
                &cds_ranges,
                bio,
                &self.genes_by_bioseq,
                self.genes.iter().map(|g| &g.loc),
            );
            // `CFeat_CI` orders the candidates by their index keys.
            let cds_odd = bio.and_then(|bi| self.query_odd_on(query, loc, bi));
            let mut cands: Vec<(u64, (u64, u64), usize, Option<&'static str>)> = Vec::new();
            for gi in found {
                let g = &self.genes[gi];
                if !self.feat_ci_collects_impl::<IGNORE_STRAND>(
                    &query.handles,
                    &g.loc,
                    false,
                    query.unresolved,
                ) {
                    continue;
                }
                let diff = if IGNORE_STRAND {
                    let g_plus = loc_with_strand_plus(&g.loc);
                    self.test_for_overlap_contained(&g_plus, q_ref, false)
                } else {
                    self.test_for_overlap_contained(&g.loc, loc, circ)
                };
                let Some(diff) = diff else {
                    continue;
                };
                let key = bio
                    .map(|bi| self.handle_range_on(&g.loc, bi, true))
                    .unwrap_or_default();
                cands.push((diff, key.view.unwrap_or((0, 0)), gi, cds_odd.or(key.odd())));
            }
            // Order into `CFeat_CI` (`CAnnotObject_Less`) order first; NCBI then takes the first
            // of a stable sort by `COverlapPairLess` (diff ASC, and `CGene_ref::GetLabel` ASC on
            // `eSame` locations), which is the first of the least unless `label_sort_odd` says.
            cands.sort_by(|a, b| {
                self.genes[a.2]
                    .annot_view(a.1)
                    .cfeat_ci_cmp(&self.genes[b.2].annot_view(b.1))
            });
            let intervals: Vec<_> = cands
                .iter()
                .map(|c| self.sorted_bioseq_intervals(&self.genes[c.2].loc))
                .collect();
            let labels: Vec<Vec<u8>> = cands
                .iter()
                .map(|c| self.genes[c.2].gene.get_label())
                .collect();
            let (code, odd) = label_sort_odd(&cands, &intervals, &labels);
            let gis: Vec<usize> = cands.iter().map(|c| c.2).collect();
            let key = OrderLookup::ContainedGene.of(
                feat_addr,
                &[
                    &[bio.unwrap_or(usize::MAX), usize::from(IGNORE_STRAND)][..],
                    &gis[..],
                ]
                .concat(),
            );
            Ok(self.odd_order_pick(key, code, &odd, |order| {
                order
                    .iter()
                    .min_by(|&&a, &&b| {
                        cands[a].0.cmp(&cands[b].0).then_with(|| {
                            if intervals[a] == intervals[b] {
                                labels[a].cmp(&labels[b])
                            } else {
                                std::cmp::Ordering::Equal
                            }
                        })
                    })
                    .map(|&i| cands[i].2)
            }))
        };
        let first_bio = OrderLookup::FirstBio.of(
            feat_addr,
            &[
                OrderLookup::ContainedGene as usize,
                usize::from(IGNORE_STRAND),
            ],
        );
        if self.range_bios(&cds_ranges).is_empty() {
            pick(None)
        } else {
            self.pick_on_each_first_bio(first_bio, &cds_ranges, |bi| pick(Some(bi)))
        }
    }

    /// `sequence::GetBioseqFromSeqLoc` for `GetGeneForFeature`: first Bioseq resolved by `loc`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1532
    pub(super) fn bioseq_from_seqloc(&self, loc: &CompactLoc) -> Option<usize> {
        loc.first_id.and_then(|r| self.bio_of(r)).or_else(|| {
            loc.pieces
                .iter()
                .find_map(|p| p.id.and_then(|r| self.bio_of(r)))
        })
    }

    /// `sequence::GetOverlappingGene` with `eTransSplicing` for `CAutoDef`, propagating
    /// `CSeq_loc::GetStrand()` and `GetOverlappingFeatures` exceptions (`Thrown`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1366-1412
    #[cold]
    #[inline(never)]
    pub(super) fn get_overlapping_gene_for_autodef(
        &self,
        loc: &CompactLoc,
        loc_strand: Result<i32, LocThrow>,
        is_trans_spliced: bool,
    ) -> Result<Option<usize>, Thrown> {
        let feat_addr = loc as *const CompactLoc as usize;
        let try_yes = || -> Result<Option<usize>, Thrown> {
            let query = self.overlap_query_impl::<true>(loc)?;
            let Some(gi) = self.best_contained_gene_idx::<true>(loc, feat_addr, &query)? else {
                return Ok(None);
            };
            Ok((self.genes[gi].loc.pieces.len() >= 2).then_some(gi))
        };
        let try_no = || -> Result<Option<usize>, Thrown> {
            let query = self.overlap_query_impl::<false>(loc)?;
            let Some(gi) = self.best_contained_gene_idx::<false>(loc, feat_addr, &query)? else {
                return Ok(None);
            };
            Ok((self.genes[gi].loc.pieces.len() < 2).then_some(gi))
        };
        if is_trans_spliced {
            return try_yes();
        }
        let strand = loc_strand.map_err(Thrown::Loc)?;
        if strand == 3 || strand == 255 {
            return try_yes();
        }
        match try_yes()? {
            Some(gi) => Ok(Some(gi)),
            None => try_no(),
        }
    }

    /// Whether gene `gi` has any location piece resolving to `bio_idx` (`GetLocalGeneByLocus`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1471-1505
    pub(super) fn gene_is_on_bioseq(&self, gi: usize, bio_idx: usize) -> bool {
        let loc = &self.genes[gi].loc;
        if let Some(r) = loc.first_id.filter(|_| loc.exact) {
            return self.bio_of(r) == Some(bio_idx);
        }
        loc.pieces
            .iter()
            .any(|p| p.id.and_then(|r| self.bio_of(r)) == Some(bio_idx))
    }
}

/// `CSeq_loc::SetStrand` to `eNa_strand_plus` on a `CompactLoc` (`GetOverlappingFeatures` under
/// `fBestFeat_IgnoreStrand`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1104-1118
fn loc_with_strand_plus(loc: &CompactLoc) -> CompactLoc {
    let mut out = loc.clone();
    out.strand = if out.pieces.iter().all(|p| p.is_whole) {
        0
    } else {
        1
    };
    for p in &mut out.pieces {
        if !p.is_whole {
            p.strand = 1;
        }
    }
    out
}

/// The code and the candidates of `best_contained_gene` (diff, range, gene, what LOSAT does not
/// model of its place; in `CFeat_CI` order) whose place is odd for `odd_order_pick`, where
/// `intervals` and `labels` are the genes' sorted intervals and labels. NCBI's stable sort
/// orders them by diff, then by label between genes of the same intervals: a strict weak order,
/// whose first is the first of the least, unless two genes of the same intervals and other
/// labels have the diff of a gene of other intervals (each of the two is then equal to that one
/// and not to the other). Then the first is the sort's own, and each candidate may be it
/// (`FEAT_LABEL_SORT`). LOSAT's diff of a gene whose place it does not model may be other than
/// NCBI's, so such a gene may have any diff here.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:908-943,1201-1205
fn label_sort_odd<I: PartialEq>(
    cands: &[(u64, (u64, u64), usize, Option<&'static str>)],
    intervals: &[I],
    labels: &[Vec<u8>],
) -> (Option<&'static str>, Vec<bool>) {
    let n = cands.len();
    let diff = |i: usize| cands[i].3.is_none().then_some(cands[i].0);
    let loose = (0..n).any(|a| {
        (0..n).any(|b| intervals[b] == intervals[a] && labels[b] != labels[a])
            && (0..n).any(|c| {
                intervals[c] != intervals[a]
                    && match (diff(a), diff(c)) {
                        (Some(x), Some(y)) => x == y,
                        _ => true,
                    }
            })
    });
    if loose {
        (Some(FEAT_LABEL_SORT), vec![true; n])
    } else {
        (
            cands.iter().find_map(|c| c.3),
            cands.iter().map(|c| c.3.is_some()).collect(),
        )
    }
}

/// The best pair of a gene with a CDS in `CFeatTree`'s scan (quality, overlap, child rank, range
/// end, range start; `best_gene_for_cds`).
type GenePair = (i8, u64, usize, u64, u64);

/// Genes with their best pair and what LOSAT does not model of their ranges.
type GenePairs = Vec<(GenePair, usize, Option<&'static str>)>;

/// The lookups of the order ties (`OrderTie::key` starts with one, then what it looks for).
#[derive(Clone, Copy)]
enum OrderLookup {
    FirstBio,
    ProductProt,
    GenePair,
    GeneTie,
    Biosrc,
    ContainedGene,
    NrGene,
    LongestProt,
    SegCds,
    ProductCds,
}

impl OrderLookup {
    /// The key of this lookup for the feature `f` of the index (by its address, which stays
    /// while the index lives) and the rest it names (`more`).
    fn of_feature<T>(self, f: &T, more: &[usize]) -> Vec<usize> {
        self.of(f as *const T as usize, more)
    }

    /// The key of this lookup for `what` (a Bioseq, or a feature's address) and `more`.
    fn of(self, what: usize, more: &[usize]) -> Vec<usize> {
        let mut key = vec![self as usize, what];
        key.extend_from_slice(more);
        key
    }
}

/// `IsReverse` for `ENa_strand`: true for `minus` (2) and `both-rev` (4).
///
/// NCBI reference (598d8ae6): c++/include/objects/seqloc/Na_strand.hpp:75-79
pub(super) fn is_reverse_strand(s: i32) -> bool {
    matches!(s, 2 | 4)
}

/// `Reverse` for `ENa_strand` used by `SeqLocRevCmpl`.
///
/// NCBI reference (598d8ae6): c++/include/objects/seqloc/Na_strand.hpp:90-105
pub(super) fn reverse_strand(s: i32) -> i32 {
    match s {
        0 | 1 => 2,
        2 => 1,
        3 => 4,
        4 => 3,
        other => other,
    }
}

/// `s_Test_Strands` in `TestForOverlap64`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:1246-1261
fn test_strands(s1: i32, s2: i32) -> bool {
    if s1 == 255 || s2 == 255 {
        return false;
    }
    s1 == s2 || s1 == 3 || s2 == 3 || (s1 == 0 && s2 != 2) || (s2 == 0 && s1 != 2)
}

/// `SeqLocRevCmpl` on a `CompactLoc`: flips every piece's strand via `Reverse` and reverses order.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:970-974
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_interval.cpp:244-251
fn reverse_loc(loc: &CompactLoc) -> CompactLoc {
    let pieces: Vec<LocPiece> = loc
        .pieces
        .iter()
        .rev()
        .map(|p| {
            let mut q = p.clone();
            if !q.is_whole {
                q.strand = reverse_strand(q.strand);
            }
            q
        })
        .collect();
    // Preserve `whole` strand (`both` -> `both`, `FlipStrand` does not alter `whole`), also when
    // the strand waits for the picks of ties (`Scope::strand`).
    let keeps_strand = loc.pieces.len() == 1 && loc.pieces[0].is_whole;
    let strand = if keeps_strand {
        loc.strand
    } else {
        reverse_strand(loc.strand)
    };
    let n = idx_u32(loc.pieces.len());
    let marks = loc
        .marks
        .iter()
        .rev()
        .map(|m| LocMark { at: n - m.at, ..*m })
        .collect();
    CompactLoc {
        pieces,
        marks,
        strand,
        is_complex: loc.is_complex,
        exact: loc.exact,
        feat_ref: loc.feat_ref,
        first_id: loc.first_id,
        ids: loc.ids.clone(),
        deferred: match loc.deferred {
            d if keeps_strand => d,
            Deferred::No => Deferred::No,
            Deferred::Strand => Deferred::Reversed,
            Deferred::Reversed => Deferred::Strand,
        },
        length_unknown: loc.length_unknown,
        revcomp_unsupported: loc.revcomp_unsupported,
        query: [loc.query[1], loc.query[0]],
        except: ExceptMode::None,
        bio_ends: BioEnds::default(),
        sub_ranges: loc
            .sub_ranges
            .as_ref()
            .map(|r| r.iter().rev().copied().collect()),
    }
}

/// Forces all pieces and top strand of `loc` to `strand` (matching `SetStrand` on the cloned
/// child location for trans-spliced features).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:2676-2684
fn force_loc_strand(loc: &CompactLoc, strand: i32) -> CompactLoc {
    let pieces = loc
        .pieces
        .iter()
        .map(|p| {
            let mut q = p.clone();
            q.strand = strand;
            q
        })
        .collect();
    CompactLoc {
        pieces,
        marks: loc.marks.clone(),
        strand,
        is_complex: loc.is_complex,
        exact: loc.exact,
        feat_ref: loc.feat_ref,
        first_id: loc.first_id,
        ids: loc.ids.clone(),
        deferred: Deferred::No,
        length_unknown: loc.length_unknown,
        revcomp_unsupported: loc.revcomp_unsupported,
        query: loc.query,
        except: ExceptMode::None,
        bio_ends: BioEnds::default(),
        sub_ranges: loc.sub_ranges.clone(),
    }
}

/// The total length of the union of the ranges under each key (strands ignored), for
/// `TseFeatureIndex::coverage`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:203-212
fn coverage_len(ranges: &[(usize, bool, u64, u64)]) -> u64 {
    let mut sorted: Vec<(usize, u64, u64)> = ranges
        .iter()
        .map(|&(bi, _, from, to_open)| (bi, from, to_open))
        .collect();
    sorted.sort_unstable();
    let mut total = 0u64;
    let mut cur: Option<(usize, u64, u64)> = None;
    for (bi, from, to_open) in sorted {
        match cur {
            Some((cbi, cf, ct)) if cbi == bi && from <= ct => {
                cur = Some((cbi, cf, ct.max(to_open)));
            }
            Some((_, cf, ct)) => {
                total = total.saturating_add(ct.saturating_sub(cf));
                cur = Some((bi, from, to_open));
            }
            None => cur = Some((bi, from, to_open)),
        }
    }
    if let Some((_, cf, ct)) = cur {
        total = total.saturating_add(ct.saturating_sub(cf));
    }
    total
}

/// `s_GetUncoveredLength`: sum of subranges of `outer` not covered by `inner` on the same
/// `(bio_idx, is_reverse)`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:1479-1532
fn uncovered_len_by_rev(
    outer: &[(usize, bool, u64, u64)],
    inner: &[(usize, bool, u64, u64)],
) -> u64 {
    let mut diff = 0u64;
    for &(bi, rev, mut from, to_open) in outer {
        for &(ibi, irev, ifrom, ito) in inner {
            if ibi != bi || irev != rev || ito <= from {
                continue;
            }
            if ifrom >= to_open {
                break;
            }
            if ifrom > from {
                diff = diff.saturating_add(ifrom - from);
            }
            if ito < to_open {
                from = ito;
            } else {
                from = to_open;
                break;
            }
        }
        diff = diff.saturating_add(to_open.saturating_sub(from));
    }
    diff
}

/// Checks that `outer` and `inner` are non-empty and every `(bio, rev, from, to_open)` in `inner`
/// lies inside some range in `outer` on the same Bioseq and strand orientation.
fn ranges_contain_all(
    outer: &[(usize, bool, u64, u64)],
    inner: &[(usize, bool, u64, u64)],
) -> bool {
    !outer.is_empty()
        && !inner.is_empty()
        && inner.iter().all(|&(bi, rev, from, to_open)| {
            outer.iter().any(|&(obi, orev, ofrom, oto)| {
                obi == bi && orev == rev && ofrom <= from && oto >= to_open
            })
        })
}

fn ranges_span_on(ranges: &[(usize, bool, u64, u64)], bio_idx: usize) -> Option<(u64, u64)> {
    let mut min_from = u64::MAX;
    let mut max_to = 0u64;
    let mut any = false;
    for &(bi, _, from, to_open) in ranges {
        if bi == bio_idx {
            min_from = min_from.min(from);
            max_to = max_to.max(to_open);
            any = true;
        }
    }
    any.then_some((min_from, max_to))
}

/// Adds feature `feat_idx` to `map` under every Bioseq whose features include a piece of `loc`
/// (`TseFeatureIndex::attached`; `empty` sub-locations add none).
fn index_loc_bioseqs(
    loc: &CompactLoc,
    attach_start: &[u32],
    attach_bios: &[u32],
    map: &mut HashMap<usize, Vec<usize>>,
    feat_idx: usize,
) {
    for p in &loc.pieces {
        let Some(r) = p.id else { continue };
        let r = r as usize;
        for &bio in &attach_bios[attach_start[r] as usize..attach_start[r + 1] as usize] {
            let list = map.entry(bio as usize).or_default();
            if list.last() != Some(&feat_idx) {
                list.push(feat_idx);
            }
        }
    }
}

/// Extracts `Dbtag::GetLabel` from a `Dbtag` `Value`.
///
/// NCBI reference (598d8ae6): c++/src/objects/general/Dbtag.cpp:187-209
fn dbtag_label(val: &Value) -> Option<Vec<u8>> {
    let Value::Str(db) = val.member(member::dbtag::DB.index())? else {
        return None;
    };
    let tag = val.member(member::dbtag::TAG.index())?;
    if let Some(str_val) = obj_id_str(tag) {
        if str_val.len() > db.len()
            && str_val[db.len()] == b':'
            && str_val[..db.len()].eq_ignore_ascii_case(db)
        {
            return Some(str_val.to_vec());
        }
        let mut out = Vec::with_capacity(db.len() + 2 + str_val.len());
        out.extend_from_slice(db);
        out.extend_from_slice(b": ");
        out.extend_from_slice(str_val);
        return Some(out);
    }
    if let Some(id_val) = obj_id_int(tag) {
        let mut out = db.clone();
        out.extend_from_slice(b": ");
        out.extend_from_slice(id_val.to_string().as_bytes());
        return Some(out);
    }
    Some(db.clone())
}

fn extract_gene_ref(val: &Value) -> CompactGeneRef {
    let get_str = |idx: usize| match val.member(idx) {
        Some(Value::Str(b)) => Some(b.clone()),
        _ => None,
    };
    let first_syn = val
        .member(member::gene_ref::SYN.index())
        .and_then(as_list)
        .and_then(|list| list.first())
        .and_then(|v| match v {
            Value::Str(b) => Some(b.clone()),
            _ => None,
        });
    let first_db_label = val
        .member(member::gene_ref::DB.index())
        .and_then(as_list)
        .and_then(|list| list.first())
        .and_then(dbtag_label);
    CompactGeneRef {
        locus: get_str(member::gene_ref::LOCUS.index()),
        desc: get_str(member::gene_ref::DESC.index()),
        locus_tag: get_str(member::gene_ref::LOCUS_TAG.index()),
        first_syn,
        first_db_label,
        maploc: get_str(member::gene_ref::MAPLOC.index()),
    }
}

fn prot_ref_label(val: &Value) -> Vec<u8> {
    if let Some(Value::Str(first)) = val
        .member(member::prot_ref::NAME.index())
        .and_then(as_list)
        .and_then(|l| l.first())
    {
        return first.clone();
    }
    if let Some(Value::Str(desc)) = val.member(member::prot_ref::DESC.index()) {
        return desc.clone();
    }
    if let Some(lbl) = val
        .member(member::prot_ref::DB.index())
        .and_then(as_list)
        .and_then(|l| l.first())
        .and_then(dbtag_label)
    {
        return lbl;
    }
    Vec::new()
}

/// Extracts `Seq-feat.qual` + `Seq-feat.comment` fallback label (`feature.cpp:717-738`).
fn extract_qual_comment_fallback(feat: &Value) -> Vec<u8> {
    let mut out = Vec::new();
    if let Some(quals) = feat
        .member(member::seq_feat::QUAL.index())
        .and_then(as_list)
    {
        let mut prefix: &[u8] = b"/";
        for q in quals {
            if let Some(Value::Str(qname)) = q.member(member::gb_qual::QUAL.index()) {
                out.extend_from_slice(prefix);
                out.extend_from_slice(qname);
                prefix = b" /";
                if let Some(Value::Str(qval)) = q.member(member::gb_qual::VAL.index()) {
                    if !qval.is_empty() {
                        out.push(b'=');
                        out.extend_from_slice(qval);
                    }
                }
            }
        }
    }
    if let Some(Value::Str(comment)) = feat.member(member::seq_feat::COMMENT.index()) {
        if out.is_empty() {
            out.extend_from_slice(comment);
        } else {
            out.extend_from_slice(b"; ");
            out.extend_from_slice(comment);
        }
    }
    out
}

/// `IsSameBioseq` and `GetId` with the TSE scope (`TseFeatureIndex::resolve_ids`).
struct Scope<'a> {
    interner: &'a SeqIdInterner,
    bio_of: &'a [Option<u32>],
    ties: &'a [Tie],
    tie_state: &'a RefCell<TieState>,
}

impl Scope<'_> {
    /// The Bioseq the scope finds for the interned Seq-id `r`; for a tie, the pick that the title
    /// is made with, noting that the title read it.
    fn bio(&self, r: IdRef) -> Option<u32> {
        match self.tie(r) {
            None => self.bio_of[r as usize],
            Some(t) => {
                let mut state = self.tie_state.borrow_mut();
                state.read[t] = true;
                if let Some(d) = self.ties[t].dynamic {
                    state.dynamic_read[d] = true;
                }
                state.picks(self.ties, t)[state.pick[t]]
            }
        }
    }

    /// Whether the TSE finds a Bioseq for the interned Seq-id `r` (`CTSE_Info::FindMatchingBioseq`
    /// with its matching Seq-ids): a lookup the scope does not keep. Every pick of a tie finds
    /// one; a `DynamicName`'s picks may not, so the title is made at each of them, but the scope
    /// keeps none (the `DynamicName` is not fixed by it).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:776-780,822-843
    fn tse_found(&self, r: IdRef) -> bool {
        match self.tie(r) {
            None => self.bio_of[r as usize].is_some(),
            Some(t) if self.ties[t].dynamic.is_none() => true,
            Some(t) => {
                let mut state = self.tie_state.borrow_mut();
                state.read[t] = true;
                state.picks(self.ties, t)[state.pick[t]].is_some()
            }
        }
    }

    /// The Bioseq the TSE finds for `r` (`tse_found`), whose length a walk reads: for a tie, the
    /// pick the title is made with.
    fn tse_bio(&self, r: IdRef) -> Option<u32> {
        match self.tie(r) {
            None => self.bio_of[r as usize],
            Some(t) => {
                let mut state = self.tie_state.borrow_mut();
                state.read[t] = true;
                state.picks(self.ties, t)[state.pick[t]]
            }
        }
    }

    /// Whether `r` is a `DynamicName`'s Seq-id, for which what the scope finds changes with the
    /// titles.
    fn is_dynamic(&self, r: IdRef) -> bool {
        self.tie(r).is_some_and(|t| self.ties[t].dynamic.is_some())
    }

    /// A lookup with the scope whose Bioseq the title does not use: the scope keeps what it finds
    /// for a `DynamicName` (`Fixed`).
    fn keep(&self, r: IdRef) {
        if let Some(t) = self.tie(r) {
            if let Some(d) = self.ties[t].dynamic {
                let mut state = self.tie_state.borrow_mut();
                state.read[t] = true;
                state.dynamic_read[d] = true;
            }
        }
    }

    /// `tse_found` when NCBI takes the entry, before any title: `None` for a `DynamicName`, which
    /// LOSAT does not decide there. NCBI decides it by the handles made by then (the entry's
    /// Seq-ids, its annotation index and the master's segments before this one), so `start_entry`
    /// also refuses where those leave one answer, as for a master of one segment (an
    /// over-refusal).
    fn found_at_start(&self, r: IdRef) -> Option<bool> {
        match self.tie(r) {
            None => Some(self.bio_of[r as usize].is_some()),
            Some(t) if self.ties[t].dynamic.is_none() => Some(true),
            Some(_) => None,
        }
    }

    fn tie(&self, r: IdRef) -> Option<usize> {
        if self.ties.is_empty() {
            return None;
        }
        self.ties.binary_search_by_key(&r, |t| t.id).ok()
    }

    /// `IsSameBioseq` with a scope: `CSeq_id::Match`, one handle, or one Bioseq that the scope
    /// finds for both.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:300-321
    /// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1880-1893
    fn same(&self, a: IdRef, b: IdRef) -> bool {
        self.interner.same_free(a, b) || self.bio(a).is_some_and(|bio| self.bio(b) == Some(bio))
    }

    /// `GetId` with the scope: the first Seq-id of `loc` when `s_GetId` finds every Seq-id on its
    /// Bioseq.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:325-370
    fn loc_id(&self, loc: &CompactLoc) -> Option<IdRef> {
        let first = loc.first_id?;
        match &loc.ids {
            LocIds::None => None,
            LocIds::Free => Some(first),
            LocIds::Scoped(scoped) => scoped
                .ids
                .iter()
                .all(|&x| self.same(first, x))
                .then_some(first),
        }
    }

    /// `GetStrand` with the scope for a location that is on one Bioseq only through the scope:
    /// `s_GetStrand` when `IsOneBioseq` holds. A location on a tie waits for the picks
    /// (`TseFeatureIndex::loc_strand`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:385-389,481-513
    fn apply_strand(&self, loc: &mut CompactLoc) {
        if let LocIds::Scoped(scoped) = &loc.ids {
            if loc.exact {
                return;
            }
            if loc.first_id.is_some_and(|f| self.tie(f).is_some())
                || scoped.ids.iter().any(|&x| self.tie(x).is_some())
            {
                loc.deferred = Deferred::Strand;
            } else if self.loc_id(loc).is_some() {
                loc.strand = scoped.strand;
            }
        }
    }

    /// `GetStrand` with the scope of `loc` (`apply_strand`, at the picks of its ties).
    fn strand(&self, loc: &CompactLoc) -> i32 {
        if loc.deferred == Deferred::No {
            return loc.strand;
        }
        let strand = match &loc.ids {
            LocIds::Scoped(scoped) if self.loc_id(loc).is_some() => scoped.strand,
            _ => 0,
        };
        if loc.deferred == Deferred::Reversed {
            reverse_strand(strand)
        } else {
            strand
        }
    }
}

/// Adds to `picks` the Bioseqs at which `x_GetSeqMatch` may end among the Bioseq Seq-ids `cands`
/// that the scope finds for a Seq-id (`None` when there are none): NCBI's walk of their handles,
/// whose one owner is `relation::weak_match_ends` (`CScope::GetBioseqHandle` of a feature lookup
/// reaches it through `CDataSource_ScopeInfo::BestResolve`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1857-1877,2167
/// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-835,865-882
fn pick_set(cands: &[Candidate<'_>], picks: &mut Vec<Option<u32>>) {
    let held: Vec<(&ParsedSeqId, u32)> = cands.iter().map(|c| (c.id, c.bio)).collect();
    for pick in weak_match_ends(&held) {
        if !picks.contains(&pick) {
            picks.push(pick);
        }
    }
}

/// What the scope finds among `cands` (`pick_set`).
fn pick_candidate(cands: &[Candidate<'_>]) -> Found {
    match cands {
        [] => Found::None,
        [one] => Found::One(one.bio),
        _ if cands.iter().all(|c| c.bio == cands[0].bio) => Found::One(cands[0].bio),
        _ => {
            let mut picks = Vec::new();
            pick_set(cands, &mut picks);
            Found::from_picks(picks)
        }
    }
}

/// What the scope finds among `cands` and any of the trees of `unsure` (whose name matches NCBI
/// may or may not take, `accession_name_match`).
fn pick_candidate_unsure(cands: &[Candidate<'_>], unsure: &[Candidate<'_>]) -> Found {
    if unsure.is_empty() {
        return pick_candidate(cands);
    }
    let mut trees: Vec<u8> = unsure.iter().map(Candidate::tree).collect();
    trees.sort_unstable();
    trees.dedup();
    let mut picks = Vec::new();
    let mut all: Vec<Candidate<'_>> = Vec::with_capacity(cands.len() + unsure.len());
    for mask in 0u64..(1u64 << trees.len()) {
        all.clear();
        all.extend_from_slice(cands);
        all.extend(unsure.iter().copied().filter(|c| {
            let at = trees
                .iter()
                .position(|&t| t == c.tree())
                .expect("a tree of unsure");
            (mask >> at) & 1 == 1
        }));
        pick_set(&all, &mut picks);
    }
    Found::from_picks(picks)
}

/// The picks of `found`, which is not a `DynamicName`.
fn found_picks(found: Found) -> Box<[Option<u32>]> {
    match found {
        Found::None => Box::new([None]),
        Found::One(bio) => Box::new([Some(bio)]),
        Found::Picks(picks) => picks.into_boxed_slice(),
        Found::Dynamic(_) => unreachable!("a DynamicName is found only by resolve_ids"),
    }
}

impl Found {
    fn of(bio: Option<u32>) -> Self {
        bio.map_or(Found::None, Found::One)
    }

    fn from_picks(picks: Vec<Option<u32>>) -> Self {
        match picks.as_slice() {
            [one] => Found::of(*one),
            _ => Found::Picks(picks),
        }
    }
}

/// `NStr::StringToNonNegativeInt` of `text` when `NStr::IntToString` gives `text` back.
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:2750-2758
fn canonical_non_negative(text: &[u8]) -> Option<i32> {
    if text.is_empty()
        || !text.iter().all(u8::is_ascii_digit)
        || (text.len() > 1 && text[0] == b'0')
    {
        return None;
    }
    std::str::from_utf8(text).ok()?.parse::<i32>().ok()
}

/// The Seq-id that NCBI's PDB tree keeps for the handle of `pdb` (`Normalize`): the normalized
/// one, without its release date, or `pdb` itself when its date does not normalize.
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3408-3463,3502-3523
fn pdb_stored(pdb: &PdbSeqId) -> PdbSeqId {
    pdb_normalized(pdb).unwrap_or_else(|| pdb.clone())
}

/// `x_IdToStrKey`: the molecule, then `_` and the `chain-id` or else the `chain` as a byte.
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3467-3481
fn pdb_str_key(pdb: &PdbSeqId) -> Vec<u8> {
    let mut key = pdb.mol.clone();
    if let Some(chain_id) = &pdb.chain_id {
        key.push(b'_');
        key.extend_from_slice(chain_id);
    } else if let Some(chain) = pdb.chain {
        key.push(b'_');
        key.push(chain as u8);
    }
    key
}

/// The Bioseq PDB Seq-ids of a TSE for `resolve_ids`: by the key of the Seq-id NCBI keeps
/// (`stored`, with that Seq-id's release date), and those with a release date by their own key
/// (`dated`, whose reverse matches add the Seq-ids kept without a date, `FindReverseMatch`).
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3552-3615
struct PdbIndex<'a> {
    stored: FxHashMap<Vec<u8>, Vec<(u32, Option<Date>, &'a ParsedSeqId)>>,
    dated: FxHashMap<Vec<u8>, Vec<u32>>,
}

impl<'a> PdbIndex<'a> {
    fn new(bioseq_ids: &[&'a [ParsedSeqId]]) -> Self {
        let mut index = PdbIndex {
            stored: FxHashMap::default(),
            dated: FxHashMap::default(),
        };
        for (bio, ids) in bioseq_ids.iter().enumerate() {
            for id in ids.iter() {
                if let ParsedSeqId::Pdb(pdb) = id {
                    let stored = pdb_stored(pdb);
                    index.stored.entry(pdb_str_key(&stored)).or_default().push((
                        idx_u32(bio),
                        stored.rel,
                        id,
                    ));
                    if pdb.rel.is_some() {
                        let list = index.dated.entry(pdb_str_key(pdb)).or_default();
                        if !list.contains(&idx_u32(bio)) {
                            list.push(idx_u32(bio));
                        }
                    }
                }
            }
        }
        index
    }
}

/// What `GetStrand` without a scope gives a sub-location, as `s_GetStrand` of a `mix` folds it.
enum NodeStrand {
    /// `null` and `empty` (skipped by the fold).
    Skip,
    /// The strand, whatever the Seq-ids (`int`, `pnt`, `packed-pnt`, `whole`, `equiv`, ...).
    Direct(i32),
    /// `s_GetStrand` of a `packed-int` or `bond`, given only when it is on one Bioseq.
    OneBioseq(i32),
}

/// The `s_GetStrand` fold of a `mix` (or of a `packed-int`): `other` once two strands disagree.
#[derive(Clone, Copy, Default)]
struct StrandFold {
    strand: i32,
    set: bool,
    other: bool,
    /// An `equiv`, whose `s_GetStrand` is unknown whatever its parts.
    sink: bool,
}

impl StrandFold {
    fn add(&mut self, istrand: i32) {
        if !self.sink
            && !self.other
            && !advance_strand_state(&mut self.strand, &mut self.set, istrand)
        {
            self.other = true;
        }
    }

    fn value(&self) -> i32 {
        if self.sink {
            0
        } else if self.other {
            255
        } else {
            self.strand
        }
    }
}

/// The `CSeq_loc::GetStrand` fold of a `mix` (`BioEnds`): `other` at the first sub-location
/// with no Seq-id or with a strand that disagrees, a throw at the first one whose `GetStrand`
/// throws; the sub-locations after either are not read.
#[derive(Clone, Copy, Default)]
struct OwnStrand {
    strand: i32,
    set: bool,
    /// What the fold gave when it stopped (`None`: it threw).
    end: Option<Option<i32>>,
}

impl OwnStrand {
    /// Folds a sub-location that is neither `null` nor `empty`: whether it has a Seq-id
    /// (`CSeq_loc::GetId`) and its `GetStrand` (`None`: it throws).
    fn add(&mut self, has_id: bool, istrand: Option<i32>) {
        if self.end.is_some() {
            return;
        }
        match istrand {
            _ if !has_id => self.end = Some(Some(255)),
            None => self.end = Some(None),
            Some(s) => {
                if !advance_strand_state(&mut self.strand, &mut self.set, s) {
                    self.end = Some(Some(255));
                }
            }
        }
    }

    /// The `GetStrand` of the `mix` (`None`: it throws).
    fn value(&self) -> Option<i32> {
        self.end.unwrap_or(Some(self.strand))
    }
}

/// Extracts a `CompactLoc` from a `Seq-loc` `Value`: its pieces, the Seq-ids of its `empty`
/// sub-locations, its Seq-ids in `CSeq_loc_CI` order (`empty` sub-locations included, `null`
/// skipped; `CSeq_loc::GetId`, `s_GetId`) and `sequence::GetStrand`, whose `s_GetStrand` gives a
/// nested `packed-int`, `mix` or `bond` its strand only when it is on one Bioseq without a scope
/// (`GetStrand` with no scope); the top level asks the scope in `build_indices` when only the
/// scope can tell.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:300-513
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:3541-3630
pub(super) fn extract_loc(root: &Value, interner: &mut SeqIdInterner) -> CompactLoc {
    let mut out = CompactLoc::default();
    let reads = loc_reads_both(root);
    (out.length_unknown, out.revcomp_unsupported) =
        (reads[0].length_throws, reads[0].revcomp_throws);
    out.query = [query_reads(root, &reads[0]), query_reads(root, &reads[1])];
    let Some((choice, inner)) = as_choice(root) else {
        return out;
    };
    out.is_complex =
        choice == member::seq_loc::MIX.index() || choice == member::seq_loc::PACKED_INT.index();
    let mut ci = std::mem::take(&mut interner.ci);
    ci.clear();
    let node = if choice == member::seq_loc::MIX.index() || choice == member::seq_loc::EQUIV.index()
    {
        let nested = extract_nested(root, interner, &mut out, &mut ci);
        out.bio_ends = nested.bio_ends;
        out.sub_ranges = nested.sub_ranges;
        out.feat_ref = nested.has_feat;
        NodeStrand::OneBioseq(nested.strand)
    } else {
        let node = visit_flat(choice, inner, interner, &mut out, &mut ci);
        out.feat_ref = choice == member::seq_loc::FEAT.index();
        // `GetStrand` throws for a `feat`.
        let own = match node {
            _ if choice == member::seq_loc::FEAT.index() => None,
            NodeStrand::Skip => Some(0),
            NodeStrand::Direct(s) | NodeStrand::OneBioseq(s) => Some(s),
        };
        out.bio_ends = BioEnds::of(own, leaf_bio_ends(choice, &out.pieces));
        node
    };
    let (first_id, exact, ids) = interner.loc_ids(&ci);
    interner.ci = ci;
    out.first_id = first_id;
    out.exact = exact;
    out.strand = match node {
        NodeStrand::Skip => 0,
        NodeStrand::Direct(strand) => strand,
        NodeStrand::OneBioseq(strand) => match &ids {
            LocIds::None => 0,
            LocIds::Free => strand,
            LocIds::Scoped(_) if exact => strand,
            LocIds::Scoped(_) => 0,
        },
    };
    out.ids = match ids {
        LocIds::Scoped(mut scoped) => {
            if let NodeStrand::OneBioseq(strand) = node {
                scoped.strand = strand;
            }
            LocIds::Scoped(scoped)
        }
        other => other,
    };
    out
}

/// What NCBI reads of a `Seq-loc` (`loc_reads`), or of the reverse complement that
/// `GetReverseComplement` makes of it: whether `sequence::GetLength` and `GetReverseComplement`
/// throw for it, whether it has a `feat` part and names a Seq-id, its `GetStrand` and
/// `IsSetStrand`, and its `GetStart` and `GetStop` at their positional extremes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct LocReads {
    /// `sequence::GetLength` throws: for a location not set, `feat` or `equiv` (through `mix`).
    length_throws: bool,
    /// `GetReverseComplement` throws: for a location not set, `feat` or `bond` (through `mix`
    /// and `equiv`).
    revcomp_throws: bool,
    /// A part is a `feat` (through `mix` and `equiv`).
    has_feat: bool,
    /// `CSeq_loc::GetId` is not null for a location on one Seq-id: every `int`, `pnt`, `whole`,
    /// `empty`, `packed-pnt` and `bond`, a `packed-int` with an interval, a `mix` or `equiv`
    /// with a part that names one.
    has_id: bool,
    /// `CSeq_loc::GetStrand`.
    strand: Result<i32, LocThrow>,
    /// `CSeq_loc::IsSetStrand`.
    set_strand: Result<bool, LocThrow>,
    /// `CSeq_loc::GetStart` at its positional extreme.
    start: Result<u32, LocThrow>,
    /// `CSeq_loc::GetStop` at its positional extreme.
    stop: Result<u32, LocThrow>,
}

/// NCBI's invalid position (`kInvalidSeqPos`).
const INVALID_POS: u32 = u32::MAX;

/// The reads (`LocReads`) of the `Seq-loc` `loc`, or (`rev`) of its reverse complement
/// (`loc_reads_both`).
fn loc_reads(loc: &Value, rev: bool) -> LocReads {
    loc_reads_both(loc)[usize::from(rev)]
}

/// The reads (`LocReads`) of the `Seq-loc` `loc` and of its reverse complement, in one walk made
/// from lists on the heap: a `mix` and an `equiv` nest to any depth (the reader reads any depth),
/// so a read of each part inside the read of the location that holds it would recurse as deep as
/// they nest. Each location's reads are made once, from those of its parts (`leaf_reads`,
/// `PartReads`): the reads of the location in the order of its parts, those of its reverse
/// complement in the reverse order, from its parts' reverse reads kept until it closes.
fn loc_reads_both(loc: &Value) -> [LocReads; 2] {
    /// An open `mix` or `equiv`: its parts, how many of them are read, the fold of their reads,
    /// and where its parts' reverse reads start in `rev_parts`.
    struct Open<'a> {
        choice: usize,
        parts: &'a [Value],
        read: usize,
        reads: PartReads,
        rev_at: usize,
    }
    let (mix, equiv) = (member::seq_loc::MIX.index(), member::seq_loc::EQUIV.index());
    let mut open: Vec<Open<'_>> = Vec::new();
    // The reverse reads of the parts read of each open location, in the order of its parts.
    let mut rev_parts: Vec<(Option<usize>, LocReads)> = Vec::new();
    let mut next = loc;
    loop {
        // The reads made (of the location, of its reverse complement), with the choice of the
        // location they are of.
        let mut done = match as_choice(next) {
            Some((choice, inner)) if choice == mix || choice == equiv => {
                open.push(Open {
                    choice,
                    parts: as_list(inner).unwrap_or_default(),
                    read: 0,
                    reads: PartReads::default(),
                    rev_at: rev_parts.len(),
                });
                None
            }
            node => Some((node.map(|(choice, _)| choice), leaf_reads(node))),
        };
        // The reads made go to the location that holds them, until one has a part left.
        loop {
            let Some(top) = open.last_mut() else {
                return done.expect("the reads of the location").1;
            };
            if let Some((choice, [reads, rev])) = done.take() {
                top.reads.add(choice, &reads);
                rev_parts.push((choice, rev));
            }
            if let Some(part) = top.parts.get(top.read) {
                top.read += 1;
                next = part;
                break;
            }
            let top = open.pop().expect("an open mix or equiv");
            let (is_equiv, empty) = (top.choice == equiv, top.parts.is_empty());
            // The reverse complement reads the parts in the reverse order.
            let mut rev = PartReads::default();
            for (choice, reads) in rev_parts[top.rev_at..].iter().rev() {
                rev.add(*choice, reads);
            }
            rev_parts.truncate(top.rev_at);
            done = Some((
                Some(top.choice),
                [
                    top.reads.close(is_equiv, empty, false),
                    rev.close(is_equiv, empty, true),
                ],
            ));
        }
    }
}

/// The reads (`LocReads`) of a location that is neither a `mix` nor an `equiv` (`node`: its
/// choice and value, `None` for a location not set), and of its reverse complement, whose
/// `int`, `pnt` and `packed-pnt` strands are reversed (an unset one reads as unknown) and whose
/// `packed-int` intervals come in reverse order; its members are read once for both.
/// `GetStrand` throws for `feat` and a reversed `bond` (`GetReverseComplement` throws for it
/// first), which are not modeled. `GetStart` and `GetStop`: `INVALID_POS` for `null`, `empty`, a
/// location not set and a `packed-int` without intervals; a `packed-int` reads its last interval
/// for the start (its first for the stop) when its strand is a reverse one, a `packed-pnt` its
/// last point when its own strand is a reverse one; `feat`, a reversed `bond` and a `packed-pnt`
/// without points are not modeled.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:88-114
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_loc_reverse_complementer.cpp:84-154
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:858-878
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:880-906
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:915-1009
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Packed_seqint.cpp:78-90,188-210,220-236
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Packed_seqpnt.cpp:55-62,172-189
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_bond.cpp:56-76
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_interval.cpp:230-241
/// NCBI reference (598d8ae6): c++/include/objects/seqloc/Na_strand.hpp:90-104
fn leaf_reads(node: Option<(usize, &Value)>) -> [LocReads; 2] {
    let Some((c, inner)) = node else {
        let reads = LocReads {
            length_throws: true,
            revcomp_throws: true,
            has_feat: false,
            has_id: false,
            strand: Ok(0),
            set_strand: Ok(false),
            start: Ok(INVALID_POS),
            stop: Ok(INVALID_POS),
        };
        return [reads, reads];
    };
    // A leaf's strand (unknown where unset), in the location and in its reverse complement,
    // and its `IsSetStrand` in each.
    let leaf = |s: Option<i32>| {
        let s = s.unwrap_or(0);
        [s, reverse_strand(s)]
    };
    let set = |s: Option<i32>| [s.is_some(), true];
    let pos = |v: Option<&Value>| int_of(v).unwrap_or(0) as u32;
    // A `Seq-interval`'s start (its `from`) and stop (its `to`, else `from`).
    let ends = |from: Option<&Value>, to: Option<&Value>| {
        let from = pos(from);
        (from, int_of(to).map_or(from, |n| n as u32))
    };
    // `ends` of a `Seq-interval`, its members read once.
    let interval = |iv: &Value| {
        let [from, to] = iv.members([
            member::seq_interval::FROM.index(),
            member::seq_interval::TO.index(),
        ]);
        ends(from, to)
    };
    let mut reads = [LocReads {
        length_throws: false,
        revcomp_throws: false,
        has_feat: false,
        has_id: c != member::seq_loc::NULL.index() && c != member::seq_loc::FEAT.index(),
        strand: Ok(0),
        set_strand: Ok(false),
        start: Err(LocThrow::Unmodeled),
        stop: Err(LocThrow::Unmodeled),
    }; 2];
    // Sets the strands and `IsSetStrand` of both reads from a leaf's own strand.
    let strands = |reads: &mut [LocReads; 2], s: Option<i32>| {
        let (strand, set) = (leaf(s), set(s));
        for (k, r) in reads.iter_mut().enumerate() {
            (r.strand, r.set_strand) = (Ok(strand[k]), Ok(set[k]));
        }
    };
    // Sets the start and the stop of both reads (a leaf's ends do not move in its reverse
    // complement).
    let both_ends = |reads: &mut [LocReads; 2], start: u32, stop: u32| {
        for r in reads.iter_mut() {
            (r.start, r.stop) = (Ok(start), Ok(stop));
        }
    };
    if c == member::seq_loc::NULL.index() || c == member::seq_loc::EMPTY.index() {
        both_ends(&mut reads, INVALID_POS, INVALID_POS);
    } else if c == member::seq_loc::WHOLE.index() {
        for r in &mut reads {
            r.strand = Ok(3);
        }
        both_ends(&mut reads, 0, INVALID_POS - 1);
    } else if c == member::seq_loc::INT.index() {
        let [from, to, strand] = inner.members([
            member::seq_interval::FROM.index(),
            member::seq_interval::TO.index(),
            member::seq_interval::STRAND.index(),
        ]);
        strands(&mut reads, strand_of(strand));
        let (start, stop) = ends(from, to);
        both_ends(&mut reads, start, stop);
    } else if c == member::seq_loc::PNT.index() {
        let [point, strand] = inner.members([
            member::seq_point::POINT.index(),
            member::seq_point::STRAND.index(),
        ]);
        strands(&mut reads, strand_of(strand));
        let point = pos(point);
        both_ends(&mut reads, point, point);
    } else if c == member::seq_loc::PACKED_PNT.index() {
        let [strand, points] = inner.members([
            member::packed_seqpnt::STRAND.index(),
            member::packed_seqpnt::POINTS.index(),
        ]);
        let own = strand_of(strand);
        strands(&mut reads, own);
        let (mut first, mut last) = (None, None);
        if let Some(v) = points {
            for_each_packed_point(v, |pt| {
                let pt = pt as u32;
                first.get_or_insert(pt);
                last = Some(pt);
            });
        }
        for (r, strand) in reads.iter_mut().zip(leaf(own)) {
            let (start, stop) = if is_reverse_strand(strand) {
                (last, first)
            } else {
                (first, last)
            };
            r.start = start.ok_or(LocThrow::Unmodeled);
            r.stop = stop.ok_or(LocThrow::Unmodeled);
        }
    } else if c == member::seq_loc::PACKED_INT.index() {
        let ints = as_list(inner).unwrap_or_default();
        // The strand of each interval, for the folds and for `IsSetStrand` (which asks its
        // intervals in order: one stated, or any at all for the reverse complement).
        let strand_of_iv = |iv: &Value| strand_of(iv.member(member::seq_interval::STRAND.index()));
        let mut folds = [StrandFold::default(); 2];
        let mut any_set = [false; 2];
        for iv in ints {
            let s = strand_of_iv(iv);
            folds[0].add(leaf(s)[0]);
            any_set[0] |= set(s)[0];
            any_set[1] |= set(s)[1];
        }
        // The reverse complement reads the intervals in the reverse order.
        for iv in ints.iter().rev() {
            folds[1].add(leaf(strand_of_iv(iv))[1]);
        }
        for (k, r) in reads.iter_mut().enumerate() {
            let rev = k == 1;
            let strand = folds[k].value();
            r.has_id = !ints.is_empty();
            r.strand = Ok(strand);
            r.set_strand = Ok(any_set[k]);
            let end = |stop: bool| {
                let last = is_reverse_strand(strand) ^ stop ^ rev;
                let iv = if last { ints.last() } else { ints.first() };
                iv.map_or(INVALID_POS, |iv| {
                    let (start, end) = interval(iv);
                    if stop {
                        end
                    } else {
                        start
                    }
                })
            };
            (r.start, r.stop) = (Ok(end(false)), Ok(end(true)));
        }
    } else if c == member::seq_loc::BOND.index() {
        // Each point's members, read once: its strand (unknown where unset) and its point.
        let point = |p: Option<&Value>| {
            p.map(|p| {
                let [point, strand] = p.members([
                    member::seq_point::POINT.index(),
                    member::seq_point::STRAND.index(),
                ]);
                (pos(point), strand_of(strand).unwrap_or(0))
            })
        };
        let [a, b] = inner.members([member::seq_bond::A.index(), member::seq_bond::B.index()]);
        let (a, b) = (point(a), point(b));
        let [fwd, rev] = &mut reads;
        fwd.strand = Ok(bond_strand(
            a.map_or(0, |(_, s)| s),
            b.map_or(0, |(_, s)| s),
        ));
        let a = a.map_or(0, |(at, _)| at);
        let b = b.map_or(a, |(at, _)| at);
        (fwd.start, fwd.stop) = (Ok(a.min(b)), Ok(a.max(b)));
        fwd.revcomp_throws = true;
        rev.revcomp_throws = true;
        rev.strand = Err(LocThrow::Unmodeled);
    } else if c == member::seq_loc::FEAT.index() {
        for r in &mut reads {
            (r.length_throws, r.revcomp_throws, r.has_feat) = (true, true, true);
            r.strand = Err(LocThrow::Unmodeled);
        }
    }
    reads
}

/// The reads of the parts of a `mix` or `equiv` (`loc_reads`), in the order of the location or
/// of its reverse complement. A `mix`'s `GetStrand` skips `null` and `empty` parts and is
/// `other` at a part without a Seq-id, and it throws at a part whose `GetStrand` throws; its
/// `IsSetStrand` asks its parts in order for a strand other than unknown (`GetStrand`, which
/// can throw); its `GetStart` and `GetStop` (`INVALID_POS` when it has no part) read its last
/// part that is not `null` for the start (its first for the stop) when its strand is a reverse
/// one, and a read of no part (a `mix` of `null` parts only) is not modeled. An `equiv`'s
/// `GetStrand` and `GetStop` throw; its `GetStart` is not modeled. A `mix` reaches that
/// `GetStart` only at an `equiv` without one Seq-id (`GetId` is null: it names none, or two
/// different ones), where the mix's strand is `other` before the equiv's `GetStrand` is read; at
/// an `equiv` of one Seq-id the mix's `GetStrand` throws first.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:858-878,880-906,915-1009
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc_mix.cpp:57-79,105-117,203-216
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc_mix.cpp:219-255,258-273
#[derive(Default)]
struct PartReads {
    length_throws: bool,
    revcomp_throws: bool,
    has_feat: bool,
    has_id: bool,
    /// The `GetStrand` fold, and what it gave when it stopped.
    strand: StrandFold,
    strand_end: Option<Result<i32, LocThrow>>,
    /// `IsSetStrand` once a part decides it.
    set_strand: Option<Result<bool, LocThrow>>,
    /// The `GetStart` and `GetStop` of the first and the last part read that is not `null`.
    first: Option<(Result<u32, LocThrow>, Result<u32, LocThrow>)>,
    last: Option<(Result<u32, LocThrow>, Result<u32, LocThrow>)>,
}

impl PartReads {
    /// Adds the reads of the next part (`choice`: its choice, `None` for one not set).
    fn add(&mut self, choice: Option<usize>, part: &LocReads) {
        self.length_throws |= part.length_throws;
        self.revcomp_throws |= part.revcomp_throws;
        self.has_feat |= part.has_feat;
        self.has_id |= part.has_id;
        let null = choice == Some(member::seq_loc::NULL.index());
        let empty = choice == Some(member::seq_loc::EMPTY.index());
        if self.strand_end.is_none() && !null && !empty {
            match part.strand {
                _ if !part.has_id => self.strand_end = Some(Ok(255)),
                Ok(s) => self.strand.add(s),
                Err(e) => self.strand_end = Some(Err(e)),
            }
        }
        if self.set_strand.is_none() {
            match part.strand {
                Ok(0) => {}
                Ok(_) => self.set_strand = Some(Ok(true)),
                Err(e) => self.set_strand = Some(Err(e)),
            }
        }
        if !null {
            let ends = (part.start, part.stop);
            self.first.get_or_insert(ends);
            self.last = Some(ends);
        }
    }

    /// The reads of the `mix` (or `equiv`) whose parts were added (`empty`: it has none), in
    /// the order of its reverse complement when `rev`.
    fn close(self, equiv: bool, empty: bool, rev: bool) -> LocReads {
        let (strand, set_strand, start, stop) = if equiv {
            (
                Err(LocThrow::EquivStrand),
                Ok(false),
                Err(LocThrow::Unmodeled),
                Err(LocThrow::EquivStop),
            )
        } else {
            let strand = self.strand_end.unwrap_or(Ok(self.strand.value()));
            // The first and the last part that is not `null`, in the order of the location.
            let (first, last) = if rev {
                (self.last, self.first)
            } else {
                (self.first, self.last)
            };
            let end = |stop: bool| match strand {
                _ if empty => Ok(INVALID_POS),
                Err(e) => Err(e),
                Ok(s) => {
                    let part = if is_reverse_strand(s) ^ stop ^ rev {
                        last
                    } else {
                        first
                    };
                    let (start, end) = part.ok_or(LocThrow::Unmodeled)?;
                    if stop {
                        end
                    } else {
                        start
                    }
                }
            };
            (
                strand,
                self.set_strand.unwrap_or(Ok(false)),
                end(false),
                end(true),
            )
        };
        LocReads {
            length_throws: equiv || self.length_throws,
            revcomp_throws: self.revcomp_throws,
            has_feat: self.has_feat,
            has_id: self.has_id,
            strand,
            set_strand,
            start,
            stop,
        }
    }
}

/// What `GetOverlappingFeatures` reads of the `Seq-loc` `loc` (`reads`: its `loc_reads`, or
/// those of the reverse complement `GetReverseComplement` makes of it) before it makes its
/// feature iterator (`QueryReads`): for `int`, `pnt`, `packed-int`, `mix` and `packed-pnt`,
/// the start and the stop at their positional extremes and the strand where set, or `Throws`
/// when one of these reads throws.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:979-998
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_loc_reverse_complementer.cpp:61-154
fn query_reads(loc: &Value, reads: &LocReads) -> QueryReads {
    let Some((c, _)) = as_choice(loc) else {
        return QueryReads::Other;
    };
    if c == member::seq_loc::WHOLE.index() {
        return QueryReads::Whole;
    }
    if c == member::seq_loc::EQUIV.index() {
        return QueryReads::Equiv;
    }
    let positional = [
        member::seq_loc::INT.index(),
        member::seq_loc::PNT.index(),
        member::seq_loc::PACKED_INT.index(),
        member::seq_loc::MIX.index(),
        member::seq_loc::PACKED_PNT.index(),
    ];
    if !positional.contains(&c) {
        return QueryReads::Other;
    }
    if reads.has_feat {
        return QueryReads::Throws(LocThrow::Unmodeled);
    }
    let read = || {
        let start = reads.start?;
        let stop = reads.stop?;
        let strand = if reads.set_strand? { reads.strand? } else { 0 };
        Ok(QueryReads::At {
            start,
            stop,
            strand,
        })
    };
    read().unwrap_or_else(QueryReads::Throws)
}

/// An integer member (a position) when set (`Value::member`, `Value::members`).
fn int_of(v: Option<&Value>) -> Option<i64> {
    match v {
        Some(Value::Int(n)) => Some(*n),
        _ => None,
    }
}

/// A strand member when set (`Value::member`, `Value::members`).
fn strand_of(v: Option<&Value>) -> Option<i32> {
    match v {
        Some(Value::Enum(s)) => Some(*s),
        _ => None,
    }
}

/// `CSeq_bond::GetStrand` from the strands of its points (unknown for one not set).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_bond.cpp:90-103
fn bond_strand(mut a: i32, mut b: i32) -> i32 {
    if a == 0 && b != 0 {
        a = b;
    } else if a != 0 && b == 0 {
        b = a;
    }
    if a != b {
        255
    } else {
        a
    }
}

/// `CSeq_loc::GetStrand` of `loc`, or (`rev`) of its reverse complement (`LocReads::strand`).
pub(super) fn seq_loc_strand(loc: &Value, rev: bool) -> Result<i32, LocThrow> {
    loc_reads(loc, rev).strand
}

/// Why NCBI's `CSeqMap` of a Bioseq cannot be built (`map_throw`): the map is built at its first
/// use and kept only when built, so every use throws (`Thrown::SeqMap`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum MapThrow {
    /// A `bond` location of the ext (`CSeqMap::x_Add`).
    Bond,
    /// A `feat` location of the ext (`CSeqMap::x_Add`).
    Feat,
    /// A `Delta-seq` of no choice (`CSeqMap::x_Add`).
    EmptyDelta,
    /// A `map` ext without `inst` length.
    ExtMapUnsetLength,
    /// No data and no ext: repr `map` without `inst` length.
    MapUnsetLength,
    /// No data and no ext: a repr other than not-set, `virtual` and `map`, with `inst` length
    /// unset or zero.
    NotNotSet,
    /// No data and no ext: repr not-set with an `inst` length other than zero.
    LengthNotZero,
    /// Data without `inst` length (`CSeq_inst::GetLength` throws `CUnassignedMember`).
    UnsetLength,
}

/// What building the `CSeqMap` of a Bioseq throws: from its data when set (which needs the
/// `inst` length), else from its ext, else from its repr and length.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:200-290,1380-1435
fn map_throw(
    from_data: bool,
    ext: Option<(usize, &Value)>,
    repr: i32,
    length: Option<u64>,
) -> Option<MapThrow> {
    if from_data {
        return length.is_none().then_some(MapThrow::UnsetLength);
    }
    if let Some((c, v)) = ext {
        let list = || as_list(v).unwrap_or_default().iter();
        return if c == member::seq_ext::SEG.index() {
            list().find_map(loc_map_throw)
        } else if c == member::seq_ext::REF.index() {
            loc_map_throw(v)
        } else if c == member::seq_ext::DELTA.index() {
            list().find_map(|d| match as_choice(d) {
                Some((dc, loc)) if dc == member::delta_seq::LOC.index() => loc_map_throw(loc),
                Some(_) => None,
                None => Some(MapThrow::EmptyDelta),
            })
        } else if c == member::seq_ext::MAP.index() {
            length.is_none().then_some(MapThrow::ExtMapUnsetLength)
        } else {
            None
        };
    }
    match (repr, length) {
        (seq_repr::VIRTUAL, _) => None,
        (seq_repr::MAP, None) => Some(MapThrow::MapUnsetLength),
        (seq_repr::MAP, Some(_)) => None,
        (0, Some(n)) if n != 0 => Some(MapThrow::LengthNotZero),
        (0, _) => None,
        (_, Some(n)) if n != 0 => None,
        _ => Some(MapThrow::NotNotSet),
    }
}

/// The throw of `CSeqMap::x_Add` for a location of an ext: its first `bond` or `feat` in order
/// (a `mix` or `equiv` adds its parts in order; a location of no choice is a gap).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:1338-1355,1380-1418
fn loc_map_throw(loc: &Value) -> Option<MapThrow> {
    let mut stack = vec![loc];
    while let Some(loc) = stack.pop() {
        let Some((c, inner)) = as_choice(loc) else {
            continue;
        };
        if c == member::seq_loc::BOND.index() {
            return Some(MapThrow::Bond);
        }
        if c == member::seq_loc::FEAT.index() {
            return Some(MapThrow::Feat);
        }
        if c == member::seq_loc::MIX.index() || c == member::seq_loc::EQUIV.index() {
            stack.extend(as_list(inner).unwrap_or_default().iter().rev());
        }
    }
    None
}

/// Calls `f` with every Seq-id of the `Seq-loc` `loc`, in order (`LocSeg`), and with `None` for
/// a `null` or unset location (inside `mix` and `equiv` too), which has no Seq-id. The
/// annotation index and `CHandleRangeMap::AddLocation` give an empty range to an `empty`
/// location and an interval that ends before it starts, and no entry to points without any
/// point; `CSeqMap` makes an `empty`, `null` or unset location a gap of length zero, an
/// interval that ends before it starts a reference of length zero, which its iterator does not
/// step over (`walk_map` refuses a walk that comes to one), and no segment of points without
/// any point.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:94-170
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:1286-1306,1328-1336,1380-1387
fn for_each_loc_seq_id<'a>(
    loc: &'a Value,
    f: &mut impl FnMut(Option<&'a ParsedSeqId>, LocSeg<'a>),
) {
    let int_of = |v: &Value, idx: usize| match v.member(idx) {
        Some(Value::Int(n)) => Some(*n),
        _ => None,
    };
    let minus_of = |v: &Value, idx: usize| matches!(v.member(idx), Some(Value::Enum(2 | 4)));
    let mut stack = vec![loc];
    while let Some(loc) = stack.pop() {
        let Some((c, inner)) = as_choice(loc).filter(|(c, _)| *c != member::seq_loc::NULL.index())
        else {
            f(
                None,
                LocSeg {
                    whole: false,
                    empty: true,
                    zero_ref: false,
                    no_points: false,
                    minus: false,
                    start: 0,
                    len: Some(0),
                    points: None,
                },
            );
            continue;
        };
        if c == member::seq_loc::WHOLE.index() || c == member::seq_loc::EMPTY.index() {
            if let Value::SeqId(sid) = inner {
                let empty = c == member::seq_loc::EMPTY.index();
                f(
                    Some(sid),
                    LocSeg {
                        whole: !empty,
                        empty,
                        zero_ref: false,
                        no_points: false,
                        minus: false,
                        start: 0,
                        len: empty.then_some(0),
                        points: None,
                    },
                );
            }
            continue;
        }
        let mut interval = |iv: &'a Value| {
            if let Some(Value::SeqId(sid)) = iv.member(member::seq_interval::ID.index()) {
                let from = int_of(iv, member::seq_interval::FROM.index()).unwrap_or(0);
                let to = int_of(iv, member::seq_interval::TO.index()).unwrap_or(0);
                f(
                    Some(sid),
                    LocSeg {
                        whole: false,
                        empty: to < from,
                        zero_ref: to < from,
                        no_points: false,
                        minus: minus_of(iv, member::seq_interval::STRAND.index()),
                        start: from.max(0) as u64,
                        len: Some(if to < from { 0 } else { (to - from + 1) as u64 }),
                        points: None,
                    },
                );
            }
        };
        if c == member::seq_loc::INT.index() {
            interval(inner);
        } else if c == member::seq_loc::PACKED_INT.index() {
            for iv in as_list(inner).unwrap_or_default() {
                interval(iv);
            }
        } else if c == member::seq_loc::PNT.index() || c == member::seq_loc::BOND.index() {
            let points: Vec<&Value> = if c == member::seq_loc::PNT.index() {
                vec![inner]
            } else {
                [member::seq_bond::A.index(), member::seq_bond::B.index()]
                    .iter()
                    .filter_map(|&end| inner.member(end))
                    .collect()
            };
            for pt in points {
                if let Some(Value::SeqId(sid)) = pt.member(member::seq_point::ID.index()) {
                    f(
                        Some(sid),
                        LocSeg {
                            whole: false,
                            empty: false,
                            zero_ref: false,
                            no_points: false,
                            minus: minus_of(pt, member::seq_point::STRAND.index()),
                            start: int_of(pt, member::seq_point::POINT.index())
                                .unwrap_or(0)
                                .max(0) as u64,
                            len: Some(1),
                            points: None,
                        },
                    );
                }
            }
        } else if c == member::seq_loc::PACKED_PNT.index() {
            if let Some(Value::SeqId(sid)) = inner.member(member::packed_seqpnt::ID.index()) {
                let points = inner.member(member::packed_seqpnt::POINTS.index());
                let mut first = None;
                let count = points.map_or(0, |pts| {
                    for_each_packed_point(pts, |pt| {
                        first.get_or_insert(pt.max(0) as u64);
                    })
                });
                f(
                    Some(sid),
                    LocSeg {
                        whole: false,
                        empty: count == 0,
                        zero_ref: false,
                        no_points: count == 0,
                        minus: minus_of(inner, member::packed_seqpnt::STRAND.index()),
                        start: first.unwrap_or(0),
                        len: Some(u64::from(count > 0)),
                        points: points.filter(|_| count > 0),
                    },
                );
            }
        } else if c == member::seq_loc::MIX.index() || c == member::seq_loc::EQUIV.index() {
            stack.extend(as_list(inner).unwrap_or_default().iter().rev());
        }
    }
}

/// Calls `f` with each point of the `points` of a `Packed-seqpnt`, in order, in whichever form
/// the reader gave the SEQUENCE OF INTEGER (numbers in a list of their own, or `Int` values), and
/// returns how many there are.
pub(super) fn for_each_packed_point(points: &Value, mut f: impl FnMut(i64)) -> usize {
    let mut count = 0;
    let mut each = |n: i64| {
        count += 1;
        f(n);
    };
    match points {
        Value::List(items) => items.iter().for_each(|p| {
            if let Value::Int(n) = p {
                each(*n);
            }
        }),
        Value::Ints(items) => items.iter().for_each(|&n| each(n)),
        Value::Int4s(items) => items.iter().for_each(|&n| each(i64::from(n))),
        _ => {}
    }
    count
}

/// What `extract_nested` finds of a `mix` or `equiv` besides its pieces and Seq-ids.
struct Nested {
    /// `s_GetStrand` without a scope.
    strand: i32,
    bio_ends: BioEnds,
    /// `CompactLoc::sub_ranges` of a `mix`.
    sub_ranges: Option<Box<[(u64, u64)]>>,
    /// A sub-location at any depth is a `feat`.
    has_feat: bool,
}

/// Walks a `mix` or `equiv` location depth first in `CSeq_loc_CI` order, adding its pieces, its
/// marks (`LocMark`) and its Seq-ids to `out` and `ci`, and returns its `s_GetStrand`, its
/// `BioEnds` and, for a `mix`, the total range of each sub-location: `GetTotalRange` unites the ranges that are not empty and keeps an `int`'s
/// own, and throws (`CompareSubLoc` then takes an empty range) for a sub-location with a `feat`
/// or with Seq-ids that are not all `Equals`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:403-530,688-697,3541-3630
/// NCBI reference (598d8ae6): c++/include/util/range.hpp:345-357
fn extract_nested(
    root: &Value,
    interner: &mut SeqIdInterner,
    out: &mut CompactLoc,
    ci: &mut Vec<IdRef>,
) -> Nested {
    enum Frame<'a> {
        Visit(&'a Value),
        /// The end of the innermost open `mix` or `equiv`.
        Close,
        /// The start of an `equiv` member after the first.
        Member,
    }
    /// An open `mix` or `equiv`: its strand folds, and the numbers of pieces, Seq-ids, leaves
    /// with a Seq-id and `feat` leaves before it.
    struct Open {
        fold: StrandFold,
        own: OwnStrand,
        pieces: usize,
        ci: usize,
        with_id: usize,
        feats: usize,
    }
    let root_mix = matches!(as_choice(root), Some((c, _)) if c == member::seq_loc::MIX.index());
    let mut frames = vec![Frame::Visit(root)];
    let mut opens: Vec<Open> = Vec::new();
    let (mut with_id, mut feats) = (0, 0);
    // The start of the first leaf that is not `null`, and the stop of the last one.
    let (mut start, mut stop) = (None, u32::MAX);
    let mut sub_ranges: Option<Vec<(u64, u64)>> = None;
    let mut res = Nested {
        strand: 0,
        bio_ends: BioEnds::default(),
        sub_ranges: None,
        has_feat: false,
    };
    while let Some(frame) = frames.pop() {
        // The finished sub-location: its `s_GetStrand` and `GetStrand` (`None` for `null` and
        // `empty`, which both folds skip), whether it has a Seq-id (`CSeq_loc::GetId`), where
        // its pieces and Seq-ids start, and whether it has a `feat` or is an `int`.
        let (strands, has_id, at, from_ci, feat, int) = match frame {
            Frame::Visit(loc) => {
                let (at, from_ci) = (out.pieces.len(), ci.len());
                let (c, node) = match as_choice(loc) {
                    Some((c, inner))
                        if c == member::seq_loc::MIX.index()
                            || c == member::seq_loc::EQUIV.index() =>
                    {
                        let equiv = c == member::seq_loc::EQUIV.index();
                        frames.push(Frame::Close);
                        opens.push(Open {
                            fold: StrandFold {
                                sink: equiv,
                                ..StrandFold::default()
                            },
                            own: OwnStrand {
                                end: equiv.then_some(None),
                                ..OwnStrand::default()
                            },
                            pieces: at,
                            ci: from_ci,
                            with_id,
                            feats,
                        });
                        if let Some(items) = as_list(inner) {
                            for (k, item) in items.iter().enumerate().rev() {
                                frames.push(Frame::Visit(item));
                                if equiv && k > 0 {
                                    frames.push(Frame::Member);
                                }
                            }
                        }
                        continue;
                    }
                    Some((c, inner)) => (Some(c), visit_flat(c, inner, interner, out, ci)),
                    // A location of no kind: no Seq-id, no range, strand unknown.
                    None => (None, NodeStrand::Direct(0)),
                };
                let is = |m: usize| c == Some(m);
                if !is(member::seq_loc::NULL.index()) {
                    let (s, t) = c.map_or((u32::MAX, u32::MAX), |c| {
                        leaf_bio_ends(c, &out.pieces[at..])
                    });
                    start.get_or_insert(s);
                    stop = t;
                }
                let feat = is(member::seq_loc::FEAT.index());
                // A `packed-pnt` has its Seq-id without any point.
                let has_id = is(member::seq_loc::PACKED_PNT.index())
                    || (c.is_some() && !feat && ci.len() > from_ci);
                with_id += usize::from(has_id);
                feats += usize::from(feat);
                let strands = match node {
                    NodeStrand::Skip => None,
                    NodeStrand::Direct(s) => Some((s, Some(s))),
                    NodeStrand::OneBioseq(s) => {
                        let free = if interner.one_free(&ci[from_ci..]) {
                            s
                        } else {
                            0
                        };
                        Some((free, Some(s)))
                    }
                };
                (
                    strands,
                    has_id,
                    at,
                    from_ci,
                    feat,
                    is(member::seq_loc::INT.index()),
                )
            }
            Frame::Member => {
                out.marks.push(LocMark {
                    at: idx_u32(out.pieces.len()),
                    empty: None,
                });
                continue;
            }
            Frame::Close => {
                let open = opens.pop().expect("an open mix or equiv");
                if opens.is_empty() {
                    res.strand = open.fold.value();
                    res.has_feat = feats > 0;
                    res.bio_ends = BioEnds::of(open.own.value(), (start.unwrap_or(u32::MAX), stop));
                    continue;
                }
                let free = if open.fold.sink || !interner.one_free(&ci[open.ci..]) {
                    0
                } else {
                    open.fold.value()
                };
                let feat = feats > open.feats;
                (
                    Some((free, open.own.value())),
                    !feat && with_id > open.with_id,
                    open.pieces,
                    open.ci,
                    feat,
                    false,
                )
            }
        };
        let parent = opens.last_mut().expect("an open mix or equiv");
        if let Some((free, own)) = strands {
            parent.fold.add(free);
            parent.own.add(has_id, own);
        }
        if root_mix && opens.len() == 1 {
            let item = &out.pieces[at..];
            let one_id = ci[from_ci..]
                .split_first()
                .is_none_or(|(&first, rest)| rest.iter().all(|&r| interner.equals(first, r)));
            let range = if feat || !one_id {
                EMPTY_RANGE
            } else if int {
                item[0].range()
            } else {
                item.iter()
                    .map(LocPiece::range)
                    .filter(|&(from, to_open)| to_open > from)
                    .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
                    .unwrap_or(EMPTY_RANGE)
            };
            match &mut sub_ranges {
                Some(ranges) => ranges.push(range),
                None if item.len() == 1 && item[0].range() == range => {}
                None => {
                    let mut ranges: Vec<(u64, u64)> =
                        out.pieces[..at].iter().map(LocPiece::range).collect();
                    ranges.push(range);
                    sub_ranges = Some(ranges);
                }
            }
        }
    }
    res.sub_ranges = sub_ranges.map(Vec::into_boxed_slice);
    res
}

/// Adds the pieces (or the `empty` Seq-id) and Seq-ids of a location with no nested locations to
/// `out` and `ci`, and returns what `GetStrand` gives it.
fn visit_flat(
    choice: usize,
    inner: &Value,
    interner: &mut SeqIdInterner,
    out: &mut CompactLoc,
    ci: &mut Vec<IdRef>,
) -> NodeStrand {
    let pieces = &mut out.pieces;
    if choice == member::seq_loc::EMPTY.index() {
        if let Value::SeqId(sid) = inner {
            let r = interner.intern(sid);
            ci.push(r);
            out.marks.push(LocMark {
                at: idx_u32(out.pieces.len()),
                empty: Some(r),
            });
        }
        NodeStrand::Skip
    } else if choice == member::seq_loc::NULL.index() {
        NodeStrand::Skip
    } else if choice == member::seq_loc::WHOLE.index() {
        if let Value::SeqId(sid) = inner {
            let r = interner.intern(sid);
            ci.push(r);
            pieces.push(LocPiece {
                id: Some(r),
                from: 0,
                to_open: 0,
                is_whole: true,
                strand: 0,
            });
        }
        NodeStrand::Direct(3) // eNa_strand_both
    } else if choice == member::seq_loc::INT.index() {
        NodeStrand::Direct(push_seq_int(inner, interner, pieces, ci))
    } else if choice == member::seq_loc::PNT.index() {
        NodeStrand::Direct(push_seq_pnt(inner, interner, pieces, ci))
    } else if choice == member::seq_loc::PACKED_INT.index() {
        let mut fold = StrandFold::default();
        if let Some(ints) = as_list(inner) {
            for iv in ints {
                fold.add(push_seq_int(iv, interner, pieces, ci));
            }
        }
        NodeStrand::OneBioseq(fold.value())
    } else if choice == member::seq_loc::PACKED_PNT.index() {
        let strand = match inner.member(member::packed_seqpnt::STRAND.index()) {
            Some(Value::Enum(v)) => *v,
            _ => 0,
        };
        let id = match inner.member(member::packed_seqpnt::ID.index()) {
            Some(Value::SeqId(sid)) => Some(interner.intern(sid)),
            _ => None,
        };
        let mut push = |pos: u64| {
            if let Some(r) = id {
                ci.push(r);
            }
            pieces.push(LocPiece {
                id,
                from: pos,
                to_open: pos.saturating_add(1),
                is_whole: false,
                strand,
            });
        };
        if let Some(points) = inner.member(member::packed_seqpnt::POINTS.index()) {
            for_each_packed_point(points, |pt| push(pt as u64));
        }
        NodeStrand::Direct(strand)
    } else if choice == member::seq_loc::BOND.index() {
        let a_strand = inner
            .member(member::seq_bond::A.index())
            .map_or(0, |a| push_seq_pnt(a, interner, pieces, ci));
        let b_strand = inner
            .member(member::seq_bond::B.index())
            .map_or(0, |b| push_seq_pnt(b, interner, pieces, ci));
        NodeStrand::OneBioseq(bond_strand(a_strand, b_strand))
    } else {
        NodeStrand::Direct(0)
    }
}

/// Adds a `Seq-interval` piece and returns its strand.
fn push_seq_int(
    iv: &Value,
    interner: &mut SeqIdInterner,
    pieces: &mut Vec<LocPiece>,
    ci: &mut Vec<IdRef>,
) -> i32 {
    let from = match iv.member(member::seq_interval::FROM.index()) {
        Some(Value::Int(v)) => *v as u64,
        _ => 0,
    };
    let to = match iv.member(member::seq_interval::TO.index()) {
        Some(Value::Int(v)) => *v as u64,
        _ => from,
    };
    let strand = match iv.member(member::seq_interval::STRAND.index()) {
        Some(Value::Enum(v)) => *v,
        _ => 0,
    };
    let id = match iv.member(member::seq_interval::ID.index()) {
        Some(Value::SeqId(sid)) => Some(interner.intern(sid)),
        _ => None,
    };
    ci.extend(id);
    pieces.push(LocPiece {
        id,
        from,
        to_open: to.saturating_add(1),
        is_whole: false,
        strand,
    });
    strand
}

/// Adds a `Seq-point` piece and returns its strand.
fn push_seq_pnt(
    pt: &Value,
    interner: &mut SeqIdInterner,
    pieces: &mut Vec<LocPiece>,
    ci: &mut Vec<IdRef>,
) -> i32 {
    let pos = match pt.member(member::seq_point::POINT.index()) {
        Some(Value::Int(v)) => *v as u64,
        _ => 0,
    };
    let strand = match pt.member(member::seq_point::STRAND.index()) {
        Some(Value::Enum(v)) => *v,
        _ => 0,
    };
    let id = match pt.member(member::seq_point::ID.index()) {
        Some(Value::SeqId(sid)) => Some(interner.intern(sid)),
        _ => None,
    };
    ci.extend(id);
    pieces.push(LocPiece {
        id,
        from: pos,
        to_open: pos.saturating_add(1),
        is_whole: false,
        strand,
    });
    strand
}

/// Exact `s_GetStrand` state transition (`seq_loc_util.cpp:435-446, 459-470`).
/// Returns `false` when the strand becomes `eNa_strand_other` (255).
fn advance_strand_state(strand: &mut i32, strand_set: &mut bool, istrand: i32) -> bool {
    if *strand == 0 && istrand == 1 {
        *strand = 1;
        *strand_set = true;
    } else if *strand == 1 && istrand == 0 {
        *strand_set = true;
    } else if !*strand_set {
        *strand = istrand;
        *strand_set = true;
    } else if istrand != *strand {
        return false;
    }
    true
}

/// Counts `CSeqMap::eSeqGap` segments (`CSeqMap_CI` with `fFindGap`) in the map of a `Seq-inst`
/// that LOSAT keeps no pieces of (`record_bioseq`): one from its data, a `map` ext, or its repr
/// and length. A `seg`, `ref` or `delta` ext gives its pieces, which the suffix's walk counts
/// (`gap_walk`), so one without any piece has no gap.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:219-292
fn count_seq_map_gaps(inst: &Value, repr: i32, length: u64) -> u32 {
    if let Some(sd) = inst.member(member::seq_inst::SEQ_DATA.index()) {
        return u32::from(is_gap_data(sd));
    }
    if let Some((ec, _)) = inst
        .member(member::seq_inst::EXT.index())
        .and_then(as_choice)
    {
        if ec == member::seq_ext::DELTA.index()
            || ec == member::seq_ext::SEG.index()
            || ec == member::seq_ext::REF.index()
        {
            return 0;
        }
        if ec == member::seq_ext::MAP.index() {
            return 1;
        }
    }
    if repr == seq_repr::VIRTUAL || repr == seq_repr::MAP || (repr != 0 && length != 0) {
        return 1;
    }
    0
}

/// Whether the `Seq-data` `sd` is a gap (`CSeqMap` makes a gap of it).
fn is_gap_data(sd: &Value) -> bool {
    matches!(as_choice(sd), Some((c, _)) if c == member::seq_data::GAP.index())
}

/// Whether `CSeqMap` makes the `Seq-literal` `lit` a gap: it has no data or gap data.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:1359-1377
fn literal_is_gap(lit: &Value) -> bool {
    lit.member(member::seq_literal::SEQ_DATA.index())
        .is_none_or(is_gap_data)
}

/// Extracts the last restriction enzyme string from `Seq-inst.ext.map` (`x_SetFlags` lines 1152-1168).
fn extract_map_r_enzyme(inst: &Value) -> Option<&[u8]> {
    let (ec, ev) = inst
        .member(member::seq_inst::EXT.index())
        .and_then(as_choice)?;
    if ec != member::seq_ext::MAP.index() {
        return None;
    }
    let mut enzyme = None;
    for feat in as_list(ev)? {
        if let Some((fc, fv)) = feat
            .member(member::seq_feat::DATA.index())
            .and_then(as_choice)
        {
            if fc == member::seqfeatdata::RSITE.index() {
                if let Some((rc, Value::Str(text))) = as_choice(fv) {
                    if rc == member::rsite_ref::STR.index() {
                        enzyme = Some(text.as_slice());
                    }
                }
            }
        }
    }
    enzyme
}

/// Borrowed Bioseq context only constructed when `AutodefOptions` is active for the Bioseq.
struct AutoDefViewCtx<'a> {
    bio_descr: &'a [Value],
    ancestors: &'a [&'a [Value]],
    ids: &'a [ParsedSeqId],
}

/// Feature query adapter bridging `TseFeatureIndex` to `report::defline::flags::DeflineFeatures`.
struct BioseqFeatureView<'a> {
    index: &'a TseFeatureIndex,
    bio_idx: usize,
    /// The posts of the title, written once the title is (`generate_asn_bioseq_title`).
    posts: RefCell<Vec<Vec<u8>>>,
    /// The exception that ended the title, or what LOSAT does not model (`Thrown`); every
    /// later read gives nothing.
    thrown: RefCell<Option<Thrown>>,
    /// Whether the title read protein features LOSAT does not map (`product_walk`).
    unmodeled: Cell<bool>,
    /// The walks of this pass (`walk`): a second walk of the same starts finds the handles made
    /// and the lengths kept, and throws where the first did.
    walks: RefCell<Vec<(Vec<WalkStart>, Result<Vec<u32>, Thrown>)>>,
    /// The Bioseqs of unset `inst` length whose map this pass built (`seq_map`), each with
    /// whether a walk resolved the map's length (`Progress::maps`).
    map_uses: RefCell<Vec<(u32, bool)>>,
    autodef_ctx: Option<&'a AutoDefViewCtx<'a>>,
    /// Whether the generator asked for the AutoDef title (`autodef_title`): it runs `CAutoDef`
    /// for this Bioseq (`MadeAsnTitle::autodef`).
    autodef_asked: Cell<bool>,
}

/// Where a walk of the sequence maps starts (`BioseqFeatureView::walk`): a Bioseq, over its
/// whole map or over a range of it, and the ranges of its handle in the feature iterator's map
/// of ranges (`parts`, `None` for the whole map), which a found reference must meet for its
/// feature search (`WalkStart::searches`).
#[derive(Clone, PartialEq, Eq)]
struct WalkStart {
    bio: u32,
    range: Option<(u64, u64)>,
    parts: Option<Box<[(u64, u64)]>>,
}

impl WalkStart {
    /// Whether the feature search of a reference found at `[a, b)` of the start's map (its part
    /// in the walk's range) is made: its range meets one of the handle's ranges, else the search
    /// stops before its lookup with the scope (the scope keeps nothing) and finds nothing.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:3794-3829
    fn searches(&self, (a, b): (u64, u64)) -> bool {
        self.parts
            .as_ref()
            .is_none_or(|parts| parts.iter().any(|&(c, d)| a.max(c) < b.min(d)))
    }
}

/// The map of ranges of a feature iterator on a location (`TseFeatureIndex::overlap_query`) and
/// whether it searches the Seq-ids the scope does not resolve.
struct OverlapQuery {
    handles: Vec<(IdRef, HandleRange)>,
    unresolved: bool,
}

/// The position of a `CRange` whose end is `p`: the invalid position (`u32::MAX`) is past every
/// length.
///
/// NCBI reference (598d8ae6): c++/include/util/range.hpp:140-156
fn crange_pos(p: u32) -> u64 {
    if p == u32::MAX {
        u64::MAX
    } else {
        u64::from(p)
    }
}

/// The empty range (`CRange`): it starts past every length.
const RANGE_EMPTY: (u64, u64) = (u64::MAX, u64::MAX);
/// The whole range (`CRange`).
const RANGE_WHOLE: (u64, u64) = (0, u64::MAX);

/// `CRange` combined with `r` (`CombineWith`): an empty range adds nothing.
///
/// NCBI reference (598d8ae6): c++/include/util/range.hpp:147-150,344-357
fn range_combine(a: (u64, u64), r: (u64, u64)) -> (u64, u64) {
    if r.1 <= r.0 {
        a
    } else if a.1 <= a.0 {
        r
    } else {
        (a.0.min(r.0), a.1.max(r.1))
    }
}

/// The ranges a feature iterator's map of ranges holds for one Seq-id (NCBI's `CHandleRange`):
/// the ranges added with their strands, the totals of the plus and minus ones, whether they are
/// all on one strand and turned back on it (`circular`), and whether the location goes on to or
/// comes from another Seq-id (`more_after`, `more_before`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:49-57,115-208
/// NCBI reference (598d8ae6): c++/include/objmgr/impl/handle_range.hpp:185-198
struct HandleRange {
    ranges: Vec<((u64, u64), i32)>,
    plus: (u64, u64),
    minus: (u64, u64),
    circular: bool,
    single_strand: bool,
    more_before: bool,
    more_after: bool,
}

impl HandleRange {
    fn new() -> Self {
        HandleRange {
            ranges: Vec::new(),
            plus: RANGE_EMPTY,
            minus: RANGE_EMPTY,
            circular: false,
            single_strand: true,
            more_before: false,
            more_after: false,
        }
    }

    /// Whether `strand` includes the plus strand (all but minus).
    fn includes_plus(strand: i32) -> bool {
        strand != 2
    }

    /// Whether `strand` includes the minus strand (unknown, minus, both, both-rev).
    fn includes_minus(strand: i32) -> bool {
        matches!(strand, 0 | 2 | 3 | 4)
    }

    /// Adds `range` on `strand`. A strand other than the first one's ends `single_strand` (and
    /// `circular`, whose totals go to the first one's strands); on the first one's strand, a
    /// range that starts before (after, on minus) the last non-empty one makes the location
    /// `circular`, whose ranges from then on go to the minus total. With `more` (a segment of
    /// the master that the location skips), the range sets `more_before` and `more_after` where
    /// it is the first or the handle already holds ranges on two strands, and `more_after` where
    /// it goes on in the handle's one strand and neither it nor an earlier range turned back.
    fn add(&mut self, range: (u64, u64), strand: i32, circular_test: bool, more: bool) {
        match self.ranges.first().copied() {
            Some((_, first)) if self.single_strand => {
                if strand != first {
                    if self.circular {
                        let total = range_combine(self.plus, self.minus);
                        self.plus = if Self::includes_plus(first) {
                            total
                        } else {
                            RANGE_EMPTY
                        };
                        self.minus = if Self::includes_minus(first) {
                            total
                        } else {
                            RANGE_EMPTY
                        };
                        self.circular = false;
                    }
                    self.single_strand = false;
                } else if circular_test && !self.circular {
                    let last = self.ranges.iter().rev().find(|(r, _)| r.0 < r.1);
                    if let Some(&(last, _)) = last {
                        self.circular = if Self::includes_plus(strand) {
                            range.0 < last.0
                        } else {
                            range.0 > last.0
                        };
                    }
                    if self.circular {
                        self.plus = range_combine(self.plus, self.minus);
                        self.minus = RANGE_EMPTY;
                    } else if more {
                        self.more_after = true;
                    }
                }
            }
            _ if more => {
                self.more_before = true;
                self.more_after = true;
            }
            _ => {}
        }
        self.ranges.push((range, strand));
        if self.circular {
            self.minus = range_combine(self.minus, range);
        } else {
            if Self::includes_plus(strand) {
                self.plus = range_combine(self.plus, range);
            }
            if Self::includes_minus(strand) {
                self.minus = range_combine(self.minus, range);
            }
        }
    }

    /// The range by which the annotation collector orders a feature with this circular handle
    /// (`AnnotView::cfeat_ci_cmp`): from the start of the ranges before the one that went back
    /// (`plus`) to the stop of those from it on (`minus`), which starts at or past its end when
    /// the two parts do not overlap; with a first range on a reverse strand, from the start of
    /// the second part to the stop of the first. `None` when the handle is not circular or LOSAT
    /// does not model it (no range after the one that went back). The whole range ends at
    /// 2^32-1 here (`WHOLE_TO_OPEN`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:115-209,299-327
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:3343-3384
    fn circular_ref_range(&self) -> Option<(u64, u64)> {
        let (before, after) = (self.plus, self.minus);
        if !self.circular || after.1 <= after.0 {
            return None;
        }
        let first_reverse = self
            .ranges
            .first()
            .is_some_and(|&(_, s)| is_reverse_strand(s));
        let (from, to) = if first_reverse {
            (after.0, before.1)
        } else {
            (before.0, after.1)
        };
        Some((from.min(WHOLE_TO_OPEN), to.min(WHOLE_TO_OPEN)))
    }

    /// The range a walk of the Seq-id's map covers (`GetOverlappingRange` on both strands): the
    /// whole range when `circular`, else the totals combined, which on one strand reach back to
    /// the start where the location comes from another Seq-id and on to the end where it goes
    /// to one (the other way round on minus).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:330-374
    fn overlapping(&self) -> (u64, u64) {
        if self.circular {
            return RANGE_WHOLE;
        }
        let mut ret = range_combine(range_combine(RANGE_EMPTY, self.plus), self.minus);
        if self.single_strand && (self.more_before || self.more_after) {
            let plus = self
                .ranges
                .first()
                .is_some_and(|&(_, s)| Self::includes_plus(s));
            let (to_start, to_end) = if plus {
                (self.more_before, self.more_after)
            } else {
                (self.more_after, self.more_before)
            };
            if to_start {
                ret.0 = RANGE_WHOLE.0;
            }
            if to_end {
                ret.1 = RANGE_WHOLE.1;
            }
        }
        ret
    }

    /// The strands of the ranges (`GetStrandsFlag`): bit 1 for plus, bit 2 for minus, from the
    /// first range's strand and, unless `circular`, from the totals (the strands of the
    /// non-empty ranges); none without ranges.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:81-106
    fn strands_flag(&self) -> u8 {
        let Some(&(_, first)) = self.ranges.first() else {
            return 0;
        };
        let totals = !self.circular;
        let mut ret = 0;
        if (totals && self.plus.0 < self.plus.1) || Self::includes_plus(first) {
            ret |= 1;
        }
        if (totals && self.minus.0 < self.minus.1) || Self::includes_minus(first) {
            ret |= 2;
        }
        ret
    }

    /// Whether the ranges are more than one or the location goes on to or comes from another
    /// Seq-id (`HasGaps`): a feature indexed with such a handle range is matched by its ranges.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:445-448
    fn has_gaps(&self) -> bool {
        self.ranges.len() > 1 || self.more_before || self.more_after
    }

    /// The ranges a feature is indexed under for this Seq-id: `overlapping`, or for a
    /// `circular` one the plus total on to the end and the minus total from the start (the
    /// other way round when the first range is on a reverse strand); none when `overlapping`
    /// is empty (NCBI posts an empty region and indexes nothing).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_annot_info.cpp:757-785
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:377-414
    fn keys(&self) -> Vec<(u64, u64)> {
        let all = self.overlapping();
        if all.1 <= all.0 {
            return Vec::new();
        }
        if !(self.circular && self.has_gaps()) {
            return vec![all];
        }
        let (mut start, mut end) = (self.plus, self.minus);
        if self
            .ranges
            .first()
            .is_some_and(|&(_, s)| is_reverse_strand(s))
        {
            start.0 = RANGE_WHOLE.0;
            end.1 = RANGE_WHOLE.1;
        } else {
            start.1 = RANGE_WHOLE.1;
            end.0 = RANGE_WHOLE.0;
        }
        vec![start, end]
    }

    /// Whether the ranges meet those of `other` (`IntersectingWith`): the plus totals or the
    /// minus totals meet (or either is `circular`), and a range of each meets on strands that
    /// meet.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:219-258
    fn intersecting_with(&self, other: &HandleRange) -> bool {
        let totals = self.circular
            || other.circular
            || ranges_meet(self.plus, other.plus)
            || ranges_meet(self.minus, other.minus);
        totals
            && self.ranges.iter().any(|&(a, s)| {
                other
                    .ranges
                    .iter()
                    .any(|&(b, t)| ranges_meet(a, b) && strands_meet(s, t))
            })
    }

    /// Whether a range meets `range` on a strand that meets `strand` (`IntersectingWith` with
    /// a range and a strand).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:430-442
    fn intersecting_range(&self, range: (u64, u64), strand: i32) -> bool {
        self.ranges
            .iter()
            .any(|&(r, s)| ranges_meet(range, r) && strands_meet(strand, s))
    }
}

/// Whether two ranges (`CRange`) meet: neither is empty and they share a position.
fn ranges_meet(a: (u64, u64), b: (u64, u64)) -> bool {
    a.0.max(b.0) < a.1.min(b.1)
}

/// Whether two strands meet in a handle range (`x_IntersectingStrands`): either is unknown,
/// or they are the same.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/handle_range.cpp:219-228
fn strands_meet(a: i32, b: i32) -> bool {
    a == 0 || b == 0 || a == b
}

impl TseFeatureIndex {
    /// The feature iterator's map of ranges for a location (NCBI's `CHandleRangeMap::AddLocation`
    /// with no master sequence), in the order its Seq-ids first come: each piece or `empty`
    /// sub-location (`CompactLoc::adds`) adds its range (the empty one for `empty`, the whole
    /// one on the unknown strand for `whole`) to the `HandleRange` of its Seq-id handle (Seq-ids
    /// that are the same handle, `same_handle`, share one), and where the location goes
    /// from one handle to another, the first goes on to (`more_after`) and the second comes from
    /// (`more_before`) another one; the start of an `equiv` member after the first is no such
    /// step. `indexed` is the map the annotation index adds a feature's location to
    /// (`CAnnotObject_Info`): with the except text `trans-splicing` it sets neither
    /// `more_before` nor `more_after`, and with `circular RNA` it does not test for a circular
    /// handle either. The index also knows the segmented-set master (`master_segs`); the map of
    /// a query does not. At a step of handle between two segments of the master that are not
    /// neighbours, with both pieces turning the same way on their segments as the step goes
    /// (backward when the second segment comes first), every segment between them gets an empty
    /// range with `more_before` and `more_after`, on the strand of the step (reversed when it
    /// goes backward), before the range of the piece that follows.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:91-208,246-281
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_object.cpp:432-441
    fn handle_range_map(&self, loc: &CompactLoc, indexed: bool) -> Vec<(IdRef, HandleRange)> {
        let (flags, circular_test) = match (indexed, loc.except) {
            (true, ExceptMode::TransSplicing) => (false, true),
            (true, ExceptMode::CircularRna) => (false, false),
            _ => (true, true),
        };
        let master = indexed && flags && !self.master_segs.segs.is_empty();
        let mut handles: Vec<(IdRef, HandleRange)> = Vec::new();
        // The handle and the strand of the last range added.
        let mut prev: Option<usize> = None;
        let mut prev_strand = 0;
        for add in loc.adds() {
            let (id, range, strand) = match add {
                LocAdd::Member => {
                    prev = None;
                    continue;
                }
                LocAdd::Empty(r) => (Some(r), RANGE_EMPTY, 0),
                LocAdd::Piece(p) if p.is_whole => (p.id, RANGE_WHOLE, 0),
                LocAdd::Piece(p) => (p.id, (p.from, p.to_open), p.strand),
            };
            // A null or not-set part adds no range and keeps the last handle.
            // NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:91-100
            let Some(r) = id else {
                continue;
            };
            let i = self.handle_index(&mut handles, r);
            if let Some(q) = prev.filter(|&q| q != i && flags) {
                handles[q].1.more_after = true;
                handles[i].1.more_before = true;
                if master {
                    let from = (handles[q].0, prev_strand);
                    self.add_master_gap(&mut handles, from, (r, strand));
                }
            }
            handles[i].1.add(range, strand, circular_test, false);
            prev = Some(i);
            prev_strand = strand;
        }
        handles
    }

    /// The position of the handle of `r` in `handles`, which it joins at the end when it is not
    /// there.
    fn handle_index(&self, handles: &mut Vec<(IdRef, HandleRange)>, r: IdRef) -> usize {
        handles
            .iter()
            .position(|h| self.same_handle(h.0, r))
            .unwrap_or_else(|| {
                handles.push((r, HandleRange::new()));
                handles.len() - 1
            })
    }

    /// Whether two Seq-ids are one handle (`SeqIdInterner::key`).
    fn same_handle(&self, a: IdRef, b: IdRef) -> bool {
        a == b
            || self
                .interner
                .key(a)
                .is_some_and(|k| self.interner.key(b) == Some(k))
    }

    /// The segments of the master between those of the Seq-ids `from` and `to` (with the
    /// strands of the pieces), as `CHandleRangeMap::AddRange` gives them an empty range.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/handle_range_map.cpp:246-279
    fn add_master_gap(
        &self,
        handles: &mut Vec<(IdRef, HandleRange)>,
        from: (IdRef, i32),
        to: (IdRef, i32),
    ) {
        let segs = &self.master_segs.segs;
        let (Some(pos1), Some(pos2)) = (self.master_seg_of(from.0), self.master_seg_of(to.0))
        else {
            return;
        };
        if pos1.abs_diff(pos2) <= 1 {
            return;
        }
        let backward = pos2 < pos1;
        let turns = |strand: i32, pos: usize| is_reverse_strand(strand) != segs[pos].minus;
        if turns(from.1, pos1) != backward || turns(to.1, pos2) != backward {
            return;
        }
        let strand = if backward { reverse_strand(to.1) } else { to.1 };
        let between = if backward {
            pos2 + 1..pos1
        } else {
            pos1 + 1..pos2
        };
        let order: Vec<usize> = if backward {
            between.rev().collect()
        } else {
            between.collect()
        };
        for pos in order {
            let i = self.handle_index(handles, segs[pos].id);
            handles[i].1.add(RANGE_EMPTY, strand, true, true);
        }
    }
}

/// A map being walked (`BioseqFeatureView::walk_map`): its Bioseq, the range of it the walk
/// covers, whether the walk goes through it backward, its next piece and that piece's position,
/// and the position on the start's map where the walk enters the range (`top_at`).
struct WalkFrame {
    bio: u32,
    lo: u64,
    hi: u64,
    rev: bool,
    next: usize,
    pos: u64,
    top_at: u64,
}

/// The pieces a walk may step through before LOSAT stops modeling it (`Thrown::Unmodeled`).
const WALK_STEPS: u32 = 1 << 20;

impl BioseqFeatureView<'_> {
    fn content_label(&self, cds: &CdsFeature) -> Vec<u8> {
        self.index.cdregion_content_label(
            cds,
            &mut |msg: &[u8]| self.posts.borrow_mut().push(msg.to_vec()),
            &mut |product| self.product_walk(product),
        )
    }

    /// Ends the title with `t` unless an earlier throw did.
    fn throw(&self, t: Thrown) {
        let mut thrown = self.thrown.borrow_mut();
        if thrown.is_none() {
            *thrown = Some(t);
        }
    }

    /// The best overlapping `Biosrc` feature for `target`, the CDS's location or its reverse
    /// complement, after the walk of its iterator (`overlap_walk`): `None` once a throw ended the
    /// title (LOSAT's refusal of an order it does not model included).
    fn biosrc_via(&self, cds: &CdsFeature, target: &CompactLoc) -> Option<Option<&BiosrcFeature>> {
        let Some(query) = self.overlap_walk(target)? else {
            return Some(None);
        };
        match self.index.biosrc_overlapping(cds, target, &query) {
            Ok(src) => Some(src),
            Err(t) => {
                self.throw(t);
                None
            }
        }
    }

    /// The range by which a feature iterator on the title's Bioseq orders a feature found on
    /// Bioseq `bi`: its index key on the Bioseq itself, the plain total range of its
    /// location on a segment that the iterator maps (the conversion keeps no key). Notes in
    /// `odd` what LOSAT does not model of the key.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:3352-3392
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_loc_cvt.cpp:1266-1316
    fn cfeat_ci_range(
        &self,
        loc: &CompactLoc,
        bi: usize,
        odd: &mut Option<&'static str>,
    ) -> (u64, u64) {
        if bi != self.bio_idx {
            // NCBI orders a feature it maps from a part of a sequence map by the converted range.
            *odd = odd.or(Some(FEAT_MAPPED));
            return self.index.loc_total_range_on(loc, bi).unwrap_or((0, 0));
        }
        let key = self.index.handle_range_on(loc, bi, true);
        *odd = odd.or(key.odd());
        key.view.unwrap_or((0, 0))
    }

    /// The first of `sorted` (range, feature, what LOSAT does not model of its place, in
    /// `CFeat_CI` order as LOSAT models it) that a feature iterator of the lookup `lookup` on
    /// the title's Bioseq gives: an order tie (`TseFeatureIndex::odd_order_pick`) when LOSAT
    /// does not model the place of some.
    fn first_in_order(
        &self,
        lookup: OrderLookup,
        sorted: &[((u64, u64), usize, Option<&'static str>)],
    ) -> Option<usize> {
        let ids: Vec<usize> = sorted.iter().map(|c| c.1).collect();
        let odd: Vec<bool> = sorted.iter().map(|c| c.2.is_some()).collect();
        let code = sorted.iter().find_map(|c| c.2);
        self.index
            .odd_order_pick(lookup.of(self.bio_idx, &ids), code, &odd, |order| {
                order.first().map(|&i| ids[i])
            })
    }

    /// The CDS that `GetCDSForProduct` finds for the title's Bioseq: the first CDS of a feature
    /// iterator by product (`CFeat_CI` order of the products' index keys: the range, the minus
    /// strand last, a `mix` or `packed-int` product, the frame, the label, then the order in the
    /// TSE; `AnnotView::cfeat_ci_cmp`). One CDS, the usual case, needs no order. An order tie
    /// (`TseFeatureIndex::odd_order_pick`) when LOSAT does not model the place of some.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:2558-2585
    fn first_cds_by_product(&self) -> Option<usize> {
        let ids = self.index.cds_by_product.get(&self.bio_idx)?;
        if let [only] = ids[..] {
            return Some(only);
        }
        let mut candidates: Vec<((u64, u64), usize, Option<&'static str>)> = Vec::new();
        for &ci in ids {
            let Some(prod) = &self.index.cds[ci].product else {
                continue;
            };
            let key = self.index.handle_range_on(prod, self.bio_idx, true);
            // The annotation index has no key by product for an empty range.
            let Some(range) = key.view else { continue };
            candidates.push((range, ci, key.odd()));
        }
        let all_cds = &self.index.cds;
        let view = |c: &((u64, u64), usize, Option<&'static str>)| all_cds[c.1].product_view(c.0);
        candidates.sort_by(|a, b| match (view(a), view(b)) {
            (Some(x), Some(y)) => x.cfeat_ci_cmp(&y),
            _ => std::cmp::Ordering::Equal,
        });
        self.first_in_order(OrderLookup::ProductCds, &candidates)
    }

    /// The walk of a feature iterator on the title's Bioseq.
    fn whole_self(&self) -> [WalkStart; 1] {
        [WalkStart {
            bio: idx_u32(self.bio_idx),
            range: None,
            parts: None,
        }]
    }

    /// The feature iterator of `GetLabel` on the CDS product's Bioseq `product` (protein
    /// features, default selector): its walk (`walk`) is caught nowhere up to `GenerateDefline`.
    /// It also maps the protein features of the Bioseqs it reaches onto the product, which
    /// LOSAT does not (`unmodeled`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/feature.cpp:179-197
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:1745-1750,2598,2629
    fn product_walk(&self, product: usize) {
        let start = [WalkStart {
            bio: idx_u32(product),
            range: None,
            parts: None,
        }];
        if let Some(reached) = self.walk(&start, false) {
            let prots = &self.index.prots_by_bioseq;
            if reached.iter().any(|&b| prots.contains_key(&(b as usize))) {
                self.unmodeled.set(true);
            }
        }
    }

    /// The walk of the sequence maps that NCBI's feature iterator with the default selector
    /// (`eResolve_TSE`, no depth limit, not adaptive) makes from `starts`, level by level while
    /// a level finds a reference the TSE resolves at its depth (`walk_map`). It gives the
    /// Bioseqs it reached, or `None` once a throw the title does not catch (`caught`) ended the
    /// title; a walk LOSAT does not model ends it even when caught.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1883-1945,1975-2015,2236-2285,2378-2430
    fn walk(&self, starts: &[WalkStart], caught: bool) -> Option<Vec<u32>> {
        if self.thrown.borrow().is_some() {
            return None;
        }
        let memo = self
            .walks
            .borrow()
            .iter()
            .find(|(s, _)| s.as_slice() == starts)
            .map(|(_, r)| r.clone());
        let res = memo.unwrap_or_else(|| {
            let r = self.walk_levels(starts);
            self.walks.borrow_mut().push((starts.to_vec(), r.clone()));
            r
        });
        match res {
            Ok(reached) => Some(reached),
            Err(t) => {
                if !caught || matches!(t, Thrown::Unmodeled(_)) {
                    self.throw(t);
                }
                None
            }
        }
    }

    /// NCBI's `GetSeqMap` of Bioseq `b`: the pieces of its map (`None` for a map from data or
    /// one with no piece), or the throw of building it (`MapThrow`), which every use repeats as
    /// the map is kept only once built. Notes the map of a Bioseq of unset `inst` length as
    /// built (`map_uses`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:1245-1253
    fn seq_map(&self, b: u32) -> Result<Option<&[MapPiece]>, Thrown> {
        let index = self.index;
        if let Some(&t) = index.map_throws.get(&(b as usize)) {
            return Err(Thrown::SeqMap(t));
        }
        if index
            .bioseq_lengths
            .get(b as usize)
            .copied()
            .flatten()
            .is_none()
        {
            self.map_uses.borrow_mut().push((b, false));
        }
        Ok(index.map_pieces.get(&(b as usize)).map(|m| &**m))
    }

    /// Whether Bioseq `b`'s sequence map has a reference (NCBI's `HasSegmentOfType` asked for a
    /// reference segment), one of length zero included (`MapPiece::is_ref`); the map's throw
    /// when it cannot be built (`seq_map`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:882-892
    fn has_ref_map(&self, b: u32) -> Result<bool, Thrown> {
        Ok(self
            .seq_map(b)?
            .is_some_and(|m| m.iter().any(MapPiece::is_ref)))
    }

    fn walk_levels(&self, starts: &[WalkStart]) -> Result<Vec<u32>, Thrown> {
        let mut with_refs = Vec::new();
        for s in starts {
            if self.has_ref_map(s.bio)? {
                with_refs.push(s);
            }
        }
        let starts = with_refs;
        let mut reached = Vec::new();
        let mut steps = 0u32;
        let mut max_depth = 0usize;
        loop {
            let mut found = false;
            for &s in &starts {
                self.walk_map(s, max_depth, &mut found, &mut reached, &mut steps)?;
            }
            if !found {
                return Ok(reached);
            }
            max_depth += 1;
        }
    }

    /// One level of `walk` (`CSeqMap_CI` with `fFindRef`, `fFindExactLevel` at `max_depth`, the
    /// TSE limit): through the pieces of the start's map in order over its range, the length of
    /// each piece the walk passes (`segment_length`), then, for a piece with a range that the
    /// TSE resolves, its lookup with the scope (a kept handle) when its part of the start's map
    /// meets a range of the start's handle (`WalkStart::searches`), else in the TSE only, and,
    /// above `max_depth`, a walk into its Bioseq's map over the part the piece covers; at every
    /// 64th map on the stack the
    /// map is looked for lower down (`eSelfReference`). A reference at `max_depth` that the TSE
    /// resolves sets `found`. The start's range lies within the start's length (`map_length`);
    /// one that starts at that length walks no piece (`walk_past_length`). A map's walk ends at
    /// the end of its range, where the length of the piece after the last one in range is
    /// resolved. A walk into a map whose pieces all end at or before the frame's first position
    /// (its last one on a frame walked backward) pushes nothing (`find_piece`). A reference of
    /// length zero strictly inside a map's range that the TSE resolves is looked up in the TSE
    /// only (its empty range is not searched, so the scope keeps nothing), found at `max_depth`
    /// and pushed above it (`zero_frame`), after which NCBI's position may lag behind the
    /// walk's, which ends where it wraps (`lagged_end`). A walk
    /// backward through a map with more than one reference or a `whole` one and a walk of more
    /// than `WALK_STEPS` pieces are not modeled. A map that cannot be built throws at its push
    /// (`seq_map`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:106-120,237-262,370-386,412-470
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1749-1760,2263-2285
    fn walk_map(
        &self,
        start: &WalkStart,
        max_depth: usize,
        found: &mut bool,
        reached: &mut Vec<u32>,
        steps: &mut u32,
    ) -> Result<(), Thrown> {
        let index = self.index;
        let scope = index.scope();
        let start_pieces = &index.map_pieces[&(start.bio as usize)];
        // The iterator's top level is the start's map up to its length, and the range starts
        // and ends within it.
        // NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:237-252
        let len = self.map_length(start.bio, start_pieces)?;
        let (from, to) = start.range.unwrap_or((0, len));
        let (lo, hi) = (from.min(len), to.min(len));
        if lo == len {
            // No piece is in range; a reference standing at the length is one found at this
            // level only at depth zero.
            // NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:627-640
            return self.walk_past_length(start.bio, start_pieces, len, |p| {
                p.is_ref() && max_depth == 0
            });
        }
        let ranged = start.range.is_some();
        let mut stack = vec![WalkFrame {
            bio: start.bio,
            lo,
            hi,
            rev: false,
            next: 0,
            pos: 0,
            top_at: lo,
        }];
        // How far NCBI's iterator position lags behind the walk's (`zero_frame`).
        let mut lag = 0u32;
        while let Some(top) = stack.last_mut() {
            let pieces = &index.map_pieces[&(top.bio as usize)];
            let Some(&p) = pieces.get(top.next) else {
                // Pieces that end inside the range leave the iterator on the map's end there.
                let f = &*top;
                if f.lo < f.pos
                    && f.pos < f.hi
                    && Self::lagged_end(f.lo, f.rev, f.top_at, f.pos, lag, ranged)?
                {
                    return Ok(());
                }
                stack.pop();
                continue;
            };
            let (bio, i, at, lo, hi, rev) = (top.bio, top.next, top.pos, top.lo, top.hi, top.rev);
            let top_at = top.top_at;
            top.next += 1;
            *steps += 1;
            if *steps > WALK_STEPS {
                return Err(Thrown::Unmodeled(WALK_LONG));
            }
            if at >= hi {
                // The iterator leaves the map through this piece.
                self.step_onto(bio, i, p)?;
                stack.pop();
                continue;
            }
            let len = self.segment_length(bio, i, p)?;
            let end = at.saturating_add(len);
            if let Some(top) = stack.last_mut() {
                top.pos = end;
            }
            // The iterator stands on the pieces in the range, one of length zero strictly
            // inside it.
            // NCBI reference (598d8ae6): c++/include/objmgr/seq_map_ci.hpp:574-579
            if end <= lo {
                continue;
            }
            if Self::lagged_end(lo, rev, top_at, at, lag, ranged)? {
                return Ok(());
            }
            if len == 0 {
                // A reference of length zero that the TSE resolves is found at `max_depth`,
                // where the feature search of its empty range stops before any lookup with the
                // scope (the scope keeps nothing), and pushed above it (`zero_frame`).
                // NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:2263-2285
                // NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:3794-3829
                // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1829-1854
                if p.is_ref() && scope.tse_found(p.id) {
                    if let Some(sub) = scope.tse_bio(p.id) {
                        index.note_made(p.id);
                        if stack.len() > max_depth {
                            *found = true;
                        } else {
                            let self_ref = (stack.len() + 1).is_multiple_of(64)
                                && stack.iter().any(|f| f.bio == sub);
                            let exact = stack.len() == max_depth;
                            let d = self.zero_frame(sub, p, rev || p.minus, exact, self_ref)?;
                            lag = lag.wrapping_add(d);
                        }
                    }
                }
                continue;
            }
            if p.empty || !scope.tse_found(p.id) {
                continue;
            }
            let (vlo, vhi) = (lo.max(at), hi.min(end));
            let span = if rev {
                (top_at + (hi - vhi), top_at + (hi - vlo))
            } else {
                (top_at + (vlo - lo), top_at + (vhi - lo))
            };
            let searched = start.searches(span);
            let found_bio = if searched {
                scope.bio(p.id)
            } else {
                scope.tse_bio(p.id)
            };
            let Some(sub) = found_bio else {
                continue;
            };
            index.note_made(p.id);
            if searched && !reached.contains(&sub) {
                reached.push(sub);
            }
            if stack.len() > max_depth {
                *found = true;
                continue;
            }
            // NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:456-458
            let Some(sub_map) = self.seq_map(sub)? else {
                continue;
            };
            let sub_rev = rev ^ p.minus;
            let (slo, shi) = if p.minus {
                (p.start + (end - vhi), p.start + (end - vlo))
            } else {
                (p.start + (vlo - at), p.start + (vhi - at))
            };
            // The push looks for the piece at the frame's first position (its last on a frame
            // walked backward): past the sub map's pieces, nothing is pushed.
            // NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:499-505
            let first = if sub_rev { shi - 1 } else { slo };
            if self.find_piece(sub, sub_map, first)?.is_none() {
                continue;
            }
            if sub_rev
                && (sub_map.iter().filter(|q| !q.empty).count() > 1
                    || sub_map.iter().any(|q| q.whole))
            {
                return Err(Thrown::Unmodeled(WALK_BACKWARD));
            }
            stack.push(WalkFrame {
                bio: sub,
                lo: slo,
                hi: shi,
                rev: sub_rev,
                next: 0,
                pos: 0,
                top_at: if rev {
                    top_at + (hi - vhi)
                } else {
                    top_at + (vlo - lo)
                },
            });
            // NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:462-470
            if stack.len().is_multiple_of(64)
                && stack[..stack.len() - 1].iter().any(|f| f.bio == sub)
            {
                return Err(Thrown::SelfReference);
            }
        }
        Ok(())
    }

    /// The length of Bioseq `bio`'s map (`pieces`) as NCBI's `CSeqMap` gives it: its `inst`
    /// length, else the sum of its pieces' lengths, which the map resolves in order
    /// (`segment_length`) and keeps (`map_uses`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:237-246
    fn map_length(&self, bio: u32, pieces: &[MapPiece]) -> Result<u64, Thrown> {
        let index = self.index;
        if let Some(len) = index.bioseq_lengths.get(bio as usize).copied().flatten() {
            return Ok(len);
        }
        let mut sum = 0u64;
        for (i, &p) in pieces.iter().enumerate() {
            sum = sum.saturating_add(self.segment_length(bio, i, p)?);
        }
        self.map_uses.borrow_mut().push((bio, true));
        Ok(sum)
    }

    /// NCBI's `x_FindSegment` on Bioseq `bio`'s map (`pieces`): the first piece that ends past
    /// position `pos`, with its index, position and end, resolving the lengths in order up to it
    /// (`segment_length`); `None` when every piece ends at or before `pos`, all of their lengths
    /// resolved.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:403-438
    fn find_piece(
        &self,
        bio: u32,
        pieces: &[MapPiece],
        pos: u64,
    ) -> Result<Option<(usize, u64, u64)>, Thrown> {
        let mut at = 0u64;
        for (i, &p) in pieces.iter().enumerate() {
            let end = at.saturating_add(self.segment_length(bio, i, p)?);
            if end > pos {
                return Ok(Some((i, at, end)));
            }
            at = end;
        }
        Ok(None)
    }

    /// The iterator on Bioseq `bio`'s map (`pieces`) started at the map's length `len`, so with
    /// no piece in range (a map of length zero, a range that starts at or past the length): it
    /// looks for the piece there (`find_piece`). On a piece that starts before `len`, it stands
    /// on the next piece, resolving its length; on one that starts at `len`, it stops when the
    /// walk looks for that piece (`found`), else it moves on to the next piece, resolving its
    /// length. Every piece found stands past the range, so the walk finds nothing.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:106-115,248-262,499-533,685-692
    fn walk_past_length(
        &self,
        bio: u32,
        pieces: &[MapPiece],
        len: u64,
        found: impl Fn(MapPiece) -> bool,
    ) -> Result<(), Thrown> {
        let Some((i, at, _)) = self.find_piece(bio, pieces, len)? else {
            return Ok(());
        };
        if at < len || !found(pieces[i]) {
            if let Some(&q) = pieces.get(i + 1) {
                self.step_onto(bio, i + 1, q)?;
            }
        }
        Ok(())
    }

    /// NCBI's push of a reference of length zero (`p`) to Bioseq `sub`: a frame of no range at
    /// `p.start`, through the piece there (`find_piece`; none pushes nothing). The iterator
    /// stands on that piece when it starts at `p.start`, then moves on to the next one; else it
    /// stands on the next one. It resolves the length of that next one. Standing on a reference
    /// the TSE resolves at the exact level (`exact`), it throws `eOutOfRange` (no piece is in
    /// the frame's range). Standing on the next one, the frame's length wraps below zero: NCBI's
    /// position lags behind from then on by that piece's position less `p.start`, which this
    /// gives (else 0). A map from data is one piece of the Bioseq's length. A push backward
    /// (`backward`) or to another map with no piece is not modeled. A push at a 64th map on the
    /// stack whose map is lower down (`self_ref`) throws `eSelfReference`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:106-120,321-327,412-470,482-539
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:557-569,592-603,629-689
    /// NCBI reference (598d8ae6): c++/include/objmgr/seq_map_ci.hpp:557-561
    fn zero_frame(
        &self,
        sub: u32,
        p: MapPiece,
        backward: bool,
        exact: bool,
        self_ref: bool,
    ) -> Result<u32, Thrown> {
        if backward {
            return Err(Thrown::Unmodeled(WALK_ZERO_REF));
        }
        let index = self.index;
        let from = p.start;
        let Some(pieces) = self.seq_map(sub)? else {
            let Some(&n) = index.data_lengths.get(&(sub as usize)) else {
                return Err(Thrown::Unmodeled(WALK_ZERO_REF));
            };
            if from >= n {
                return Ok(0);
            }
            if self_ref {
                return Err(Thrown::SelfReference);
            }
            return Ok(if from > 0 { (n - from) as u32 } else { 0 });
        };
        let Some((i, at, end)) = self.find_piece(sub, pieces, from)? else {
            return Ok(0);
        };
        if self_ref {
            return Err(Thrown::SelfReference);
        }
        let on = if at < from { i + 1 } else { i };
        if let Some(&q) = pieces.get(on) {
            if on > i {
                self.step_onto(sub, on, q)?;
            }
            if exact && q.is_ref() && index.scope().tse_found(q.id) {
                index.note_made(q.id);
                return Err(Thrown::OutOfRange);
            }
        }
        if at < from {
            return Ok((end - from) as u32);
        }
        if let Some(&q) = pieces.get(i + 1) {
            self.step_onto(sub, i + 1, q)?;
        }
        Ok(0)
    }

    /// Whether NCBI's iterator ends the walk on the piece at `at` (or the map's end there) of a
    /// frame (`lo`, `rev`, `top_at` of `WalkFrame`) while its position lags `lag` behind the
    /// walk's (`zero_frame`): its position wraps to the end of a whole walk's search range. A
    /// lag is not modeled on a walk with a range (`ranged`: it moves the search window) or
    /// backward through the frame.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:344-352,541-569,592-603,683-689
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:724-730
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:2263-2266
    fn lagged_end(
        lo: u64,
        rev: bool,
        top_at: u64,
        at: u64,
        lag: u32,
        ranged: bool,
    ) -> Result<bool, Thrown> {
        if lag == 0 {
            return Ok(false);
        }
        if ranged || rev {
            return Err(Thrown::Unmodeled(WALK_ZERO_REF));
        }
        let pos = top_at + (at.max(lo) - lo);
        Ok((pos as u32).wrapping_sub(lag) == u32::MAX)
    }

    /// The iterator's step onto piece `i` (`p`) of Bioseq `bio`'s map past a range, which only
    /// resolves its length (`segment_length`) when not known or kept.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:106-120
    fn step_onto(&self, bio: u32, i: usize, p: MapPiece) -> Result<(), Thrown> {
        if p.len.is_none() && !self.index.length_kept(bio, i) {
            self.segment_length(bio, i, p)?;
        }
        Ok(())
    }

    /// The length of piece `i` (`p`) of Bioseq `bio`'s map as `CSeqMap` resolves it: a `whole`
    /// piece's length once kept (`Progress::kept`) is not looked up again (for a `DynamicName`'s
    /// Seq-id, the kept length, `Progress::kept_lens`); else it is looked up in the TSE (kept,
    /// no handle) and then with the scope, which keeps the handle and throws `eFail`. A length
    /// that an earlier title may or may not have kept is not modeled, unless a `DynamicName`'s
    /// kept length is the one the TSE finds now.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:319-372
    fn segment_length(&self, bio: u32, i: usize, p: MapPiece) -> Result<u64, Thrown> {
        if let Some(len) = p.len {
            return Ok(len);
        }
        let index = self.index;
        let scope = index.scope();
        let k = (bio, idx_u32(i));
        let kept = index.length_kept(bio, i);
        let dynamic = scope.is_dynamic(p.id);
        if kept && dynamic {
            return index.kept_len(k).ok_or(Thrown::Unmodeled(WALK_MAYBE_KEPT));
        }
        let maybe_kept = index.progress.borrow().kept.get(&k) == Some(&Made::Maybe);
        if kept || scope.tse_found(p.id) {
            let len = scope
                .tse_bio(p.id)
                .and_then(|b| index.bioseq_lengths.get(b as usize).copied().flatten())
                .ok_or(Thrown::Unmodeled(WALK_UNSET_LENGTH))?;
            if !kept {
                if dynamic && maybe_kept && index.kept_len(k) != Some(len) {
                    return Err(Thrown::Unmodeled(WALK_MAYBE_KEPT));
                }
                index.note_kept(k, dynamic.then_some(len));
            }
            return Ok(len);
        }
        if maybe_kept {
            return Err(Thrown::Unmodeled(WALK_MAYBE_KEPT));
        }
        index.note_made(p.id);
        scope.keep(p.id);
        let mut msg = b"Cannot resolve ".to_vec();
        label::fasta(index.interner.id(p.id), &mut msg);
        msg.extend_from_slice(b": unknown");
        Err(Thrown::Unknown(msg))
    }

    /// The walk of a feature iterator on its map of ranges `handles`: the map of a location
    /// (`CFeat_CI` with the scope, `handle_range_map`), or the one range on one Bioseq
    /// `GetOverlappingFeatures` reads of it (`overlap_query`). Each Seq-id of `noted` is looked
    /// up with the scope in `CSeq_loc_CI` order first. Then the walk (`walk`) starts
    /// from the Bioseq of each Seq-id whose map has a reference or cannot be built (`seq_map`),
    /// over its handle's range (`HandleRange::overlapping`); more than one such Bioseq is walked
    /// in the order of the Seq-id handles in memory, which LOSAT does not model. Gives `None`
    /// once a throw the title does not catch ended it, else whether the walk ended without a
    /// throw: `GetBestOverlappingFeat` catches its iterator's throw (`caught`) and finds nothing
    /// then.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_types_ci.cpp:121-151
    /// NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1975-2015,2378-2430,3432-3445
    /// NCBI reference (598d8ae6): c++/include/objmgr/impl/handle_range.hpp:142-146
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:1085-1097,1198-1201
    fn loc_walk(
        &self,
        handles: &[(IdRef, HandleRange)],
        noted: Option<&CompactLoc>,
        caught: bool,
    ) -> Option<bool> {
        if self.thrown.borrow().is_some() {
            return None;
        }
        let index = self.index;
        let scope = index.scope();
        if let Some(loc) = noted {
            for add in loc.adds() {
                let id = match add {
                    LocAdd::Member => None,
                    LocAdd::Empty(r) => Some(r),
                    LocAdd::Piece(p) => p.id,
                };
                if let Some(r) = id {
                    index.note_made(r);
                    scope.keep(r);
                }
            }
        }
        // Each Bioseq's map is asked for a reference, and one that cannot be built throws there
        // (`walk_levels` asks again), in the order of the handles.
        let starts: Vec<WalkStart> = handles
            .iter()
            .filter_map(|(r, h)| {
                let range = h.overlapping();
                Some(WalkStart {
                    bio: scope.bio(*r)?,
                    range: (range != RANGE_WHOLE).then_some(range),
                    parts: Some(h.ranges.iter().map(|&(range, _)| range).collect()),
                })
            })
            .filter(|s| self.has_ref_map(s.bio) != Ok(false))
            .collect();
        if starts.len() > 1 {
            self.throw(Thrown::Unmodeled(WALK_HANDLE_ORDER));
            return None;
        }
        match self.walk(&starts, caught) {
            Some(_) => Some(true),
            None => self.thrown.borrow().is_none().then_some(false),
        }
    }

    /// The feature iterator of `GetOverlappingFeatures` on `loc`: its map of ranges
    /// (`overlap_query`, whose throw the title does not catch) and its walk (`loc_walk`), whose
    /// throw `GetBestOverlappingFeat` catches. `None` once a throw ended the title, else the map
    /// when the walk ended without a throw.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:979-998,1001-1062,1085-1097,1198-1201
    fn overlap_walk(&self, loc: &CompactLoc) -> Option<Option<OverlapQuery>> {
        if self.thrown.borrow().is_some() {
            return None;
        }
        let query = match self.index.overlap_query(loc) {
            Ok(query) => query,
            Err(t) => {
                self.throw(t);
                return None;
            }
        };
        let walked = self.loc_walk(&query.handles, Some(loc), true)?;
        Some(walked.then_some(query))
    }

    /// Whether a walk that reached `reached` found features (`has`) on a Bioseq the title's
    /// reads do not cover (`target_bioseqs`), which NCBI maps onto the Bioseq and LOSAT does
    /// not: such a title is not modeled.
    ///
    /// The walk of a feature iterator on the title's Bioseq reaches another Bioseq only when
    /// the title's Bioseq has a map with a reference, so no Seq-data: makeblastdb makes its
    /// title, then never stores the Bioseq. Where the features found there
    /// change only the title's text (the clone check, an NR title's gene), they are not read;
    /// where they lead to more lookups (an NM title's CDS label, the longest protein's length),
    /// this refusal stays.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:290-295,469-486,871-875
    fn reached_unmapped(&self, reached: &[u32], has: impl Fn(usize) -> bool) -> bool {
        let targets = self.index.target_bioseqs(self.bio_idx);
        let unmapped = reached
            .iter()
            .map(|&b| b as usize)
            .any(|b| !targets.contains(&b) && has(b));
        if unmapped {
            self.throw(Thrown::Unmodeled(WALK_UNMAPPED));
        }
        unmapped
    }

    /// The walk of `x_SetSuffix` (`CSeqMap_CI` with `fFindGap`, no deeper level) on the title's
    /// Bioseq: the number of its map's gaps before the map's length (`map_length`), or `None`
    /// for a map without pieces (`seq_map`) or after a throw, which nothing catches. It resolves
    /// the pieces' lengths in order (`segment_length`) up to the first piece at or past the
    /// length, onto which it steps (`step_onto`), and counts each gap it passes but those of
    /// length zero at the map's start. On a map of length zero it stands on the piece there
    /// (`walk_past_length`) and counts none.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2903-2911,3029-3039
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:106-120,237-262,724-730
    /// NCBI reference (598d8ae6): c++/include/objmgr/seq_map_ci.hpp:574-579
    /// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:403-438
    fn gap_walk(&self) -> Option<u32> {
        if self.thrown.borrow().is_some() {
            return None;
        }
        let bio = idx_u32(self.bio_idx);
        let counted = self.seq_map(bio).and_then(|pieces| {
            let Some(pieces) = pieces else {
                return Ok(None);
            };
            let len = self.map_length(bio, pieces)?;
            if len == 0 {
                self.walk_past_length(bio, pieces, len, |p| p.gap)?;
                return Ok(Some(0));
            }
            let (mut at, mut gaps) = (0u64, 0u32);
            for (i, &p) in pieces.iter().enumerate() {
                if at >= len {
                    self.step_onto(bio, i, p)?;
                    break;
                }
                let plen = self.segment_length(bio, i, p)?;
                if p.gap && (at > 0 || plen > 0) {
                    gaps = gaps.saturating_add(1);
                }
                at = at.saturating_add(plen);
            }
            Ok(Some(gaps))
        });
        counted.unwrap_or_else(|t| {
            self.throw(t);
            None
        })
    }

    /// `CSeqdesc_CI` on a `ref` Bioseq resolves its reference with the scope when the title
    /// starts; when that finds another `ref` Bioseq, reading on past the Bioseq's descriptors
    /// resolves that one's reference too, and so on (`note_made`). The chain this pass reads
    /// (`TseFeatureIndex::ref_chain`, a tie at this pass's pick) where it is not `chain` (the
    /// title's chain without a tie); `None` where it is, or where it comes back to a Bioseq,
    /// which never ends in NCBI: LOSAT refuses it.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/seqdesc_ci.cpp:84-96,129-138,258-283
    fn resolve_references(&self, chain: &[usize]) -> Option<Vec<usize>> {
        let walked = self.index.walk_ref_chain(self.bio_idx, chain, |at, r| {
            if at != self.bio_idx {
                self.index.note_made(r);
            }
            Ok(self.index.bio_of(r))
        });
        match walked {
            Ok(other) => other,
            Err(_) => {
                self.throw(Thrown::Unmodeled(REFERENCE_CYCLE));
                None
            }
        }
    }

    /// Whether a feature iterator by product (`GetCDSForProduct`, `GetMappedCDSForProduct`)
    /// reads: it walks the Bioseq's map (`walk`; a second walk over the other TSEs when the
    /// first finds nothing repeats its lookups), and its throw is caught nowhere.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:2549-2585
    fn by_product(&self) -> bool {
        self.walk(&self.whole_self(), false).is_some()
    }
}

impl DeflineFeatures for BioseqFeatureView<'_> {
    fn suffix_map_walk(&self) -> Option<u32> {
        self.gap_walk()
    }

    #[cold]
    #[inline(never)]
    fn autodef_title(&self) -> Option<Vec<u8>> {
        // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3974-3991
        self.autodef_asked.set(true);
        if self.thrown.borrow().is_some() {
            return None;
        }
        let ctx = self.autodef_ctx?;
        let ad = self.index.autodef.as_deref()?;
        // The options are the first `AutodefOptions` user object that `CSeqdesc_CI` reads: on the
        // Bioseq or its sets, else on a Bioseq that its reference chain reaches
        // (`TseFeatureIndex::ref_chain`), which is refused (`Thrown::AutoDefOptionsOnChain`).
        // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3976-3979
        // NCBI reference (598d8ae6): c++/src/objmgr/seqdesc_ci.cpp:84-96,258-283
        let Some(opt_val) = find_autodef_options_user(ctx.bio_descr, ctx.ancestors) else {
            self.throw(Thrown::AutoDefOptionsOnChain);
            return None;
        };
        let input = build_autodef_bioseq_input(
            self.index,
            ad,
            self.bio_idx,
            ctx.bio_descr,
            ctx.ancestors,
            ctx.ids,
            opt_val,
        );
        let resolve_gene = |feat: &crate::report::defline::autodef::AutoDefFeature| {
            match resolve_gene_for_feature(self.index, ad, feat.raw_feat_idx) {
                Ok(g) => Ok(g),
                Err(t) => {
                    self.throw(t);
                    Err(AutoDefError::Aborted)
                }
            }
        };
        match generate_autodef_title_with(&input, &resolve_gene) {
            Ok(title) => Some(title),
            Err(AutoDefError::Aborted) => None,
            Err(err) => {
                self.throw(Thrown::AutoDef(err));
                None
            }
        }
    }

    fn has_biosrc_clone_feature(&self) -> bool {
        // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:1407-1433
        if self.walk(&self.whole_self(), true).is_none() {
            return false;
        }
        let index = self.index;
        // The features NCBI maps from the Bioseqs the walk reached change only the title's
        // text (`reached_unmapped`).
        index.target_bioseqs(self.bio_idx).into_iter().any(|b| {
            index
                .biosrcs_by_bioseq
                .get(&b)
                .is_some_and(|ids| ids.iter_ids().any(|si| index.biosrcs[si].has_clone))
        })
    }

    fn nm_single_gene_and_cds(&self) -> Option<(Vec<u8>, Vec<u8>)> {
        let reached = self.walk(&self.whole_self(), false)?;
        let index = self.index;
        if self.reached_unmapped(&reached, |b| {
            index.interval_genes(b).next().is_some() || index.cds_by_bioseq.contains_key(&b)
        }) {
            return None;
        }
        let targets = self.index.target_bioseqs(self.bio_idx);
        let mut gene_idx = None;
        let mut gene_count = 0usize;
        let mut seen_genes = Vec::new();
        for &bi in &targets {
            for gi in self.index.interval_genes(bi) {
                if !seen_genes.contains(&gi) {
                    seen_genes.push(gi);
                    gene_count += 1;
                    gene_idx = Some(gi);
                }
            }
        }
        let mut cds_idx = None;
        let mut cds_count = 0usize;
        let mut seen_cds = Vec::new();
        for &bi in &targets {
            if let Some(ids) = self.index.cds_by_bioseq.get(&bi) {
                for &ci in ids {
                    if !seen_cds.contains(&ci) {
                        seen_cds.push(ci);
                        cds_count += 1;
                        cds_idx = Some(ci);
                    }
                }
            }
        }
        if gene_count != 1 || cds_count != 1 {
            return None;
        }
        let cds = &self.index.cds[cds_idx?];
        let gene = &self.index.genes[gene_idx?];
        let cds_label = self.content_label(cds);
        let gene_label = gene.content_label();
        Some((cds_label, gene_label))
    }

    fn nr_first_gene_label(&self) -> Option<Vec<u8>> {
        // The genes NCBI maps from the Bioseqs the walk reached change only the title's text
        // (`reached_unmapped`).
        self.walk(&self.whole_self(), false)?;
        let targets = self.index.target_bioseqs(self.bio_idx);
        let mut candidates: Vec<((u64, u64), usize, Option<&'static str>)> = Vec::new();
        let mut seen = Vec::new();
        for &bi in &targets {
            for gi in self.index.interval_genes(bi) {
                if seen.contains(&gi) {
                    continue;
                }
                seen.push(gi);
                let f = &self.index.genes[gi];
                let mut odd = None;
                let range = self.cfeat_ci_range(&f.loc, bi, &mut odd);
                candidates.push((range, gi, odd));
            }
        }
        let genes = &self.index.genes;
        candidates.sort_by(|a, b| {
            genes[a.1]
                .annot_view(a.0)
                .cfeat_ci_cmp(&genes[b.1].annot_view(b.0))
        });
        // The first in `CFeat_CI` order, which an order tie gives when LOSAT does not model the
        // place of some (`odd_order_pick`).
        let gi = self.first_in_order(OrderLookup::NrGene, &candidates)?;
        Some(genes[gi].content_label())
    }

    fn longest_protein(&self) -> Option<ProteinFeatInfo> {
        let reached = self.walk(&self.whole_self(), false)?;
        let index = self.index;
        if self.reached_unmapped(&reached, |b| index.prots_by_bioseq.contains_key(&b)) {
            return None;
        }
        let targets = self.index.target_bioseqs(self.bio_idx);
        let mut candidates: Vec<((u64, u64), usize, Option<&'static str>)> = Vec::new();
        let mut seen = Vec::new();
        for &bi in &targets {
            if let Some(ids) = self.index.prots_by_bioseq.get(&bi) {
                for &pi in ids {
                    if seen.contains(&pi) {
                        continue;
                    }
                    let f = &self.index.prots[pi];
                    if bi == self.bio_idx
                        && self.index.handle_range_on(&f.loc, bi, true).range.is_none()
                    {
                        continue;
                    }
                    seen.push(pi);
                    let mut odd = None;
                    let range = self.cfeat_ci_range(&f.loc, bi, &mut odd);
                    candidates.push((range, pi, odd));
                }
            }
        }
        let prots = &self.index.prots;
        candidates.sort_by(|a, b| {
            prots[a.1]
                .annot_view(a.0)
                .cfeat_ci_cmp(&prots[b.1].annot_view(b.0))
        });
        // The loop throws at the first protein of unknown length in `CFeat_CI` order, so at
        // any one of them in every order.
        // NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:88-114
        if candidates.iter().any(|c| prots[c.1].loc.length_unknown) {
            self.throw(Thrown::UnknownLength);
            return None;
        }
        let pis: Vec<usize> = candidates.iter().map(|c| c.1).collect();
        let odd: Vec<bool> = candidates.iter().map(|c| c.2.is_some()).collect();
        let key = OrderLookup::LongestProt.of(self.bio_idx, &pis);
        let code = candidates.iter().find_map(|c| c.2);
        let best_pi = self.index.odd_order_pick(key, code, &odd, |order| {
            let mut longest = 0u64;
            let mut best_processed = 0i32;
            let mut best_pi: Option<usize> = None;
            for &i in order {
                let f = &prots[pis[i]];
                let plen = self.index.loc_length(&f.loc);
                if plen > longest
                    || (plen == longest && best_pi.is_some() && f.processed < best_processed)
                {
                    best_pi = Some(pis[i]);
                    longest = plen;
                    best_processed = f.processed;
                }
            }
            best_pi
        });
        let pi = best_pi?;
        let f = &self.index.prots[pi];
        Some(ProteinFeatInfo {
            names: f.names.clone(),
            desc: f.desc.clone(),
            first_activity: f.first_activity.clone(),
        })
    }

    fn cds_for_product(&self) -> Option<CdsForProductInfo> {
        if !self.by_product() {
            return None;
        }
        let ci = self.first_cds_by_product()?;
        Some(CdsForProductInfo {
            has_low_quality_exception: self.index.cds[ci].low_quality_except,
        })
    }

    fn gene_via_cds(&self) -> Option<GeneViaCdsInfo> {
        if !self.by_product() {
            return None;
        }
        let ci = self.first_cds_by_product()?;
        let cds = &self.index.cds[ci];
        // `CFeatTree` finds the gene with an adaptive depth, which stops at level 0: the CDS is
        // a trigger there.
        // NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:1762-1766,1905-1915
        let gene = match &cds.xref_gene {
            Some(gene) => gene,
            None => match self.index.best_gene_for_cds(cds) {
                Ok(g) => &g?.gene,
                Err(t) => {
                    self.throw(t);
                    return None;
                }
            },
        };
        Some(GeneViaCdsInfo {
            locus: gene.locus.clone(),
            first_syn: gene.first_syn.clone(),
            desc: gene.desc.clone(),
            locus_tag: gene.locus_tag.clone(),
        })
    }

    /// The taxname of the best overlapping `Biosrc` feature (`biosrc_overlapping`) of the CDS
    /// whose product is the title's Bioseq (`x_GetSourceFeatViaCDS`): one for the CDS's
    /// location, else (its reverse complement made, which can throw) one for that reverse
    /// complement; none from a walk that threw (`overlap_walk`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2044-2096
    fn source_taxname_via_cds(&self) -> Option<Vec<u8>> {
        if !self.by_product() {
            return None;
        }
        let index = self.index;
        let ci = self.first_cds_by_product()?;
        let cds = &index.cds[ci];
        let mut src = self.biosrc_via(cds, &cds.loc)?;
        if src.is_none() {
            // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2073-2077
            if cds.loc.revcomp_unsupported {
                self.throw(Thrown::RevComp);
                return None;
            }
            let rev = reverse_loc(&cds.loc);
            src = self.biosrc_via(cds, &rev)?;
        }
        src?.taxname.clone()
    }

    fn segseq_info_via_cds(&self) -> Option<SegSeqCdsInfo> {
        // `GetSeg` of the ext, a lookup with the scope of every Seq-id of its locations, then
        // the walk of a feature iterator on them (`loc_walk`).
        // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2578-2593
        // NCBI reference (598d8ae6): c++/src/objmgr/annot_collector.cpp:3432-3449
        if self.thrown.borrow().is_some() {
            return None;
        }
        let index = self.index;
        match index.seg_ext.get(&self.bio_idx)? {
            SegExt::Other("") => {
                self.throw(Thrown::Unmodeled(SEG_EXT_UNSET));
                return None;
            }
            SegExt::Other(name) => {
                self.throw(Thrown::NotSeg(name));
                return None;
            }
            SegExt::Seg(ids) => {
                let scope = index.scope();
                for &r in ids.iter() {
                    index.note_made(r);
                    scope.keep(r);
                }
            }
        }
        let seg_loc = self.index.bioseq_seg_locs.get(&self.bio_idx)?;
        self.loc_walk(&self.index.handle_range_map(seg_loc, false), None, false)?;
        let mut candidates: Vec<((u64, u64), usize, Option<&'static str>)> = Vec::new();
        let mut seen = Vec::new();
        // A feature iterator on the segments' Seq-ids: `CFeat_CI` order of the index keys.
        for p in &seg_loc.pieces {
            let Some(bi) = p.id.and_then(|r| self.index.bio_of(r)) else {
                continue;
            };
            if let Some(ids) = self.index.cds_by_bioseq.get(&bi) {
                for &ci in ids {
                    if seen.contains(&ci) {
                        continue;
                    }
                    let f = &self.index.cds[ci];
                    let key = self.index.handle_range_on(&f.loc, bi, true);
                    let Some(range) = key.view else {
                        continue;
                    };
                    seen.push(ci);
                    candidates.push((range, ci, key.odd()));
                }
            }
        }
        let all_cds = &self.index.cds;
        candidates.sort_by(|a, b| {
            all_cds[a.1]
                .annot_view(a.0)
                .cfeat_ci_cmp(&all_cds[b.1].annot_view(b.0))
        });
        let ci = self.first_in_order(OrderLookup::SegCds, &candidates)?;
        let cds = &all_cds[ci];
        let product = self.content_label(cds);
        let mut locus = if let Some(g) = &cds.xref_gene {
            g.locus
                .clone()
                .or_else(|| g.first_syn.clone())
                .unwrap_or_default()
        } else {
            Vec::new()
        };
        if locus.is_empty() {
            if let Some(query) = self.overlap_walk(&cds.loc)? {
                match self.index.best_contained_gene(cds, &query) {
                    Ok(Some(gene)) => locus = gene.content_label(),
                    Ok(None) => {}
                    Err(t) => {
                        self.throw(t);
                        return None;
                    }
                }
            }
        }
        Some(SegSeqCdsInfo {
            product,
            locus,
            is_partial: cds.partial_is_set,
        })
    }
}

/// One pass of a title (`generate_asn_bioseq_title`): the text and whether it reads past the
/// end (or the `HtmlDecode` error), its posts, the exception that ended it, and whether it read
/// protein features LOSAT does not map.
type MadeTitle = (
    Result<(Vec<u8>, bool), ()>,
    Vec<Vec<u8>>,
    Option<Thrown>,
    bool,
);

/// What ends a title (`BioseqFeatureView::thrown`): an exception NCBI throws, or a read LOSAT
/// does not model (a refusal, with what it is).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum Thrown {
    /// `CSeqMapException` `eFail` for a Seq-id the scope does not find, with its message.
    Unknown(Vec<u8>),
    /// `CSeqMapException` `eSelfReference` of a map iterator.
    SelfReference,
    /// `CSeqMapException` `eOutOfRange` of a map iterator standing on a piece out of its range.
    OutOfRange,
    /// `CObjmgrUtilException` `eUnknownLength` of `sequence::GetLength`.
    UnknownLength,
    /// The exception of `GetReverseComplement` for a location it does not support.
    RevComp,
    /// `CInvalidChoiceSelection` of `CSeq_ext::GetSeg` for the ext choice named.
    NotSeg(&'static str),
    /// The throw of building a Bioseq's `CSeqMap` (`MapThrow`).
    SeqMap(MapThrow),
    /// `CSeqMapException` `eNullPointer` of a length lookup without a scope for a Seq-id the TSE
    /// does not find, with its message (`TseFeatureIndex::unset_length_turn`).
    NullScope(Vec<u8>),
    /// The throw of a read of the location `GetOverlappingFeatures` searches (`LocThrow`).
    Loc(LocThrow),
    /// An exception thrown by `CAutoDef` while parsing options or building clauses.
    AutoDef(AutoDefError),
    Unmodeled(&'static str),
    /// LOSAT's refusal of `CAutoDef` with an `AutodefOptions` user object that only the
    /// reference chain of the Bioseq reaches (none on the Bioseq or its sets): LOSAT's AutoDef
    /// input reads the descriptors of the Bioseq and of its sets only.
    AutoDefOptionsOnChain,
}

const WALK_LONG: &str = "steps through more than 2^20 pieces of sequence maps";
const WALK_MAYBE_KEPT: &str =
    "resolves the length of a whole segment that an earlier title may have resolved";
const WALK_BACKWARD: &str = "goes backward through a sequence map with more than one reference";
const WALK_ZERO_REF: &str = "reaches a reference of length zero";
const WALK_UNSET_LENGTH: &str =
    "resolves the length of a whole segment whose Bioseq has unset length";
const WALK_HANDLE_ORDER: &str = "starts on more than one segmented Bioseq (NCBI walks them in the \
     order of Seq-id handles in memory)";
const WALK_UNMAPPED: &str = "reaches features below the first level of the sequence map, which \
     NCBI maps onto the Bioseq";
const SEG_EXT_UNSET: &str = "reads the unset ext of a segmented Bioseq";
const QUERY_EMPTY_WALK: &str =
    "goes over the empty range of a location whose stop comes before its start";
const QUERY_TOP_LEVEL: &str = "starts from a location that is an equiv at its top level";
const QUERY_CIRCULAR_LEN: &str = "crosses the origin of a circular Bioseq whose length is unset";
const SUBSET_WHOLE_UNSET: &str = "tests whether a source holds a CDS location where one of them \
     has a whole piece on a Bioseq whose length is unset";
const QUERY_THROWS: &str = "starts from a location whose start, stop or strand LOSAT does not \
     read (one with a feat part, a mix of null locations only, or packed points without points)";

const FEAT_CIRCULAR: &str = "orders features by a circular range LOSAT does not model (the \
     search by a feature location, a CDS's or one whose gene an automatic title looks up, whose \
     ranges go back on the strand of a Seq-id: one under more than one Seq-id, or one on the \
     strand both-rev over the origin of a circular Bioseq, which the source of a CDS on the \
     strand both is looked up again by, the reverse complement of the CDS; a location \
     that goes back with no piece after it; or a location NCBI splits at the origin of a \
     circular Bioseq whose inst has no length)";
const FEAT_MAPPED: &str = "orders features that NCBI maps from the parts of a sequence map onto \
     the Bioseq, by the converted range, which LOSAT does not map";
const FEAT_LOC_REF: &str = "orders a feature whose location has a piece that is a reference to \
     a feature (the choice feat), which NCBI takes the range of in a way LOSAT does not model";
const FEAT_MRNA_REF: &str = "gives a CDS a gene through a feature that its Feat-id \
     cross-reference names (an mRNA or an immunoglobulin segment, whose gene NCBI gives the CDS), \
     where that feature has a Gene-ref that names two genes, two such features of one kind are \
     named under one Feat-id, an mRNA names a segment, or the feature does not hold the CDS on its \
     strands and Bioseqs, has a location whose ends LOSAT does not read or has cross-references \
     with other data, while the CDS names a gene, either of them is trans-spliced or more than \
     one gene touches them";
const FEAT_SORT_ORDER: &str = "picks among genes that hold a CDS alike out of more than 16 \
     gene ranges, which NCBI's sort puts in an order of its own";
const FEAT_LABEL_SORT: &str = "picks among genes that hold a CDS alike, two of them of the same \
     location with other names and one of another location, which NCBI's sort puts in an order \
     of its own";
const FEAT_MULTI_HANDLE: &str = "orders features one of which has pieces under two Seq-ids of \
     the same Bioseq, which NCBI orders by the range of the Seq-id it searches first";
const FEAT_HANDLE_ORDER: &str = "picks a feature for a location on more than one Bioseq, and \
     the pick changes with the Bioseq NCBI searches first (in the order of Seq-id handles in \
     memory)";
const REFERENCE_CYCLE: &str = "follows a chain of references that comes back to a Bioseq (NCBI \
     never ends)";
const REFERENCE_PICK: &str = "follows a reference whose Seq-id two Bioseqs match alike to the \
     descriptors of one of them that give an AutodefOptions user object or a descriptor stated as \
     NULL, which the other does not";

impl Thrown {
    /// The exception NCBI throws, or LOSAT's refusal.
    fn into_error(self) -> WriteDbError {
        let (site, message) = match self {
            // NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:333-336
            Thrown::Unknown(msg) => (
                ThrowSite {
                    file: "src/objmgr/seq_map.cpp",
                    line: 336,
                    kind: "CSeqMapException::eFail",
                    function: None,
                },
                msg,
            ),
            // NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:462-470
            Thrown::SelfReference => (
                ThrowSite {
                    file: "src/objmgr/seq_map_ci.cpp",
                    line: 469,
                    kind: "CSeqMapException::eSelfReference",
                    function: Some("ncbi::objects::CSeqMap_CI::x_Push"),
                },
                b"Self-reference in CSeqMap".to_vec(),
            ),
            // NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:323-327
            Thrown::OutOfRange => (
                ThrowSite {
                    file: "src/objmgr/seq_map_ci.cpp",
                    line: 326,
                    kind: "CSeqMapException::eOutOfRange",
                    function: None,
                },
                b"Iterator out of range".to_vec(),
            ),
            // NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:108-113
            Thrown::UnknownLength => (
                ThrowSite {
                    file: "src/objmgr/util/seq_loc_util.cpp",
                    line: 112,
                    kind: "CObjmgrUtilException::eUnknownLength",
                    function: Some("ncbi::objects::sequence::GetLength"),
                },
                b"Unable to determine length".to_vec(),
            ),
            // NCBI reference (598d8ae6): c++/src/objects/seq/seq_loc_reverse_complementer.cpp:141-154
            Thrown::RevComp => (
                ThrowSite {
                    file: "src/objects/seq/seq_loc_reverse_complementer.cpp",
                    line: 153,
                    kind: "CException::eUnknown",
                    function: Some("ncbi::objects::GetReverseComplement"),
                },
                b"CSeq_loc::GetReverseComplement -- unsupported location type".to_vec(),
            ),
            // The generated `CSeq_ext_Base` (BLAST+ 2.17.0's report names this place; probe
            // rx6 of review 4d).
            // NCBI reference (598d8ae6): c++/src/serial/exception.cpp:122-150
            Thrown::NotSeg(name) => (
                ThrowSite {
                    file: "src/objects/seq/Seq_ext_.cpp",
                    line: 111,
                    kind: "CInvalidChoiceSelection::eFail",
                    function: None,
                },
                format!(
                    "CSeq_ext::GetSeg(): Invalid choice selection: NCBI-Sequence::Seq-ext.{name}"
                )
                .into_bytes(),
            ),
            // NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:244-290,1405-1435
            Thrown::SeqMap(t) => {
                const ADD: &str = "ncbi::objects::CSeqMap::x_Add";
                const NEW: &str = "ncbi::objects::CSeqMap::CSeqMap";
                let at = |line, function| ThrowSite {
                    file: "src/objmgr/seq_map.cpp",
                    line,
                    kind: "CSeqMapException::eSeqDataError",
                    function: Some(function),
                };
                let (site, message) = match t {
                    MapThrow::Bond => (at(1410, ADD), "e_Bond is not allowed as a reference type"),
                    MapThrow::Feat => (at(1413, ADD), "e_Feat is not allowed as a reference type"),
                    MapThrow::EmptyDelta => (at(1433, ADD), "Can not add empty Delta-seq"),
                    MapThrow::ExtMapUnsetLength => (
                        at(246, NEW),
                        "CSeq_inst.ext.map with unset CSeq_inst.length",
                    ),
                    MapThrow::MapUnsetLength => (
                        at(269, NEW),
                        "CSeq_inst.repr map with unset CSeq_inst.length",
                    ),
                    MapThrow::NotNotSet => (
                        at(281, NEW),
                        "CSeq_inst.repr of sequence without data should be not_set",
                    ),
                    MapThrow::LengthNotZero => (
                        at(286, NEW),
                        "CSeq_inst.length of sequence without data should be 0",
                    ),
                    MapThrow::UnsetLength => (
                        UNASSIGNED_MEMBER,
                        "CSeq_inst::GetLength(): Attempt to get unassigned member \
                         NCBI-Sequence::Seq-inst.length",
                    ),
                };
                (site, message.as_bytes().to_vec())
            }
            // NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:320-333
            Thrown::NullScope(msg) => (
                ThrowSite {
                    file: "src/objmgr/seq_map.cpp",
                    line: 331,
                    kind: "CSeqMapException::eNullPointer",
                    function: None,
                },
                msg,
            ),
            // The places BLAST+ 2.17.0's messages name (probes e26_s_mixequiv, e26_s_equivstop).
            // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:880-908
            Thrown::Loc(LocThrow::EquivStrand) => (
                ThrowSite {
                    file: "src/objects/seq/../seqloc/Seq_loc.cpp",
                    line: 908,
                    kind: "CSeqLocException::eUnsupported",
                    function: None,
                },
                b"CSeq_loc::GetStrand(): unsupported location typeequiv".to_vec(),
            ),
            // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:915-1009
            Thrown::Loc(LocThrow::EquivStop) => (
                ThrowSite {
                    file: "src/objects/seq/../seqloc/Seq_loc.cpp",
                    line: 1004,
                    kind: "CSeqLocException::eUnsupported",
                    function: None,
                },
                b"CSeq_loc::GetStop(): unsupported location type: equiv".to_vec(),
            ),
            Thrown::Loc(LocThrow::Unmodeled) => {
                return Thrown::Unmodeled(QUERY_THROWS).into_error();
            }
            // NCBI reference (598d8ae6): c++/src/serial/exception.cpp:122-150
            Thrown::AutoDef(AutoDefError::ObjectIdNotStr) => (
                ThrowSite {
                    file: "src/objects/general/Object_id_.cpp",
                    line: 96,
                    kind: "CInvalidChoiceSelection::eFail",
                    function: None,
                },
                b"CObject_id::GetStr(): Invalid choice selection: NCBI-General::Object-id.id"
                    .to_vec(),
            ),
            // NCBI reference (598d8ae6): c++/src/serial/exception.cpp:122-150
            Thrown::AutoDef(AutoDefError::ObjectIdUnset) => (
                ThrowSite {
                    file: "src/objects/general/Object_id_.cpp",
                    line: 96,
                    kind: "CInvalidChoiceSelection::eFail",
                    function: None,
                },
                b"CObject_id::GetStr(): Invalid choice selection: NCBI-General::Object-id.not set"
                    .to_vec(),
            ),
            // Observed from NCBI BLAST+ 2.17.0 binaries for `basic_string::substr`'s
            // `std::out_of_range` at `PluralizeInterval`; not taken from a library's source.
            // NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:665-665
            Thrown::AutoDef(AutoDefError::OutOfRange { pos, size }) => {
                return WriteDbError::Std(format!(
                    "basic_string::substr: __pos (which is {pos}) > this->size() (which is {size})"
                ));
            }
            // NCBI reference (598d8ae6): c++/src/serial/serialobject.cpp:277-297
            Thrown::AutoDef(AutoDefError::TaxnameUnset) => (
                UNASSIGNED_MEMBER,
                b"COrg_ref::GetTaxname(): Attempt to get unassigned member \
                  NCBI-Organism::Org-ref.taxname"
                    .to_vec(),
            ),
            Thrown::AutoDef(AutoDefError::Aborted) => {
                unreachable!("AutoDefError::Aborted is intercepted before wrapping in Thrown")
            }
            Thrown::Unmodeled(what) => {
                return WriteDbError::Unsupported(format!(
                    "a title whose feature lookup {what} (a case LOSAT does not model) is not \
                     supported by LOSAT's makeblastdb"
                ))
            }
            Thrown::AutoDefOptionsOnChain => {
                return WriteDbError::Unsupported(
                    "a title from an AutodefOptions user object that only a Bioseq's reference \
                     chain reaches is not supported by LOSAT's makeblastdb"
                        .to_string(),
                )
            }
        };
        WriteDbError::Exception(NcbiException::new(site, message))
    }
}

/// The title NCBI makes for a Bioseq (`generate_asn_bioseq_title`).
#[derive(Debug, Default)]
pub(crate) struct AsnTitle {
    /// The text at the first pick of every tie.
    pub(crate) text: Vec<u8>,
    /// The other texts that picks of ties may give (the order of Seq-id handles in memory, or
    /// an order of features LOSAT does not model, decides which NCBI makes): empty when every
    /// pick gives `text`. A run where makeblastdb uses the text is refused
    /// (`title_pick_refusal`).
    pub(crate) alternatives: Vec<Vec<u8>>,
    /// The code of the order tie that gave `alternatives` (`Picks::TextDiffers`), which LOSAT's
    /// refusal names; `None` for the ties of Seq-ids.
    pub(crate) pick_order: Option<&'static str>,
}

/// LOSAT's refusal of a title that NCBI picks by the order of Seq-id handles in memory, or
/// (`order`, an order tie's code) by an order of features that LOSAT does not model.
pub(crate) fn title_pick_refusal(order: Option<&'static str>) -> WriteDbError {
    if let Some(what) = order {
        return Thrown::Unmodeled(what).into_error();
    }
    WriteDbError::Unsupported(
        "a title made from the features that changes with the Bioseq NCBI's object manager \
         finds for a location Seq-id, which two Bioseqs of the entry match alike (NCBI picks one \
         by the order of Seq-id handles in memory) or, for a pir or prf accession alone, by a \
         name where Seq-ids that LOSAT does not read (annotations other than feature tables, \
         lookups whose handles LOSAT does not model) may hold another accession of its prefix, \
         is not supported by LOSAT's makeblastdb"
            .to_string(),
    )
}

/// Runs full `CDeflineGenerator::GenerateDefline` over a typed ASN.1 Bioseq, its ancestor
/// descriptors, and the TSE feature index, including `CAutoDef` titles when `AutodefOptions` is
/// present, with the flags of `bioseq` (makeblastdb's: none).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:612-1434,3928-4107
pub(crate) fn generate_asn_bioseq_title<'a>(
    bio_idx: usize,
    bioseq: &TitleBioseq<'a, '_>,
    index: Option<&TseFeatureIndex>,
    warn: Warn<'_>,
) -> Result<AsnTitle, WriteDbError> {
    let made = make_asn_bioseq_title(bio_idx, bioseq, index, warn)?;
    match made.defline {
        Ok((_, true)) => Err(WriteDbError::Unsupported(
            concat!(
                "a title ",
                crate::report::defline::punctuation_title!("NCBI makeblastdb crashes")
            )
            .to_string(),
        )),
        Ok((text, false)) => {
            for post in &made.posts {
                warn(post);
            }
            Ok(AsnTitle {
                text,
                alternatives: made.alternatives,
                pick_order: made.pick_order,
            })
        }
        Err(()) => {
            for post in &made.posts {
                warn(post);
            }
            // NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:4530-4533
            Err(WriteDbError::Exception(NcbiException::new(
                ThrowSite {
                    file: "src/corelib/ncbistr.cpp",
                    line: 4531,
                    kind: "CStringException::eBadArgs",
                    function: Some("ncbi::NStr::HtmlDecode"),
                },
                "Unable to guess the source string encoding",
            )))
        }
    }
}

/// One title of a Bioseq as `generate_asn_bioseq_title` makes it, before its ends: the text and
/// whether NCBI's `x_CleanAndCompress` reads past its end (`Err(())` where `NStr::HtmlDecode`
/// threw), the other texts that NCBI may make (`AsnTitle::alternatives`), the code of their tie,
/// the posts that the title writes once it is made, whether a pass of the generator asked the
/// feature index for the AutoDef title (`DeflineFeatures::autodef_title`, where `GenerateDefline`
/// runs `CAutoDef`: an `AutodefOptions` user object, no main title, a nucleotide Bioseq that is
/// neither TLS nor NZ) and whether a title descriptor gave the title (`DeflineInput::main_title`).
pub(crate) struct MadeAsnTitle {
    pub(crate) defline: Result<(Vec<u8>, bool), ()>,
    pub(crate) alternatives: Vec<Vec<u8>>,
    pub(crate) pick_order: Option<&'static str>,
    pub(crate) posts: Vec<Vec<u8>>,
    pub(crate) autodef: bool,
    pub(crate) titled: bool,
}

/// The flags of `CDeflineGenerator::GenerateDefline` that LOSAT's titles of typed ASN.1 Bioseqs
/// use: `fLeavePrefixSuffix` (the formatters' description table) and `fFastaFormat`
/// (`CFastaOstream`, the queries of `-import_search_strategy`); none for makeblastdb.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct TitleFlags {
    pub(crate) leave_prefix_suffix: bool,
    pub(crate) fasta_format: bool,
}

/// `CDeflineGenerator::GenerateDefline` of Bioseq `bio_idx` of a TSE (`generate_asn_bioseq_title`),
/// `bioseq`, with its flags; its `refs` gives the descriptors of a Bioseq of the TSE (by its
/// index) that the reference chain reaches (`TseFeatureIndex::ref_chain`). The ends that NCBI's
/// generator itself reaches (a descriptor stated as NULL, an exception of its feature walks)
/// write their posts with `warn` and are `Err`; so are LOSAT's refusals, which write none.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:612-1434,3928-4107
pub(crate) fn make_asn_bioseq_title<'a>(
    bio_idx: usize,
    bioseq: &TitleBioseq<'a, '_>,
    index: Option<&TseFeatureIndex>,
    warn: Warn<'_>,
) -> Result<MadeAsnTitle, WriteDbError> {
    // The posts are written once the title is; a refusal writes none.
    let mut posts: Vec<Vec<u8>> = Vec::new();
    let may_have_autodef = index.is_none_or(TseFeatureIndex::has_autodef);
    // The chain without a tie; a pass whose pick of a tie reaches other Bioseqs reads theirs
    // (`pass_input`). A chain that comes back to a Bioseq is refused by each pass.
    let chain = index
        .and_then(|index| index.ref_chain(bio_idx).ok())
        .unwrap_or_default();
    // The input of the title through the chain `chain`, filled in place (`inp`).
    let mut inp = DeflineInput::default();
    if asn_defline_input(bioseq, may_have_autodef, &chain, &mut posts, &mut inp).is_err() {
        let muted = crate::ncbi_exception::main_diag_failbit();
        if muted {
            for post in &posts {
                warn(post);
            }
        }
        return Err(super::asn_source::null_pointer(muted));
    }
    let mut titled_by_pass = None;
    // Without an index no pass asks for the AutoDef title.
    let mut autodef = false;
    let ((defline, title_posts, thrown, _), others, pick_order) = if let Some(index) = index {
        index.begin_title(bio_idx);
        // The maps of Bioseqs of unset length that each pass built (`Progress::maps`).
        let pass_maps: RefCell<Vec<Vec<(u32, bool)>>> = RefCell::new(Vec::new());
        let autodef_ctx = inp.has_autodef.then_some(AutoDefViewCtx {
            bio_descr: bioseq.bio_descr,
            ancestors: bioseq.ancestors,
            ids: bioseq.ids,
        });
        // Whether the first pass's input has a title descriptor (`MadeAsnTitle::titled`).
        let titled: Cell<Option<bool>> = Cell::new(None);
        // Whether a pass ran `CAutoDef` (`MadeAsnTitle::autodef`).
        let autodef_run = Cell::new(false);
        let make = || {
            let view = BioseqFeatureView {
                index,
                bio_idx,
                posts: RefCell::new(Vec::new()),
                thrown: RefCell::new(None),
                unmodeled: Cell::new(false),
                walks: RefCell::new(Vec::new()),
                map_uses: RefCell::new(Vec::new()),
                autodef_ctx: autodef_ctx.as_ref(),
                autodef_asked: Cell::new(false),
            };
            // A pass whose pick of a tie reaches other Bioseqs reads their descriptors; one that
            // finds an AutodefOptions user object or a NULL descriptor that the others do not is
            // refused.
            let pass_input = match view.resolve_references(&chain) {
                Some(pass_chain) => {
                    let mut pass_inp = DeflineInput::default();
                    match asn_defline_input(
                        bioseq,
                        may_have_autodef,
                        &pass_chain,
                        &mut Vec::new(),
                        &mut pass_inp,
                    ) {
                        Ok(()) if pass_inp.has_autodef == inp.has_autodef => Some(pass_inp),
                        _ => {
                            view.throw(Thrown::Unmodeled(REFERENCE_PICK));
                            None
                        }
                    }
                }
                None => None,
            };
            let pass_inp = pass_input.as_ref().unwrap_or(&inp);
            if titled.get().is_none() {
                titled.set(Some(!pass_inp.main_title.is_empty()));
            }
            let defline = generate_defline_core(pass_inp, Some(&view))
                .map(|d| (d.text, d.reads_past_end))
                .map_err(|_| ());
            autodef_run.set(autodef_run.get() || view.autodef_asked.get());
            pass_maps.borrow_mut().push(view.map_uses.into_inner());
            (
                defline,
                view.posts.into_inner(),
                view.thrown.into_inner(),
                view.unmodeled.get(),
            )
        };
        // NCBI makes the title (its posts, its exceptions) of every Bioseq, but stores the text
        // only where `AddSequences` uses it; picks that change the text alone leave the run to
        // that (`AsnTitle::alternatives`).
        // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:499-548
        let same_rest = |a: &MadeTitle, b: &MadeTitle| {
            a.1 == b.1
                && a.2 == b.2
                && a.3 == b.3
                && match (&a.0, &b.0) {
                    (Ok((_, x)), Ok((_, y))) => x == y,
                    (Err(()), Err(())) => true,
                    _ => false,
                }
        };
        let res = match index.same_at_every_pick(make, same_rest) {
            Picks::Same(title) => (title, Vec::new(), None),
            Picks::TextDiffers(title, others, order) => (title, others, order),
            Picks::Differ(order) => return Err(title_pick_refusal(order)),
        };
        index.note_maps(&pass_maps.into_inner());
        if res.0 .3 && res.0 .2.is_none() {
            return Err(WriteDbError::Unsupported(
                "a title from the protein features of a CDS product whose sequence map reaches \
                 Bioseqs with protein features (NCBI maps those onto the product) is not supported \
                 by LOSAT's makeblastdb"
                    .to_string(),
            ));
        }
        index.end_title();
        titled_by_pass = titled.get();
        autodef = autodef_run.get();
        res
    } else {
        let defline = generate_defline_core(&inp, None)
            .map(|d| (d.text, d.reads_past_end))
            .map_err(|_| ());
        ((defline, Vec::new(), None, false), Vec::new(), None)
    };
    posts.extend(title_posts);
    if let Some(t) = thrown {
        // A refusal writes no posts.
        if !matches!(t, Thrown::Unmodeled(_) | Thrown::AutoDefOptionsOnChain) {
            for post in &posts {
                warn(post);
            }
        }
        return Err(t.into_error());
    }
    Ok(MadeAsnTitle {
        defline,
        alternatives: others
            .into_iter()
            .filter_map(|(defline, ..)| defline.ok().map(|(text, _)| text))
            .collect(),
        pick_order,
        posts,
        autodef,
        titled: titled_by_pass.unwrap_or(!inp.main_title.is_empty()),
    })
}

/// A reference chain being walked from Bioseq `start` (`TseFeatureIndex::walk_ref_chain`),
/// compared as it goes with a chain walked before (`known`): its Bioseqs are copied only once
/// one differs from `known`'s.
struct ChainWalk<'k> {
    start: usize,
    known: &'k [usize],
    /// How many of the Bioseqs reached are `known`'s first ones, while none differs.
    same: usize,
    /// The Bioseqs reached, once one differs from `known`'s.
    other: Option<Vec<usize>>,
}

impl<'k> ChainWalk<'k> {
    fn new(start: usize, known: &'k [usize]) -> Self {
        ChainWalk {
            start,
            known,
            same: 0,
            other: None,
        }
    }

    /// Reaches Bioseq `next`; `Err(RefChainEnd::Cycle)` where the chain comes back to `start`
    /// or to a Bioseq it reached before.
    fn reach(&mut self, next: usize) -> Result<(), RefChainEnd> {
        let reached = self.other.as_deref().unwrap_or(&self.known[..self.same]);
        if next == self.start || reached.contains(&next) {
            return Err(RefChainEnd::Cycle);
        }
        match &mut self.other {
            Some(chain) => chain.push(next),
            None if self.known.get(self.same) == Some(&next) => self.same += 1,
            None => {
                let mut chain = self.known[..self.same].to_vec();
                chain.push(next);
                self.other = Some(chain);
            }
        }
        Ok(())
    }

    /// The chain reached; `None` where it is `known`.
    fn end(self) -> Option<Vec<usize>> {
        let ChainWalk {
            known, same, other, ..
        } = self;
        other.or_else(|| (same < known.len()).then(|| known[..same].to_vec()))
    }
}

/// Where `TseFeatureIndex::ref_chain` ends without a chain.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RefChainEnd {
    /// The chain comes back to a Bioseq.
    Cycle,
    /// A reference's Seq-id is a tie of the scope (two Bioseqs of the TSE match it alike).
    Tie,
}

/// The descriptors that `CSeqdesc_CI` reads of a Bioseq that a reference chain reaches
/// (`TseFeatureIndex::ref_chain`): its own, then those of each of its sets, innermost first.
#[derive(Clone, Debug)]
pub(crate) struct BioseqDescrs<'a> {
    pub(crate) own: &'a [Value],
    pub(crate) sets: Vec<&'a [Value]>,
}

/// The descriptors `make_asn_bioseq_title` reads for a Bioseq of a TSE without another Bioseq
/// (a Bioseq that its scope holds as a Seq-entry of its own): its reference chain reaches none
/// (one that finds itself is a cycle, which the title refuses).
pub(crate) fn no_ref_chain<'a>(_: usize) -> BioseqDescrs<'a> {
    BioseqDescrs {
        own: &[],
        sets: Vec::new(),
    }
}

/// What `make_asn_bioseq_title` reads of a Bioseq's `inst`: its molecule (`is_aa`, `is_na`),
/// `repr` and length.
#[derive(Clone, Copy, Debug)]
pub(crate) struct BioseqShape {
    pub(crate) is_aa: bool,
    pub(crate) is_na: bool,
    pub(crate) repr: i32,
    pub(crate) length: u64,
}

impl BioseqShape {
    /// The shape of an `inst` whose `mol` is `mol` (`Seq-inst.mol`: 3 aa; 1 dna, 2 rna, 4 na),
    /// `repr` `repr` (each 0 where unset) and length `length` (`Seq-inst.length`, which the
    /// caller has read).
    pub(crate) fn of_parts(mol: i32, repr: i32, length: u64) -> Self {
        BioseqShape {
            is_aa: mol == 3,
            is_na: matches!(mol, 1 | 2 | 4),
            repr,
            length,
        }
    }
}

/// A Bioseq whose title `make_asn_bioseq_title` makes, as its caller holds it: its Seq-ids, its
/// descriptors and those of its sets, innermost first, its `inst` and what it holds (`shape`),
/// the descriptors of a Bioseq of the TSE that a reference chain reaches (`refs`, by its index)
/// and the generator's flags. Passed by reference from the caller to every reader
/// (`asn_defline_input`), so that a title packs it once.
#[derive(Clone, Copy)]
pub(crate) struct TitleBioseq<'a, 'r> {
    pub(crate) ids: &'a [ParsedSeqId],
    pub(crate) bio_descr: &'a [Value],
    pub(crate) ancestors: &'r [&'a [Value]],
    pub(crate) inst: &'a Value,
    pub(crate) shape: BioseqShape,
    pub(crate) refs: &'r dyn Fn(usize) -> BioseqDescrs<'a>,
    pub(crate) flags: TitleFlags,
}

/// What `CDeflineGenerator::x_SetFlags` reads of a Bioseq, written into the default input `inp`
/// (in place: the input is large): its Seq-ids `ids` (each warning of the accession guide in
/// `posts`), its descriptors `bio_descr` and those of its sets `ancestors`, innermost first
/// (`CSeqdesc_CI`: the Bioseq's own descriptors, then each parent's), then those of the Bioseqs
/// of its reference chain `chain` (`TseFeatureIndex::ref_chain`, each read with `refs`), and its
/// `inst`, with the generator's flags (`may_have_autodef`: whether the TSE may have an
/// `AutodefOptions` descriptor); `Err(())` where a descriptor is stated as NULL. The one
/// owner of this reading for every program that titles a typed ASN.1 Bioseq: makeblastdb's
/// ASN.1 input, the Bioseqs of a request (`asn_source::lone_bioseq_titles`) and the queries of
/// `-import_search_strategy`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:612-1150
fn asn_defline_input<'a>(
    bioseq: &TitleBioseq<'a, '_>,
    may_have_autodef: bool,
    chain: &[usize],
    posts: &mut Vec<Vec<u8>>,
    inp: &mut DeflineInput<'a>,
) -> Result<(), ()> {
    let TitleBioseq {
        ids,
        inst,
        shape,
        flags,
        ..
    } = *bioseq;
    let BioseqShape {
        is_aa,
        is_na,
        repr,
        length,
    } = shape;
    let is_seg = repr == seq_repr::SEG;

    let is_delta = repr == seq_repr::DELTA;
    let is_virtual = repr == seq_repr::VIRTUAL;
    let is_map = repr == seq_repr::MAP;
    let topo = match inst.member(member::seq_inst::TOPOLOGY.index()) {
        Some(Value::Enum(v)) => *v,
        _ => topology::LINEAR,
    };
    let sid = classify_seq_ids_full(ids, is_virtual, &mut |w| {
        post_seq_id_warning(w, &mut |msg: &[u8]| posts.push(msg.to_vec()));
    });

    inp.is_na = is_na;
    inp.is_aa = is_aa;
    inp.topology = topo;
    inp.length = length;
    inp.is_seg = is_seg;
    inp.is_delta = is_delta;
    inp.is_virtual = is_virtual;
    inp.is_map = is_map;
    inp.is_nc = sid.is_nc;
    inp.is_nm = sid.is_nm;
    inp.is_nr = sid.is_nr;
    inp.is_nz = sid.is_nz;
    inp.is_wp = sid.is_wp;
    inp.third_party = sid.third_party;
    inp.wgs_master = sid.wgs_master;
    inp.tsa_master = sid.tsa_master;
    inp.general_str = sid.general_str;
    inp.general_id = sid.general_id;
    inp.is_pdb = sid.is_pdb;
    inp.pdb_chain_id = sid.pdb_chain_id;
    inp.pdb_chain = sid.pdb_chain;
    inp.is_patent = sid.is_patent;
    inp.patent_sequence = sid.patent_sequence;
    inp.patent_country = sid.patent_country;
    inp.patent_number = sid.patent_number;

    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:876-877
    // After the Seq-ids, `x_SetFlags` reads every descriptor of the Bioseq and of its sets
    // through its reference (its loop needs the comments, so it ends at the last): one stated as
    // NULL ends the run there (`null_pointer`; probe D3c-6a y13, y14).
    inp.has_autodef = scan_descriptors_into(bioseq, may_have_autodef, chain, inp)?;

    if is_map {
        if let Some(enz) = extract_map_r_enzyme(inst) {
            inp.r_enzyme = enz;
        }
    }
    inp.use_pdb_compound_for_defline =
        compute_use_pdb_compound(inp.is_pdb, inp.is_na, inp.length, inp.comment);
    if is_delta {
        inp.delta_gap_count = count_seq_map_gaps(inst, repr, length);
    }
    inp.leave_prefix_suffix = flags.leave_prefix_suffix;
    inp.fasta_format = flags.fasta_format;
    Ok(())
}

/// `CDeflineGenerator::GenerateDefline` of a Bioseq that its scope holds as a Seq-entry of its
/// own (`asn_source::lone_bioseq_titles`), without a feature index: the flags 0 and
/// `fLeavePrefixSuffix` of one input in one pass (`report::defline::generate_defline_titles`).
/// `Ok(None)` where the index can answer the titles (`index_answers`, given whether the Bioseq
/// has an `AutodefOptions` descriptor): `make_asn_bioseq_title` makes them then. The end
/// `NullDescriptor` where a descriptor is stated as NULL, and `FeatureTable` where its
/// annotations hold a Seq-table of features (`feature_tables`), which the TSE feature index does
/// not record, and a title asks the Bioseq's features what its rows can answer
/// (`titles_ask_features`). The accession
/// guide's warnings are not written, as the formatters' other titles write none
/// (`report::defline::bioseq_facts`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:612-1434,3928-4107
pub(super) fn lone_titles_without_index(
    ids: &[ParsedSeqId],
    bio_descr: &[Value],
    inst: &Value,
    shape: BioseqShape,
    feature_tables: Option<FeatureTables>,
    index_answers: impl FnOnce(bool) -> bool,
) -> Result<Option<crate::report::defline::BioseqTitles>, LoneTitleEnd> {
    let mut inp = DeflineInput::default();
    lone_defline_input(ids, bio_descr, inst, shape, &mut inp)?;
    if let Some(tables) = feature_tables {
        if titles_ask_features(&inp, tables) {
            return Err(LoneTitleEnd::FeatureTable);
        }
    }
    if index_answers(inp.has_autodef) {
        return Ok(None);
    }
    Ok(Some(crate::report::defline::generate_defline_titles(&inp)))
}

/// [`asn_defline_input`] of a Bioseq that is a Seq-entry of its own, without its posts, into the
/// default input `inp`.
fn lone_defline_input<'a>(
    ids: &'a [ParsedSeqId],
    bio_descr: &'a [Value],
    inst: &'a Value,
    shape: BioseqShape,
    inp: &mut DeflineInput<'a>,
) -> Result<(), LoneTitleEnd> {
    // A Bioseq without a sequence map other than its letters has no reference chain.
    let bioseq = TitleBioseq {
        ids,
        bio_descr,
        ancestors: &[],
        inst,
        shape,
        refs: &no_ref_chain,
        flags: TitleFlags::default(),
    };
    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:876-877
    asn_defline_input(&bioseq, true, &[], &mut Vec::new(), inp)
        .map_err(|()| LoneTitleEnd::NullDescriptor)
}

/// What NCBI's generator first asks of the annotations as it makes a title.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum TitleAsks {
    /// Nothing: the title is made of the Seq-ids and the descriptors.
    Nothing,
    /// The features of the Bioseq.
    Features,
    /// What LOSAT does not know: an AutoDef title (`CAutoDef`, whose options decide what it
    /// reads), or the features on the pieces of a segmented sequence.
    Unknown,
}

/// What the title of a Bioseq that is a Seq-entry of its own, with the flags 0 or
/// `fLeavePrefixSuffix` (`leave_prefix_suffix`), asks of its annotations, whatever they hold: the
/// first question of `generate_defline_core` ([`AskedFeatures`]).
pub(super) fn lone_title_asks(
    ids: &[ParsedSeqId],
    bio_descr: &[Value],
    inst: &Value,
    shape: BioseqShape,
    leave_prefix_suffix: bool,
) -> TitleAsks {
    let mut inp = DeflineInput::default();
    if lone_defline_input(ids, bio_descr, inst, shape, &mut inp).is_err() {
        return TitleAsks::Unknown;
    }
    inp.leave_prefix_suffix = leave_prefix_suffix;
    let asked = AskedFeatures {
        asked: Cell::new(TitleAsks::Nothing),
        tables: FeatureTables {
            source_via_cds: true,
        },
    };
    let _ = generate_defline_core(&inp, Some(&asked));
    asked.asked.get()
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2044-2097,3263-3300
// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3393-3404,3952-3971
/// Whether NCBI's generator reads, as it makes the title of the Bioseq of `inp` with the flags 0
/// or `fLeavePrefixSuffix`, a feature that the rows of its Seq-tables `tables` can give.
/// `generate_defline_core` asks the features through `DeflineFeatures` alone, and reads nothing
/// of them before its first question, so a run whose questions go unanswered (`AskedFeatures`)
/// asks where NCBI's first reads them: a Bioseq that keeps its title asks none, but for a
/// protein heading whose title ends in its organism (`x_AdjustProteinTitleSuffix`), whose
/// taxname may come from the source feature via the CDS (`x_GetSourceFeatViaCDS`), the last
/// question of that title, whose answer leads to no other. That question reads the rows only
/// where they can answer it (`FeatureTables::source_via_cds`); every other question counts
/// whatever the rows are, as its answer leads to the questions that follow.
fn titles_ask_features(inp: &DeflineInput<'_>, tables: FeatureTables) -> bool {
    let asked = AskedFeatures {
        asked: Cell::new(TitleAsks::Nothing),
        tables,
    };
    let mut flagged = inp.clone();
    [false, true].into_iter().any(|leave_prefix_suffix| {
        flagged.leave_prefix_suffix = leave_prefix_suffix;
        let _ = generate_defline_core(&flagged, Some(&asked));
        asked.asked.get() != TitleAsks::Nothing
    })
}

/// Features that answer no question of `DeflineFeatures` and note the first one asked that the
/// rows of the Seq-tables `tables` can answer (`titles_ask_features`). The walk of a sequence map
/// (`suffix_map_walk`) reads no feature: it keeps its default answer.
struct AskedFeatures {
    asked: Cell<TitleAsks>,
    tables: FeatureTables,
}

impl AskedFeatures {
    /// Notes the question of the kind `asks`, unless one came before, whose answer decides
    /// whether NCBI asks this one.
    fn note<T>(&self, asks: TitleAsks) -> Option<T> {
        if self.asked.get() == TitleAsks::Nothing {
            self.asked.set(asks);
        }
        None
    }

    fn asked<T>(&self) -> Option<T> {
        self.note(TitleAsks::Features)
    }
}

impl DeflineFeatures for AskedFeatures {
    fn has_biosrc_clone_feature(&self) -> bool {
        self.asked::<()>().is_some()
    }

    fn nm_single_gene_and_cds(&self) -> Option<(Vec<u8>, Vec<u8>)> {
        self.asked()
    }

    fn nr_first_gene_label(&self) -> Option<Vec<u8>> {
        self.asked()
    }

    fn longest_protein(&self) -> Option<ProteinFeatInfo> {
        self.asked()
    }

    fn cds_for_product(&self) -> Option<CdsForProductInfo> {
        self.asked()
    }

    fn gene_via_cds(&self) -> Option<GeneViaCdsInfo> {
        self.asked()
    }

    fn source_taxname_via_cds(&self) -> Option<Vec<u8>> {
        if self.tables.source_via_cds {
            self.asked()
        } else {
            None
        }
    }

    fn segseq_info_via_cds(&self) -> Option<SegSeqCdsInfo> {
        self.note(TitleAsks::Unknown)
    }

    fn autodef_title(&self) -> Option<Vec<u8>> {
        self.note(TitleAsks::Unknown)
    }
}

/// Populates `inp` from Bioseq and ancestor descriptors in `CSeqdesc_CI` order, then from those
/// of the Bioseqs of its reference chain `chain` (each read with `refs` when the loop reaches
/// it), returning `Err(())` if any descriptor is `Value::Null`, otherwise `Ok(has_autodef)`
/// (`may_have_autodef`: whether the TSE may have an `AutodefOptions` descriptor at all).
/// The iterator reads no source of a Bioseq of the chain, and no title after a Bioseq (with its
/// sets) whose descriptors held one.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:840-1150,1264-1406
/// NCBI reference (598d8ae6): c++/src/objmgr/seqdesc_ci.cpp:258-283
fn scan_descriptors_into<'a>(
    bioseq: &TitleBioseq<'a, '_>,
    may_have_autodef: bool,
    chain: &[usize],
    inp: &mut DeflineInput<'a>,
) -> Result<bool, ()> {
    let mut st = DescScan::new(inp.is_pdb);
    // The groups in order: the Bioseq's own descriptors with its sets', then those of each
    // Bioseq of the chain with its sets' (`scan_chain_descriptors`). The iterator yields no
    // source after the Bioseq's own group (`x_RemoveChoice`). It yields no title after a group
    // that held one either, but the first title read clears `F_TITLE`, so a later one changes
    // nothing.
    scan_descriptor_group(
        bioseq.bio_descr,
        bioseq.ancestors,
        true,
        may_have_autodef,
        inp,
        &mut st,
    )?;
    if !chain.is_empty() {
        st = scan_chain_descriptors(chain, bioseq.refs, may_have_autodef, inp, st)?;
    }

    if let Some(kw_list) = st.keywords {
        apply_keyword_clauses(
            inp,
            kw_list.iter().filter_map(|v| match v {
                Value::Str(b) => Some(b.as_slice()),
                _ => None,
            }),
        );
    }

    Ok(st.has_autodef)
}

/// What `scan_descriptors_into` carries from one group of descriptors to the next: the
/// descriptors it still reads (`F_*` bits), the keywords of the first GenBank or EMBL block,
/// the count of the subsources and orgmod kingdoms (`scan_biosource_for_mag_and_kingdom`) and
/// whether an `AutodefOptions` user object was seen.
#[derive(Clone, Copy)]
struct DescScan<'a> {
    needed: u8,
    keywords: Option<&'a [Value]>,
    num_sk: usize,
    sk_diff: bool,
    has_autodef: bool,
}

const F_MOLINFO: u8 = 1 << 0;
const F_USER: u8 = 1 << 1;
const F_SOURCE: u8 = 1 << 2;
const F_GENBANK: u8 = 1 << 3;
const F_EMBL: u8 = 1 << 4;
const F_TITLE: u8 = 1 << 5;
const F_PDB: u8 = 1 << 6;

impl DescScan<'_> {
    /// The state before the first group: every descriptor still read (the PDB block only for a
    /// PDB Bioseq).
    fn new(is_pdb: bool) -> Self {
        let mut needed = F_MOLINFO | F_USER | F_SOURCE | F_GENBANK | F_EMBL | F_TITLE;
        if is_pdb {
            needed |= F_PDB;
        }
        DescScan {
            needed,
            keywords: None,
            num_sk: 0,
            sk_diff: false,
            has_autodef: false,
        }
    }
}

/// The groups of `scan_descriptors_into` after the Bioseq's own: those of each Bioseq of its
/// reference chain `chain` (each read with `refs`), with no source. Out of line, so that the
/// Bioseq's own group, which every title reads, keeps its state in registers.
#[inline(never)]
fn scan_chain_descriptors<'a>(
    chain: &[usize],
    refs: &dyn Fn(usize) -> BioseqDescrs<'a>,
    may_have_autodef: bool,
    inp: &mut DeflineInput<'a>,
    mut st: DescScan<'a>,
) -> Result<DescScan<'a>, ()> {
    for &next in chain {
        let d = refs(next);
        scan_descriptor_group(d.own, &d.sets, false, may_have_autodef, inp, &mut st)?;
    }
    Ok(st)
}

/// One group of `scan_descriptors_into`: the descriptors `own` of a Bioseq, then those of its
/// sets `sets`, innermost first; `sources`: whether the group's sources are read (the Bioseq's
/// own group only).
#[inline(always)]
fn scan_descriptor_group<'a>(
    own: &'a [Value],
    sets: &[&'a [Value]],
    sources: bool,
    may_have_autodef: bool,
    inp: &mut DeflineInput<'a>,
    st: &mut DescScan<'a>,
) -> Result<(), ()> {
    for (level_idx, level) in std::iter::once(own).chain(sets.iter().copied()).enumerate() {
        let on_bioseq = level_idx == 0;
        for desc in level {
            let (choice, inner) = match desc {
                Value::Choice(c, inner) => (usize::from(*c), inner.as_ref()),
                Value::Null => return Err(()),
                _ => continue,
            };
            if choice == member::seqdesc::MOLINFO.index() {
                if st.needed & F_MOLINFO == 0 {
                    continue;
                }
                inp.mi_biomol = match inner.member(member::molinfo::BIOMOL.index()) {
                    Some(Value::Enum(v)) => *v,
                    _ => 0,
                };
                inp.mi_tech = match inner.member(member::molinfo::TECH.index()) {
                    Some(Value::Enum(v)) => *v,
                    _ => 0,
                };
                inp.mi_completeness = match inner.member(member::molinfo::COMPLETENESS.index()) {
                    Some(Value::Enum(v)) => *v,
                    _ => 0,
                };
                apply_molinfo_tech(inp);
                if inp.htgs_unfinished {
                    st.needed &= !F_TITLE;
                }
                st.needed &= !F_MOLINFO;
            } else if choice == member::seqdesc::USER.index() {
                if !may_have_autodef && st.needed & F_USER == 0 {
                    continue;
                }
                if let Some(ty) = inner
                    .member(member::user_object::TYPE.index())
                    .and_then(obj_id_str)
                {
                    if may_have_autodef
                        && ty.len() == 14
                        && ty.eq_ignore_ascii_case(b"AutodefOptions")
                    {
                        st.has_autodef = true;
                    }
                    if st.needed & F_USER != 0 {
                        if ty.len() == 10 && ty.eq_ignore_ascii_case(b"Unverified") {
                            inp.is_unverified = true;
                            st.needed &= !F_USER;
                            let (mut feat, mut mis, mut cont, mut org) =
                                (false, false, false, false);
                            if let Some(fields) = inner
                                .member(member::user_object::DATA.index())
                                .and_then(as_list)
                            {
                                for fld in fields {
                                    if fld
                                        .member(member::user_field::LABEL.index())
                                        .and_then(obj_id_str)
                                        != Some(b"Type")
                                    {
                                        continue;
                                    }
                                    if let Some((dc, Value::Str(val))) = fld
                                        .member(member::user_field::DATA.index())
                                        .and_then(as_choice)
                                    {
                                        if dc == member::user_field::data::STR.index() {
                                            match val.as_slice() {
                                                b"Features" => feat = true,
                                                b"Misassembled" => mis = true,
                                                b"Contaminant" => cont = true,
                                                b"Organism" => org = true,
                                                _ => {}
                                            }
                                        }
                                    }
                                }
                            }
                            inp.unverified_prefix =
                                unverified_prefix_from_types(feat, mis, cont, org);
                        } else if ty.len() == 10 && ty.eq_ignore_ascii_case(b"Unreviewed") {
                            inp.is_unreviewed = true;
                            let mut unannot = false;
                            if let Some(fields) = inner
                                .member(member::user_object::DATA.index())
                                .and_then(as_list)
                            {
                                for fld in fields {
                                    if fld
                                        .member(member::user_field::LABEL.index())
                                        .and_then(obj_id_str)
                                        != Some(b"Type")
                                    {
                                        continue;
                                    }
                                    if let Some((dc, Value::Str(val))) = fld
                                        .member(member::user_field::DATA.index())
                                        .and_then(as_choice)
                                    {
                                        if dc == member::user_field::data::STR.index()
                                            && val.as_slice() == b"Unannotated"
                                        {
                                            unannot = true;
                                        }
                                    }
                                }
                            }
                            inp.unreviewed_prefix = unreviewed_prefix_from_unannotated(unannot);
                        } else if may_have_autodef && ty == b"AutodefOptions" {
                            if let Some(fields) = inner
                                .member(member::user_object::DATA.index())
                                .and_then(as_list)
                            {
                                for fld in fields {
                                    let Some(lbl) = fld
                                        .member(member::user_field::LABEL.index())
                                        .and_then(obj_id_str)
                                    else {
                                        continue;
                                    };
                                    if !lbl.eq_ignore_ascii_case(b"Targeted Locus Name") {
                                        continue;
                                    }
                                    if let Some((dc, Value::Str(val))) = fld
                                        .member(member::user_field::DATA.index())
                                        .and_then(as_choice)
                                    {
                                        if dc == member::user_field::data::STR.index() {
                                            inp.targeted_locus = val.as_slice();
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            } else if choice == member::seqdesc::COMMENT.index() {
                if let Value::Str(c) = inner {
                    inp.comment = c.as_slice();
                    if contains_bytes(c, b"[CAUTION] Could be the product of a pseudogene") {
                        inp.is_pseudogene = true;
                    }
                }
            } else if choice == member::seqdesc::SOURCE.index() {
                if !sources {
                    continue;
                }
                if st.needed & F_SOURCE != 0 {
                    st.needed &= !F_SOURCE;
                    inp.has_source = true;
                    populate_primary_biosource(inner, inp);
                }
                scan_biosource_for_mag_and_kingdom(inner, inp, &mut st.num_sk, &mut st.sk_diff);
            } else if choice == member::seqdesc::TITLE.index() {
                if st.needed & F_TITLE != 0 {
                    if inp.is_pdb || on_bioseq {
                        if let Value::Str(t) = inner {
                            inp.main_title = t.as_slice();
                        }
                    }
                    st.needed &= !F_TITLE;
                }
            } else if choice == member::seqdesc::GENBANK.index() {
                if st.needed & F_GENBANK != 0 {
                    if let Some(kw) = inner
                        .member(member::gb_block::KEYWORDS.index())
                        .and_then(as_list)
                    {
                        st.keywords = Some(kw);
                    }
                    st.needed &= !(F_GENBANK | F_EMBL);
                }
            } else if choice == member::seqdesc::EMBL.index() {
                if st.needed & F_EMBL != 0 {
                    if let Some(kw) = inner
                        .member(member::embl_block::KEYWORDS.index())
                        .and_then(as_list)
                    {
                        st.keywords = Some(kw);
                    }
                    st.needed &= !F_EMBL;
                }
            } else if choice == member::seqdesc::PDB.index() && (st.needed & F_PDB != 0) {
                if let Some(compounds) = inner
                    .member(member::pdb_block::COMPOUND.index())
                    .and_then(as_list)
                {
                    for cp in compounds {
                        if inp.pdb_compound.is_empty() {
                            if let Value::Str(text) = cp {
                                inp.pdb_compound = text.as_slice();
                                st.needed &= !F_PDB;
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

fn populate_primary_biosource<'a>(bsrc: &'a Value, inp: &mut DeflineInput<'a>) {
    if let Some(Value::Enum(g)) = bsrc.member(member::biosource::GENOME.index()) {
        inp.genome = *g;
        inp.is_plasmid = *g == genome::PLASMID;
        inp.is_chromosome = *g == genome::CHROMOSOME;
    }
    if let Some(subs) = bsrc
        .member(member::biosource::SUBTYPE.index())
        .and_then(as_list)
    {
        for sbs in subs {
            let Some(Value::Enum(sub)) = sbs.member(member::subsource::SUBTYPE.index()) else {
                continue;
            };
            let Some(Value::Str(name)) = sbs.member(member::subsource::NAME.index()) else {
                continue;
            };
            match *sub {
                subsource::CHROMOSOME => inp.chromosome = name.as_slice(),
                subsource::CLONE => {
                    inp.clone = name.as_slice();
                    inp.has_clone = true;
                }
                subsource::MAP => inp.map = name.as_slice(),
                subsource::PLASMID_NAME => inp.plasmid = name.as_slice(),
                subsource::SEGMENT => inp.segment = name.as_slice(),
                subsource::LINKAGE_GROUP => inp.linkage_group = name.as_slice(),
                _ => {}
            }
        }
    }
    let Some(org) = bsrc.member(member::biosource::ORG.index()) else {
        return;
    };
    if let Some(Value::Str(taxname)) = org.member(member::org_ref::TAXNAME.index()) {
        inp.taxname = taxname.as_slice();
    }
    let Some(orgname) = org.member(member::org_ref::ORGNAME.index()) else {
        return;
    };
    if let Some((choice, inner)) = orgname
        .member(member::orgname::NAME.index())
        .and_then(as_choice)
    {
        if choice == member::orgname::name::BINOMIAL.index() {
            if let Some(Value::Str(g)) = inner.member(member::binomialorgname::GENUS.index()) {
                inp.genus = g.as_slice();
            }
            if let Some(Value::Str(sp)) = inner.member(member::binomialorgname::SPECIES.index()) {
                inp.species = sp.as_slice();
            }
        } else if choice == member::orgname::name::PARTIAL.index() {
            if let Some(elems) = as_list(inner) {
                for te in elems {
                    let Some(Value::Enum(fl)) = te.member(member::taxelement::FIXED_LEVEL.index())
                    else {
                        continue;
                    };
                    if *fl > 0 {
                        inp.multispecies_from_source = true;
                    } else if let Some(Value::Str(lvl)) =
                        te.member(member::taxelement::LEVEL.index())
                    {
                        if !lvl.eq_ignore_ascii_case(b"species") {
                            inp.multispecies_from_source = true;
                        }
                    }
                }
            }
        }
    }
    if let Some(mods) = orgname
        .member(member::orgname::MOD.index())
        .and_then(as_list)
    {
        for m in mods {
            let Some(Value::Enum(sub)) = m.member(member::orgmod::SUBTYPE.index()) else {
                continue;
            };
            let Some(Value::Str(val)) = m.member(member::orgmod::SUBNAME.index()) else {
                continue;
            };
            match *sub {
                orgmod::STRAIN if inp.strain.is_empty() => inp.strain = val.as_slice(),
                orgmod::SUBSTRAIN if inp.substrain.is_empty() => inp.substrain = val.as_slice(),
                orgmod::CULTIVAR if inp.cultivar.is_empty() => inp.cultivar = val.as_slice(),
                orgmod::SPECIMEN_VOUCHER if inp.specimen_voucher.is_empty() => {
                    inp.specimen_voucher = val.as_slice();
                }
                orgmod::ISOLATE if inp.isolate.is_empty() => inp.isolate = val.as_slice(),
                orgmod::BREED if inp.breed.is_empty() => inp.breed = val.as_slice(),
                orgmod::METAGENOME_SOURCE if inp.metagenome_source.is_empty() => {
                    inp.metagenome_source = val.as_slice();
                }
                _ => {}
            }
        }
    }
}

fn scan_biosource_for_mag_and_kingdom<'a>(
    bsrc: &'a Value,
    inp: &mut DeflineInput<'a>,
    num_sk: &mut usize,
    sk_diff: &mut bool,
) {
    let Some(orgname) = bsrc
        .member(member::biosource::ORG.index())
        .and_then(|o| o.member(member::org_ref::ORGNAME.index()))
    else {
        return;
    };
    if let Some(om_list) = orgname
        .member(member::orgname::MOD.index())
        .and_then(as_list)
    {
        for m in om_list {
            if matches!(
                m.member(member::orgmod::SUBTYPE.index()),
                Some(Value::Enum(orgmod::METAGENOME_SOURCE))
            ) {
                if let Some(Value::Str(val)) = m.member(member::orgmod::SUBNAME.index()) {
                    if inp.metagenome_source.is_empty() {
                        inp.metagenome_source = val.as_slice();
                    }
                }
            }
        }
    }
    if inp.is_wp {
        if let Some((choice, partial_val)) = orgname
            .member(member::orgname::NAME.index())
            .and_then(as_choice)
        {
            if choice == member::orgname::name::PARTIAL.index() {
                if let Some(tax_elems) = as_list(partial_val) {
                    for te in tax_elems {
                        if !matches!(
                            te.member(member::taxelement::FIXED_LEVEL.index()),
                            Some(Value::Enum(0))
                        ) {
                            continue;
                        }
                        let Some(Value::Str(lvl)) = te.member(member::taxelement::LEVEL.index())
                        else {
                            continue;
                        };
                        if !lvl.eq_ignore_ascii_case(b"superkingdom") {
                            continue;
                        }
                        *num_sk += 1;
                        if let Some(Value::Str(name)) = te.member(member::taxelement::NAME.index())
                        {
                            if inp.first_super_kingdom.is_empty() {
                                inp.first_super_kingdom = name.as_slice();
                            } else if !inp.first_super_kingdom.eq_ignore_ascii_case(name)
                                && inp.second_super_kingdom.is_empty()
                            {
                                *sk_diff = true;
                                inp.second_super_kingdom = name.as_slice();
                            }
                        }
                        if *num_sk > 1 && *sk_diff {
                            inp.is_cross_kingdom = true;
                        }
                    }
                }
            }
        }
    }
}

fn contains_bytes(haystack: &[u8], needle: &[u8]) -> bool {
    haystack.windows(needle.len()).any(|w| w == needle)
}

#[cfg(test)]
#[path = "asn_defline_tests.rs"]
mod tests;
