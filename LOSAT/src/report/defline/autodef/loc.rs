//! Compact `CSeq_loc` representation and location operations for `CAutoDef`.
//!
//! NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:985-1238,2107-2114
//! NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:3222-3343,5037-5084
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:842-852,1593-1623
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1079-1135

use std::collections::BTreeMap;

use crate::writedb::mask_data::range_set::{
    combine_default_strand, merge_and_sort_ranges, Range, RangeMergeKind,
};

/// `ENa_strand` constants.
pub(crate) const STRAND_UNKNOWN: i32 = 0;
pub(crate) const STRAND_PLUS: i32 = 1;
pub(crate) const STRAND_MINUS: i32 = 2;
pub(crate) const STRAND_BOTH_REV: i32 = 4;
pub(crate) const STRAND_OTHER: i32 = 255;

/// `Int-fuzz` lim values.
pub(crate) const FUZZ_LIM_UNK: i32 = 0;
pub(crate) const FUZZ_LIM_GT: i32 = 1;
pub(crate) const FUZZ_LIM_LT: i32 = 2;
pub(crate) const FUZZ_LIM_TR: i32 = 3;
pub(crate) const FUZZ_LIM_TL: i32 = 4;

fn is_reverse(strand: i32) -> bool {
    matches!(strand, STRAND_MINUS | STRAND_BOTH_REV)
}

/// Exact ASN.1 `Int-fuzz` value for `CSeq_loc::Equals` and `TRangeWithFuzz` merging.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:4108-4230
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum LocFuzz {
    Pm(i64),
    Range { max: i64, min: i64 },
    Pct(i64),
    Lim(i32),
    Alt(Vec<i64>),
}

/// One interval inside an `EmbeddingLoc::PackedInt`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct EmbeddingInt {
    pub(crate) bio_key: u32,
    pub(crate) from: u32,
    pub(crate) to: u32,
    pub(crate) strand: i32,
    pub(crate) fuzz_from: Option<LocFuzz>,
    pub(crate) fuzz_to: Option<LocFuzz>,
}

/// One embedding `CSeq_loc` yielded by `CSeq_loc_CI::GetEmbeddingSeq_loc()` for `ShareInterval`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:1455-1510
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:842-852
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum EmbeddingLoc {
    Whole {
        bio_key: u32,
    },
    Int(EmbeddingInt),
    Pnt {
        bio_key: u32,
        point: u32,
        strand: i32,
        fuzz: Option<LocFuzz>,
    },
    PackedInt(Vec<EmbeddingInt>),
    PackedPnt {
        bio_key: u32,
        points: Vec<u32>,
        strand: i32,
        fuzz: Option<LocFuzz>,
    },
}

/// `sequence::ECompare`.
///
/// NCBI reference (598d8ae6): c++/include/objmgr/util/seq_loc_util.hpp:194-203
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LocCompare {
    NoOverlap,
    Contained,
    Contains,
    Same,
    Overlap,
}

/// One concrete positional interval of a `CSeq_loc` in biological order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct AutoDefInterval {
    /// Canonical sequence identity key: two Seq-ids on the same Bioseq share a `bio_key`.
    pub(crate) bio_key: u32,
    pub(crate) from: u32,
    pub(crate) to: u32,
    pub(crate) strand: i32,
    pub(crate) fuzz_from: Option<LocFuzz>,
    pub(crate) fuzz_to: Option<LocFuzz>,
}

/// Compact `CSeq_loc` model holding intervals, embedding `CSeq_loc`s, partialness flags, and
/// strand summary.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct AutoDefLoc {
    pub(crate) intervals: Vec<AutoDefInterval>,
    /// Embedding `CSeq_loc`s visited by `CSeq_loc_CI` (`eEmpty_Skip`) for `ShareInterval`.
    pub(crate) embeddings: Vec<EmbeddingLoc>,
    pub(crate) partial5: bool,
    pub(crate) partial3: bool,
}

impl AutoDefLoc {
    pub(crate) fn single(bio_key: u32, from: u32, to: u32, strand: i32) -> Self {
        Self {
            intervals: vec![AutoDefInterval {
                bio_key,
                from,
                to,
                strand,
                fuzz_from: None,
                fuzz_to: None,
            }],
            embeddings: vec![EmbeddingLoc::Int(EmbeddingInt {
                bio_key,
                from,
                to,
                strand,
                fuzz_from: None,
                fuzz_to: None,
            })],
            partial5: false,
            partial3: false,
        }
    }

    /// `CSeq_loc::GetStrand()` over intervals.
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:250-310
    pub(crate) fn strand(&self) -> i32 {
        let mut iter = self.intervals.iter();
        let Some(first) = iter.next() else {
            return STRAND_UNKNOWN;
        };
        let mut s = first.strand;
        for iv in iter {
            if iv.strand != s {
                if s == STRAND_UNKNOWN && iv.strand == STRAND_PLUS {
                    s = STRAND_PLUS;
                } else if s == STRAND_PLUS && iv.strand == STRAND_UNKNOWN {
                    // keep plus
                } else {
                    return STRAND_OTHER;
                }
            }
        }
        s
    }

    /// `CAutoDefFeatureClause::SameStrand`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1086-1098
    pub(crate) fn same_strand(&self, other: &AutoDefLoc) -> bool {
        let a = self.strand();
        let b = other.strand();
        (a == STRAND_MINUS) == (b == STRAND_MINUS)
    }

    /// `CAutoDefFeatureClause::IsPartial`: biological start or stop partial.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1100-1108
    pub(crate) fn is_partial(&self) -> bool {
        self.partial5 || self.partial3
    }

    /// Biological start position (`sequence::GetStart` with `eExtreme_Biological`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:540-620
    pub(crate) fn bio_start(&self) -> Option<u32> {
        let first = self.intervals.first()?;
        if is_reverse(first.strand) {
            Some(first.to)
        } else {
            Some(first.from)
        }
    }

    /// Biological stop position (`sequence::GetStop` with `eExtreme_Biological`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:622-705
    pub(crate) fn bio_stop(&self) -> Option<u32> {
        let last = self.intervals.last()?;
        if is_reverse(last.strand) {
            Some(last.from)
        } else {
            Some(last.to)
        }
    }

    /// Overlapping location comparison (`sequence::Compare` with `fCompareOverlapping`).
    ///
    /// Matches `CAutoDefFeatureClause::CompareLocation`: compares `loc` against this clause's
    /// location, returning `Contained` when `loc` is contained in `self` and `Contains` when
    /// `loc` contains `self`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:1012-1150
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1079-1083
    pub(crate) fn compare_overlapping(&self, loc: &AutoDefLoc) -> LocCompare {
        compare_seq_locs(loc, self)
    }

    /// `CAutoDefFeatureClause::AddToLocation`: merges `other` sorted with overlapping (or
    /// touching when `merge_all` is true) intervals merged, preserving or unioning partials.
    ///
    /// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1117-1135
    pub(crate) fn add_to_location(
        &mut self,
        other: &AutoDefLoc,
        also_set_partials: bool,
        merge_all: bool,
    ) {
        let mut p5 = self.partial5;
        let mut p3 = self.partial3;
        if also_set_partials {
            p5 |= other.partial5;
            p3 |= other.partial3;
        }
        *self = merge_sorted_locs(self, other, merge_all);
        self.set_partial_start_bio(p5);
        self.set_partial_stop_bio(p3);
    }

    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:3280-3343
    fn set_partial_start_bio(&mut self, val: bool) {
        self.partial5 = val;
        if let Some(iv) = self.intervals.first_mut() {
            set_interval_partial_end(&mut iv.fuzz_from, &mut iv.fuzz_to, iv.strand, false, val);
        }
        if let Some(emb) = self.embeddings.first_mut() {
            set_embedding_partial_end(emb, false, val);
        }
    }

    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:3310-3343
    fn set_partial_stop_bio(&mut self, val: bool) {
        self.partial3 = val;
        if let Some(iv) = self.intervals.last_mut() {
            set_interval_partial_end(&mut iv.fuzz_from, &mut iv.fuzz_to, iv.strand, true, val);
        }
        if let Some(emb) = self.embeddings.last_mut() {
            set_embedding_partial_end(emb, true, val);
        }
    }
}

fn set_fuzz_lim(slot: &mut Option<LocFuzz>, lim: i32, val: bool) {
    let cur = matches!(slot, Some(LocFuzz::Lim(l)) if *l == lim);
    if cur != val {
        *slot = val.then_some(LocFuzz::Lim(lim));
    }
}

fn set_interval_partial_end(
    fuzz_from: &mut Option<LocFuzz>,
    fuzz_to: &mut Option<LocFuzz>,
    strand: i32,
    is_stop: bool,
    val: bool,
) {
    let (slot, lim) = if is_reverse(strand) ^ is_stop {
        (fuzz_to, FUZZ_LIM_GT)
    } else {
        (fuzz_from, FUZZ_LIM_LT)
    };
    set_fuzz_lim(slot, lim, val);
}

fn set_embedding_partial_end(emb: &mut EmbeddingLoc, is_stop: bool, val: bool) {
    match emb {
        EmbeddingLoc::Int(iv) => {
            set_interval_partial_end(&mut iv.fuzz_from, &mut iv.fuzz_to, iv.strand, is_stop, val);
        }
        EmbeddingLoc::Pnt { strand, fuzz, .. } => {
            let lim = if is_reverse(*strand) ^ is_stop {
                FUZZ_LIM_GT
            } else {
                FUZZ_LIM_LT
            };
            set_fuzz_lim(fuzz, lim, val);
        }
        _ => {}
    }
}

/// Overlapping comparison of two locations (`s_CompareOverlapping`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:1012-1150
pub(crate) fn compare_seq_locs(me: &AutoDefLoc, you: &AutoDefLoc) -> LocCompare {
    let me_map = to_range_info_map(me);
    let you_map = to_range_info_map(you);

    // Check exact equality of normalized sorted range lists per sequence.
    if me_map.len() == you_map.len() && me_map == you_map {
        return LocCompare::Same;
    }

    // Check if `me` is contained in or overlaps `you`.
    let mut me_contained = true;
    let mut overlap = false;
    for (id, me_ranges) in &me_map {
        let Some(you_ranges) = you_map.get(id) else {
            me_contained = false;
            if overlap {
                break;
            }
            continue;
        };
        for &(m_from, m_to_open) in me_ranges {
            let mut mit_contained = false;
            for &(y_from, y_to_open) in you_ranges {
                if y_to_open > m_from && y_from < m_to_open {
                    overlap = true;
                    if y_from <= m_from && y_to_open >= m_to_open {
                        mit_contained = true;
                        break;
                    }
                }
            }
            if !mit_contained {
                me_contained = false;
                if overlap {
                    break;
                }
            }
        }
        if !me_contained && overlap {
            break;
        }
    }

    // Reverse check: if `you` is contained in `me`.
    let mut you_contained = true;
    for (id, you_ranges) in &you_map {
        let Some(me_ranges) = me_map.get(id) else {
            you_contained = false;
            break;
        };
        for &(y_from, y_to_open) in you_ranges {
            let mut yit_contained = false;
            for &(m_from, m_to_open) in me_ranges {
                if m_from <= y_from && m_to_open >= y_to_open {
                    yit_contained = true;
                    break;
                }
            }
            if !yit_contained {
                you_contained = false;
                break;
            }
        }
        if !you_contained {
            break;
        }
    }

    if you_contained {
        LocCompare::Contains
    } else if me_contained {
        LocCompare::Contained
    } else if overlap {
        LocCompare::Overlap
    } else {
        LocCompare::NoOverlap
    }
}

fn to_range_info_map(loc: &AutoDefLoc) -> BTreeMap<u32, Vec<(u64, u64)>> {
    let mut map: BTreeMap<u32, Vec<(u64, u64)>> = BTreeMap::new();
    for iv in &loc.intervals {
        let from = u64::from(iv.from);
        let to_open = u64::from(iv.to) + 1;
        map.entry(iv.bio_key).or_default().push((from, to_open));
    }
    for list in map.values_mut() {
        list.sort_unstable();
    }
    map
}

/// Sorts and merges two locations (`Seq_loc_Add` with `fSort` and `fMerge_Overlapping` or
/// `fMerge_All`), reusing `range_set::merge_and_sort_ranges` (`x_MergeAndSort`).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:4108-4230,4333-4493,4546-4594,4640-4693,5060-5084
pub(crate) fn merge_sorted_locs(
    loc1: &AutoDefLoc,
    loc2: &AutoDefLoc,
    merge_all: bool,
) -> AutoDefLoc {
    #[derive(Clone, Default)]
    struct FuzzData {
        from: Option<LocFuzz>,
        to: Option<LocFuzz>,
        strand: i32,
    }

    let mut plus_map: BTreeMap<u32, Vec<(Range, FuzzData)>> = BTreeMap::new();
    let mut minus_map: BTreeMap<u32, Vec<(Range, FuzzData)>> = BTreeMap::new();
    let mut default_plus = STRAND_UNKNOWN;
    let mut default_minus = STRAND_UNKNOWN;

    for iv in loc1.intervals.iter().chain(loc2.intervals.iter()) {
        let item = (
            Range::new(iv.from, iv.to),
            FuzzData {
                from: iv.fuzz_from.clone(),
                to: iv.fuzz_to.clone(),
                strand: iv.strand,
            },
        );
        if is_reverse(iv.strand) {
            minus_map.entry(iv.bio_key).or_default().push(item);
            combine_default_strand(&mut default_minus, iv.strand);
        } else {
            plus_map.entry(iv.bio_key).or_default().push(item);
            combine_default_strand(&mut default_plus, iv.strand);
        }
    }

    if plus_map.is_empty() && minus_map.is_empty() {
        return AutoDefLoc::default();
    }

    let mut intervals = Vec::new();
    let mut embeddings = Vec::new();
    let mut emit =
        |map: BTreeMap<u32, Vec<(Range, FuzzData)>>, default_strand: i32, rev: bool| {
            for (bio_key, items) in map {
                let merged =
                    merge_and_sort_ranges(&items, rev, merge_all, |d1, old_rg, d2, rg2, kind| {
                        match kind {
                            RangeMergeKind::ContainedInFirst | RangeMergeKind::Overlapping => {
                                let new_from = old_rg.from.min(rg2.from);
                                let new_to = old_rg.to().max(rg2.to());
                                if old_rg.from != new_from {
                                    d1.from = d2.from.clone();
                                } else if old_rg.from == rg2.from {
                                    add_fuzz(&mut d1.from, d1.strand, &d2.from, d2.strand);
                                }
                                if old_rg.to() != new_to {
                                    d1.to = d2.to.clone();
                                } else if old_rg.to() == rg2.to() {
                                    add_fuzz(&mut d1.to, d1.strand, &d2.to, d2.strand);
                                }
                            }
                            RangeMergeKind::ContainedInSecond => {
                                *d1 = d2.clone();
                            }
                            RangeMergeKind::AbuttingTo => {
                                d1.to = d2.to.clone();
                            }
                            RangeMergeKind::AbuttingFrom => {
                                d1.from = d2.from.clone();
                            }
                        }
                    });
                for (rg, fuzz) in merged {
                    let from = rg.from;
                    let to = rg.to();
                    intervals.push(AutoDefInterval {
                        bio_key,
                        from,
                        to,
                        strand: default_strand,
                        fuzz_from: fuzz.from.clone(),
                        fuzz_to: fuzz.to.clone(),
                    });
                    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:4435-4491
                    if from == to && fuzz.from == fuzz.to {
                        embeddings.push(EmbeddingLoc::Pnt {
                            bio_key,
                            point: from,
                            strand: default_strand,
                            fuzz: fuzz.from,
                        });
                    } else {
                        embeddings.push(EmbeddingLoc::Int(EmbeddingInt {
                            bio_key,
                            from,
                            to,
                            strand: default_strand,
                            fuzz_from: fuzz.from,
                            fuzz_to: fuzz.to,
                        }));
                    }
                }
            }
        };
    emit(plus_map, default_plus, false);
    emit(minus_map, default_minus, true);

    let partial5 = intervals
        .first()
        .is_some_and(|iv| interval_is_partial_end(iv, false));
    let partial3 = intervals
        .last()
        .is_some_and(|iv| interval_is_partial_end(iv, true));

    AutoDefLoc {
        intervals,
        embeddings,
        partial5,
        partial3,
    }
}

fn interval_is_partial_end(iv: &AutoDefInterval, is_stop: bool) -> bool {
    if is_reverse(iv.strand) ^ is_stop {
        matches!(iv.fuzz_to, Some(LocFuzz::Lim(FUZZ_LIM_GT)))
    } else {
        matches!(iv.fuzz_from, Some(LocFuzz::Lim(FUZZ_LIM_LT)))
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:4108-4230
fn add_fuzz(
    dst: &mut Option<LocFuzz>,
    dst_strand: i32,
    other: &Option<LocFuzz>,
    other_strand: i32,
) {
    let Some(ofz) = other else {
        return;
    };
    let Some(fz) = dst else {
        *dst = Some(ofz.clone());
        return;
    };
    match (fz, ofz) {
        (LocFuzz::Lim(this_lim), LocFuzz::Lim(other_lim)) => {
            let this_rev = is_reverse(dst_strand);
            let other_rev = is_reverse(other_strand);
            let other_lt = *other_lim == FUZZ_LIM_LT
                || (!other_rev && *other_lim == FUZZ_LIM_TL)
                || (other_rev && *other_lim == FUZZ_LIM_TR);
            let other_gt = *other_lim == FUZZ_LIM_GT
                || (!other_rev && *other_lim == FUZZ_LIM_TR)
                || (other_rev && *other_lim == FUZZ_LIM_TL);
            let same = match *this_lim {
                FUZZ_LIM_LT => other_lt,
                FUZZ_LIM_GT => other_gt,
                FUZZ_LIM_TL => (!this_rev && other_lt) || (this_rev && other_gt),
                FUZZ_LIM_TR => (!this_rev && other_gt) || (this_rev && other_lt),
                l => *other_lim == l,
            };
            if !same {
                *this_lim = FUZZ_LIM_UNK;
            }
        }
        (LocFuzz::Alt(v1), LocFuzz::Alt(v2)) => {
            v1.extend_from_slice(v2);
        }
        (LocFuzz::Range { max: mx1, min: mn1 }, LocFuzz::Range { max: mx2, min: mn2 }) => {
            if *mn1 > *mn2 {
                *mn1 = *mn2;
            }
            if *mx1 < *mx2 {
                *mx1 = *mx2;
            }
        }
        (LocFuzz::Pm(a), LocFuzz::Pm(b)) => {
            if *a < *b {
                *a = *b;
            }
        }
        (LocFuzz::Pct(a), LocFuzz::Pct(b)) => {
            if *a < *b {
                *a = *b;
            }
        }
        _ => {
            *dst = Some(LocFuzz::Lim(FUZZ_LIM_UNK));
        }
    }
}

/// `ShareInterval`: true if any embedding `CSeq_loc` of `loc1` equals any embedding `CSeq_loc`
/// of `loc2` (`CSeq_loc_CI::GetEmbeddingSeq_loc` and `CSeq_loc::Equals`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:842-852
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:1455-1510
pub(crate) fn share_interval(loc1: &AutoDefLoc, loc2: &AutoDefLoc) -> bool {
    for a in &loc1.embeddings {
        for b in &loc2.embeddings {
            if a == b {
                return true;
            }
        }
    }
    false
}

/// `CAutoDefExonListClause::SeqLocIntersect`: intersects constituent intervals using strict
/// inequality on start and stop coordinates.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:1593-1623
pub(crate) fn seq_loc_intersect(loc1: &AutoDefLoc, loc2: &AutoDefLoc) -> AutoDefLoc {
    let mut acc = AutoDefLoc::default();
    let mut first = true;
    let first_bio = loc1.intervals.first().map_or(0, |iv| iv.bio_key);
    for r1 in &loc1.intervals {
        for r2 in &loc2.intervals {
            let start = r1.from.max(r2.from);
            let stop = r1.to.min(r2.to);
            if start < stop {
                let piece = AutoDefLoc::single(first_bio, start, stop, r1.strand);
                if first {
                    acc = piece;
                    first = false;
                } else {
                    acc = merge_sorted_locs(&acc, &piece, true);
                }
            }
        }
    }
    acc
}
