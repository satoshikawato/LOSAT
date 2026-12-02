//! Compact `CSeq_loc` representation and location operations for `CAutoDef`.
//!
//! NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:985-1238,2107-2114
//! NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:3222-3343,5037-5084
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:842-852,1593-1623
//! NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause.cpp:1079-1135

use std::collections::BTreeMap;

/// `ENa_strand` constants.
pub(crate) const STRAND_UNKNOWN: i32 = 0;
pub(crate) const STRAND_PLUS: i32 = 1;
pub(crate) const STRAND_MINUS: i32 = 2;
pub(crate) const STRAND_OTHER: i32 = 255;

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
}

/// Compact `CSeq_loc` model holding intervals, partialness flags, and strand summary.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct AutoDefLoc {
    pub(crate) intervals: Vec<AutoDefInterval>,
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
            }],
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
        if first.strand == STRAND_MINUS {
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
        if last.strand == STRAND_MINUS {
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
        self.partial5 = p5;
        self.partial3 = p3;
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

/// Sorts and merges two locations (`Seq_loc_Add` with overlapping or touching merge).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:5060-5084
pub(crate) fn merge_sorted_locs(
    loc1: &AutoDefLoc,
    loc2: &AutoDefLoc,
    merge_all: bool,
) -> AutoDefLoc {
    let mut all: Vec<AutoDefInterval> =
        Vec::with_capacity(loc1.intervals.len() + loc2.intervals.len());
    all.extend(loc1.intervals.iter().cloned());
    all.extend(loc2.intervals.iter().cloned());
    if all.is_empty() {
        return AutoDefLoc::default();
    }
    let reverse = all.iter().all(|iv| iv.strand == STRAND_MINUS);
    all.sort_by(|a, b| {
        a.bio_key
            .cmp(&b.bio_key)
            .then_with(|| a.from.cmp(&b.from))
            .then_with(|| a.to.cmp(&b.to))
    });
    let mut merged: Vec<AutoDefInterval> = Vec::with_capacity(all.len());
    for iv in all {
        if let Some(last) = merged.last_mut() {
            if last.bio_key == iv.bio_key && last.strand == iv.strand {
                let touching = if merge_all {
                    u64::from(iv.from) <= u64::from(last.to) + 1
                } else {
                    iv.from <= last.to
                };
                if touching {
                    if iv.to > last.to {
                        last.to = iv.to;
                    }
                    continue;
                }
            }
        }
        merged.push(iv);
    }
    if reverse {
        merged.reverse();
    }
    AutoDefLoc {
        intervals: merged,
        partial5: false,
        partial3: false,
    }
}

/// `ShareInterval`: true if any constituent interval matches identically.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/autodef_feature_clause_base.cpp:842-852
pub(crate) fn share_interval(loc1: &AutoDefLoc, loc2: &AutoDefLoc) -> bool {
    for a in &loc1.intervals {
        for b in &loc2.intervals {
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
