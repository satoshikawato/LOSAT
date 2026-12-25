//! NCBI's `CRange<TSeqPos>` and `CRangeCollection<TSeqPos>` (`SeqRange`, `RangeCollection`): the
//! parts that `GetUniqSeqCoverage` calls for the unique query coverage of the tabular formats
//! (`qcovus`), with their `TSeqPos` arithmetic.
//!
//! NCBI reference (598d8ae6): c++/include/util/range_coll.hpp:321-376

use crate::utils::lower_bound::lower_bound_by;

/// A position of a [`SeqRange`]: `TSeqPos` (`u32`, wrapping as NCBI's) for the query, `u64` for
/// the subject, whose positions reach past 2^32 (line RG-D2 item ls, Owner Q-D2T-LONGSEQ=A,
/// 2026-11-30); a subject range is never empty or wrapped (its HSP's letters), so below 2^32 both
/// widths give the same ranges.
pub(crate) trait RangePos: Copy + Ord + Default {
    const ONE: Self;
    fn wrapping_add(self, other: Self) -> Self;
    fn wrapping_sub(self, other: Self) -> Self;
    fn saturating_sub(self, other: Self) -> Self;
}

macro_rules! range_pos {
    ($($t:ty),*) => {$(
        impl RangePos for $t {
            const ONE: Self = 1;
            #[inline(always)]
            fn wrapping_add(self, other: Self) -> Self {
                <$t>::wrapping_add(self, other)
            }
            #[inline(always)]
            fn wrapping_sub(self, other: Self) -> Self {
                <$t>::wrapping_sub(self, other)
            }
            #[inline(always)]
            fn saturating_sub(self, other: Self) -> Self {
                <$t>::saturating_sub(self, other)
            }
        }
    )*};
}
range_pos!(u32, u64);

/// NCBI's `CRange<TSeqPos>`: `from` and `to_open` as `TSeqPos` (unsigned 32-bit, wrapping), or
/// as `u64` for a subject's range ([`RangePos`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct SeqRange<P = u32> {
    pub(crate) from: P,
    pub(crate) to_open: P,
}

impl<P: RangePos> SeqRange<P> {
    /// `CRange` from `from` to `to` (`Set` calls `SetFrom` with `from` and `SetTo` with `to`,
    /// which is `SetToOpen` with `to` plus 1).
    pub(crate) fn new(from: P, to: P) -> Self {
        SeqRange {
            from,
            to_open: to.wrapping_add(P::ONE),
        }
    }

    pub(crate) fn to(self) -> P {
        self.to_open.wrapping_sub(P::ONE)
    }

    pub(crate) fn is_empty(self) -> bool {
        self.to_open <= self.from
    }

    fn length(self) -> P {
        self.to_open.saturating_sub(self.from)
    }

    /// `CombineWith`.
    pub(crate) fn combine_with(&mut self, r: Self) {
        if !r.is_empty() {
            if !self.is_empty() {
                self.from = self.from.min(r.from);
                self.to_open = self.to_open.max(r.to_open);
            } else {
                *self = r;
            }
        }
    }

    /// `s_FixMinusStrandRange`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4829-4836
    pub(crate) fn fix_minus_strand(self) -> Self {
        if self.from > self.to() {
            SeqRange::new(self.to(), self.from)
        } else {
            self
        }
    }
}

/// NCBI's `CRangeCollection<TSeqPos>`: sorted ranges that do not overlap or touch (the parts of
/// `x_CombineWith`, `x_Subtract` and `GetCoveredLength` that `GetUniqSeqCoverage` calls, with
/// their `TSeqPos` arithmetic).
#[derive(Clone, Debug, Default)]
pub(crate) struct RangeCollection<P = u32>(pub(crate) Vec<SeqRange<P>>);

impl<P: RangePos> RangeCollection<P> {
    /// `lower_bound(begin, end, pos, p)` of `x_CombineWith` and `x_Subtract` (cited below) from
    /// position `start`: the first position of `start..len` whose range is not less than `pos` by
    /// `p` (less: `to_open <= pos`), or `len` when there is none.
    ///
    /// NCBI reference (598d8ae6): c++/include/util/range_coll.hpp:44-51
    /// The ranges are not always in the order of `to_open`: a query gap at the first or last subject
    /// letter of a part gives a query range whose `TSeqPos` arithmetic wrapped (`uniq_seq_coverage`).
    /// The position found then depends on which ranges are compared, so they are compared in the
    /// order NCBI's `lower_bound` compares them (`utils::lower_bound`).
    fn lower_bound(&self, start: usize, pos: P) -> usize {
        lower_bound_by(start, self.0.len(), |i| self.0[i].to_open <= pos)
    }

    /// `x_CombineWith` of a `TRange`.
    ///
    /// NCBI reference (598d8ae6): c++/include/util/range_coll.hpp:321-346
    pub(crate) fn combine_with(&mut self, r: SeqRange<P>) {
        let mut pos_from = r.from;
        let pos_to_open = r.to_open;
        if pos_from == P::default() {
            pos_from = P::ONE;
        }
        let begin = self.lower_bound(0, pos_from.wrapping_sub(P::ONE));
        if begin < self.0.len() && self.0[begin].from <= pos_to_open {
            let mut end = self.lower_bound(begin, pos_to_open);
            self.0[begin].combine_with(r);
            if end < self.0.len() && self.0[end].from <= pos_to_open {
                self.0[begin].to_open = self.0[end].to_open;
                end += 1;
            }
            self.0.drain(begin + 1..end);
        } else {
            self.0.insert(begin, r);
        }
    }

    /// `x_Subtract` of a `TRange`.
    ///
    /// NCBI reference (598d8ae6): c++/include/util/range_coll.hpp:348-376
    pub(crate) fn subtract(&mut self, r: SeqRange<P>) {
        let pos_from = r.from;
        let pos_to_open = r.to_open;
        let mut begin = self.lower_bound(0, pos_from);
        if begin == self.0.len() {
            return;
        }
        if self.0[begin].from < pos_from && self.0[begin].to_open > pos_to_open {
            let range = self.0[begin];
            self.0.insert(begin, range);
            self.0[begin].to_open = pos_from;
            self.0[begin + 1].from = pos_to_open;
        } else {
            if self.0[begin].from < pos_from {
                self.0[begin].to_open = pos_from;
                begin += 1;
            }
            let end = self.lower_bound(begin, pos_to_open);
            if end < self.0.len() && self.0[end].from < pos_to_open {
                self.0[end].from = pos_to_open;
            }
            self.0.drain(begin..end);
        }
    }
}

impl RangeCollection<u32> {
    /// `GetCoveredLength`: the sum of the lengths, in `TSeqPos`.
    pub(crate) fn covered_length(&self) -> u32 {
        self.0
            .iter()
            .fold(0u32, |total, range| total.wrapping_add(range.length()))
    }
}

#[cfg(test)]
#[path = "range_coll_tests.rs"]
mod tests;
