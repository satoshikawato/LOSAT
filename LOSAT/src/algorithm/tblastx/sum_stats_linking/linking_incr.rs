//! The per-group kernel of TBLASTX even-gap HSP linking: `linking.rs` runs it
//! for every group (`LOSAT_LINKING_LEGACY` and the linking traces run the
//! literal port `link_hsp_group_ncbi` instead; both return the same result).
//! It ports s_BlastEvenGapLinkHSPs for one group - the same rounds, "current
//! max" selection, add-back, E-values and removal as the literal port - with
//! two differences: the predecessor searches use index structures (a grid at
//! index 0, a prefix-maximum Fenwick tree at index 1) instead of NCBI's scans,
//! and a recompute pass after the first computes again only the HSPs whose
//! values can have changed since the previous pass.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:414-419,584-589
//! The rounds of s_BlastEvenGapLinkHSPs for one group (one query frame and one subject frame
//! sign), with the same control flow as link_hsp_group_ncbi.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:603-652
//! A round after the first starts from the maxima of the previous round. The kernel keeps
//! `first_pass`, `path_changed` and `use_current_max` and tests them in the same way; a removed
//! HSP (NCBI: `linked_to == -1000`) is one that is not alive.
//!
//! # What a search returns
//!
//! NCBI scans the remaining HSPs before H in list order, nearest first, and
//! keeps a candidate when `sum` exceeds `H_hsp_sum` (link_hsps.c:738; at index 1 the
//! `b0` test of line 838 and the keep of lines 852-860). The result is the
//! candidate with the largest sum and, among equal sums, the one nearest to
//! H: the largest post-sort list index. A key (`LinkKey`: the value, then the
//! list index) orders candidates exactly that way, so every search here is
//! "largest key".
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:702-745
//! The small-gap predecessor scan: for each H it walks the earlier HSPs from the nearest one
//! down, keeps those inside the window, and takes one with a strictly larger sum, starting from
//! 0 (so the nearest of equal sums wins). The grid search ("Index 0" below) returns the same
//! HSP.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:781-795
//! At index 1 NCBI keeps the choice of the previous pass without a scan when it selected
//! nothing or when the HSP it selected kept its own choice (`changed == 0`, so its values did not
//! change). Both are the cases 1 and 2 of "Which HSPs a later pass visits" below, so the kept HSP
//! is the largest key as well.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:812-816,838-860
//! The large-gap predecessor scan. It starts from `sum - 1` of the previous choice when that HSP
//! remains (lines 812-816), else from 0, and takes the last entry of the downward scan that passes
//! all three tests. `next_larger` jumps to the nearest earlier entry with a larger sum, so it only
//! skips entries that fail `b0` as well. The previous choice precedes H, so its sum is already
//! the one of this pass, and it is itself a candidate above `sum - 1`: the start value only
//! lowers the threshold below a candidate that is present and does not change the selected HSP.
//! The scan therefore returns the largest key among the candidates with a positive sum, and every
//! candidate at index 1 has a positive sum ("Index 1" below).
//!
//! # What a pass computes
//!
//! A recompute pass gives every remaining HSP H, for each ordering method,
//! the sum `score(H) - cutoff + max(0, largest candidate sum)`, its number of
//! HSPs and xsum, and the link to the candidate with the largest (sum, list
//! index) ("What a search returns"; NCBI's index-1 reuse, start value and
//! `next_larger` select the same HSP). The sums are added in i64 ("Sums"
//! below), so these are the exact chain maxima over the remaining HSPs.
//!
//! # Which HSPs a later pass visits
//!
//! Between two passes HSPs are only removed, and the tests that make an
//! earlier HSP a candidate of H (coordinates, window) do not change, so the
//! candidates of H in pass r are a subset of those in pass r-1. Write S_r(j)
//! for the sum of HSP j in pass r: `score(j) - cutoff + max(0, largest S_r(k)
//! over the candidates k of j)` when `score(j) > cutoff`, else `score(j) -
//! cutoff`. A candidate precedes j in the list, so by induction in list order
//! S_r(j) <= S_{r-1}(j): a maximum over fewer and not larger values (the sums
//! are exact, "Sums" below). The add-back of line 907 does not enter: every
//! pass stores the pass value of every remaining HSP before an HSP after it
//! reads it (link_hsps.c:755-758), and the add-back is read only by the
//! "current max" scan of lines 610-623 ("NCBI's other state" below). Let P be
//! the HSP that H selected in the previous pass.
//!
//! 1. P remains and its sum did not change: every other candidate has a sum
//!    at most its previous one, which was at most P's, with a smaller list
//!    index on a tie, so H selects P again. H's values change only if P's
//!    number of HSPs, xsum or link changed.
//! 2. H selected nothing: no candidate had a positive sum, and none has now.
//!
//! So a pass computes again only the HSPs whose selected HSP was removed since
//! the previous pass and, recursively, those whose selected HSP changed in
//! this pass, each method on its own (the two methods do not read each
//! other's values). A selected HSP precedes H in the list, so visiting these
//! HSPs in list order reads final values; in case 1 H keeps P without a
//! search. Every other remaining HSP keeps its values and its link.
//!
//! # NCBI's other state
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:685,764-766,964-970
//! A pass sets `linked_to` of every remaining HSP to the number of links of
//! the remaining HSPs into it; removals do not change it until the next pass.
//! `indeg` keeps that number: a pass takes out the links of the HSPs removed
//! since the previous pass and moves the links that change. NCBI's `changed`
//! flags only decide its index-1 reuse, which selects the same HSPs (above).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:901-937
//! The add-back changes a stored sum until the next pass computes it again,
//! and the stored sums are read only by the "current max" scan. Here the
//! stored sums are the leaves of the key tree; `sum` holds the pass values,
//! which the searches read, and a pass writes the pass value back into the
//! leaf of every HSP that received an add-back.
//!
//! # Index 0 (small gaps, link_hsps.c:691-768)
//!
//! The candidates of H are the remaining HSPs before H whose trimmed start
//! lies in (qe, qe+W] x (se, se+W] and whose sum is positive (an HSP with
//! `score <= cutoff[0]` has a sum of at most 0 and is never one). They are
//! found in a uniform grid of W x W cells over the trimmed starts of the HSPs
//! with `score > cutoff[0]`; each cell lists its HSPs by increasing list
//! index, and the walk of a cell stops at H. NCBI's early `break` (lines
//! 733-734) only skips HSPs whose `q_off_t` is not above `H_q_et_gap` (the list is
//! sorted by decreasing query offset, and the trimmed start differs from the
//! offset by at most `trim_size`) and has no counterpart.
//!
//! # Index 1 (large gaps, link_hsps.c:771-896)
//!
//! The candidates of H are the remaining HSPs before H with qo > qe(H) and
//! so > se(H). Every pass sweeps the remaining HSPs with score > `cutoff[1]` by
//! decreasing `q_end_trim`: every candidate of H has qe >= qo > qe(H), so it
//! has its value of this pass before H is visited, as in NCBI's list-order
//! loop. "qo > qe(H)" is then a prefix of the HSPs by decreasing qo, which the
//! sweep inserts into a prefix-maximum Fenwick tree over the ranks of so, and
//! the tree answers "so > se(H)". The sweep computes again only the HSPs that
//! need it ("Which HSPs a later pass visits"); a selected HSP has a larger
//! `q_end_trim` than the HSPs that select it, so it is final when they are
//! visited. (The removal of a chain changes the values of a large share of
//! the HSPs downstream of it at index 1, so a search per HSP in a dynamic 2-d
//! structure costs more than the sweep.)
//!
//! The tree also holds HSPs after H in list order. One of those can pass the
//! coordinate test only if H spans at most 4 residues: the list is sorted by
//! decreasing query offset, so qo(j) is at most q_off(H) - 1 + 5, and qe(H)
//! is at least q_off(H) + 4 from 5 residues on. Such an H can arise from
//! two-hit extension alone (an extension that ends after 4 residues, and NCBI
//! 2.17.0 prints rows of length 4), and also when
//! `Blast_HSPReevaluateWithAmbiguitiesUngapped` trims an HSP. When the tree
//! answers with an HSP after H, the search falls back to NCBI's scan over the
//! remaining HSPs before H. The result does not depend on the length
//! condition: the fallback runs whenever the tree returns an HSP after H.
//!
//! The tree returns the largest candidate whatever its sum, NCBI the largest
//! one above its start value: 0, or `sum - 1` of the previous choice. They
//! agree because every candidate in the tree has a positive sum (an HSP with
//! score > `cutoff[1]` has a sum of at least score - `cutoff[1]` > 0, the sums
//! being exact), and the previous choice, when it remains, is itself a
//! candidate above `sum - 1` ("What a search returns").
//!
//! # Sums
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:753,868
//! NCBI adds the chain sums in Int4 without a range check; beyond Int4 the C
//! addition is undefined behaviour (in practice it wraps, and a large chain
//! can lose to a small one). This kernel adds them in i64 and does not
//! reproduce the wrap (Owner decision 2026-10-10). Within Int4 the two agree;
//! the largest pass value of the 16 tblastx comparison rows is 0.04% of
//! INT4_MAX.
//!
//! The trees keep a value and a list index in one key (`LinkKey`): a u64 with
//! the value in 40 bits and the list index + 1 in 24 when the group has fewer
//! than 2^24 - 1 HSPs and every pass value is below 2^39 - 1 (`pass_bound`),
//! else a u128 with 64 bits each. Both run the same kernel, for any group
//! below NCBI's Int4 count of HSPs. Pass values and the values of HSPs without
//! a link (`score - cutoff`, above -2^32) fit the key. A value after the
//! add-back is clamped to the range of the key, which does not change what the
//! kernel selects:
//!
//! - Only `best[index]` receives an add-back, and between two passes no other
//!   value grows. A value reaches the top only while its HSP is the maximum;
//!   it then stays above every other value until the HSP is removed or the
//!   next pass writes its pass value back, so no two values are at the top.
//! - A value at the bottom is below `-cutoff[index]`, the start value of the
//!   "current max" scan, so its HSP is not selected again before the next
//!   pass.
//! - The predecessor searches read the pass values (`sum`), not these values.
//!
//! # Checking
//!
//! `LOSAT_LINK_FAST_VERIFY=1` compares, after every pass, the values, links
//! and `indeg` of every remaining HSP with a pass computed from scratch by
//! NCBI's scans. `LOSAT_LINK_FAST_SHADOW=1` (in `linking.rs`) also runs the
//! literal NCBI port on every group and compares the complete result.
//! `LOSAT_LINK_STATS=1` prints the counters of every group (`IncrStats`), and
//! `LOSAT_LINK_WIDE_KEYS=1` links every group with the u128 key.

use std::cell::Cell;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::sync::OnceLock;

use crate::algorithm::tblastx::chaining::UngappedHit;
use crate::algorithm::tblastx::lookup::QueryContext;
use crate::stats::sum_statistics::{
    defaults::{GAP_SIZE, OVERLAP_SIZE},
    gap_decay_divisor, ncbi_large_gap_sum_e, small_gap_sum_e,
};

use super::params::LinkHspCutoffs;
use crate::utils::stop::Stop;
use crate::utils::x_block::{x_words, XBlock, XRoom};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:465-467
// The same expressions over the default gap_size and overlap_size of HSP linking.
const WINDOW_SIZE: i32 = GAP_SIZE + OVERLAP_SIZE + 1;
const TRIM_SIZE: i32 = (OVERLAP_SIZE + 1) / 2;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:701
// NULL of a link (and the end of a list) as a list index.
const NONE: u32 = u32::MAX;

// No NCBI counterpart: LOSAT_LINK_STATS only prints counters; it does not change any value NCBI computes.
fn stats_enabled() -> bool {
    static FLAG: OnceLock<bool> = OnceLock::new();
    *FLAG.get_or_init(|| std::env::var_os("LOSAT_LINK_STATS").is_some())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:604-623
// This tree replaces the linear loop over all remaining HSPs that finds the current maxima of
// sum[0] and sum[1] at the start of a later round. `root()` returns the same HSPs as `best[0]`
// and `best[1]` of the C loop (largest sum, ties to the later HSP in the list; `best_of_root`).
/// Flat maximum tree over the stable post-sort list indices, one channel per
/// ordering method, with keys (`LinkKey`) and an update that stops at the
/// first unchanged parent. `K::default()` is "no entry".
/// A tree of `n` leaves is `2 n` nodes: the leaves at `n..2 n`, the parent of `i` at `i / 2`, so
/// every leaf is below node 1 for any `n >= 1`.
struct MaxTree<'b, K> {
    cap: usize,
    nodes: &'b mut [[K; 2]],
}

impl<'b, K: Copy + Ord + Default> MaxTree<'b, K> {
    /// The words of the group's block that the tree of `n` leaves takes.
    const fn words(n: usize) -> usize {
        x_words::<[K; 2]>(2 * n)
    }

    fn new(n: usize, room: &mut XRoom<'b>) -> Self {
        Self {
            cap: n,
            nodes: room.array(2 * n, |_| [K::default(); 2]),
        }
    }

    #[inline]
    fn leaf(&self, i: usize) -> [K; 2] {
        self.nodes[self.cap + i]
    }

    #[inline]
    fn set(&mut self, i: usize, v: [K; 2]) {
        let nodes = &mut *self.nodes;
        let leaf = self.cap + i;
        nodes[leaf] = v;
        // `m` is the value of node `pos`, so a parent is the maximum of `m` and of the other child,
        // `pos ^ 1`.
        // On wasm32 (LOSAT Web) each channel walks up on its own, which leaves the same tree (a
        // parent whose channel does not change leaves its ancestors' channel unchanged). Walking
        // both channels at once, LLVM made the two maxima of `u64` keys one 64x2 vector, which needs
        // an unsigned compare that WebAssembly lacks; V8 ran it as lane extracts, scalar compares
        // and lane inserts.
        #[cfg(target_arch = "wasm32")]
        for c in 0..2 {
            let mut pos = leaf;
            let mut m = v[c];
            while pos > 1 {
                m = m.max(nodes[pos ^ 1][c]);
                pos >>= 1;
                if nodes[pos][c] == m {
                    break;
                }
                nodes[pos][c] = m;
            }
        }
        #[cfg(not(target_arch = "wasm32"))]
        {
            let mut pos = leaf;
            let mut m = v;
            while pos > 1 {
                let other = nodes[pos ^ 1];
                m = [m[0].max(other[0]), m[1].max(other[1])];
                pos >>= 1;
                if nodes[pos] == m {
                    break;
                }
                nodes[pos] = m;
            }
        }
    }

    #[inline]
    fn root(&self) -> [K; 2] {
        self.nodes[1]
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:610-623
// NCBI keeps `best[index]` as the last HSP in list order with the largest sum (`>=`). A key
// (value, index + 1) has the same order: larger value first, then larger list index.
/// A tree key: a value and a list index packed so that the integer order is
/// larger value first, then larger index. `Default` (0) is "no entry". A key
/// holds values in `MIN_VALUE..=MAX_VALUE` (module documentation, "Sums").
pub(super) trait LinkKey: Copy + Ord + Default {
    const MIN_VALUE: i64;
    const MAX_VALUE: i64;
    fn new(value: i64, idx: usize) -> Self;
    fn idx(self) -> usize;
    fn value(self) -> i64;
}

/// A 40-bit value (offset by 2^39) and a 24-bit list index + 1.
impl LinkKey for u64 {
    const MIN_VALUE: i64 = -(1 << 39);
    const MAX_VALUE: i64 = (1 << 39) - 1;

    #[inline(always)]
    fn new(value: i64, idx: usize) -> u64 {
        (((value - Self::MIN_VALUE) as u64) << 24) | ((idx as u64) + 1)
    }

    #[inline(always)]
    fn idx(self) -> usize {
        ((self & 0xff_ffff) - 1) as usize
    }

    #[inline(always)]
    fn value(self) -> i64 {
        (self >> 24) as i64 + Self::MIN_VALUE
    }
}

/// A 64-bit value (sign bit flipped) and a 64-bit list index + 1.
impl LinkKey for u128 {
    const MIN_VALUE: i64 = i64::MIN;
    const MAX_VALUE: i64 = i64::MAX;

    #[inline(always)]
    fn new(value: i64, idx: usize) -> u128 {
        ((((value as u64) ^ (1 << 63)) as u128) << 64) | ((idx as u128) + 1)
    }

    #[inline(always)]
    fn idx(self) -> usize {
        ((self as u64) - 1) as usize
    }

    #[inline(always)]
    fn value(self) -> i64 {
        (((self >> 64) as u64) ^ (1 << 63)) as i64
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:753,868
// No NCBI counterpart for the bound: it only chooses the key of this kernel (module documentation,
// "Sums").
/// A bound of every pass value: a chain sum adds `score - cutoff > 0` over
/// distinct HSPs, so it is at most the sum of the positive `score - cutoff`
/// (for the method with the larger sum).
pub(super) fn pass_bound(group_hits: &[UngappedHit], cutoffs: &LinkHspCutoffs) -> i64 {
    [cutoffs.cutoff_small_gap, cutoffs.cutoff_big_gap]
        .iter()
        .map(|&c| {
            group_hits
                .iter()
                .map(|hit| (i64::from(hit.raw_score) - i64::from(c)).max(0))
                .sum::<i64>()
        })
        .max()
        .unwrap_or(0)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:607-623,692,772
// NCBI starts both maxima at -cutoff[index], so best[index] stays NULL when every sum is below it.
// The root of the key tree is the largest (value, index); it is best[index] when its value reaches
// the start value.
/// `best[0]` and `best[1]` from the root of the key tree (`None` when the
/// largest value is below `-cutoff[index]`).
#[inline]
fn best_of_root<K: LinkKey>(
    root: [K; 2],
    c: [i32; 2],
    ignore_small_gaps: bool,
) -> [Option<usize>; 2] {
    let mut best = [None, None];
    for m in usize::from(ignore_small_gaps)..2 {
        if root[m] != K::default() && root[m].value() >= -i64::from(c[m]) {
            best[m] = Some(root[m].idx());
        }
    }
    best
}

// No NCBI counterpart: options of the check (verify) and of the key (wide_keys).
/// How the kernel runs. `from_env` is what a search uses.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct IncrOptions {
    /// Compare every pass with a pass computed from scratch.
    pub verify: bool,
    /// Use the u128 key whatever the group (`LOSAT_LINK_WIDE_KEYS=1`, to
    /// measure its cost; the result is the same).
    pub wide_keys: bool,
}

impl IncrOptions {
    pub(super) fn from_env() -> Self {
        static OPTIONS: OnceLock<IncrOptions> = OnceLock::new();
        *OPTIONS.get_or_init(|| IncrOptions {
            verify: std::env::var_os("LOSAT_LINK_FAST_VERIFY").is_some(),
            wide_keys: crate::utils::xdiag::var_os("LOSAT_LINK_WIDE_KEYS").is_some(),
        })
    }
}

// No NCBI counterpart: counters of what the kernel did; they do not change any value NCBI computes.
/// What one call did. Tests assert on it; `LOSAT_LINK_STATS=1` prints it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct IncrStats {
    pub rounds: u64,
    pub passes: u64,
    /// HSPs removed before a later pass (their links are taken out then).
    pub removed: u64,
    /// Index 0 / index 1: HSPs computed again, of which kept their selected
    /// HSP without a search, and searched.
    pub visited0: u64,
    pub kept0: u64,
    pub searched0: u64,
    pub visited1: u64,
    pub kept1: u64,
    pub searched1: u64,
    /// Searches that selected the previous choice again.
    pub same0: u64,
    pub same1: u64,
    /// HSPs read by the index-1 sweeps of the passes after the first.
    pub swept: u64,
    /// Sweep searches answered by NCBI's scan (the tree returned a later HSP).
    pub fallbacks: u64,
    pub verified_passes: u64,
    /// Groups linked with the u128 key, and add-backs clamped to the range of
    /// the key (module documentation, "Sums").
    pub wide_groups: u64,
    pub clamped: u64,
    /// Largest number of HSPs of a pass value (exact, before NCBI's Int2).
    pub max_num: i64,
    pub max_pass_sum: i64,
}

impl IncrStats {
    #[cfg(test)]
    pub(super) fn add(&mut self, o: &IncrStats) {
        self.rounds += o.rounds;
        self.passes += o.passes;
        self.removed += o.removed;
        self.visited0 += o.visited0;
        self.kept0 += o.kept0;
        self.searched0 += o.searched0;
        self.visited1 += o.visited1;
        self.kept1 += o.kept1;
        self.searched1 += o.searched1;
        self.same0 += o.same0;
        self.same1 += o.same1;
        self.swept += o.swept;
        self.fallbacks += o.fallbacks;
        self.verified_passes += o.verified_passes;
        self.wide_groups += o.wide_groups;
        self.clamped += o.clamped;
        self.max_num = self.max_num.max(o.max_num);
        self.max_pass_sum = self.max_pass_sum.max(o.max_pass_sum);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:702-745
// No counterpart: finds the HSPs of a cell for the grid walk of the index-0 scan.
/// The grid of the index-0 scan (module documentation, "Index 0"): its cells in increasing order
/// of their keys, and a hash table of their numbers. All of it lies in the group's block.
struct Grid<'b> {
    /// The cells' keys.
    keys: &'b [u64],
    /// Per cell, where its HSPs start in `items`; one entry more, their end.
    starts: &'b [u32],
    /// The HSPs of the cells, one cell after the other, each by increasing list index.
    items: &'b [u32],
    /// The number of a cell in the first free slot from its hash on; `NONE` in the others.
    slots: &'b [u32],
}

impl<'b> Grid<'b> {
    /// The slots of a table of `cells` cells: a power of two, and at least one slot stays free.
    const fn slots(cells: usize) -> usize {
        (2 * cells + 1).next_power_of_two()
    }

    /// The grid of the first `cells` of `keys` and `starts`.
    fn new(
        keys: &'b [u64],
        starts: &'b [u32],
        items: &'b [u32],
        cells: usize,
        room: &mut XRoom<'b>,
    ) -> Self {
        let keys = &keys[..cells];
        let slots = room.array(Self::slots(cells), |_| NONE);
        for (number, &key) in keys.iter().enumerate() {
            let mut slot = Self::first_slot(key, slots.len());
            while slots[slot] != NONE {
                slot = (slot + 1) & (slots.len() - 1);
            }
            slots[slot] = number as u32;
        }
        Self {
            keys,
            starts: &starts[..=cells],
            items,
            slots,
        }
    }

    /// Where the search for `key` starts: the upper half of a product with an odd constant (2^64
    /// over the golden ratio), on which every bit of the subject's half of the key and the low
    /// bits of the query's act.
    #[inline]
    fn first_slot(key: u64, slots: usize) -> usize {
        (key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 32) as usize & (slots - 1)
    }

    /// The HSPs of the cell `key`, none for a cell without one.
    #[inline]
    fn cell(&self, key: u64) -> &'b [u32] {
        let mut slot = Self::first_slot(key, self.slots.len());
        loop {
            let number = self.slots[slot];
            if number == NONE {
                return &[];
            }
            let number = number as usize;
            if self.keys[number] == key {
                return &self.items[self.starts[number] as usize..self.starts[number + 1] as usize];
            }
            slot = (slot + 1) & (self.slots.len() - 1);
        }
    }
}

// No NCBI counterpart: reverse links. NCBI keeps only the forward link of each HSP; these lists
// find the HSPs that selected a given HSP.
/// For one ordering method, the HSPs whose link is a given HSP, as
/// intrusive doubly linked lists.
struct Children<'b> {
    first: &'b mut [u32],
    next: &'b mut [u32],
    prev: &'b mut [u32],
}

impl<'b> Children<'b> {
    fn new(n: usize, room: &mut XRoom<'b>) -> Self {
        Self {
            first: room.array(n, |_| NONE),
            next: room.array(n, |_| NONE),
            prev: room.array(n, |_| NONE),
        }
    }

    #[inline]
    fn insert(&mut self, parent: usize, child: usize) {
        let head = self.first[parent];
        self.next[child] = head;
        self.prev[child] = NONE;
        if head != NONE {
            self.prev[head as usize] = child as u32;
        }
        self.first[parent] = child as u32;
    }

    #[inline]
    fn remove(&mut self, parent: usize, child: usize) {
        let p = self.prev[child];
        let x = self.next[child];
        if p != NONE {
            self.next[p as usize] = x;
        } else {
            self.first[parent] = x;
        }
        if x != NONE {
            self.prev[x as usize] = p;
        }
        self.next[child] = NONE;
        self.prev[child] = NONE;
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:414-419,589
// link_hsp_group_incr only wraps link_hsp_group_incr_slice on its Vec and returns the Vec: the
// kernel writes fields of the group's records in place and keeps their order and number.
/// The kernel `linking.rs` runs for every group, unless `LOSAT_LINKING_LEGACY`
/// or a linking trace selects the literal port.
#[allow(clippy::too_many_arguments)]
pub(super) fn link_hsp_group_incr(
    mut group_hits: Vec<UngappedHit>,
    cutoffs: &LinkHspCutoffs,
    gap_decay_rate: f64,
    subject_len_nucl: i64,
    query_contexts: &[QueryContext],
    length_adj_per_context: &[i64],
    eff_searchsp_per_context: &[i64],
    log_k_by_ctx: &[f64],
    stop: Stop<'_>,
) -> Vec<UngappedHit> {
    link_hsp_group_incr_slice(
        &mut group_hits,
        cutoffs,
        gap_decay_rate,
        subject_len_nucl,
        query_contexts,
        length_adj_per_context,
        eff_searchsp_per_context,
        log_k_by_ctx,
        stop,
    );
    group_hits
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:553-558
// NCBI links each group as a sublist of the one sorted array. The kernel on the group's records
// wherever they lie (a Vec of its own, or a sub-slice of the linking call's list,
// tblastx/x_link_slices.rs): it wraps link_hsp_group_incr_with_slice, adds
// the LOSAT_LINK_STATS line and changes no value of the result.
/// `link_hsp_group_incr` on the group's records in place.
#[allow(clippy::too_many_arguments)]
pub(super) fn link_hsp_group_incr_slice(
    group_hits: &mut [UngappedHit],
    cutoffs: &LinkHspCutoffs,
    gap_decay_rate: f64,
    subject_len_nucl: i64,
    query_contexts: &[QueryContext],
    length_adj_per_context: &[i64],
    eff_searchsp_per_context: &[i64],
    log_k_by_ctx: &[f64],
    stop: Stop<'_>,
) {
    let n = group_hits.len();
    let stats_on = stats_enabled() && n > 0;
    let bound = if stats_on {
        pass_bound(group_hits, cutoffs)
    } else {
        0
    };
    let started = stats_on.then(std::time::Instant::now);
    let stats = link_hsp_group_incr_with_slice(
        group_hits,
        cutoffs,
        gap_decay_rate,
        subject_len_nucl,
        query_contexts,
        length_adj_per_context,
        eff_searchsp_per_context,
        log_k_by_ctx,
        IncrOptions::from_env(),
        stop,
    );
    if let Some(started) = started {
        crate::report::ostream::diag_line!(
            "[LINK_INCR_STATS] n={} us={} bound={} max_pass_sum={} max_num={} rounds={} passes={} removed={} visited0={} kept0={} searched0={} visited1={} kept1={} searched1={} same0={} same1={} swept={} fallbacks={} verified_passes={} wide={} clamped={}",
            n,
            started.elapsed().as_micros(),
            bound,
            stats.max_pass_sum,
            stats.max_num,
            stats.rounds,
            stats.passes,
            stats.removed,
            stats.visited0,
            stats.kept0,
            stats.searched0,
            stats.visited1,
            stats.kept1,
            stats.searched1,
            stats.same0,
            stats.same1,
            stats.swept,
            stats.fallbacks,
            stats.verified_passes,
            stats.wide_groups,
            stats.clamped
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:702-745
// Check only: one pass computed from scratch with NCBI's scans (nearest first, strictly larger
// sum, start value 0), for the remaining HSPs in list order, and the number of links into each.
/// `LOSAT_LINK_FAST_VERIFY`: (sum, num, xsum bits, link) of both methods and
/// the number of links into every HSP, for the remaining HSPs, by NCBI's
/// scans.
#[allow(clippy::too_many_arguments)]
#[allow(clippy::type_complexity)]
fn verify_pass(
    alive: &[bool],
    score: &[i32],
    qo: &[i32],
    so: &[i32],
    qe: &[i32],
    se: &[i32],
    sl: &[f64],
    lk: &[f64],
    c: [i32; 2],
    ignore_small_gaps: bool,
) -> ([Vec<(i64, i16, u64, u32)>; 2], Vec<i32>) {
    let n = alive.len();
    let mut out: [Vec<(i64, i16, u64, u32)>; 2] = [
        (0..n)
            .map(|i| {
                (
                    i64::from(score[i]) - i64::from(c[0]),
                    1,
                    (sl[i] - lk[i]).to_bits(),
                    NONE,
                )
            })
            .collect(),
        (0..n)
            .map(|i| {
                (
                    i64::from(score[i]) - i64::from(c[1]),
                    1,
                    (sl[i] - lk[i]).to_bits(),
                    NONE,
                )
            })
            .collect(),
    ];
    let mut indeg = vec![0i32; n];
    for m in usize::from(ignore_small_gaps)..2 {
        for i in 0..n {
            if !alive[i] || score[i] <= c[m] {
                continue;
            }
            let (mut h_sum, mut h_num, mut h_xsum, mut h_link) = (0i64, 0i16, 0.0f64, NONE);
            for j in (0..i).rev() {
                if !alive[j] {
                    continue;
                }
                let ok = if m == 0 {
                    qo[j] > qe[i]
                        && so[j] > se[i]
                        && qo[j] <= qe[i] + WINDOW_SIZE
                        && so[j] <= se[i] + WINDOW_SIZE
                } else {
                    qo[j] > qe[i] && so[j] > se[i]
                };
                if ok && out[m][j].0 > h_sum {
                    h_sum = out[m][j].0;
                    h_num = out[m][j].1;
                    h_xsum = f64::from_bits(out[m][j].2);
                    h_link = j as u32;
                }
            }
            let new_sum = h_sum + (i64::from(score[i]) - i64::from(c[m]));
            out[m][i] = (
                new_sum,
                h_num.wrapping_add(1),
                (h_xsum + sl[i] - lk[i]).to_bits(),
                h_link,
            );
            if h_link != NONE {
                indeg[h_link as usize] += 1;
            }
        }
    }
    (out, indeg)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:414-419,584-589
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:158
// NCBI counts the HSPs of a list in Int4. Below that count every pass value fits i64 (at most
// n * 2^32 < 2^63). The u64 key when the group fits it, else the u128 key (module documentation,
// "Sums"); both run the same kernel.
/// Links one group with the u64 key when it fits, else with the u128 key.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
pub(super) fn link_hsp_group_incr_with(
    mut group_hits: Vec<UngappedHit>,
    cutoffs: &LinkHspCutoffs,
    gap_decay_rate: f64,
    subject_len_nucl: i64,
    query_contexts: &[QueryContext],
    length_adj_per_context: &[i64],
    eff_searchsp_per_context: &[i64],
    log_k_by_ctx: &[f64],
    options: IncrOptions,
) -> (Vec<UngappedHit>, IncrStats) {
    let stats = link_hsp_group_incr_with_slice(
        &mut group_hits,
        cutoffs,
        gap_decay_rate,
        subject_len_nucl,
        query_contexts,
        length_adj_per_context,
        eff_searchsp_per_context,
        log_k_by_ctx,
        options,
        Stop::NONE,
    );
    (group_hits, stats)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:414-419,584-589
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:158
// `link_hsp_group_incr_with` on the group's records in place (the Vec version wraps this one): the
// same assertion, the same choice of the key and the same kernel on the same records.
/// Links one group, in place, with the u64 key when it fits, else with the u128 key.
#[allow(clippy::too_many_arguments)]
pub(super) fn link_hsp_group_incr_with_slice(
    group_hits: &mut [UngappedHit],
    cutoffs: &LinkHspCutoffs,
    gap_decay_rate: f64,
    subject_len_nucl: i64,
    query_contexts: &[QueryContext],
    length_adj_per_context: &[i64],
    eff_searchsp_per_context: &[i64],
    log_k_by_ctx: &[f64],
    options: IncrOptions,
    stop: Stop<'_>,
) -> IncrStats {
    // A group after the caller stopped the search stays unlinked, in its place.
    if stop.asked() {
        return IncrStats::default();
    }
    let n = group_hits.len();
    assert!(
        n < 1 << 31,
        "link_hsps: a group of {n} HSPs (NCBI counts HSPs in Int4)"
    );
    let wide = options.wide_keys
        || n >= (1 << 24) - 1
        || pass_bound(group_hits, cutoffs) >= <u64 as LinkKey>::MAX_VALUE;
    if wide {
        let (_, mut stats) = link_group::<u128>(
            group_hits,
            cutoffs,
            gap_decay_rate,
            subject_len_nucl,
            query_contexts,
            length_adj_per_context,
            eff_searchsp_per_context,
            log_k_by_ctx,
            options,
            stop,
        );
        stats.wide_groups = 1;
        stats
    } else {
        let (_, stats) = link_group::<u64>(
            group_hits,
            cutoffs,
            gap_decay_rate,
            subject_len_nucl,
            query_contexts,
            length_adj_per_context,
            eff_searchsp_per_context,
            log_k_by_ctx,
            options,
            stop,
        );
        stats
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:414-419,584-589
// The replacement for the per-group body of s_BlastEvenGapLinkHSPs: same rounds, same selection
// rule, same removal; a pass after the first computes again only the HSPs described in the
// module documentation. It takes the group's records as a slice (its own Vec, or a sub-slice of
// the linking call's list, `x_link_slices.rs`) and hands the same slice back: the body indexes,
// reads and writes fields of the records and never adds, removes or moves one.
#[allow(clippy::too_many_arguments)]
fn link_group<'g, K: LinkKey>(
    group_hits: &'g mut [UngappedHit],
    cutoffs: &LinkHspCutoffs,
    gap_decay_rate: f64,
    subject_len_nucl: i64,
    query_contexts: &[QueryContext],
    length_adj_per_context: &[i64],
    eff_searchsp_per_context: &[i64],
    log_k_by_ctx: &[f64],
    options: IncrOptions,
    stop: Stop<'_>,
) -> (&'g mut [UngappedHit], IncrStats) {
    let mut stats = IncrStats::default();
    let n = group_hits.len();
    if n == 0 {
        return (group_hits, stats);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:559-571
    // Query and subject lengths and the length adjustment, as in link_hsp_group_ncbi.
    let query_context = group_hits[0].ctx_idx as usize;
    let query_len_aa = query_contexts[query_context].aa_len as i64;
    let subject_len_aa = (subject_len_nucl / 3).max(1);
    let length_adjustment = length_adj_per_context[query_context];
    let eff_search_space = eff_searchsp_per_context[query_context];
    let eff_query_len = (query_len_aa - length_adjustment).max(1) as f64;
    let length_adj_for_subject = length_adjustment / 3;
    let eff_subject_len = (subject_len_aa - length_adj_for_subject).max(1) as f64;

    let c = [cutoffs.cutoff_small_gap, cutoffs.cutoff_big_gap];
    let gap_prob = cutoffs.gap_prob;
    let ignore_small_gaps = cutoffs.ignore_small_gaps();

    // No NCBI counterpart: the group's arrays lie in one block (`XBlock`), cut in the order below;
    // the arrays that are done before the rounds use the room of the trees, which are cut last (the
    // key tree alone has 2 n words or more, and none of those arrays needs more than n).
    let above = |cutoff: i32| {
        group_hits
            .iter()
            .filter(|hit| hit.raw_score > cutoff)
            .count()
    };
    let in_grid = if ignore_small_gaps { 0 } else { above(c[0]) };
    let in_sweep = above(c[1]);
    let mut block = XBlock::new(
        // Per HSP: score, qo, so, qe, se, indeg; sl, lk, sum, xsum; num; link, next_active,
        // prev_active, children, rr, kq; alive, queued, sum_changed, leaf_dirty.
        6 * x_words::<i32>(n)
            + 6 * x_words::<f64>(n)
            + 2 * x_words::<i16>(n)
            + 12 * x_words::<u32>(n)
            + 6 * x_words::<bool>(n)
            // Per HSP in the grid: its place there; the cells' keys, starts and slots.
            + x_words::<u32>(in_grid)
            + x_words::<u64>(in_grid)
            + x_words::<u32>(in_grid + 1)
            + x_words::<u32>(Grid::slots(in_grid))
            + 2 * x_words::<u32>(in_sweep)
            + x_words::<K>(in_sweep + 1)
            + MaxTree::<K>::words(n),
    );
    let mut room = block.room();

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:545-550
    // The trimmed offsets, with the same expressions.
    let trim = |start: u32, end: u32| {
        let (off, end) = (start as i32, end as i32);
        let t = TRIM_SIZE.min((end - off) / 4);
        (off + t, end - t)
    };
    let score = &*room.array(n, |i| group_hits[i].raw_score);
    let qo = &*room.array(n, |i| {
        trim(group_hits[i].q_aa_start, group_hits[i].q_aa_end).0
    });
    let so = &*room.array(n, |i| {
        trim(group_hits[i].s_aa_start, group_hits[i].s_aa_end).0
    });
    let qe = &*room.array(n, |i| {
        trim(group_hits[i].q_aa_start, group_hits[i].q_aa_end).1
    });
    let se = &*room.array(n, |i| {
        trim(group_hits[i].s_aa_start, group_hits[i].s_aa_end).1
    });
    let sl = &*room.array(n, |i| {
        let hit = &group_hits[i];
        (hit.raw_score as f64) * query_contexts[hit.ctx_idx as usize].karlin_params.lambda
    });
    let lk = &*room.array(n, |i| log_k_by_ctx[group_hits[i].ctx_idx as usize]);

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:750-757,764-766
    // The pass values of LinkHSPStruct (hsp_link.sum, num, xsum, link) per method, initialised to
    // the values of an HSP without a predecessor; `indeg` is linked_to.
    let mut sum = c.map(|c| room.array(n, |i| i64::from(score[i]) - i64::from(c)));
    let mut xsum = [(); 2].map(|()| room.array(n, |i| sl[i] - lk[i]));
    let mut num = [(); 2].map(|()| room.array(n, |_| 1i16));
    let mut link = [(); 2].map(|()| room.array(n, |_| NONE));
    let indeg = room.array(n, |_| 0i32);
    let alive = room.array(n, |_| true);
    let next_active = room.array(n, |i| if i + 1 < n { (i + 1) as u32 } else { NONE });
    let prev_active = room.array(n, |i| if i > 0 { (i - 1) as u32 } else { NONE });
    let mut active_head: u32 = 0;
    let mut children = [(); 2].map(|()| Children::new(n, &mut room));
    // Per pass: queued for a method, sum changed in this pass, leaf to write. Their lists (`seeds`,
    // `sum_changed_list`, `leaf_list`) and the heap are of the passes after the first, which visits
    // every HSP above the cutoff and writes every leaf.
    let mut queued = [(); 2].map(|()| room.array(n, |_| false));
    let mut sum_changed = [(); 2].map(|()| room.array(n, |_| false));
    let leaf_dirty = room.array(n, |_| false);
    let PassLists {
        mut sum_changed_list,
        mut leaf_list,
        mut seeds,
        mut addback_hsps,
        mut removed,
        mut heap,
    } = X_PASS_LISTS.take();

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:702-745
    // The grid of the index-0 scan (module documentation, "Index 0"): W x W cells over
    // (q_off_t, s_off_t) of the HSPs with score > cutoff[0], each listing its HSPs by increasing
    // list index.
    let w = WINDOW_SIZE;
    let cell_of = |q: i32, s: i32| -> u64 {
        (((q.div_euclid(w)) as u32 as u64) << 32) | ((s.div_euclid(w)) as u32 as u64)
    };
    let grid_items = room.array(in_grid, |_| 0u32);
    let cell_keys = room.array(in_grid, |_| 0u64);
    let cell_starts = room.array(in_grid + 1, |_| 0u32);
    let mut cell_count = 0usize;
    if !ignore_small_gaps {
        let mut scratch = room.scratch();
        let mut eligible = (0..n).filter(|&i| score[i] > c[0]);
        let cells = scratch.array(in_grid, |_| {
            let i = eligible.next().expect("in_grid HSPs above the cutoff");
            (cell_of(qo[i], so[i]), i as u32)
        });
        cells.sort_unstable();
        for (k, &(cell, i)) in cells.iter().enumerate() {
            grid_items[k] = i;
            if k == 0 || cell_keys[cell_count - 1] != cell {
                cell_keys[cell_count] = cell;
                cell_starts[cell_count] = k as u32;
                cell_count += 1;
            }
        }
        cell_starts[cell_count] = in_grid as u32;
    }
    let grid = Grid::new(cell_keys, cell_starts, grid_items, cell_count, &mut room);

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:827-861
    // The structures of the index-1 scan: the orders, ranks and Fenwick tree of the sweep (module
    // documentation, "Index 1"), over the HSPs with score > cutoff[1].
    let mut eligible = (0..n).filter(|&i| score[i] > c[1]);
    let qorder = room.array(in_sweep, |_| {
        eligible.next().expect("in_sweep HSPs above the cutoff") as u32
    });
    let iorder = room.array(in_sweep, |k| qorder[k]);
    qorder.sort_unstable_by(|&a, &b| qe[b as usize].cmp(&qe[a as usize]).then_with(|| a.cmp(&b)));
    iorder.sort_unstable_by(|&a, &b| qo[b as usize].cmp(&qo[a as usize]).then_with(|| a.cmp(&b)));
    // The remaining HSPs of the two orders, at their start.
    let mut q_left = in_sweep;
    let mut i_left = in_sweep;
    let rr = room.array(n, |_| 0u32);
    let kq = room.array(n, |_| 0u32);
    let msz = {
        let so_vals = room.scratch().array(in_sweep, |k| so[qorder[k] as usize]);
        so_vals.sort_unstable();
        let mut msz = 0usize;
        for k in 0..so_vals.len() {
            if k == 0 || so_vals[k] != so_vals[msz - 1] {
                so_vals[msz] = so_vals[k];
                msz += 1;
            }
        }
        let so_vals = &so_vals[..msz];
        for &i in qorder.iter() {
            let i = i as usize;
            let rank = so_vals.partition_point(|&v| v < so[i]);
            rr[i] = (msz - rank) as u32;
            let le = so_vals.partition_point(|&v| v <= se[i]);
            kq[i] = (msz - le) as u32;
        }
        msz
    };
    let fen = room.array(msz + 1, |_| K::default());

    let mut tree = MaxTree::<K>::new(n, &mut room);
    // Every word of the block is cut but those of equal `so` values, which have one rank, and those
    // of the grid's slots, which are for its cells.
    debug_assert_eq!(
        room.words_left(),
        x_words::<K>(in_sweep + 1) - x_words::<K>(msz + 1) + x_words::<u32>(Grid::slots(in_grid))
            - x_words::<u32>(Grid::slots(cell_count))
    );

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:584-589
    // The rounds, one call of `LinkRounds::round` each (its own function on wasm32 only).
    let mut remaining = n;
    let mut first_pass = true;
    let mut path_changed = true;
    let mut turn = 0u32;
    while remaining > 0 {
        // A group of a long subject takes seconds: a look every 256 rounds.
        turn = turn.wrapping_add(1);
        if turn.is_multiple_of(256) && stop.asked() {
            break;
        }
        let round = LinkRounds {
            n,
            c,
            gap_prob,
            ignore_small_gaps,
            w,
            eff_query_len,
            eff_subject_len,
            eff_search_space,
            gap_decay_rate,
            options,
            group_hits: &mut *group_hits,
            stats: &mut stats,
            score,
            qo,
            so,
            qe,
            se,
            sl,
            lk,
            sum: &mut sum,
            xsum: &mut xsum,
            num: &mut num,
            link: &mut link,
            indeg: &mut *indeg,
            alive: &mut *alive,
            next_active: &mut *next_active,
            prev_active: &mut *prev_active,
            children: &mut children,
            queued: &mut queued,
            sum_changed: &mut sum_changed,
            sum_changed_list: &mut sum_changed_list,
            leaf_dirty: &mut *leaf_dirty,
            leaf_list: &mut leaf_list,
            seeds: &mut seeds,
            addback_hsps: &mut addback_hsps,
            removed: &mut removed,
            heap: &mut heap,
            grid: &grid,
            qorder: &mut *qorder,
            iorder: &mut *iorder,
            q_left: &mut q_left,
            i_left: &mut i_left,
            rr: &*rr,
            kq: &*kq,
            fen: &mut *fen,
            tree: &mut tree,
            remaining: &mut remaining,
            first_pass: &mut first_pass,
            path_changed: &mut path_changed,
            active_head: &mut active_head,
        };
        if !round.round() {
            break;
        }
    }
    X_PASS_LISTS.set(PassLists {
        sum_changed_list: x_emptied(sum_changed_list),
        leaf_list: x_emptied(leaf_list),
        seeds: x_emptied(seeds),
        addback_hsps: x_emptied(addback_hsps),
        removed: x_emptied(removed),
        heap: x_emptied(heap.into_vec()).into(),
    });

    (group_hits, stats)
}

/// The lists of a group's rounds, which grow as they are filled.
#[derive(Default)]
struct PassLists {
    sum_changed_list: Vec<(u8, u32)>,
    leaf_list: Vec<u32>,
    seeds: Vec<u32>,
    addback_hsps: Vec<u32>,
    removed: Vec<u32>,
    heap: BinaryHeap<Reverse<u32>>,
}

thread_local! {
    /// No NCBI counterpart: the thread's lists of its last group, empty, for its next one: most
    /// groups have a few HSPs, and the threads of WebAssembly share one allocator behind one lock
    /// (`utils/x_kept.rs`).
    static X_PASS_LISTS: Cell<PassLists> = Cell::default();
}

/// No NCBI counterpart: `list` emptied for the next group, without its memory when that is the
/// memory of a long list (8 KiB or more).
fn x_emptied<T>(mut list: Vec<T>) -> Vec<T> {
    list.clear();
    crate::utils::x_mapped::x_keep_small(&mut list, 8 << 10);
    list
}

// No NCBI counterpart for the struct and the function boundary: link_group's locals that its
// round loop uses (s_BlastEvenGapLinkHSPs' loop while `number_of_hsps` is above 0, link_hsps.c:589),
// borrowed for one round, so that a round is one call of `round`. On wasm32 (LOSAT Web) `round`
// is a function of its own: V8 runs the first calls of a freshly compiled function in its baseline
// code (Liftoff) and switches to its optimized code (TurboFan) only at a later call, never inside a
// running call (no on-stack replacement for Wasm), and a group was one long call. Elsewhere
// `round` is inlined into the loop, which it was the body of.
/// One round's view of a group: its read-only values, and references to the pass values and
/// structures and to the loop's variables, which `link_group` owns.
struct LinkRounds<'r, 'b, K> {
    // Read-only values of the group.
    n: usize,
    c: [i32; 2],
    gap_prob: f64,
    ignore_small_gaps: bool,
    w: i32,
    eff_query_len: f64,
    eff_subject_len: f64,
    eff_search_space: i64,
    gap_decay_rate: f64,
    options: IncrOptions,
    // The group's records and counters, the trimmed offsets, scores and pass values, and the
    // structures of the passes: link_group's locals of the same names.
    group_hits: &'r mut [UngappedHit],
    stats: &'r mut IncrStats,
    score: &'r [i32],
    qo: &'r [i32],
    so: &'r [i32],
    qe: &'r [i32],
    se: &'r [i32],
    sl: &'r [f64],
    lk: &'r [f64],
    sum: &'r mut [&'b mut [i64]; 2],
    xsum: &'r mut [&'b mut [f64]; 2],
    num: &'r mut [&'b mut [i16]; 2],
    link: &'r mut [&'b mut [u32]; 2],
    indeg: &'r mut [i32],
    alive: &'r mut [bool],
    next_active: &'r mut [u32],
    prev_active: &'r mut [u32],
    children: &'r mut [Children<'b>; 2],
    queued: &'r mut [&'b mut [bool]; 2],
    sum_changed: &'r mut [&'b mut [bool]; 2],
    sum_changed_list: &'r mut Vec<(u8, u32)>,
    leaf_dirty: &'r mut [bool],
    leaf_list: &'r mut Vec<u32>,
    seeds: &'r mut Vec<u32>,
    addback_hsps: &'r mut Vec<u32>,
    removed: &'r mut Vec<u32>,
    heap: &'r mut BinaryHeap<Reverse<u32>>,
    grid: &'r Grid<'b>,
    qorder: &'r mut [u32],
    iorder: &'r mut [u32],
    q_left: &'r mut usize,
    i_left: &'r mut usize,
    rr: &'r [u32],
    kq: &'r [u32],
    fen: &'r mut [K],
    tree: &'r mut MaxTree<'b, K>,
    // The loop's variables: number_of_hsps, first_pass, path_changed and the head of the list of
    // remaining HSPs.
    remaining: &'r mut usize,
    first_pass: &'r mut bool,
    path_changed: &'r mut bool,
    active_head: &'r mut u32,
}

impl<K: LinkKey> LinkRounds<'_, '_, K> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:589-980
    // One round of the loop: the body of `link_group`'s loop statement for statement, on
    // link_group's locals through the fields of the same names (the loop's variables read at the
    // start and written back at the end).
    /// Runs one round: a pass when the best chains cannot be used again, the choice of the
    /// ordering method, and the removal of the chosen chain. False when no chain is left.
    #[cfg_attr(target_arch = "wasm32", inline(never))]
    #[cfg_attr(not(target_arch = "wasm32"), inline(always))]
    fn round(self) -> bool {
        let int4_max = i32::MAX as f64;
        let LinkRounds {
            n,
            c,
            gap_prob,
            ignore_small_gaps,
            w,
            eff_query_len,
            eff_subject_len,
            eff_search_space,
            gap_decay_rate,
            options,
            group_hits,
            stats,
            score,
            qo,
            so,
            qe,
            se,
            sl,
            lk,
            sum,
            xsum,
            num,
            link,
            indeg,
            alive,
            next_active,
            prev_active,
            children,
            queued,
            sum_changed,
            sum_changed_list,
            leaf_dirty,
            leaf_list,
            seeds,
            addback_hsps,
            removed,
            heap,
            grid,
            qorder,
            iorder,
            q_left,
            i_left,
            rr,
            kq,
            fen,
            tree,
            remaining: remaining_at,
            first_pass: first_pass_at,
            path_changed: path_changed_at,
            active_head: active_head_at,
        } = self;
        let mut remaining = *remaining_at;
        let mut first_pass = *first_pass_at;
        let mut path_changed = *path_changed_at;
        let mut active_head = *active_head_at;
        // The arrays that a round only indexes, as slices: their buffers and lengths are values
        // of this call, so they are not read again from link_group's frame after each store
        // (that is what `round` would otherwise do where it is its own function, on wasm32).
        // Inlined into link_group (other targets), the loop compiles to fewer instructions with
        // these slices and references than as the locals it was (callgrind: link_group -5 to -6 %
        // on TBLASTX at one thread).
        let [sum0, sum1] = sum;
        let sum = [&mut sum0[..], &mut sum1[..]];
        let [xsum0, xsum1] = xsum;
        let xsum = [&mut xsum0[..], &mut xsum1[..]];
        let [num0, num1] = num;
        let num = [&mut num0[..], &mut num1[..]];
        let [link0, link1] = link;
        let link = [&mut link0[..], &mut link1[..]];
        let [queued0, queued1] = queued;
        let queued = [&mut queued0[..], &mut queued1[..]];
        let [changed0, changed1] = sum_changed;
        let sum_changed = [&mut changed0[..], &mut changed1[..]];

        stats.rounds += 1;
        let mut best: [Option<usize>; 2] = [None, None];
        let mut use_current_max = false;

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:603-652
        // Same rule; a removed HSP is one that is not alive.
        if !first_pass {
            best = best_of_root(tree.root(), c, ignore_small_gaps);
            use_current_max = true;
            if path_changed {
                for (m, b) in best.iter().enumerate() {
                    if (m == 0 && ignore_small_gaps) || !use_current_max {
                        continue;
                    }
                    if let Some(bi) = *b {
                        let mut cur = bi as u32;
                        while cur != NONE {
                            if !alive[cur as usize] {
                                use_current_max = false;
                                break;
                            }
                            cur = link[m][cur as usize];
                        }
                    }
                }
            }
        }

        if !use_current_max {
            stats.passes += 1;

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:685
            // NCBI counts linked_to again from the remaining HSPs: the links of the HSPs removed since
            // the previous pass are taken out, and the HSPs that selected them are computed again.
            if first_pass {
                for m in usize::from(ignore_small_gaps)..2 {
                    for i in 0..n {
                        queued[m][i] = score[i] > c[m];
                    }
                }
            } else {
                stats.removed += removed.len() as u64;
                for &y in removed.iter() {
                    let y = y as usize;
                    for m in 0..2 {
                        let p = link[m][y];
                        if p != NONE && alive[p as usize] {
                            children[m].remove(p as usize, y);
                            indeg[p as usize] -= 1;
                        }
                        let mut ch = children[m].first[y];
                        while ch != NONE {
                            let cu = ch as usize;
                            let next = children[m].next[cu];
                            children[m].next[cu] = NONE;
                            children[m].prev[cu] = NONE;
                            if alive[cu] && !queued[m][cu] {
                                queued[m][cu] = true;
                                if m == 0 {
                                    seeds.push(ch);
                                }
                            }
                            ch = next;
                        }
                        children[m].first[y] = NONE;
                    }
                }
                removed.clear();
                for &x in addback_hsps.iter() {
                    let x = x as usize;
                    if alive[x] && !leaf_dirty[x] {
                        leaf_dirty[x] = true;
                        leaf_list.push(x as u32);
                    }
                }
            }
            addback_hsps.clear();

            // Index 0 in list order (link_hsps.c:691-768), index 1 by the sweep in decreasing
            // q_end_trim order (link_hsps.c:771-896).
            for m in usize::from(ignore_small_gaps)..2 {
                let sweep = m == 1;
                if sweep {
                    for f in fen.iter_mut() {
                        *f = K::default();
                    }
                }
                // The remaining HSPs of the orders as slices of their own length: the loops below then
                // read them without bounds checks.
                let qorder = &mut qorder[..*q_left];
                let iorder = &mut iorder[..*i_left];
                let mut p = 0usize;
                let mut qw = 0usize;
                let mut qi = 0usize;
                let mut next0 = 0usize;
                if !sweep {
                    heap.clear();
                    heap.extend(seeds.drain(..).map(Reverse));
                }
                loop {
                    // The next HSP to visit: in list order (the first pass walks the list, the others
                    // take it from the heap), or the next remaining HSP of the sweep (which also fills
                    // the Fenwick tree with the HSPs before it).
                    let x = if sweep {
                        let mut found = NONE;
                        while qi < qorder.len() {
                            let i = qorder[qi] as usize;
                            qi += 1;
                            if !alive[i] {
                                continue;
                            }
                            qorder[qw] = i as u32;
                            qw += 1;
                            let h_qe = qe[i];
                            while p < iorder.len() {
                                let j = iorder[p] as usize;
                                if qo[j] <= h_qe {
                                    break;
                                }
                                p += 1;
                                if alive[j] {
                                    let k = K::new(sum[1][j], j);
                                    let mut f = rr[j] as usize;
                                    // `fen` ends at `msz`; its length as the limit is also the
                                    // bounds check.
                                    while f < fen.len() {
                                        if fen[f] >= k {
                                            break;
                                        }
                                        fen[f] = k;
                                        f += f & f.wrapping_neg();
                                    }
                                }
                            }
                            if !first_pass {
                                stats.swept += 1;
                            }
                            if queued[1][i] {
                                found = i as u32;
                                break;
                            }
                        }
                        if found == NONE {
                            break;
                        }
                        found as usize
                    } else if first_pass {
                        // Every HSP above the cutoff, in list order. An HSP selects one before it, so
                        // no visit queues an HSP that this walk has passed.
                        while next0 < n && !queued[0][next0] {
                            next0 += 1;
                        }
                        if next0 == n {
                            break;
                        }
                        next0
                    } else {
                        match heap.pop() {
                            Some(Reverse(x)) => x as usize,
                            None => break,
                        }
                    };
                    queued[m][x] = false;
                    if !alive[x] || score[x] <= c[m] {
                        continue;
                    }
                    if m == 0 {
                        stats.visited0 += 1;
                    } else {
                        stats.visited1 += 1;
                    }
                    let old = link[m][x];
                    let keep = !first_pass
                        && old != NONE
                        && alive[old as usize]
                        && !sum_changed[m][old as usize];
                    let (h_sum, h_num, h_xsum, h_link) = if keep {
                        if m == 0 {
                            stats.kept0 += 1;
                        } else {
                            stats.kept1 += 1;
                        }
                        let o = old as usize;
                        (sum[m][o], num[m][o], xsum[m][o], old)
                    } else {
                        let mut bestk = K::default();
                        if m == 0 {
                            // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:702-745
                            // The grid walk (module documentation, "Index 0"): the remaining HSP
                            // before H in the window with the largest positive (sum, list index).
                            stats.searched0 += 1;
                            let h_qe = qe[x];
                            let h_se = se[x];
                            let h_qe_gap = h_qe + w;
                            let h_se_gap = h_se + w;
                            for cq in (h_qe + 1).div_euclid(w)..=h_qe_gap.div_euclid(w) {
                                for cs in (h_se + 1).div_euclid(w)..=h_se_gap.div_euclid(w) {
                                    let cell = ((cq as u32 as u64) << 32) | (cs as u32 as u64);
                                    for &j in grid.cell(cell) {
                                        let j = j as usize;
                                        if j >= x {
                                            break;
                                        }
                                        if !alive[j] {
                                            continue;
                                        }
                                        let (qj, sj) = (qo[j], so[j]);
                                        if qj <= h_qe
                                            || sj <= h_se
                                            || qj > h_qe_gap
                                            || sj > h_se_gap
                                        {
                                            continue;
                                        }
                                        let s = sum[0][j];
                                        if s > 0 {
                                            bestk = bestk.max(K::new(s, j));
                                        }
                                    }
                                }
                            }
                        } else {
                            // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:827-861
                            // The prefix maximum of the sweep; NCBI's scan when it returns an HSP
                            // after H (module documentation, "Index 1").
                            stats.searched1 += 1;
                            let mut f = kq[x] as usize;
                            while f > 0 {
                                bestk = bestk.max(fen[f]);
                                f &= f - 1;
                            }
                            if bestk != K::default() && bestk.idx() > x {
                                stats.fallbacks += 1;
                                bestk = K::default();
                                let mut j = prev_active[x];
                                while j != NONE {
                                    let jj = j as usize;
                                    if score[jj] > c[1] && qo[jj] > qe[x] && so[jj] > se[x] {
                                        bestk = bestk.max(K::new(sum[1][jj], jj));
                                    }
                                    j = prev_active[jj];
                                }
                            }
                        }
                        if bestk != K::default() && bestk.idx() as u32 == old {
                            if m == 0 {
                                stats.same0 += 1;
                            } else {
                                stats.same1 += 1;
                            }
                        }
                        if bestk != K::default() {
                            let j = bestk.idx();
                            (sum[m][j], num[m][j], xsum[m][j], j as u32)
                        } else {
                            (0, 0, 0.0, NONE)
                        }
                    };

                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:750-757,764-766
                    // Same statements, the sum in i64 (module documentation, "Sums"); the counter and the
                    // reverse links follow a changed link, and the HSPs that selected H are computed
                    // again when H's values change.
                    let new_sum = h_sum + (i64::from(score[x]) - i64::from(c[m]));
                    stats.max_pass_sum = stats.max_pass_sum.max(new_sum);
                    stats.max_num = stats.max_num.max(i64::from(h_num) + 1);
                    let new_num = h_num.wrapping_add(1);
                    let new_xsum = h_xsum + sl[x] - lk[x];
                    if h_link != old {
                        if old != NONE && alive[old as usize] {
                            children[m].remove(old as usize, x);
                            indeg[old as usize] -= 1;
                        }
                        if h_link != NONE {
                            children[m].insert(h_link as usize, x);
                            indeg[h_link as usize] += 1;
                        }
                    }
                    let sum_moved = new_sum != sum[m][x];
                    let changed = sum_moved
                        || new_num != num[m][x]
                        || new_xsum.to_bits() != xsum[m][x].to_bits()
                        || h_link != old;
                    if changed {
                        sum[m][x] = new_sum;
                        num[m][x] = new_num;
                        xsum[m][x] = new_xsum;
                        link[m][x] = h_link;
                        // Only later passes read the changed sums, and the first writes every leaf.
                        if sum_moved && !first_pass {
                            sum_changed[m][x] = true;
                            sum_changed_list.push((m as u8, x as u32));
                            if !leaf_dirty[x] {
                                leaf_dirty[x] = true;
                                leaf_list.push(x as u32);
                            }
                        }
                        let mut ch = children[m].first[x];
                        while ch != NONE {
                            let cu = ch as usize;
                            if alive[cu] && !queued[m][cu] {
                                queued[m][cu] = true;
                                if !sweep && !first_pass {
                                    heap.push(Reverse(ch));
                                }
                            }
                            ch = children[m].next[cu];
                        }
                    }
                }
                if sweep {
                    *q_left = qw;
                    let mut kept = 0usize;
                    for k in 0..iorder.len() {
                        let j = iorder[k];
                        if alive[j as usize] {
                            iorder[kept] = j;
                            kept += 1;
                        }
                    }
                    *i_left = kept;
                }
            }

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:759-763,887-891
            // best[] after the pass from the key tree; the leaves of the HSPs whose pass sum changed or
            // that received an add-back are written.
            if first_pass {
                for i in 0..n {
                    tree.set(i, [K::new(sum[0][i], i), K::new(sum[1][i], i)]);
                }
            } else {
                for &x in leaf_list.iter() {
                    let x = x as usize;
                    if alive[x] {
                        tree.set(x, [K::new(sum[0][x], x), K::new(sum[1][x], x)]);
                    }
                }
            }
            for &x in leaf_list.iter() {
                leaf_dirty[x as usize] = false;
            }
            leaf_list.clear();
            for &(m, x) in sum_changed_list.iter() {
                sum_changed[m as usize][x as usize] = false;
            }
            sum_changed_list.clear();

            if options.verify {
                let (expected, expected_indeg) =
                    verify_pass(alive, score, qo, so, qe, se, sl, lk, c, ignore_small_gaps);
                let mut cur = active_head;
                while cur != NONE {
                    let i = cur as usize;
                    for m in usize::from(ignore_small_gaps)..2 {
                        let actual = (sum[m][i], num[m][i], xsum[m][i].to_bits(), link[m][i]);
                        assert_eq!(
                            expected[m][i], actual,
                            "LOSAT_LINK_FAST_VERIFY: pass {}, method {m}, HSP {i} of {n}",
                            stats.passes
                        );
                    }
                    assert_eq!(
                        expected_indeg[i], indeg[i],
                        "LOSAT_LINK_FAST_VERIFY: pass {}, linked_to of HSP {i} of {n}",
                        stats.passes
                    );
                    cur = next_active[i];
                }
                stats.verified_passes += 1;
            }
            best = best_of_root(tree.root(), c, ignore_small_gaps);
            path_changed = false;
            first_pass = false;
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:901-937
        // Same statements. The add-back changes the stored sum, which is the leaf of the key tree.
        let mut prob = [f64::MAX, f64::MAX];
        // The value is clamped to the range of the key (module documentation, "Sums").
        let addback = |tree: &mut MaxTree<'_, K>, m: usize, bi: usize, stats: &mut IncrStats| {
            let mut v = tree.leaf(bi);
            let added = v[m]
                .value()
                .saturating_add(i64::from(num[m][bi]) * i64::from(c[m]));
            let clamped = added.clamp(K::MIN_VALUE, K::MAX_VALUE);
            stats.clamped += u64::from(clamped != added);
            v[m] = K::new(clamped, bi);
            tree.set(bi, v);
        };
        if !ignore_small_gaps {
            if let Some(bi) = best[0] {
                addback(tree, 0, bi, stats);
                addback_hsps.push(bi as u32);
                // NCBI's Int2 count: a wrapped (negative) count is not "> 1" (c++/src/algo/blast/core/link_hsps.c:918).
                // BLAST_GapDecayDivisor takes it as an unsigned and raises the rate to the Int4
                // `nsegs` less 1; `as usize` sign-extends and gap_decay_divisor truncates
                // `num_segments - 1` to the same i32.
                let k = num[0][bi];
                let divisor = gap_decay_divisor(gap_decay_rate, k as usize);
                prob[0] = small_gap_sum_e(
                    WINDOW_SIZE,
                    k,
                    xsum[0][bi],
                    eff_query_len as i32,
                    eff_subject_len as i64,
                    eff_search_space,
                    divisor,
                );
                if k > 1 {
                    if gap_prob == 0.0 || (prob[0] / gap_prob) > int4_max {
                        prob[0] = int4_max;
                    } else {
                        prob[0] /= gap_prob;
                    }
                }
            }
            if let Some(bi) = best[1] {
                let k = num[1][bi];
                let divisor = gap_decay_divisor(gap_decay_rate, k as usize);
                prob[1] = ncbi_large_gap_sum_e(
                    k,
                    xsum[1][bi],
                    eff_query_len as i32,
                    eff_subject_len as i64,
                    eff_search_space,
                    divisor,
                );
                if k > 1 {
                    let denom = 1.0 - gap_prob;
                    if denom == 0.0 || (prob[1] / denom) > int4_max {
                        prob[1] = int4_max;
                    } else {
                        prob[1] /= denom;
                    }
                }
            }
        } else if let Some(bi) = best[1] {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:939-953
            // Only large gaps are considered when cutoff[0] == 0, and their E-value is not
            // divided by `1 - gap_prob`.
            addback(tree, 1, bi, stats);
            addback_hsps.push(bi as u32);
            let k = num[1][bi];
            let divisor = gap_decay_divisor(gap_decay_rate, k as usize);
            prob[1] = ncbi_large_gap_sum_e(
                k,
                xsum[1][bi],
                eff_query_len as i32,
                eff_subject_len as i64,
                eff_search_space,
                divisor,
            );
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:936-937
        // Same choice of ordering method.
        let ordering = if !ignore_small_gaps && prob[0] <= prob[1] {
            0
        } else {
            1
        };
        let best_i = if let Some(i) = best[ordering] {
            i
        } else if let Some(i) = best[1 - ordering] {
            i
        } else {
            // No HSP is left to start a chain: the group ends here.
            return false;
        };
        let evalue = prob[ordering];

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:955-980
        // Same removal of the chosen chain and the same fields set on it, written to the group as
        // the chain is removed; `indeg` is linked_to as of the last pass.
        if indeg[best_i] > 0 {
            path_changed = true;
        }
        let linked_set = link[ordering][best_i] != NONE;
        group_hits[best_i].hsp_link_num = num[ordering][best_i];
        let mut cur = best_i;
        loop {
            if indeg[cur] > 1 {
                path_changed = true;
            }
            alive[cur] = false;
            removed.push(cur as u32);
            let prev_idx = prev_active[cur];
            let next_idx = next_active[cur];
            if prev_idx != NONE {
                next_active[prev_idx as usize] = next_idx;
            } else {
                active_head = next_idx;
            }
            if next_idx != NONE {
                prev_active[next_idx as usize] = prev_idx;
            }
            tree.set(cur, [K::default(); 2]);
            let next = link[ordering][cur];
            let chain_next_link_id = (next != NONE).then(|| group_hits[next as usize].link_id);
            let hit = &mut group_hits[cur];
            hit.ordering_method = ordering as u8;
            hit.e_value = evalue;
            hit.linked_set = linked_set;
            hit.chain_next_link_id = chain_next_link_id;
            hit.start_of_chain = cur == best_i;
            remaining -= 1;
            if next == NONE {
                break;
            }
            cur = next as usize;
        }

        *remaining_at = remaining;
        *first_pass_at = first_pass;
        *path_changed_at = path_changed;
        *active_head_at = active_head;
        true
    }
}

#[cfg(test)]
#[path = "linking_incr_grid_tests.rs"]
mod grid_tests;
#[cfg(test)]
#[path = "linking_incr_tree_tests.rs"]
mod tree_tests;
