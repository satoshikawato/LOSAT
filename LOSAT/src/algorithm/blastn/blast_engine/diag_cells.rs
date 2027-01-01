//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:62-71,97-106
//! The cells of the blastn diagonal hash (`DiagHashTable`), those of a bucket side by side.
//!
//! NCBI links the cells of a bucket through one array: a cell is written in place or made, never
//! taken out, and a new one goes to the head of its bucket's chain (na_ungapped.c:396-449). So a
//! chain is an array that only grows at one end, and the walks here go over it from the end NCBI's
//! chain has its head at:
//! - on a table with NCBI's one-thread history a new cell goes to the head: the array's last cell is
//!   the chain's first, and a walk goes from the last cell to the first (`NEWEST` true);
//! - on a table searched without it a new cell goes to the tail (`diag_spec.rs`): the array's first
//!   cell is the chain's first (`NEWEST` false).
//!
//! The number of a cell in NCBI's array decides nothing, and there is none here.
//!
//! The diagonals of a bucket lie in one lane, its levels in the next, and what only the cell that is
//! found gives (the hit's length and its saved bit) in a third, so a walk compares `LANES` cells at
//! once and does not wait for one cell to know the next, which the links of a chain make it do.

use super::DIAGHASH_NUM_BUCKETS;

/// The cells that a walk compares at once, and the least room of a bucket that has a cell.
const LANES: usize = 8;
/// The lanes of a bucket: the diagonals, the levels, and the lengths with the saved bits.
const WORDS_PER_CELL: usize = 3;
/// The least room for cells that a table takes, in words.
const LEAST_WORDS: usize = 64 * LANES * WORDS_PER_CELL;

/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:62-71
/// A cell of the diagonal hash.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct DiagHashCell {
    pub(super) diag: i32,
    pub(super) level: i32,
    pub(super) hit_len: i32,
    pub(super) hit_saved: bool,
}

/// Where the cells of a bucket are: `len` cells in lanes of `room` words each from word `start` on.
/// `room` is a multiple of `LANES`.
#[derive(Clone, Copy, Default)]
struct Bucket {
    start: u32,
    len: u32,
    room: u32,
}

impl Bucket {
    #[inline(always)]
    fn words(self) -> std::ops::Range<usize> {
        let start = self.start as usize;
        start..start + self.room as usize * WORDS_PER_CELL
    }
}

/// The cells of all buckets of a table, in one block of memory.
#[derive(Clone, Default)]
pub(super) struct DiagCells {
    /// Empty in a table that was not used yet.
    buckets: Vec<Bucket>,
    words: Vec<i32>,
    /// The words given to buckets so far, those that a bucket left when it grew included.
    used: usize,
    /// Whether a bucket has a cell.
    any: bool,
}

/// `hit_len` and `hit_saved` in one word (a hit is as long as a chunk at most: below 2^30).
#[inline(always)]
fn packed(hit_len: i32, hit_saved: bool) -> i32 {
    debug_assert!((-(1 << 30)..1 << 30).contains(&hit_len));
    (hit_len << 1) | i32::from(hit_saved)
}

impl DiagCells {
    /// The bytes of `buckets`.
    pub(super) const HEADS_BYTES: usize = DIAGHASH_NUM_BUCKETS * std::mem::size_of::<Bucket>();

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:122-134
    /// Every bucket without a cell.
    pub(super) fn new() -> Self {
        Self {
            buckets: vec![Bucket::default(); DIAGHASH_NUM_BUCKETS],
            ..Self::default()
        }
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:174-179
    /// Every bucket without a cell again. The room of each stays.
    #[inline]
    pub(super) fn clear(&mut self) {
        if self.any {
            for bucket in &mut self.buckets {
                bucket.len = 0;
            }
            self.any = false;
        }
    }

    /// Whether no bucket has a cell.
    pub(super) fn is_empty(&self) -> bool {
        self.buckets.iter().all(|bucket| bucket.len == 0)
    }

    /// The number of cells of `bucket`: the length of its chain.
    #[inline(always)]
    pub(super) fn len(&self, bucket: usize) -> usize {
        self.buckets[bucket].len as usize
    }

    /// Cell `at` of `bucket`, in the order the cells were made.
    #[inline(always)]
    pub(super) fn cell(&self, bucket: usize, at: usize) -> DiagHashCell {
        let bucket = self.buckets[bucket];
        debug_assert!(at < bucket.len as usize);
        let (words, room) = (&self.words[bucket.words()], bucket.room as usize);
        let hit = words[2 * room + at];
        DiagHashCell {
            diag: words[at],
            level: words[room + at],
            hit_len: hit >> 1,
            hit_saved: hit & 1 != 0,
        }
    }

    /// Cell `at` of `bucket` becomes `cell`.
    #[inline(always)]
    pub(super) fn set(&mut self, bucket: usize, at: usize, cell: DiagHashCell) {
        let bucket = self.buckets[bucket];
        debug_assert!(at < bucket.len as usize);
        let room = bucket.room as usize;
        let words = &mut self.words[bucket.words()];
        words[at] = cell.diag;
        words[room + at] = cell.level;
        words[2 * room + at] = packed(cell.hit_len, cell.hit_saved);
    }

    /// The first cell of `bucket`'s chain that `mask` takes, with its number: `mask(diags, levels)` has
    /// bit k set when it takes the cell of lane k.
    #[inline(always)]
    fn first<const NEWEST: bool>(
        &self,
        bucket: usize,
        mask: impl Fn(&[i32; LANES], &[i32; LANES]) -> u32,
    ) -> Option<(usize, DiagHashCell)> {
        let bucket = self.buckets[bucket];
        let last = (bucket.len as usize).checked_sub(1)?;
        let room = bucket.room as usize;
        let (diags, rest) = self.words[bucket.words()].split_at(room);
        let (levels, hits) = rest.split_at(room);
        let (diags, levels) = (diags.as_chunks().0, levels.as_chunks().0);
        let (diags, levels) = (&diags[..=last / LANES], &levels[..=last / LANES]);
        // The cell of a lane of block `block`, whose diagonals and levels these are.
        let cell = |block: usize, lane: u32, diags: &[i32; LANES], levels: &[i32; LANES]| {
            let (at, lane) = (block * LANES + lane as usize, lane as usize % LANES);
            let hit = hits.as_chunks::<LANES>().0[block][lane];
            let cell = DiagHashCell {
                diag: diags[lane],
                level: levels[lane],
                hit_len: hit >> 1,
                hit_saved: hit & 1 != 0,
            };
            (at, cell)
        };
        // The words after the last cell hold no cell.
        let of_last = (2u32 << (last % LANES)) - 1;
        if NEWEST {
            let mut held = of_last;
            for (block, (diags, levels)) in diags.iter().zip(levels).enumerate().rev() {
                let found = mask(diags, levels) & held;
                if found != 0 {
                    return Some(cell(block, found.ilog2(), diags, levels));
                }
                held = u32::MAX;
            }
            None
        } else {
            for (block, (diags, levels)) in diags.iter().zip(levels).enumerate() {
                let found = mask(diags, levels);
                if found != 0 {
                    let lane = found.trailing_zeros();
                    let held = block * LANES + lane as usize <= last;
                    return held.then(|| cell(block, lane, diags, levels));
                }
            }
            None
        }
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:361-381
    /// The first cell of `diag` in the chain of `bucket`, with its number.
    #[inline(always)]
    pub(super) fn find<const NEWEST: bool>(
        &self,
        bucket: usize,
        diag: i32,
    ) -> Option<(usize, DiagHashCell)> {
        self.first::<NEWEST>(bucket, |diags, _| eq_mask(diags, diag))
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:407-425
    /// The first cell in the chain of `bucket` that an insert of `diag` may write: one of `diag`, or
    /// one whose level is more than the window before the insert's `s_off`, so below `stale_below`,
    /// `s_off` less the window. With its number, and as it is before the insert.
    #[inline(always)]
    pub(super) fn writable<const NEWEST: bool>(
        &self,
        bucket: usize,
        diag: i32,
        stale_below: i32,
    ) -> Option<(usize, DiagHashCell)> {
        self.first::<NEWEST>(bucket, |diags, levels| {
            eq_mask(diags, diag) | lt_mask(levels, stale_below)
        })
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:428-447
    /// A new cell of `bucket`.
    #[inline(always)]
    pub(super) fn push(&mut self, bucket: usize, cell: DiagHashCell) {
        if !self.push_in_room(bucket, cell) {
            self.give_room(bucket, self.len(bucket) + 1);
            self.push_in_room(bucket, cell);
        }
    }

    /// `push` where the bucket has room for the cell; else `false`, with nothing done.
    #[inline(always)]
    pub(super) fn push_in_room(&mut self, bucket: usize, cell: DiagHashCell) -> bool {
        let Bucket { len, room, .. } = self.buckets[bucket];
        if len == room {
            return false;
        }
        self.any = true;
        self.buckets[bucket].len = len + 1;
        self.set(bucket, len as usize, cell);
        true
    }

    /// `bucket` has `n` cells, all of them `cell`.
    pub(super) fn fill(&mut self, bucket: usize, n: usize, cell: DiagHashCell) {
        self.buckets[bucket].len = 0;
        if n > self.buckets[bucket].room as usize {
            self.give_room(bucket, n);
        }
        self.any |= n > 0;
        self.buckets[bucket].len = n as u32;
        for at in 0..n {
            self.set(bucket, at, cell);
        }
    }

    /// The cells of buckets `part`, `part + parts`, ... become those of `from`; the others stay.
    pub(super) fn copy_part(&mut self, from: &Self, part: usize, parts: usize) {
        if self.buckets.is_empty() {
            self.buckets.resize(DIAGHASH_NUM_BUCKETS, Bucket::default());
        }
        for bucket in (part..DIAGHASH_NUM_BUCKETS).step_by(parts) {
            let theirs = from.buckets.get(bucket).copied().unwrap_or_default();
            let len = theirs.len as usize;
            self.buckets[bucket].len = 0;
            if len == 0 {
                continue;
            }
            if len > self.buckets[bucket].room as usize {
                self.give_room(bucket, len);
            }
            self.any = true;
            self.buckets[bucket].len = theirs.len;
            let ours = self.buckets[bucket];
            copy_cells(
                &mut self.words[ours.words()],
                &from.words[theirs.words()],
                len,
            );
        }
    }

    /// Room for `len` cells in `bucket`, twice its room at least, at the end of the words in use.
    #[cold]
    #[inline(never)]
    fn give_room(&mut self, bucket: usize, len: usize) {
        let old = self.buckets[bucket];
        let room = len.max(2 * old.room as usize).next_multiple_of(LANES);
        let need = room * WORDS_PER_CELL;
        if self.words.len() - self.used < need {
            self.repack(need);
        }
        let old = self.buckets[bucket];
        let new = Bucket {
            start: self.used as u32,
            len: old.len,
            room: room as u32,
        };
        self.used += need;
        let (before, after) = self.words.split_at_mut(new.start as usize);
        copy_cells(&mut after[..need], &before[old.words()], old.len as usize);
        self.buckets[bucket] = new;
    }

    /// The words of the buckets moved together into a new block, with room for `need` more and half
    /// as much again: the words that buckets left when they grew are free again, and as many words
    /// are given out before the next time as a share of those moved.
    fn repack(&mut self, need: usize) {
        let held: usize = self.buckets.iter().map(|b| b.words().len()).sum();
        let size = (held + need) / 2 * 3;
        let size = size.max(LEAST_WORDS);
        assert!(
            u32::try_from(size).is_ok(),
            "the diagonal hash is too large"
        );
        let mut words = vec![0; size];
        let mut used = 0;
        for bucket in &mut self.buckets {
            let old = bucket.words();
            bucket.start = used as u32;
            words[bucket.words()].copy_from_slice(&self.words[old]);
            used = bucket.words().end;
        }
        self.words = words;
        self.used = used;
    }

    /// Tests: an allocation that a table keeps.
    #[cfg(all(
        test,
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn test_place(&self) -> *const () {
        self.buckets.as_ptr().cast()
    }

    /// Tests: the number of cells of all buckets.
    #[cfg(test)]
    pub(super) fn test_count(&self) -> usize {
        self.buckets.iter().map(|bucket| bucket.len as usize).sum()
    }

    /// Tests: the cells of every bucket, in the order they were made.
    #[cfg(test)]
    pub(super) fn test_cells(&self) -> Vec<Vec<DiagHashCell>> {
        (0..self.buckets.len())
            .map(|bucket| {
                (0..self.len(bucket))
                    .map(|at| self.cell(bucket, at))
                    .collect()
            })
            .collect()
    }
}

/// The first `len` cells of the lanes `from` into the lanes `to`, whose room may be another.
fn copy_cells(to: &mut [i32], from: &[i32], len: usize) {
    if len == 0 {
        return;
    }
    let (ours, theirs) = (to.len() / WORDS_PER_CELL, from.len() / WORDS_PER_CELL);
    for (to, from) in to.chunks_exact_mut(ours).zip(from.chunks_exact(theirs)) {
        to[..len].copy_from_slice(&from[..len]);
    }
}

/// Bit k set where lane k of `lanes` is `v`.
#[inline(always)]
pub(super) fn eq_mask(lanes: &[i32; 8], v: i32) -> u32 {
    lanes_mask::<false>(lanes, v)
}

/// Bit k set where lane k of `lanes` is below `v`.
#[inline(always)]
pub(super) fn lt_mask(lanes: &[i32; 8], v: i32) -> u32 {
    lanes_mask::<true>(lanes, v)
}

/// Bit k set where lane k of `lanes` is below `v` (`LT`) or is `v`: two 128-bit compares and one
/// mask where the target has them (x86_64's SSE2, wasm32's simd128), else `scalar_mask`. The
/// compiler does not make the loop over the lanes into the compares (it kept about 30
/// instructions of scalar compares and shuffles per mask, against 10).
#[inline(always)]
pub(super) fn lanes_mask<const LT: bool>(lanes: &[i32; 8], v: i32) -> u32 {
    #[cfg(target_arch = "x86_64")]
    {
        use core::arch::x86_64::{
            _mm_cmpeq_epi32, _mm_cmplt_epi32, _mm_loadu_si128, _mm_movemask_epi8, _mm_packs_epi16,
            _mm_packs_epi32, _mm_set1_epi32,
        };
        // SAFETY: SSE2 is part of every x86_64 target; the two loads read the 32 bytes of
        // `lanes`.
        unsafe {
            let v = _mm_set1_epi32(v);
            let lo = _mm_loadu_si128(lanes.as_ptr().cast());
            let hi = _mm_loadu_si128(lanes.as_ptr().add(4).cast());
            let (lo, hi) = if LT {
                (_mm_cmplt_epi32(lo, v), _mm_cmplt_epi32(hi, v))
            } else {
                (_mm_cmpeq_epi32(lo, v), _mm_cmpeq_epi32(hi, v))
            };
            // lanes of all ones or zeros, narrowed to one byte each (saturation keeps them)
            let words = _mm_packs_epi32(lo, hi);
            _mm_movemask_epi8(_mm_packs_epi16(words, words)) as u32 & 0xff
        }
    }
    #[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
    {
        use core::arch::wasm32::{i32x4_bitmask, i32x4_eq, i32x4_lt, i32x4_splat, v128_load};
        // SAFETY: the two loads read the 32 bytes of `lanes` (no alignment needed).
        let (lo, hi) = unsafe {
            (
                v128_load(lanes.as_ptr().cast()),
                v128_load(lanes.as_ptr().add(4).cast()),
            )
        };
        let v = i32x4_splat(v);
        let (lo, hi) = if LT {
            (i32x4_lt(lo, v), i32x4_lt(hi, v))
        } else {
            (i32x4_eq(lo, v), i32x4_eq(hi, v))
        };
        u32::from(i32x4_bitmask(lo)) | (u32::from(i32x4_bitmask(hi)) << 4)
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "wasm32", target_feature = "simd128")
    )))]
    {
        scalar_mask::<LT>(lanes, v)
    }
}

/// `lanes_mask` lane by lane (the targets without the compares, and the tests' reference).
#[cfg(any(
    test,
    not(any(
        target_arch = "x86_64",
        all(target_arch = "wasm32", target_feature = "simd128")
    ))
))]
#[inline(always)]
pub(super) fn scalar_mask<const LT: bool>(lanes: &[i32; 8], v: i32) -> u32 {
    let mut mask = 0u32;
    for (k, &lane) in lanes.iter().enumerate() {
        mask |= u32::from(if LT { lane < v } else { lane == v }) << k;
    }
    mask
}

#[cfg(test)]
#[path = "diag_cells_tests.rs"]
mod tests;
