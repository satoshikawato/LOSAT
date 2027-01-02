//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:62-71,97-106
//! The cells of the blastn diagonal hash (`DiagHashTable`), those of a bucket side by side.
//!
//! NCBI links the cells of a bucket through one array: a cell is written in place or made, never
//! taken out, and a new one goes to the head of its bucket's chain (na_ungapped.c:396-449). So a
//! chain is an array that only grows at one end: here its cells lie side by side in the chain's
//! order, and every walk goes up from the first.
//! - On a table with NCBI's one-thread history a new cell goes to the head: it is put before the
//!   first one (`push_head`), and the free part of the bucket's room lies there.
//! - On a table searched without it a new cell goes to the tail (`diag_spec.rs`): it is put after the
//!   last one (`push_tail`).
//!
//! The number of a cell in NCBI's array decides nothing, and there is none here.
//!
//! The diagonals of a bucket lie in one lane, its levels in the next, and what only the cell that is
//! found gives (the hit's length and its saved bit) in a third, so a walk compares `LANES` cells at
//! once after the first and does not wait for one cell to know the next, which the links of a chain
//! make it do.

use super::DIAGHASH_NUM_BUCKETS;

/// The cells that a walk compares at once.
const LANES: usize = 8;
/// The least room of a bucket that has a cell: most buckets of a table with few live hits keep one
/// or two cells, and every thread has tables.
const LEAST_ROOM: usize = 2;
/// The lanes of a bucket: the diagonals, the levels, and the lengths with the saved bits.
const WORDS_PER_CELL: usize = 3;
/// The least room for cells that a table takes, in words.
const LEAST_WORDS: usize = 128 * LEAST_ROOM * WORDS_PER_CELL;

/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:62-71
/// A cell of the diagonal hash.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct DiagHashCell {
    pub(super) diag: i32,
    pub(super) level: i32,
    pub(super) hit_len: i32,
    pub(super) hit_saved: bool,
}

/// Where the cells of a bucket are: its room is three lanes of `room` words from word `start` on, and
/// its `len` cells have their diagonals from word `first` on, in the first lane.
#[derive(Clone, Copy, Default)]
struct Bucket {
    first: u32,
    len: u32,
    room: u32,
    start: u32,
}

impl Bucket {
    #[inline(always)]
    fn words(self) -> std::ops::Range<usize> {
        let start = self.start as usize;
        start..start + self.room as usize * WORDS_PER_CELL
    }

    /// The words from the first cell's diagonal to the last one's length: the `len` cells of the three
    /// lanes and what lies between.
    fn cells(self) -> std::ops::Range<usize> {
        let (first, len, room) = (self.first as usize, self.len as usize, self.room as usize);
        first..first + 2 * room + len
    }

    /// The bucket of `len` cells (its room has them), at the end of the lanes that leaves the free
    /// room where the next cell goes: before the first with `head`, else after the last.
    #[inline(always)]
    fn of_len(self, len: u32, head: bool) -> Self {
        let free = if head { self.room - len } else { 0 };
        Self {
            first: self.start + free,
            len,
            ..self
        }
    }
}

/// A cell that `DiagCells::first` found.
#[derive(Clone, Copy)]
struct Found {
    /// The word of its diagonal; its level and its length lie `room` and `2 * room` words on.
    at: usize,
    room: usize,
}

/// The cells of all buckets of a table, in one block of memory.
#[derive(Clone, Default)]
pub(super) struct DiagCells {
    /// Empty in a table that was not used yet.
    buckets: Vec<Bucket>,
    /// The rooms, and `LANES` words more: a walk reads `LANES` words from a cell on, so past the last
    /// cells of a lane, of the last room too (`first`). No block until a bucket gets a room
    /// (`repack`): the stage's thread makes the partitions' tables (`copy_part`) and other threads
    /// fill them. A block of a few words that it made and another thread freed would go to that
    /// thread's next small list, and glibc's `realloc` grows a list in the heap its block came from:
    /// the lists of all threads would grow in one heap, beside what their own keep free.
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

/// The cell of `diag` and `level` whose `hit_len` and `hit_saved` are `hit` (`packed`).
#[inline(always)]
fn unpacked(diag: i32, level: i32, hit: i32) -> DiagHashCell {
    DiagHashCell {
        diag,
        level,
        hit_len: hit >> 1,
        hit_saved: hit & 1 != 0,
    }
}

impl DiagCells {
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

    /// Cell `rank` of `bucket`'s chain, from 0.
    #[inline(always)]
    pub(super) fn cell(&self, bucket: usize, rank: usize) -> DiagHashCell {
        let bucket = self.buckets[bucket];
        debug_assert!(rank < bucket.len as usize);
        let (at, room) = (bucket.first as usize + rank, bucket.room as usize);
        let words = &self.words[at..at + 2 * room + 1];
        unpacked(words[0], words[room], words[2 * room])
    }

    /// Cell `rank` of `bucket`'s chain, from 0, becomes `cell`.
    #[inline(always)]
    pub(super) fn set(&mut self, bucket: usize, rank: usize, cell: DiagHashCell) {
        let bucket = self.buckets[bucket];
        debug_assert!(rank < bucket.len as usize);
        let (at, room) = (bucket.first as usize + rank, bucket.room as usize);
        let words = &mut self.words[at..at + 2 * room + 1];
        words[0] = cell.diag;
        words[room] = cell.level;
        words[2 * room] = packed(cell.hit_len, cell.hit_saved);
    }

    /// The first cell of `bucket`'s chain that has the diagonal `diag` or, with `STALE`, a level
    /// below `stale_below`.
    #[inline(always)]
    fn first<const STALE: bool>(
        &self,
        bucket: usize,
        diag: i32,
        stale_below: i32,
    ) -> Option<Found> {
        let bucket = self.buckets[bucket];
        let room = bucket.room as usize;
        let (mut at, mut left) = (bucket.first as usize, bucket.len as usize);
        if left == 0 {
            return None;
        }
        // The first cell by itself: where the chains are short it ends most walks, and the mask of
        // `LANES` cells takes longer than one test.
        // SAFETY: `at` is the place of a cell of `bucket`.
        let (first_diag, first_level) = unsafe {
            (
                *self.words.get_unchecked(at),
                *self.words.get_unchecked(at + room),
            )
        };
        if first_diag == diag || (STALE && first_level < stale_below) {
            return Some(Found { at, room });
        }
        if left == 1 {
            return None;
        }
        at += 1;
        left -= 1;
        // (The words after the last cell hold none.)
        let cell = |lane: u32, at: usize, left: usize| {
            let lane = lane as usize;
            (lane < left).then_some(Found {
                at: at + lane,
                room,
            })
        };
        loop {
            // SAFETY: `at` is the place of a cell of `bucket`.
            let (diags, levels) = unsafe { self.lanes(at, room) };
            let found = lanes_bits::<true, STALE>(diags, diag, levels, stale_below);
            if found != 0 {
                return cell(found.trailing_zeros(), at, left);
            }
            if left <= LANES {
                return None;
            }
            at += LANES;
            left -= LANES;
        }
    }

    /// The diagonals and the levels of `LANES` cells from the one at word `at` on.
    ///
    /// # Safety
    /// `at` is a word of the first lane of a bucket of `room` cells. Then the `LANES` words from `at`
    /// and from `at + room` on end at most `LANES` words after the bucket's second lane, and `words`
    /// has every room and `LANES` words more (`repack`).
    #[inline(always)]
    unsafe fn lanes(&self, at: usize, room: usize) -> (&[i32; LANES], &[i32; LANES]) {
        debug_assert!(at + room + LANES <= self.words.len());
        // SAFETY: the caller's.
        unsafe {
            let diags = self.words.as_ptr().add(at);
            (&*diags.cast(), &*diags.add(room).cast())
        }
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:361-381
    /// The first cell of `diag` in the chain of `bucket`.
    #[inline(always)]
    pub(super) fn find(&self, bucket: usize, diag: i32) -> Option<DiagHashCell> {
        let Found { at, room } = self.first::<false>(bucket, diag, 0)?;
        // SAFETY: `first` gives a cell of a bucket: its words are in its room, inside `words`.
        let (level, hit) = unsafe {
            (
                *self.words.get_unchecked(at + room),
                *self.words.get_unchecked(at + 2 * room),
            )
        };
        Some(unpacked(diag, level, hit))
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:407-425
    /// An insert into the chain of `bucket` that makes no cell: `cell` is written over the first one
    /// of its diagonal or whose level is more than the window before the insert's `s_off`, so below
    /// `stale_below`, `s_off` less the window. Returns the rank of that cell, from 0; `None`, with
    /// nothing done, where the chain has none.
    #[inline(always)]
    pub(super) fn overwrite(
        &mut self,
        bucket: usize,
        cell: DiagHashCell,
        stale_below: i32,
    ) -> Option<usize> {
        let Found { at, room } = self.first::<true>(bucket, cell.diag, stale_below)?;
        // SAFETY: as in `find`.
        unsafe {
            *self.words.get_unchecked_mut(at) = cell.diag;
            *self.words.get_unchecked_mut(at + room) = cell.level;
            *self.words.get_unchecked_mut(at + 2 * room) = packed(cell.hit_len, cell.hit_saved);
        }
        Some(at - self.buckets[bucket].first as usize)
    }

    /// The rank, from 0, of the last cell that `overwrite` could take of an insert of `diag`.
    pub(super) fn last_writable(
        &self,
        bucket: usize,
        diag: i32,
        stale_below: i32,
    ) -> Option<usize> {
        let Bucket {
            first, len, room, ..
        } = self.buckets[bucket];
        let last = (len as usize).checked_sub(1)?;
        // The words after the last cell hold no cell.
        let mut held = (2u32 << (last % LANES)) - 1;
        for block in (0..=last / LANES).rev() {
            let at = first as usize + block * LANES;
            // SAFETY: `at` is the place of a cell of `bucket`.
            let (diags, levels) = unsafe { self.lanes(at, room as usize) };
            let found = lanes_bits::<true, true>(diags, diag, levels, stale_below) & held;
            if found != 0 {
                return Some(block * LANES + found.ilog2() as usize);
            }
            held = 0xff;
        }
        None
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:428-447
    /// A new cell at the head of `bucket`'s chain. Out of line: most inserts of a table with the
    /// one-thread history write a cell it has.
    #[inline(never)]
    pub(super) fn push_head(
        &mut self,
        bucket: usize,
        diag: i32,
        level: i32,
        hit_len: i32,
        hit_saved: bool,
    ) {
        let cell = DiagHashCell {
            diag,
            level,
            hit_len,
            hit_saved,
        };
        self.push(bucket, cell, true);
    }

    /// A new cell at the tail of `bucket`'s chain (`diag_spec.rs`).
    #[inline(always)]
    pub(super) fn push_tail(&mut self, bucket: usize, cell: DiagHashCell) {
        self.push(bucket, cell, false);
    }

    #[inline(always)]
    fn push(&mut self, bucket: usize, cell: DiagHashCell, head: bool) {
        let mut b = self.buckets[bucket];
        if b.len == 0 {
            b = b.of_len(0, head);
        }
        let full = if head {
            b.first == b.start
        } else {
            b.first + b.len == b.start + b.room
        };
        if full {
            self.give_room(bucket, b.len as usize + 1, head);
            b = self.buckets[bucket];
        }
        self.any = true;
        b.first -= u32::from(head);
        b.len += 1;
        self.buckets[bucket] = b;
        let rank = if head { 0 } else { b.len as usize - 1 };
        self.set(bucket, rank, cell);
    }

    /// `bucket` has `n` cells, all of them `cell`, on a table whose new cells go to the head.
    pub(super) fn fill(&mut self, bucket: usize, n: usize, cell: DiagHashCell) {
        self.make_len(bucket, n, true);
        for rank in 0..n {
            self.set(bucket, rank, cell);
        }
    }

    /// `bucket` has `n` cells, to be written; those it had are gone.
    fn make_len(&mut self, bucket: usize, n: usize, head: bool) {
        self.buckets[bucket].len = 0;
        if n > self.buckets[bucket].room as usize {
            self.give_room(bucket, n, head);
        }
        self.any |= n > 0;
        self.buckets[bucket] = self.buckets[bucket].of_len(n as u32, head);
    }

    /// The cells of buckets `part`, `part + parts`, ... become those of `from`; the others stay. New
    /// cells go to the heads of both tables' chains with `head`, else to the tails.
    pub(super) fn copy_part(&mut self, from: &Self, part: usize, parts: usize, head: bool) {
        if self.buckets.is_empty() {
            *self = Self::new();
        }
        for bucket in (part..DIAGHASH_NUM_BUCKETS).step_by(parts) {
            let theirs = from.buckets.get(bucket).copied().unwrap_or_default();
            self.make_len(bucket, theirs.len as usize, head);
            let ours = self.buckets[bucket];
            copy_cells(
                &mut self.words[ours.cells()],
                &from.words[theirs.cells()],
                theirs.len as usize,
            );
        }
    }

    /// Room for `len` cells in `bucket`, twice its room at least, at the end of the words in use.
    #[cold]
    #[inline(never)]
    fn give_room(&mut self, bucket: usize, len: usize, head: bool) {
        let room = len
            .max(2 * self.buckets[bucket].room as usize)
            .max(LEAST_ROOM);
        let need = room * WORDS_PER_CELL;
        // (`LANES` more: also where there is no block yet.)
        if self.words.len() < self.used + need + LANES {
            self.repack(need);
        }
        let old = self.buckets[bucket];
        let new = Bucket {
            start: self.used as u32,
            room: room as u32,
            ..old
        }
        .of_len(old.len, head);
        self.used += need;
        let (before, after) = self.words.split_at_mut(new.start as usize);
        let cells = new.cells();
        copy_cells(
            &mut after[cells.start - before.len()..cells.end - before.len()],
            &before[old.cells()],
            old.len as usize,
        );
        self.buckets[bucket] = new;
    }

    /// The words of the buckets moved together into a new block, with room for `need` more and half
    /// as much again: the words that buckets left when they grew are free again, and as many words
    /// are given out before the next time as a share of those moved.
    fn repack(&mut self, need: usize) {
        let held: usize = self.buckets.iter().map(|b| b.words().len()).sum();
        let size = (held + need) / 2 * 3;
        let size = size.max(LEAST_WORDS) + LANES;
        assert!(
            u32::try_from(size).is_ok(),
            "the diagonal hash is too large"
        );
        let mut words = vec![0; size];
        let mut used = 0;
        for bucket in &mut self.buckets {
            let old = bucket.words();
            let free = bucket.first - bucket.start;
            bucket.start = used as u32;
            bucket.first = bucket.start + free;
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

    /// Tests: the cells of every bucket, in the order of its chain.
    #[cfg(test)]
    pub(super) fn test_cells(&self) -> Vec<Vec<DiagHashCell>> {
        (0..self.buckets.len())
            .map(|bucket| {
                (0..self.len(bucket))
                    .map(|rank| self.cell(bucket, rank))
                    .collect()
            })
            .collect()
    }
}

/// The `len` cells of `from` (`Bucket::cells`) into `to`, whose room may be another.
fn copy_cells(to: &mut [i32], from: &[i32], len: usize) {
    let (ours, theirs) = ((to.len() - len) / 2, (from.len() - len) / 2);
    for lane in 0..WORDS_PER_CELL {
        to[lane * ours..][..len].copy_from_slice(&from[lane * theirs..][..len]);
    }
}

/// Bit k set where lane k of `lanes` is `v`.
#[inline(always)]
pub(super) fn eq_mask(lanes: &[i32; LANES], v: i32) -> u32 {
    lanes_bits::<true, false>(lanes, v, lanes, 0) & 0xff
}

/// Bit k set where lane k of `lanes` is below `v`.
#[inline(always)]
pub(super) fn lt_mask(lanes: &[i32; LANES], v: i32) -> u32 {
    lanes_bits::<false, true>(lanes, 0, lanes, v) & 0xff
}

/// Bit k set where lane k of `diags` is `diag` (with `EQ`) or lane k of `levels` is below `below`
/// (with `LT`); bit k + 8 is alike or not set, so the lowest bit is the first lane's without a mask.
/// The 128-bit compares where the target has them (x86_64's SSE2, little-endian aarch64's NEON,
/// wasm32's simd128), put together before they become one mask, else `scalar_mask`. The compiler does
/// not make the loop over the lanes into the compares (it kept about 30 instructions of scalar
/// compares and shuffles per mask).
#[inline(always)]
fn lanes_bits<const EQ: bool, const LT: bool>(
    diags: &[i32; LANES],
    diag: i32,
    levels: &[i32; LANES],
    below: i32,
) -> u32 {
    #[cfg(target_arch = "x86_64")]
    {
        use core::arch::x86_64::{
            __m128i, _mm_cmpeq_epi32, _mm_cmplt_epi32, _mm_loadu_si128, _mm_movemask_epi8,
            _mm_or_si128, _mm_packs_epi16, _mm_packs_epi32, _mm_set1_epi32, _mm_setzero_si128,
        };
        // SAFETY: SSE2 is part of every x86_64 target; the loads read the 32 bytes of `diags` and
        // of `levels`.
        unsafe {
            let load = |lanes: &[i32; LANES]| {
                let lanes: *const __m128i = lanes.as_ptr().cast();
                [_mm_loadu_si128(lanes), _mm_loadu_si128(lanes.add(1))]
            };
            let mut taken = [_mm_setzero_si128(); 2];
            if EQ {
                let v = _mm_set1_epi32(diag);
                taken = load(diags).map(|half| _mm_cmpeq_epi32(half, v));
            }
            if LT {
                let ([lo, hi], v) = (load(levels), _mm_set1_epi32(below));
                taken[0] = _mm_or_si128(taken[0], _mm_cmplt_epi32(lo, v));
                taken[1] = _mm_or_si128(taken[1], _mm_cmplt_epi32(hi, v));
            }
            // lanes of all ones or zeros, narrowed to one byte each (saturation keeps them)
            let words = _mm_packs_epi32(taken[0], taken[1]);
            _mm_movemask_epi8(_mm_packs_epi16(words, words)) as u32
        }
    }
    #[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
    {
        use core::arch::wasm32::{
            i32x4_bitmask, i32x4_eq, i32x4_lt, i32x4_splat, v128, v128_load, v128_or,
        };
        let load = |lanes: &[i32; LANES]| {
            let lanes: *const v128 = lanes.as_ptr().cast();
            // SAFETY: the two loads read the 32 bytes of `lanes` (no alignment needed).
            unsafe { [v128_load(lanes), v128_load(lanes.add(1))] }
        };
        let mut taken = [i32x4_splat(0); 2];
        if EQ {
            let v = i32x4_splat(diag);
            taken = load(diags).map(|half| i32x4_eq(half, v));
        }
        if LT {
            let ([lo, hi], v) = (load(levels), i32x4_splat(below));
            taken[0] = v128_or(taken[0], i32x4_lt(lo, v));
            taken[1] = v128_or(taken[1], i32x4_lt(hi, v));
        }
        u32::from(i32x4_bitmask(taken[0])) | (u32::from(i32x4_bitmask(taken[1])) << 4)
    }
    #[cfg(all(target_arch = "aarch64", target_endian = "little"))]
    {
        use core::arch::aarch64::{
            int32x4_t, vaddvq_u16, vandq_u16, vceqq_s32, vcltq_s32, vcombine_u16, vdupq_n_s32,
            vdupq_n_u32, vld1q_s32, vld1q_u16, vmovn_u32, vorrq_u32,
        };
        const BITS: [u16; LANES] = [1, 2, 4, 8, 16, 32, 64, 128];
        // SAFETY: NEON is part of every aarch64 target of Rust's std; the loads read the 32 bytes
        // of `diags` and of `levels` and the 16 bytes of `BITS`.
        unsafe {
            let load = |lanes: &[i32; LANES]| -> [int32x4_t; 2] {
                let lanes = lanes.as_ptr();
                [vld1q_s32(lanes), vld1q_s32(lanes.add(4))]
            };
            let mut taken = [vdupq_n_u32(0); 2];
            if EQ {
                let v = vdupq_n_s32(diag);
                taken = load(diags).map(|half| vceqq_s32(half, v));
            }
            if LT {
                let ([lo, hi], v) = (load(levels), vdupq_n_s32(below));
                taken[0] = vorrq_u32(taken[0], vcltq_s32(lo, v));
                taken[1] = vorrq_u32(taken[1], vcltq_s32(hi, v));
            }
            // lanes of all ones or zeros, narrowed to two bytes each; each keeps its bit
            let words = vcombine_u16(vmovn_u32(taken[0]), vmovn_u32(taken[1]));
            u32::from(vaddvq_u16(vandq_u16(words, vld1q_u16(BITS.as_ptr()))))
        }
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little"),
        all(target_arch = "wasm32", target_feature = "simd128")
    )))]
    {
        scalar_mask::<EQ, LT>(diags, diag, levels, below)
    }
}

/// `lanes_bits` lane by lane (the targets without the compares, and the tests' reference).
#[cfg(any(
    test,
    not(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little"),
        all(target_arch = "wasm32", target_feature = "simd128")
    ))
))]
#[inline(always)]
fn scalar_mask<const EQ: bool, const LT: bool>(
    diags: &[i32; LANES],
    diag: i32,
    levels: &[i32; LANES],
    below: i32,
) -> u32 {
    let mut mask = 0u32;
    for k in 0..LANES {
        mask |= u32::from((EQ && diags[k] == diag) || (LT && levels[k] < below)) << k;
    }
    mask
}

#[cfg(test)]
#[path = "diag_cells_tests.rs"]
mod tests;
