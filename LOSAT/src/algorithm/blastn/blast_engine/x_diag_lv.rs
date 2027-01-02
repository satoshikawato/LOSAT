//! EXPERIMENT (LOSAT_X_DIAGLV, a strict-set switch since 2026-10-17): a seed's retrieve of its own
//! diagonal from the diagonal hash skips its read-only chain walk when every cell of the diagonal's
//! bucket has a level below the smallest level that could change a decision of the seed. The table
//! keeps, per bucket, an upper bound of the levels of its cells (`DiagHashTable::max_level`, 512
//! values).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:361-382
//! (`s_BlastDiagHashRetrieve`)
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:828-841,887
//! (`s_BlastnDiagHashExtendInitialHit`: the two-hit and the one-hit branch)
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:396-450
//! (`s_BlastDiagHashInsert`)
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:174-181
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:939-941
//! (`s_BlastnDiagHashExtendInitialHit`: the insert at the end of every seed)
//!
//! The bound of a seed at `s_off_pos` (`LvSeeds::bound`; `level_bound` for one seed) is
//! `s_off_pos + 1` (the `last_hit` test) and, with two hits, at most `s_end_pos - window_size`
//! = `s_off_pos + word_length - window_size` (the window test). Both are `s_off_pos` plus a
//! constant of the fold's seeds, so `LvSeeds::new` takes that constant (and the positions that
//! have a bound) once per chunk or fold call, and a seed's bound is one add and two compares.
//! For dc-megablast (window 40, template 16, 18 or 21) the window term binds, `s_off_pos - 24`
//! to `s_off_pos - 19`; with one hit (megablast, blastn, blastn-short) the bound is
//! `s_off_pos + 1`. `retrieve_below` returns `None` without a walk when the bucket's
//! `max_level` is below the bound, and is `retrieve` otherwise. The callers: the retrieves of the
//! two reference scans, `extend_offset_pairs` (`pair_extend.rs`, two-stage tables) and
//! `scan_na_lookup` (`na_scan.rs`, the other tables), not while the debug, trace or window
//! diagnostics print what they read; the one-hit fold of PAIRPAR (`x_pair_seed.rs` `fold`), the
//! two-hit fold of `LOSAT_X_PAIRPARDISC` (`x_pair_seed_disc.rs` `fold_two_hit`), the na fold
//! of `LOSAT_X_PAIRPARNA` (`x_pair_seed_na.rs` `fold_na_t`) and the bucket-split folds of
//! `LOSAT_X_PAIRPARFOLD` (`x_pair_seed_part.rs` `last_hit`). The
//! off-diagonal retrieves (`scan_range > 0`, an unported option) stay plain walks.
//!
//! Why the output is the same:
//! - (i) `max_level[b]` is at least the level of every cell reachable from the head of bucket
//!   `b`, at all times. Every level is written by `insert`, which raises `max_level` of the
//!   diagonal's bucket to `level` before its walk and writes `level` into one cell of that
//!   bucket's chain only (the cell of the same diagonal, a stale cell it takes over, both found
//!   by walking this chain, or the cell it appends and links at this bucket's head; a take-over
//!   keeps the cell in its bucket, since the walk visits only this bucket). The clear when the
//!   offset reaches `INT4_MAX` divided by 4 empties every chain and resets every bound to `i32::MIN`;
//!   moving the offset between subjects writes no level; the cells the chain grows by are not
//!   linked; `copy_hash` copies the bounds with the chains. The bound never decreases between
//!   clears, so it stays an upper bound when a cell's level is lowered.
//! - (ii) When `max_level[b] < bound`, a cell that the walk would return has a level
//!   `L <= max_level[b] < bound`, and it makes the decisions of no cell (`last_hit` and
//!   `hit_saved` both 0):
//!   - the `last_hit` test: `L < s_off_pos + 1`, so `s_off_pos < L` is false; with no cell
//!     `s_off_pos < 0` is false (`s_off_pos >= 0`; positions beyond `i32::MAX`, where the
//!     decisions' `as i32` would wrap, get no bound);
//!   - with two hits, the window test (`hit_saved` set, or `s_end_pos` past `last_hit` plus
//!     `window_size`), where `s_end_pos` is `s_off_pos` plus `word_length` at this point: a level
//!     `L` below `s_end_pos` minus `window_size` makes it true whatever `hit_saved` says, and with
//!     no cell it is true because `s_end_pos > window_size` (the hash offset starts at
//!     `window_size` and only grows or returns to it, so `s_off_pos >= window_size`; positions
//!     where that fails get no bound); with one hit (`window_size == 0`) the test is false either
//!     way and the `check_masks` branch runs;
//!   - nothing else reads what the retrieve returns: `s_l` (`hit_len`) is never read, and
//!     `last_hit` and `hit_saved` only by these two tests (na_ungapped.c:839, 841; the
//!     off-diagonal block at 853-886 makes retrieves of its own).
//!
//!   So the bound needs no term for the insert. The prototype's third term, the insert's stale
//!   limit `s_off_pos - (window_size + Delta + 1)`, only lowered the bound (it came from a
//!   variant whose skip also covered the insert's walk): the insert at the end of the seed
//!   (na_ungapped.c:939-941) takes `s_end_pos`, `hit_ready`, `s_off_pos` and the window, all of
//!   this seed and its extension, and `hit_ready` depends on the retrieve only through the two
//!   tests above; `s_BlastDiagHashInsert` walks the chain itself to find the cell it updates,
//!   takes over or appends, whether the retrieve walked or not; and the next seed reads only
//!   the table, which no retrieve writes.
//!
//!   The bound is tight: a cell at `s_off_pos + 1` is rejected where no cell is not, and with
//!   two hits a cell at `s_end_pos - window_size` with `hit_saved = 0` fails the window test
//!   where no cell passes it (test `the_bound_is_tight_at_every_reachable_setting`).
//! - (iii) `insert` is not changed and still walks the chain, so the table is the reference's
//!   cell for cell; only the retrieve's read-only walk is skipped. The decisions, the ungapped
//!   extensions, the hit list and the table are therefore the reference's element for element.
//!
//! Which programs reach it: BLASTN only (every task: megablast, dc-megablast, blastn,
//! blastn-short), `-subject` and `-db`, when the query block is longer than 8000 letters (the
//! diagonal hash; a shorter block uses the diagonal array, NCBI's other structure, which has no
//! chain to walk: the switch has no rule of its own and is not recorded, `LOSAT_X_REACH`). No
//! other program has a `DiagHashTable` (BLASTP, BLASTX, TBLASTN and TBLASTX keep diagonal arrays
//! of their own). The Web reactors receive no environment, so they run the default set: this
//! switch is on there. With LOSAT_X_STATS, `main` prints at exit the chunks whose
//! reference fold read the diagonal hash and those that took the level bounds (`print_summary`).
//!
//! With the switch off the table has no bounds (`max_level` empty), `insert` does one length
//! test of the empty vector, the clear fills an empty vector, and the callers call `retrieve`.

use super::{DiagHashTable, DIAGHASH_NUM_BUCKETS};
use std::sync::OnceLock;

/// No NCBI counterpart: reads LOSAT_X_DIAGLV (a strict-set switch: on unless it is `0`) once. It
/// does not change any value NCBI computes.
fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_DIAGLV"))
}

#[cfg(test)]
thread_local! {
    // The walks this thread skipped (tests only: a fold's skips, counted on its thread).
    static TEST_SKIPS: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// No NCBI counterpart: the bounds of a new table (`DiagHashTable::new`): one `i32::MIN` per
/// bucket while the switch is on, nothing while it is off.
pub(super) fn new_levels() -> Vec<i32> {
    if on() {
        vec![i32::MIN; DIAGHASH_NUM_BUCKETS]
    } else {
        Vec::new()
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:828-841
/// What the level bound and the decisions read of a fold's seeds, fixed for a chunk
/// (the reference fold) or a fold call (the strips folds) and made there once: whether the
/// seeds take two hits, the word length that `s_end` adds to `s_off`, and the window. A seed's
/// bound (module comment, (ii)) is `s_off_pos + add`, where `add` is 1 (the `last_hit` test),
/// with two hits at most `word_length - window_size` (the window test), for `s_off_pos` in
/// `lo..=hi`, and `i32::MIN` (nothing is below it) elsewhere: where `s_end_pos` passes
/// `i32::MAX` (the decisions' `as i32` would wrap) and, with two hits, where `s_end_pos <=
/// window_size` (with no cell the window test would be false).
#[derive(Clone, Copy, Debug)]
pub(super) struct LvSeeds {
    #[cfg(test)]
    two_hits: bool,
    #[cfg(test)]
    word_length: usize,
    #[cfg(test)]
    window_size: usize,
    lo: usize,
    hi: usize,
    add: i64,
}

impl LvSeeds {
    /// The seeds' constants: `two_hits` (`window_size > 0`), `word_length` (the length that
    /// `s_end` adds to `s_off`: the two-stage word length, or the lookup word without the
    /// two-stage table) and `window_size`.
    pub(super) fn new(two_hits: bool, word_length: usize, window_size: usize) -> Self {
        // The positions with a bound: `s_end_pos = s_off_pos + word_length` at most `i32::MAX`
        // (`word_length.max(1)`, so that the bound `s_off_pos + 1` fits too) and, with two hits,
        // above `window_size`. No position has one when `lo > hi`.
        let (lo, hi) = match (i32::MAX as usize).checked_sub(word_length.max(1)) {
            Some(hi) if two_hits => ((window_size + 1).saturating_sub(word_length), hi),
            Some(hi) => (0, hi),
            None => (1, 0),
        };
        let add = if two_hits {
            1.min(word_length as i64 - window_size as i64)
        } else {
            1
        };
        Self {
            #[cfg(test)]
            two_hits,
            #[cfg(test)]
            word_length,
            #[cfg(test)]
            window_size,
            lo,
            hi,
            add,
        }
    }

    /// The level bound of a seed at `s_off_pos` (`s_off` plus `hash_table->offset`): a cell whose
    /// level lies below it makes the decisions of no cell (module comment, (ii)). In `lo..=hi`
    /// it lies in `1..=i32::MAX` (`s_off_pos + 1 <= i32::MAX`; with two hits and `add < 1`,
    /// `s_off_pos + word_length - window_size >= 1` because `s_end_pos > window_size`).
    #[inline(always)]
    pub(super) fn bound(&self, s_off_pos: usize) -> i32 {
        if s_off_pos < self.lo || s_off_pos > self.hi {
            return i32::MIN;
        }
        let bound = s_off_pos as i64 + self.add;
        debug_assert!((1..=i32::MAX as i64).contains(&bound));
        bound as i32
    }

    /// EXPERIMENT (LOSAT_X_DCFOLDREG): `bound` of a position that lies in `lo..=hi`, without the
    /// test of the range: for a fold that checked once that all its positions have a bound
    /// (`x_dc_fold_reg.rs`).
    #[inline(always)]
    pub(super) fn bound_in(&self, s_off_pos: i32) -> i32 {
        debug_assert!(s_off_pos >= 0 && self.bound(s_off_pos as usize) != i32::MIN);
        (i64::from(s_off_pos) + self.add) as i32
    }

    /// Tests only: the decisions of `s_BlastnDiagHashExtendInitialHit` that read the retrieve
    /// (module comment, (ii)), as the four callers take them from `last_hit` and `hit_saved` (`0`
    /// and `false` with no cell) before the seed is extended: rejected (`s_off_pos < last_hit`),
    /// and if not, whether the two-hit branch runs (`two_hits && (hit_saved || s_end_pos >
    /// last_hit + window_size)`, `s_end_pos = s_off_pos + word_length`).
    #[cfg(test)]
    pub(super) fn decisions(
        &self,
        found: Option<(i32, i32, bool)>,
        s_off_pos: usize,
    ) -> (bool, bool) {
        let (last_hit, _hit_len, hit_saved) = found.unwrap_or((0, 0, false));
        let rejected = (s_off_pos as i32) < last_hit;
        let s_end_pos_i32 = (s_off_pos + self.word_length) as i32;
        let window_end = last_hit.wrapping_add(self.window_size as i32);
        let branch = self.two_hits && (hit_saved || s_end_pos_i32 > window_end);
        (rejected, !rejected && branch)
    }
}

/// The level bound of one seed (`LvSeeds::bound`; the folds make their `LvSeeds` once).
#[cfg(test)]
pub(super) fn level_bound(
    s_off_pos: usize,
    two_hits: bool,
    word_length: usize,
    window_size: usize,
) -> i32 {
    LvSeeds::new(two_hits, word_length, window_size).bound(s_off_pos)
}

impl DiagHashTable {
    /// No NCBI counterpart: whether this table keeps level bounds (LOSAT_X_DIAGLV was on when
    /// it was made).
    #[inline(always)]
    pub(super) fn x_lv_on(&self) -> bool {
        !self.max_level.is_empty()
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:368-381
    /// `retrieve` for a seed of `seeds` at `s_off_pos`, or `None` without a walk when every cell
    /// of `diag`'s bucket has a level below the seed's bound (`max_level`). A table without
    /// bounds always walks.
    #[inline(always)]
    pub(super) fn retrieve_below(
        &self,
        diag: i32,
        seeds: &LvSeeds,
        s_off_pos: usize,
    ) -> Option<(i32, i32, bool)> {
        let bucket =
            ((diag as u32).wrapping_mul(0x9E370001) % DIAGHASH_NUM_BUCKETS as u32) as usize;
        let bound = seeds.bound(s_off_pos);
        let below = matches!(self.max_level.get(bucket), Some(&max_level) if max_level < bound);
        if below {
            #[cfg(test)]
            TEST_SKIPS.with(|skips| skips.set(skips.get() + 1));
            return None;
        }
        self.retrieve(diag)
    }

    /// Tests only: bounds for a table made without them, from its cells.
    #[cfg(test)]
    pub(super) fn x_lv_start(&mut self) {
        self.max_level = vec![i32::MIN; self.num_buckets];
        for bucket in 0..self.num_buckets {
            let mut index = self.backbone[bucket];
            while index != 0 {
                let cell = &self.chain[index as usize];
                self.max_level[bucket] = self.max_level[bucket].max(cell.level);
                index = cell.next;
            }
        }
    }
}

// No NCBI counterpart: the chunks whose reference fold read the diagonal hash (index 0) and those
// of them whose table kept the level bounds (index 1), counted only where LOSAT_X_STATS is set
// (`xstats::on`, `x_count_chunk`) for `print_summary`; they change no value NCBI computes.
static X_HASH_CHUNKS: [std::sync::atomic::AtomicU64; 2] =
    [const { std::sync::atomic::AtomicU64::new(0) }; 2];

/// No NCBI counterpart: counts a chunk whose reference fold reads the diagonal hash, with the
/// level bounds (`bounds`) or without, for `print_summary` (the caller tests `xstats::on`).
pub(super) fn x_count_chunk(bounds: bool) {
    use std::sync::atomic::Ordering::Relaxed;
    X_HASH_CHUNKS[0].fetch_add(1, Relaxed);
    X_HASH_CHUNKS[1].fetch_add(u64::from(bounds), Relaxed);
}

/// EXPERIMENT (LOSAT_X_DIAGLV, LOSAT_X_STATS): the summary line `main` prints at exit once a
/// chunk's reference fold read the diagonal hash: `[X_STATS] DIAGLV hash_chunks=<n>
/// bounds_chunks=<n>`, those chunks and the ones of them that took the level bounds. No NCBI
/// counterpart: it prints counters and changes no value NCBI computes.
pub(super) fn print_summary() {
    use std::sync::atomic::Ordering::Relaxed;
    if !crate::utils::xstats::on() {
        return;
    }
    let [hash, bounds] = X_HASH_CHUNKS.each_ref().map(|c| c.load(Relaxed));
    if hash > 0 {
        crate::report::ostream::diag_line!(
            "[X_STATS] DIAGLV hash_chunks={hash} bounds_chunks={bounds}"
        );
    }
}

/// Tests only: the walks this thread has skipped so far.
#[cfg(test)]
pub(super) fn test_skips() -> u64 {
    TEST_SKIPS.with(|skips| skips.get())
}

#[cfg(test)]
#[path = "x_diag_lv_tests.rs"]
mod tests;
