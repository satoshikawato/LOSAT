//! The BLASTX lookup tables' pool (LOSAT_X_BXPOOLN1): the vectors of a table and the temporaries of
//! its build, handed from one unit of a search to the next, and the neighbour lists all builds share.
//!
//! No NCBI counterpart (buffer reuse and one memo for all threads; the table is the one
//! `x_build_direct` builds). NCBI builds a BLASTX table with calloc'd vectors and frees them with the
//! search (blast_aalookup.c BlastAaLookupTableNew / BlastAaLookupFinalize, cited in
//! `x_lut_direct.rs`). LOSAT builds one per query batch or chunk (a unit) searched side by side; a
//! thread's glibc arena keeps what the thread allocated after it is freed, so every building thread
//! kept a table's worth (3-6 MiB with the build's counts, exact backbone and its own neighbour memo).
//! So the builds read one set of neighbour lists shared by all threads (`XSharedLists`, filled as a
//! thread's memo is), take the table's vectors from the tables dropped before (`x_give_back_pooled`)
//! and the build's counts and exact backbone from the builds before (`XBuildTemps`), each cleared and
//! zero-filled to the sizes of the new table as calloc gives them. The values written are those of
//! `x_build_direct`; in diagnostics mode the reference builder runs, without the pool.
//!
//! A unit is counted from before its build until its table is dropped (`XBxUnit`, also when a panic
//! unwinds), and one rule holds at every thread count: the kept sets of table vectors, and those of
//! build temporaries, are at most *the most units ever alive side by side, less one*, and the sets
//! over that are freed. Units that run side by side hand their sets on: the pool keeps, for the
//! units after them, every set but the last one given back when none is alive, and the kept pages
//! stay resident. Where one unit is alive at a time (a search on one thread) nothing is kept: each
//! build's temporaries are freed with the build and each table with its unit, as NCBI does, into
//! the heap of the one thread, whose next build, composition-based statistics and traceback use the
//! memory again. A new set is calloc'd and a set over the rule is freed as any other vector is.
//!
//! The count is the process's, not a search's, and it only grows: after a search whose units ran
//! side by side the pool keeps its sets until the process ends, as it did before the rule. A host
//! that runs k one-thread searches at the same time has k units alive and keeps up to k - 1 sets.
//! With `LOSAT_X_BXPOOLN1=0` the pool keeps every set: at one thread a table and its build's
//! temporaries then stay through the end of each query batch (the composition-based statistics and
//! the traceback), which takes its memory on top (AP027131 against the 543 proteins of AP027133 at
//! one thread: a peak `RssAnon` of 14.8-15.3 MB, 13.5 without).

use super::*;
use std::sync::atomic::{AtomicPtr, Ordering};

// No NCBI counterpart (buffer reuse only).
/// The units alive, the most ever alive side by side and the sets kept for the units after them,
/// under one lock: the counts and what they allow to keep are read and written together.
struct XBxSets {
    units: usize,
    side: usize,
    temps: Vec<XBuildTemps>,
    tables: Vec<XAaVectors>,
    counts: XBxCounts,
}

/// No NCBI counterpart: the `[X_STATS] BXPOOL` line's numbers (`x_bx_pool_print_summary`), one
/// addition for a build or a dropped table: the units, the sets taken by a build, the sets freed
/// because the pool keeps no more, and the most sets of one kind kept at a time.
#[derive(Clone, Copy, Default)]
struct XBxCounts {
    units: u64,
    taken: u64,
    freed: u64,
    most: usize,
}

/// No NCBI counterpart: the pool of a process (a unit test has its own).
pub(super) struct XBxPool {
    sets: std::sync::Mutex<XBxSets>,
    /// Whether every set is kept (`LOSAT_X_BXPOOLN1=0`).
    keeps_all: fn() -> bool,
}

// No NCBI counterpart: the pool of the searches.
static X_BX_POOL: XBxPool = XBxPool::new(|| {
    static ALL: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ALL.get_or_init(|| !crate::utils::xswitch::on("LOSAT_X_BXPOOLN1"))
});

impl XBxPool {
    pub(super) const fn new(keeps_all: fn() -> bool) -> Self {
        Self {
            sets: std::sync::Mutex::new(XBxSets {
                units: 0,
                side: 0,
                temps: Vec::new(),
                tables: Vec::new(),
                counts: XBxCounts {
                    units: 0,
                    taken: 0,
                    freed: 0,
                    most: 0,
                },
            }),
            keeps_all,
        }
    }

    /// A unit, alive until the returned token is dropped.
    pub(super) fn x_unit(&'static self) -> XBxUnit {
        let mut sets = x_pool_lock(&self.sets);
        sets.units += 1;
        sets.side = sets.side.max(sets.units);
        sets.counts.units += 1;
        XBxUnit { pool: self }
    }

    // `change` made to the sets under the lock, then the rule: the sets over the most units ever
    // alive side by side, less one, are freed after the lock (their free may unmap them). A set
    // given back before a second unit was ever alive is freed; the unit that then runs beside the
    // first makes its own.
    fn x_settle(&self, change: impl FnOnce(&mut XBxSets)) {
        let mut sets = x_pool_lock(&self.sets);
        change(&mut sets);
        let keep = if (self.keeps_all)() {
            usize::MAX
        } else {
            sets.side.saturating_sub(1)
        };
        // The sets given back first go first: a build takes the last ones.
        let temps = sets.temps.len().saturating_sub(keep);
        let tables = sets.tables.len().saturating_sub(keep);
        let over = (
            sets.temps.drain(..temps).collect::<Vec<_>>(),
            sets.tables.drain(..tables).collect::<Vec<_>>(),
        );
        sets.counts.freed += (temps + tables) as u64;
        sets.counts.most = sets
            .counts
            .most
            .max(sets.temps.len())
            .max(sets.tables.len());
        drop(sets);
        drop(over);
    }
}

// No NCBI counterpart (buffer reuse only).
/// A pooled unit: a query batch or chunk whose lookup table is being built or is alive. Made before
/// the build and kept with the table (`blastx/x_seed_scan.rs` `XKeptPresence`), so that it is
/// dropped with the table, or by the unwinding where the build or the search panics.
pub(crate) struct XBxUnit {
    pool: &'static XBxPool,
}

/// The unit of a BLASTX table about to be built: a pooled one, or none in diagnostics mode (the
/// reference builder runs, whose tables are freed).
pub(crate) fn x_bx_unit() -> Option<XBxUnit> {
    (!diagnostics_enabled()).then(|| X_BX_POOL.x_unit())
}

impl Drop for XBxUnit {
    fn drop(&mut self) {
        self.pool.x_settle(|sets| sets.units -= 1);
    }
}

impl XBxUnit {
    /// The temporaries of a build before, or new ones.
    pub(super) fn x_take_temps(&self) -> XBuildTemps {
        let mut sets = x_pool_lock(&self.pool.sets);
        let taken = sets.temps.pop();
        sets.counts.taken += u64::from(taken.is_some());
        taken.unwrap_or_default()
    }

    /// Keeps `temps` for the build of a unit after this one, or frees them (`XBxPool::x_settle`).
    pub(super) fn x_give_temps(&self, temps: XBuildTemps) {
        self.pool.x_settle(|sets| sets.temps.push(temps));
    }

    // A set holds the vectors of one width (`x_give_back_pooled`, `x_give_back_pooled16`), and the
    // build leaves the sets of the other width in the pool.
    /// The kept set a build of width `C` takes, the last one given back by a table of that width, or
    /// an empty one.
    pub(super) fn x_take_vectors<C: XVec>(&self) -> XAaVectors {
        let mut sets = x_pool_lock(&self.pool.sets);
        let vectors = x_take_kept_from::<C>(&mut sets.tables);
        sets.counts.taken += u64::from(!vectors.is_empty());
        vectors
    }

    /// `own` or the overflow vector of a kept set that fits a table of `n` hits better
    /// ([`x_fitting_overflow`]).
    pub(super) fn x_fitting_overflow<C: XVec>(&self, own: &mut Vec<C::Hit>, n: usize) {
        x_fitting_overflow::<C>(&mut x_pool_lock(&self.pool.sets).tables, own, n);
    }

    // The unit's drop frees the sets the pool does not keep, this one's among them.
    fn x_end(self, vectors: XAaVectors) {
        if !vectors.is_empty() {
            x_pool_lock(&self.pool.sets).tables.push(vectors);
        }
    }

    /// The units alive, the kept build temporaries and the kept sets of table vectors.
    #[cfg(test)]
    pub(super) fn x_state(pool: &XBxPool) -> (usize, usize, usize) {
        let sets = x_pool_lock(&pool.sets);
        (sets.units, sets.temps.len(), sets.tables.len())
    }
}

// No NCBI counterpart: buffer reuse (the pooled build); NCBI frees the vectors.
/// Ends `unit`, whose `table` is dropped: its backbone, overflow and pv vectors are kept for the
/// build of a unit after it, or freed (the table is left empty).
pub(crate) fn x_give_back_pooled(table: &mut BlastAaLookupTable, unit: XBxUnit) {
    unit.x_end(XAaVectors {
        backbone: std::mem::take(&mut table.backbone).into_vec(),
        overflow: std::mem::take(&mut table.overflow).into_vec(),
        pv: std::mem::take(&mut table.pv),
        ..XAaVectors::default()
    });
}

// No NCBI counterpart: buffer reuse (the pooled build); NCBI frees the vectors.
/// [`x_give_back_pooled`] for a table of 16-bit hits (its padding goes with its vectors).
pub(crate) fn x_give_back_pooled16(table: &mut BlastAaLookupTable<BackboneCell16>, unit: XBxUnit) {
    unit.x_end(XAaVectors {
        backbone16: std::mem::take(&mut table.backbone).into_vec(),
        overflow16: std::mem::take(&mut table.overflow).into_vec(),
        pv: std::mem::take(&mut table.pv),
        ..XAaVectors::default()
    });
}

/// The `[X_STATS] BXPOOL units= side= taken= freed= most= left=` line (printed by `main` at exit) with
/// `LOSAT_X_STATS`, when a pooled table was built: `XBxCounts`, the most units
/// ever alive side by side, and the sets the pool still keeps.
// No NCBI counterpart: prints counters; it does not change any value NCBI computes.
pub(crate) fn x_bx_pool_print_summary() {
    if std::env::var_os("LOSAT_X_STATS").is_none() {
        return;
    }
    let sets = x_pool_lock(&X_BX_POOL.sets);
    let (counts, side, left) = (sets.counts, sets.side, sets.temps.len() + sets.tables.len());
    drop(sets);
    let XBxCounts {
        units,
        taken,
        freed,
        most,
    } = counts;
    if units > 0 {
        crate::report::ostream::diag_line!(
            "[X_STATS] BXPOOL units={units} side={side} taken={taken} freed={freed} most={most} left={left}"
        );
    }
}

// No NCBI counterpart (memoised neighbour lists shared by threads, `XNeighborMemo` otherwise).
/// The neighbour lists of one (matrix, threshold, word length, alphabet) setting, by source cell,
/// made by the first build that needs each: a pointer a cell, null until its list is made, so that
/// the cells start as zero pages. A list is one allocation: its length, then its target cells
/// ([`XSharedLists::x_start`]).
pub(super) struct XSharedLists(Box<[AtomicPtr<u16>]>);

impl XSharedLists {
    pub(super) fn new(cells: usize) -> Self {
        // SAFETY: zero bytes are a null `AtomicPtr` (it has the representation of `*mut u16`).
        Self(unsafe { Box::new_zeroed_slice(cells).assume_init() })
    }

    /// The vector a list is appended to: the place of its length.
    fn x_start() -> Vec<u16> {
        let mut list = Vec::with_capacity(4);
        list.push(0);
        list
    }

    /// The list of cell `idx`, if it was made.
    #[inline(always)]
    pub(super) fn get(&self, idx: usize) -> Option<&[u16]> {
        // Acquire: the entries written before the pointer was stored are seen.
        let list = self.0[idx].load(Ordering::Acquire);
        // SAFETY: a cell's pointer is null or a list `get_or_make` stored, which lives, unchanged,
        // until `self` is dropped.
        (!list.is_null()).then(|| unsafe { Self::x_list(list) })
    }

    /// The list of cell `idx`; where it was not made, the vector `make` returns for
    /// [`Self::x_start`]'s with the list's entries appended. Two threads may make the same list
    /// (each a function of the cell's word alone): one is kept.
    #[inline(always)]
    pub(super) fn get_or_make(
        &self,
        idx: usize,
        make: impl FnOnce(Vec<u16>) -> Box<[u16]>,
    ) -> &[u16] {
        match self.get(idx) {
            Some(list) => list,
            None => self.x_keep(idx, make(Self::x_start())),
        }
    }

    /// Keeps `made` (its first entry the place of its length) as the list of cell `idx`, unless
    /// another thread stored one meanwhile.
    fn x_keep(&self, idx: usize, mut made: Box<[u16]>) -> &[u16] {
        // At most one entry a cell of a 16-bit backbone index, less than 65,536 cells
        // (`compute_backbone_size` of 28 letters).
        made[0] = u16::try_from(made.len() - 1).expect("a neighbour list has at most 65,535 cells");
        let made = Box::into_raw(made).cast::<u16>();
        let kept = match self.0[idx].compare_exchange(
            std::ptr::null_mut(),
            made,
            Ordering::AcqRel,
            Ordering::Acquire,
        ) {
            Ok(_) => made,
            Err(other) => {
                // SAFETY: `made` was not stored, so nothing else has it.
                unsafe { Self::x_free(made) };
                other
            }
        };
        // SAFETY: as in `get`.
        unsafe { Self::x_list(kept) }
    }

    /// # Safety
    /// `list` must be a list `x_keep` made that lives, unchanged, as long as the returned slice.
    #[inline(always)]
    unsafe fn x_list<'a>(list: *const u16) -> &'a [u16] {
        // SAFETY: (caller) the first entry is the number of the entries after it.
        unsafe { std::slice::from_raw_parts(list.add(1), usize::from(*list)) }
    }

    /// # Safety
    /// `list` must be a list `x_keep` made that nothing reads any more.
    unsafe fn x_free(list: *mut u16) {
        // SAFETY: (caller) `list` came from `Box::into_raw` of a slice of its length and one entry.
        drop(unsafe {
            Box::from_raw(std::ptr::slice_from_raw_parts_mut(
                list,
                usize::from(*list) + 1,
            ))
        });
    }
}

impl Drop for XSharedLists {
    fn drop(&mut self) {
        for list in &mut self.0 {
            let list = *list.get_mut();
            if !list.is_null() {
                // SAFETY: a stored list, freed once: `self` is being dropped.
                unsafe { Self::x_free(list) };
            }
        }
    }
}
