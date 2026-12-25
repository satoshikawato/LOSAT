//! No NCBI counterpart: an ordered loop whose expensive,
//! pure step is evaluated ahead of the loop by the other threads of the
//! search pool.
//!
//! The pattern in BLAST's gapped stages is
//!
//! ```text
//! for i in 0..n {                      // score order, must stay ordered
//!     if tree.contains(item[i]) { continue; }
//!     let value = align(item[i]);      // expensive, depends on item[i] only
//!     tree.add(value); ...             // changes what later items see
//! }
//! ```
//!
//! Only the owner of the loop (the thread that runs it) looks at the tree and
//! decides what happens to each index, exactly as in the serial loop. What the
//! other threads may do is evaluate `align(item[j])` for indexes the owner has
//! not reached yet. Because that value is a function of the index alone, it
//! does not matter who evaluates it, when, or on which scratch memory: the
//! owner either takes a value that is already there or evaluates it itself,
//! and a value nobody takes is dropped. The schedule therefore changes the
//! running time only.
//!
//! Compared with evaluating a fixed batch in a fork-join region and then
//! consuming it, the helpers here never stop between batches (no wake-up per
//! batch), an expensive index does not hold up the rest of its batch, and the
//! owner never waits idle: while a value it needs is still being produced it
//! evaluates later indexes itself.
//!
//! Two forms of helpers. `with_helpers` runs one helper job per scratch, each held
//! to the loop's end (`Ahead::work`: it waits in `x_idle` while nothing is offered,
//! or, for a ring made by `x_new_leaving`, leaves once every index is claimed).
//! EXPERIMENT (LOSAT_X_BNUNITS, stage D2a): `x_with_units` runs units instead, for
//! blastn's loops on a pool with the switch (`x_bnunits::x_ahead_loop`): a unit is a
//! job of the pool that takes a scratch of the query batch's pool (`XUnitPool`),
//! evaluates the indexes it can claim while there are, gives the scratch back and
//! returns, so that its thread takes other work of the pool; the owner offers units
//! again when `announce` opens new indexes. Neither form changes a value.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,3918-3919,4045-4046,4087-4088
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:375,404-405,509-512,600-601
//! These are the two ordered loops of NCBI (`BLAST_GetGappedScore`, the preliminary
//! gapped extension, and `Blast_TracebackFromHSPList`). Each iteration tests the tree,
//! aligns, and adds to the tree. This module does not change that order. The owner thread
//! still tests and adds in the NCBI order; the other threads only evaluate the
//! alignment call for indexes the owner has not reached, which depends on the index
//! alone. A value nobody takes is dropped. This changes which thread computes a value and
//! when, and nothing else.

use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Mutex, MutexGuard};

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,3918-3919,4045-4046
/// The number of upcoming indexes of the loop above that may be evaluated ahead (the built-in
/// value of the former `LOSAT_X_AHEAD`, which graduated on 2026-10-22). Placement of work only.
pub(crate) const WINDOW: usize = 16;

// No NCBI counterpart: the states of one slot of the look-ahead ring; the slot holds a
// value that NCBI computes inside its loop, computed earlier.
enum State<R> {
    /// Not offered to the helpers, or withdrawn by the owner.
    Closed,
    /// Offered; nobody has started.
    Open,
    /// Being evaluated.
    Running,
    /// Evaluated, not taken yet.
    Ready(R),
}

struct Cell<R> {
    index: usize,
    state: State<R>,
}

// No NCBI counterpart: cache-line padding against false sharing; it does not change any
// value NCBI computes.
#[repr(align(128))]
struct Padded<T>(T);

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,3918-3919,4045-4046
// One slot per upcoming index of this loop (and of the loop of `Blast_TracebackFromHSPList`).
// A slot holds the value of the alignment call for that index. The loop itself and its tree
// operations stay on the owner thread.
pub(crate) struct Ahead<R> {
    /// Ring indexed by `index % window`; the tag says which index a cell is for.
    cells: Box<[Mutex<Cell<R>>]>,
    /// Indexes below this have been offered or closed by the owner.
    announced: Padded<AtomicUsize>,
    /// The loop's length as the owner last gave it (`announce`), `usize::MAX` before.
    total: Padded<AtomicUsize>,
    /// Whether a helper leaves once every index of the loop is claimed (`x_new_leaving`), instead
    /// of waiting for the owner to finish.
    leave: bool,
    /// Whether a wait with nothing to do sleeps after spinning and yielding (`x_new_napping`).
    naps: bool,
    /// The next index a helper looks at.
    cursor: Padded<AtomicUsize>,
    finished: AtomicBool,
    evaluated: AtomicU64,
    taken: AtomicU64,
}

/// Puts an index back to `Open` if its evaluation unwinds, so that the owner
/// evaluates it itself (and meets the same panic) instead of waiting forever.
// No NCBI counterpart: puts a slot back on offer if its evaluation panics, so that the
// owner evaluates it itself; it does not change any value NCBI computes.
struct Reopen<'a, R> {
    cell: &'a Mutex<Cell<R>>,
    index: usize,
    armed: bool,
}

impl<R> Drop for Reopen<'_, R> {
    fn drop(&mut self) {
        if self.armed {
            let mut cell = lock(self.cell);
            if cell.index == self.index && matches!(cell.state, State::Running) {
                cell.state = State::Open;
            }
        }
    }
}

// No NCBI counterpart: a mutex lock that ignores poisoning; it does not change any value
// NCBI computes.
fn lock<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    // No lock is held while user code runs, so poisoning carries no meaning.
    mutex
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
}

impl<R> Ahead<R> {
    // No NCBI counterpart: makes an empty ring of `window` slots; it does not change any value
    // NCBI computes.
    pub(crate) fn new(window: usize) -> Self {
        Self::x_with(window, false, false)
    }

    // No NCBI counterpart: scheduling only. A helper that leaves frees its thread for other work
    // of the pool (another loop's tasks) while the owner takes the last values.
    /// `new(window)` whose helpers leave once every index of the loop is claimed.
    #[cfg_attr(
        not(feature = "parallel"),
        expect(dead_code, reason = "used only with the parallel feature")
    )]
    pub(crate) fn x_new_leaving(window: usize) -> Self {
        Self::x_with(window, true, false)
    }

    // No NCBI counterpart: scheduling only. For a loop whose values take milliseconds (BLASTX's
    // composition redo, `blastx/runtime/kappa_batch.rs`): a helper or the owner that waits sleeps
    // 50 us at a time once it has spun and yielded (`x_idle`), so that a long wait does not keep
    // a core in `sched_yield` (6 to 13 s of system time in 13 to 18 s of wall time, q200k
    // `-use_sw_tback` at BATCH_SIZE 40000 and 32 threads), while a value is ready again within
    // 50 us, little beside one value's time.
    /// `x_new_leaving(window)` whose waits nap.
    #[cfg_attr(
        not(feature = "parallel"),
        expect(dead_code, reason = "used only with the parallel feature")
    )]
    pub(crate) fn x_new_napping(window: usize) -> Self {
        Self::x_with(window, true, true)
    }

    // No NCBI counterpart: scheduling only. For the flow across BLASTX chunks
    // (`blastx/x_subject_flow.rs` `run_chunks`), whose window stops at its chunk's end: at each
    // chunk's end the helpers wait while the chunk's last tasks finish, so its waits nap as
    // `x_new_napping`'s do (spinning, then yielding there held 31 helpers' CPUs at 32 threads
    // beside the threads still searching: fly 2L 50 kb x the fly proteins, 0.55 s of system time
    // against 0.22 s with naps, at the same wall time). Its helpers leave once every task is
    // claimed only where `leave` says so (inside the capped batch flow).
    /// `Ahead` whose waits nap, and whose helpers leave if `leave`.
    #[cfg_attr(
        not(feature = "parallel"),
        expect(dead_code, reason = "used only with the parallel feature")
    )]
    pub(crate) fn x_new_flow_napping(window: usize, leave: bool) -> Self {
        Self::x_with(window, leave, true)
    }

    // No NCBI counterpart: the constructor of the four (scheduling only).
    fn x_with(window: usize, leave: bool, naps: bool) -> Self {
        let window = window.max(2);
        Self {
            cells: (0..window)
                .map(|_| {
                    Mutex::new(Cell {
                        index: usize::MAX,
                        state: State::Closed,
                    })
                })
                .collect(),
            announced: Padded(AtomicUsize::new(0)),
            total: Padded(AtomicUsize::new(usize::MAX)),
            leave,
            naps,
            cursor: Padded(AtomicUsize::new(0)),
            finished: AtomicBool::new(false),
            evaluated: AtomicU64::new(0),
            taken: AtomicU64::new(0),
        }
    }

    fn cell(&self, index: usize) -> &Mutex<Cell<R>> {
        &self.cells[index % self.cells.len()]
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,3878
    /// The owner offers the indexes after the one it is at, in the order of the NCBI loop.
    /// `wanted` is the owner's guess whether an index will reach the alignment call; a wrong
    /// guess costs time only, because the owner decides for each index itself.
    /// Owner, at index `at`: offer the indexes of `[at, at + window)` below
    /// `len` that have not been offered yet. `wanted(j)` is the owner's guess,
    /// with what it knows now, whether index `j` will need its value.
    /// Returns whether at least one new index was opened (`x_announce_while`; the owner of a
    /// loop whose helpers are units offers units then, `x_with_units`).
    pub(crate) fn announce(
        &self,
        at: usize,
        len: usize,
        mut wanted: impl FnMut(usize) -> bool,
    ) -> bool {
        self.x_announce_while(at, len, |next| Some(wanted(next)))
    }

    // No NCBI counterpart (scheduling only): `announce` of a loop of `len` indexes that offers none
    // at or past `until` yet (the flow across BLASTX chunks offers the tasks of the loop's chunk
    // only, `blastx/x_subject_flow.rs` `run_chunks`). Helpers that leave do so once
    // every index below `len` is claimed, as with `announce`.
    #[cfg_attr(
        not(any(feature = "parallel", test)),
        expect(dead_code, reason = "used only with the parallel feature or tests")
    )]
    pub(crate) fn x_announce_until(
        &self,
        at: usize,
        until: usize,
        len: usize,
        mut wanted: impl FnMut(usize) -> bool,
    ) {
        self.x_announce_while(at, len, |next| (next < until).then(|| wanted(next)));
    }

    // No NCBI counterpart (scheduling only): `announce` whose guess may also say "not yet"
    // (`guess(j)` = `None`): the offers stop at that index, which with the later ones stays
    // unoffered until a later call, made when the owner knows more, offers or closes it (the
    // composition redo's matches redone ahead, `blastx/runtime/kappa_batch.rs`, which stops where
    // only its matches still on offer would end the redo early). The loop's length stays `len`, so
    // helpers that leave wait while the offers are stopped. `announce` and `x_announce_until` are
    // this loop with a guess that says "not yet" never or from `until` on. Returns whether at least
    // one new index was opened.
    pub(crate) fn x_announce_while(
        &self,
        at: usize,
        len: usize,
        mut guess: impl FnMut(usize) -> Option<bool>,
    ) -> bool {
        self.total.0.store(len, Ordering::Release);
        let end = at.saturating_add(self.cells.len()).min(len);
        let mut next = self.announced.0.load(Ordering::Relaxed);
        let mut opened = false;
        while next < end {
            let state = match guess(next) {
                Some(true) => {
                    opened = true;
                    State::Open
                }
                Some(false) => State::Closed,
                None => return opened,
            };
            // The cell's previous index is below `at`: the owner is done with it.
            *lock(self.cell(next)) = Cell { index: next, state };
            next += 1;
            self.announced.0.store(next, Ordering::Release);
        }
        opened
    }

    // No NCBI counterpart (scheduling only): number of announced indexes not yet claimed.
    #[cfg(feature = "parallel")]
    pub(crate) fn open_count(&self) -> usize {
        let cursor = self.cursor.0.load(Ordering::SeqCst);
        let announced = self.announced.0.load(Ordering::SeqCst);
        announced.saturating_sub(cursor)
    }

    // No NCBI counterpart (scheduling only): indexes of the loop not yet claimed.
    #[cfg(feature = "parallel")]
    pub(crate) fn remaining(&self) -> usize {
        self.total
            .0
            .load(Ordering::Acquire)
            .saturating_sub(self.cursor.0.load(Ordering::Acquire))
    }

    // No NCBI counterpart (scheduling only): `claim` of a look-ahead unit (`x_with_units`), none
    // once the loop has ended.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn x_claim_live(&self) -> Option<usize> {
        if self.finished.load(Ordering::Acquire) {
            return None;
        }
        self.claim()
    }

    // No NCBI counterpart: a helper takes the next offered index; which thread evaluates an
    // index does not change its value.
    pub(crate) fn claim(&self) -> Option<usize> {
        let mut next = self.cursor.0.load(Ordering::Relaxed);
        loop {
            if next >= self.announced.0.load(Ordering::Acquire) {
                return None;
            }
            match self.cursor.0.compare_exchange_weak(
                next,
                next + 1,
                Ordering::AcqRel,
                Ordering::Relaxed,
            ) {
                Ok(_) => return Some(next),
                Err(now) => next = now,
            }
        }
    }

    /// No NCBI counterpart: runs the alignment call of the NCBI loop for an index ahead of the
    /// owner. The call depends on the index alone, so the value is the one the owner would get.
    /// Evaluates `index` if it is still on offer.
    pub(crate) fn evaluate<S>(
        &self,
        index: usize,
        scratch: &mut S,
        compute: &impl Fn(usize, &mut S) -> R,
    ) {
        let cell = self.cell(index);
        {
            let mut cell = lock(cell);
            if cell.index != index || !matches!(cell.state, State::Open) {
                return;
            }
            cell.state = State::Running;
        }
        let mut reopen = Reopen {
            cell,
            index,
            armed: true,
        };
        let value = compute(index, scratch);
        reopen.armed = false;
        self.evaluated.fetch_add(1, Ordering::Relaxed);
        let mut cell = lock(cell);
        // The owner may have moved on and reused the cell for a later index.
        if cell.index == index && matches!(cell.state, State::Running) {
            cell.state = State::Ready(value);
        }
    }

    /// No NCBI counterpart: the helper loop (scheduling of independent work); it does not
    /// change any value NCBI computes.
    /// Helper thread: evaluate offered indexes until the owner is done.
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        expect(
            dead_code,
            reason = "used only where the helper pool runs (parallel, and wasm-threads on wasm32)"
        )
    )]
    pub(crate) fn work<S>(&self, scratch: &mut S, compute: &impl Fn(usize, &mut S) -> R) {
        let mut idle = 0u32;
        while !self.finished.load(Ordering::Acquire) {
            match self.claim() {
                Some(index) => {
                    idle = 0;
                    self.evaluate(index, scratch, compute);
                }
                None => {
                    // Every index below `total` is claimed: no later one will be offered.
                    if self.leave
                        && self.cursor.0.load(Ordering::Acquire)
                            >= self.total.0.load(Ordering::Acquire)
                    {
                        return;
                    }
                    self.x_idle(&mut idle);
                }
            }
        }
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3918-3919
    /// The tree test said "contained", so NCBI does not call the aligner for this index. The
    /// owner withdraws the index from the helpers.
    /// Owner: index `index` does not need its value.
    pub(crate) fn skip(&self, index: usize) {
        let mut cell = lock(self.cell(index));
        if cell.index == index && matches!(cell.state, State::Open) {
            cell.state = State::Closed;
        }
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3918-3921,4045-4046
    /// Called by the owner at the point where NCBI calls the aligner, after the tree test has
    /// said "not contained". The owner uses a helper's value for this index, or computes it
    /// itself.
    /// Owner: the value of `index` if a helper has produced it or is producing
    /// it. `None` means nobody has started; the owner then evaluates it itself.
    pub(crate) fn take<S>(
        &self,
        index: usize,
        scratch: &mut S,
        compute: &impl Fn(usize, &mut S) -> R,
    ) -> Option<R> {
        self.take_or(index, scratch, compute, || false)
    }

    /// No NCBI counterpart (scheduling only): `take`, except that while a helper is producing
    /// `index` and no index of this loop is left to claim, the owner calls `help_other` to run one
    /// unit of another active loop instead of idling.
    pub(crate) fn take_or<S>(
        &self,
        index: usize,
        scratch: &mut S,
        compute: &impl Fn(usize, &mut S) -> R,
        mut help_other: impl FnMut() -> bool,
    ) -> Option<R> {
        let cell = self.cell(index);
        let mut idle = 0u32;
        loop {
            {
                let mut cell = lock(cell);
                if cell.index != index {
                    return None;
                }
                match std::mem::replace(&mut cell.state, State::Closed) {
                    State::Ready(value) => {
                        self.taken.fetch_add(1, Ordering::Relaxed);
                        return Some(value);
                    }
                    State::Running => cell.state = State::Running,
                    State::Open | State::Closed => return None,
                }
            }
            // A helper is producing this value: do useful work meanwhile.
            match self.claim() {
                Some(other) => {
                    idle = 0;
                    self.evaluate(other, scratch, compute);
                }
                None if help_other() => {
                    idle = 0;
                }
                None => self.x_idle(&mut idle),
            }
        }
    }

    // No NCBI counterpart (scheduling only): one step of a wait with nothing to claim, of a helper
    // (`work`) or of the owner (`take`): spin, then yield; with `naps` (`x_new_napping`,
    // `x_new_flow_napping`), after 64 yields, sleep 50 us at a time. A wasm thread keeps
    // yielding: `std::thread::sleep` panics under the browser's WASI shim
    // (`blastn/blast_engine/x_bnstream.rs`, `pause`).
    fn x_idle(&self, idle: &mut u32) {
        *idle = idle.saturating_add(1);
        if *idle < 128 {
            std::hint::spin_loop();
        } else if !self.naps || *idle < 128 + 64 || cfg!(target_arch = "wasm32") {
            std::thread::yield_now();
        } else {
            std::thread::sleep(std::time::Duration::from_micros(50));
        }
    }

    // No NCBI counterpart: tells the helpers that the loop has ended; it does not change any
    // value NCBI computes.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn finish(&self) {
        self.finished.store(true, Ordering::Release);
    }

    /// No NCBI counterpart: counters for LOSAT_X_STATS; they do not change any value NCBI
    /// computes.
    /// (values evaluated ahead of the owner, values the owner took)
    pub(crate) fn counts(&self) -> (u64, u64) {
        (
            self.evaluated.load(Ordering::Relaxed),
            self.taken.load(Ordering::Relaxed),
        )
    }
}

// No NCBI counterpart: ends the helpers when the loop exits, also on a panic.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct Finish<'a, R>(&'a Ahead<R>);

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl<R> Drop for Finish<'_, R> {
    fn drop(&mut self) {
        self.0.finish();
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,3918-3919,4087-4088
/// `body` is this loop, run in the NCBI order on the calling thread. The other threads of
/// the pool only evaluate values ahead; they never touch the tree or the result list.
/// Runs `body` (the ordered loop) on this thread while one helper per scratch
/// runs on the other threads of the pool this thread belongs to. Without a
/// pool, or with `ahead == None`, this is just `body()`. EXPERIMENT (LOSAT_X_BNUNITS): each
/// helper job counts its thread helping in `idle` from its start to its return (`Ahead::work`
/// waits in `x_idle`, never in a wait that runs other jobs, so the thread is not free before).
pub(crate) fn with_helpers<R, S, T>(
    ahead: Option<&Ahead<R>>,
    idle: Option<&crate::utils::threading::XIdle>,
    scratches: impl IntoIterator<Item = S>,
    compute: &(impl Fn(usize, &mut S) -> R + Sync),
    body: impl FnOnce() -> T,
) -> T
where
    R: Send,
    S: Send,
{
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if let Some(ahead) = ahead {
        // Outside a pool `in_place_scope` would start Rayon's global pool.
        if rayon::current_thread_index().is_some() {
            return rayon::in_place_scope(|scope| {
                // Set when the loop is over, also when it unwinds: the scope
                // waits for the helpers.
                let _finish = Finish(ahead);
                // A helper that starts on this thread (inside a wait of the pool in `body`, which
                // takes this thread's own tasks first) would wait for the loop's end on the loop's
                // own thread, so it does nothing there. No such wait is known in the bodies (the
                // table builds of BLASTX's flow across chunks run on a build board,
                // `x_clut_par.rs`); this keeps one, should it come, from deadlocking.
                let owner = rayon::current_thread_index();
                let mut spawned = false;
                for mut scratch in scratches {
                    scope.spawn(move |_| {
                        if rayon::current_thread_index() != owner {
                            let _x_helping = idle.map(crate::utils::threading::XIdle::helping);
                            ahead.work(&mut scratch, compute);
                        }
                    });
                    spawned = true;
                }
                if spawned {
                    crate::utils::threading::x_flow_wake();
                }
                body()
            });
        }
    }
    let _ = (ahead, idle, scratches, compute);
    body()
}

// No NCBI counterpart (scheduling only): EXPERIMENT (LOSAT_X_BNUNITS, stage D2a).
/// The scratches of one query batch's look-ahead units (`x_with_units`): a unit takes one at its
/// first claim and gives it back at its end, and one is made only when none is free, so that no
/// more are made than units hold at once, at most one per thread of the pool (a unit makes no pool
/// call, so no unit runs inside another on one thread). `made` counts those made (a scratch of a
/// unit whose evaluation unwinds is dropped with it).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) struct XUnitPool<P> {
    free: Mutex<Vec<P>>,
    made: AtomicUsize,
    make: fn() -> P,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl<P> XUnitPool<P> {
    /// An empty pool whose scratches `make` makes.
    pub(crate) fn new(make: fn() -> P) -> Self {
        XUnitPool {
            free: Mutex::new(Vec::new()),
            made: AtomicUsize::new(0),
            make,
        }
    }

    fn take(&self) -> P {
        if let Some(scratch) = lock(&self.free).pop() {
            return scratch;
        }
        self.made.fetch_add(1, Ordering::Relaxed);
        (self.make)()
    }

    fn give(&self, scratch: P) {
        lock(&self.free).push(scratch);
    }

    /// The scratches made so far.
    pub(crate) fn made(&self) -> usize {
        self.made.load(Ordering::Relaxed)
    }
}

// No NCBI counterpart (scheduling only): counts one more unit live if fewer than `cap` are.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_unit_enter(live: &AtomicUsize, cap: usize) -> bool {
    let mut now = live.load(Ordering::SeqCst);
    loop {
        if now >= cap {
            return false;
        }
        match live.compare_exchange_weak(now, now + 1, Ordering::SeqCst, Ordering::SeqCst) {
            Ok(_) => return true,
            Err(seen) => now = seen,
        }
    }
}

// No NCBI counterpart (scheduling only): gives back a unit's count of `live` (`x_unit`), also when
// its evaluation unwinds.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct XUnitLeave<'a>(&'a AtomicUsize);

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl Drop for XUnitLeave<'_> {
    fn drop(&mut self) {
        self.0.fetch_sub(1, Ordering::SeqCst);
    }
}

/// No NCBI counterpart (scheduling only): one look-ahead unit (`x_with_units`), a job of the pool
/// counted in `live` by the offer that spawned it. It evaluates the indexes it can claim while
/// there are, with a scratch of `pool`, counting its thread helping in `idle` meanwhile, gives the
/// scratch back and returns when none is claimable, so that its thread takes other work. An offer
/// made after its last claim may have seen it live and spawned none: after it leaves `live` it
/// looks again (the fences make the owner see it gone or this see the new indexes) and takes such
/// indexes up itself while fewer than `units` units are live.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_unit<R, P>(
    ahead: &Ahead<R>,
    pool: &XUnitPool<P>,
    idle: Option<&crate::utils::threading::XIdle>,
    live: &AtomicUsize,
    units: usize,
    compute: &impl Fn(usize, &mut P) -> R,
) {
    loop {
        {
            let _leave = XUnitLeave(live);
            if let Some(first) = ahead.x_claim_live() {
                let _x_helping = idle.map(crate::utils::threading::XIdle::helping);
                let mut scratch = pool.take();
                let mut next = Some(first);
                while let Some(index) = next {
                    ahead.evaluate(index, &mut scratch, compute);
                    next = ahead.x_claim_live();
                }
                pool.give(scratch);
            }
        }
        std::sync::atomic::fence(Ordering::SeqCst);
        if ahead.finished.load(Ordering::Acquire)
            || ahead.open_count() == 0
            || !x_unit_enter(live, units)
        {
            return;
        }
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,3918-3919,4087-4088
/// `body` is this loop, run in the NCBI order on the calling thread, as in `with_helpers`; the
/// other threads only evaluate values ahead. EXPERIMENT (LOSAT_X_BNUNITS, stage D2a): the helpers
/// are units (`x_unit`), not jobs held to the loop's end. `body` gets the offer, which it calls
/// when it opened new indexes (`announce` returned `true`): the offer spawns units while fewer
/// than the open indexes and than `units` (the pool's other threads) are live, each a job of the
/// pool that evaluates claimable indexes with a scratch of `pool` and returns when none is left,
/// so that no thread waits in `x_idle` for the loop while the pool has other work. The owner never
/// waits for a unit to start: an index nobody took it evaluates itself (`take`). Outside a pool,
/// or with `units == 0`, this is `body` with an offer that does nothing.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) fn x_with_units<R, P, T>(
    ahead: &Ahead<R>,
    pool: &XUnitPool<P>,
    idle: Option<&crate::utils::threading::XIdle>,
    units: usize,
    compute: &(impl Fn(usize, &mut P) -> R + Sync),
    body: impl FnOnce(&dyn Fn()) -> T,
) -> T
where
    R: Send,
    P: Send,
{
    // Outside a pool `in_place_scope` would start Rayon's global pool.
    if units == 0 || rayon::current_thread_index().is_none() {
        return body(&|| {});
    }
    let live = AtomicUsize::new(0);
    let live = &live;
    rayon::in_place_scope(|scope| {
        // Set when the loop is over, also when it unwinds: the units stop claiming, and the scope
        // waits for those still running.
        let _finish = Finish(ahead);
        let offer = || {
            std::sync::atomic::fence(Ordering::SeqCst);
            let want = ahead.open_count().min(units);
            let mut spawned = false;
            while x_unit_enter(live, want) {
                scope.spawn(move |_| x_unit(ahead, pool, idle, live, units, compute));
                spawned = true;
            }
            if spawned {
                crate::utils::threading::x_flow_wake();
            }
        };
        body(&offer)
    })
}

#[cfg(test)]
#[path = "xahead_tests.rs"]
mod tests;
