//! No NCBI counterpart (scheduling only): a board of the open look-ahead loops
//! (`utils::xahead::Ahead`) of one search, whose indexes free threads of the pool evaluate:
//! BLASTX's composition redo (one board per run, `blastx/runtime/x_redo_board.rs`) and, with
//! LOSAT_X_BNUNITS, blastn's two ordered loops of a chunk (one board per query batch,
//! `blastn/blast_engine/x_bnunits.rs`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3448-3451,3499-3502
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,4087-4088
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:375,600-601
//! These are the loops that NCBI runs on one thread (the redo of `Blast_RedoAlignmentCore_MT` per
//! thread, `BLAST_GetGappedScore` and `Blast_TracebackFromHSPList`). Their owner still walks each
//! in NCBI's order (`xahead.rs`); this board only decides which thread evaluates an index ahead of
//! the owner, and when, which does not change its value.
//!
//! # How
//!
//! Each active loop registers its look-ahead ring and a step (claim one index of that ring and
//! evaluate it) on the board, and leaves the step's lifetime bounded by `XAheadGuard` (the same
//! lifetime proof as `utils::xitems::XSet` / `XOwned`). BLASTX's loops, whose indexes take
//! milliseconds (`run_one`, `spawn_helper`):
//! - Each helper job keeps claiming open indexes across all registered loops (re-picking the open
//!   loop with the most remaining unclaimed indexes and re-checking the holds before every index)
//!   and returns to Rayon as soon as nothing is open or a hold is out; after it leaves it looks
//!   once more (a SeqCst fence pairs it with the announcer's) and queues a successor if an index is
//!   open.
//! - The owner of a loop offers helpers (`XAheadBoard::spawn_helper`) when it opened new indexes:
//!   up to the lesser of the open indexes over all loops and `threads - 1` helpers are queued or
//!   running at once.
//! - While a hold is out (`XAheadBoard::x_hold`; BLASTX: a query batch spawned and not yet
//!   started), helper jobs exit without re-spawning, so that pool threads pick up the waiting work
//!   first; the last hold's release spawns helpers again.
//! - When a loop's owner waits in `Ahead::take_or` with nothing left to claim in its own ring, it
//!   calls `XAheadBoard::run_one(Some(&own_set))` to evaluate one index of another registered loop
//!   instead of idling (and never calls `rayon::yield_now`, which could start another loop on its
//!   stack).
//!
//! blastn's loops, whose indexes take about a microsecond (`x_run_loop`), share none of that per
//! index:
//! - An offer spawns a helper job only for an idle thread of the pool (`XIdle::try_take`: one token
//!   per job, which the job takes up), and none while there is something to claim (`to_claim`: a
//!   chunk or a subject, which is shared without loss; a value made ahead may be dropped).
//! - The job stays on one loop (`Ahead::x_work_until`) with one count and one scratch: it claims
//!   the ring's indexes without the board's lock and waits where none is open, until the loop ends
//!   (then it takes the open loop with the most indexes left, else it ends) or there is something
//!   to claim (then it ends, and its thread is back in the loop it came from, which claims).
//! - The owner evaluates only its own loop's indexes while it waits.
//!
//! Both:
//! - The scratch an evaluation needs is kept in thread-indexed slots on the board
//!   (`x_seed_slot`, `x_take_slot`), one per pool thread, and is used by whichever loop that thread
//!   evaluates next, so that the scratches grown by all concurrent loops number at most one per
//!   pool thread, none migrating across threads or glibc arenas (a thread outside the pool's
//!   indexes, or one whose slot is taken, uses a list off the slots).

#[cfg(any(not(target_arch = "wasm32"), feature = "wasm-threads"))]
use crate::utils::threading::{XIdle, XToken};
use crate::utils::xahead::Ahead;
use std::any::Any;
use std::marker::PhantomData;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock};

/// Lock-free progress queries of a look-ahead ring registered on `XAheadBoard`.
pub(crate) trait XAheadQueue: Send + Sync {
    /// Whether an announced index has not yet been claimed.
    fn has_open(&self) -> bool {
        self.open_count() > 0
    }
    /// Number of announced indexes not yet claimed.
    fn open_count(&self) -> usize;
    /// Total indexes of the loop not yet claimed.
    fn remaining(&self) -> usize;
    /// Whether the loop's owner is done with it (`Finish`, blastn's loops; `x_pick_loop` asks it).
    #[cfg(any(not(target_arch = "wasm32"), feature = "wasm-threads"))]
    fn x_ended(&self) -> bool;
}

impl<R: Send> XAheadQueue for Ahead<R> {
    fn open_count(&self) -> usize {
        Ahead::open_count(self)
    }

    fn remaining(&self) -> usize {
        Ahead::remaining(self)
    }

    #[cfg(any(not(target_arch = "wasm32"), feature = "wasm-threads"))]
    fn x_ended(&self) -> bool {
        self.x_finished()
    }
}

type StepFn<'a> = dyn Fn() -> bool + Sync + 'a;

/// One active loop registered on `XAheadBoard`.
pub(crate) struct XAheadSet {
    queue: *const (dyn XAheadQueue + 'static),
    step: *const StepFn<'static>,
    closing: AtomicBool,
    active: Mutex<usize>,
    all_done: Condvar,
    panic: Mutex<Option<Box<dyn Any + Send>>>,
}

// SAFETY: `step` is a `Sync` closure called only while `active` holds a count acquired before
// `closing` is set; `XAheadGuard::drop` sets `closing` under `active` and blocks until `active`
// returns to 0 before the owner's stack frame can return or unwind. `queue` (`Sync`) is read only
// under the board's `sets` lock while the set is in `sets`, and `XAheadGuard::drop` removes it
// under that lock first.
unsafe impl Send for XAheadSet {}
unsafe impl Sync for XAheadSet {}

struct XAheadActive<'a>(&'a XAheadSet);

impl Drop for XAheadActive<'_> {
    fn drop(&mut self) {
        let mut active = self.0.active.lock().unwrap_or_else(|e| e.into_inner());
        *active -= 1;
        if *active == 0 && self.0.closing.load(Ordering::Acquire) {
            self.0.all_done.notify_all();
        }
    }
}

impl XAheadSet {
    fn try_enter(&self) -> Option<XAheadActive<'_>> {
        let mut active = self.active.lock().unwrap_or_else(|e| e.into_inner());
        if self.closing.load(Ordering::Acquire) {
            return None;
        }
        *active += 1;
        Some(XAheadActive(self))
    }

    /// The ring's progress queries; called only under the board's `sets` lock while this set is
    /// in `sets`.
    fn queue(&self) -> &dyn XAheadQueue {
        // SAFETY: see `unsafe impl Send for XAheadSet`: the caller holds `sets`, from which
        // `XAheadGuard::drop` removes this set before the queue's frame can end.
        unsafe { &*self.queue }
    }

    /// Runs one step of this loop if it is still open; catches any panic for the owner.
    fn try_step(&self) -> bool {
        self.x_try_step().unwrap_or(false)
    }

    /// `try_step`, with what the step returned (`None`: the loop was closed, or the step
    /// panicked).
    fn x_try_step(&self) -> Option<bool> {
        let _active = self.try_enter()?;
        match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            // SAFETY: `_active` keeps `XAheadGuard::drop` from returning until this call ends.
            unsafe { (*self.step)() }
        })) {
            Ok(ran) => Some(ran),
            Err(payload) => {
                // Close this set immediately so `run_one` never re-selects a panicking closure
                // (even if the panic occurred before `claim()` advanced the cursor).
                self.closing.store(true, Ordering::Release);
                self.panic
                    .lock()
                    .unwrap_or_else(|e| e.into_inner())
                    .get_or_insert(payload);
                None
            }
        }
    }
}

/// Owner's lifetime guard for a registered `XAheadSet`.
pub(crate) struct XAheadGuard<'a, W> {
    board: Arc<XAheadBoard<W>>,
    set: Arc<XAheadSet>,
    _step: PhantomData<&'a StepFn<'a>>,
}

impl<W> XAheadGuard<'_, W> {
    /// The registered set handle (passed as `exclude` to `XAheadBoard::run_one`).
    pub(crate) fn set(&self) -> &Arc<XAheadSet> {
        &self.set
    }

    /// Deregisters the set, waits for every active helper step to finish, and returns the first
    /// helper panic (if any).
    pub(crate) fn finish(self) -> Option<Box<dyn Any + Send>> {
        let set = Arc::clone(&self.set);
        drop(self);
        let panic = set.panic.lock().unwrap_or_else(|e| e.into_inner()).take();
        panic
    }
}

impl<W> Drop for XAheadGuard<'_, W> {
    fn drop(&mut self) {
        {
            let mut sets = self.board.sets.lock().unwrap_or_else(|e| e.into_inner());
            sets.retain(|entry| !Arc::ptr_eq(entry, &self.set));
        }
        self.board.registered.fetch_sub(1, Ordering::Release);
        let mut active = self.set.active.lock().unwrap_or_else(|e| e.into_inner());
        self.set.closing.store(true, Ordering::Release);
        while *active > 0 {
            active = self
                .set
                .all_done
                .wait(active)
                .unwrap_or_else(|e| e.into_inner());
        }
    }
}

/// Cache-line-padded per-thread scratch slot so each pool thread reuses its own scratch without
/// contending on a shared pool mutex or migrating allocations across glibc arenas.
#[repr(align(128))]
struct PaddedSlot<W>(Mutex<Option<W>>);

impl<W> PaddedSlot<W> {
    #[inline]
    fn lock(&self) -> std::sync::MutexGuard<'_, Option<W>> {
        self.0.lock().unwrap_or_else(|e| e.into_inner())
    }
}

/// RAII guard borrowing a scratch of `XAheadBoard` for one evaluation (`x_take_slot`); it goes
/// back to the slot of the thread that took it (or, that slot being full or the thread outside the
/// slots, to the list off the slots) at the drop, unless the thread unwinds.
pub(crate) struct XSlotted<'a, W> {
    board: &'a XAheadBoard<W>,
    slot: Option<usize>,
    worker: Option<W>,
}

impl<W> XSlotted<'_, W> {
    /// The borrowed scratch.
    pub(crate) fn get_mut(&mut self) -> &mut W {
        self.worker
            .as_mut()
            .expect("pooled redo worker present until drop")
    }
}

impl<W> Drop for XSlotted<'_, W> {
    fn drop(&mut self) {
        if let Some(worker) = self.worker.take() {
            if !std::thread::panicking() {
                if let Some(tid) = self.slot {
                    if let Some(slot) = self.board.thread_workers.get().and_then(|s| s.get(tid)) {
                        let mut guard = slot.lock();
                        if guard.is_none() {
                            *guard = Some(worker);
                            return;
                        }
                    }
                }
                self.board
                    .fallback_workers
                    .lock()
                    .unwrap_or_else(|e| e.into_inner())
                    .push(worker);
            }
        }
    }
}

/// A hold on the board's helpers (`XAheadBoard::x_hold`): while one is out, helper jobs leave
/// without re-spawning and no offer spawns one; the last one's drop spawns helpers again.
pub(crate) struct XHelperHold<W: Send + 'static>(Arc<XAheadBoard<W>>);

impl<W: Send + 'static> Drop for XHelperHold<W> {
    fn drop(&mut self) {
        if self.0.holds.fetch_sub(1, Ordering::SeqCst) == 1 {
            self.0.spawn_helper();
        }
    }
}

/// The board of the active look-ahead loops of one search, with one scratch slot (`W`) per thread
/// of its pool.
pub(crate) struct XAheadBoard<W> {
    sets: Mutex<Vec<Arc<XAheadSet>>>,
    thread_workers: OnceLock<Box<[PaddedSlot<W>]>>,
    fallback_workers: Mutex<Vec<W>>,
    registered: AtomicUsize,
    helpers: helper_spawn::XHelperCounts,
    holds: AtomicUsize,
    /// the helper jobs that the offers of blastn's loops spawned (`x_offer`; tests)
    #[cfg(test)]
    x_jobs: AtomicUsize,
}

impl<W> Default for XAheadBoard<W> {
    fn default() -> Self {
        XAheadBoard {
            sets: Mutex::default(),
            thread_workers: OnceLock::new(),
            fallback_workers: Mutex::default(),
            registered: AtomicUsize::default(),
            helpers: helper_spawn::XHelperCounts::default(),
            holds: AtomicUsize::default(),
            #[cfg(test)]
            x_jobs: AtomicUsize::default(),
        }
    }
}

impl<W> XAheadBoard<W> {
    pub(crate) fn new() -> Self {
        Self::default()
    }

    fn thread_slots(&self) -> &[PaddedSlot<W>] {
        self.thread_workers.get_or_init(|| {
            (0..rayon::current_num_threads())
                .map(|_| PaddedSlot(Mutex::new(None)))
                .collect::<Vec<_>>()
                .into_boxed_slice()
        })
    }

    #[inline]
    fn current_thread_slot(&self) -> Option<(usize, &PaddedSlot<W>)> {
        let tid = rayon::current_thread_index()?;
        let slot = self.thread_slots().get(tid)?;
        Some((tid, slot))
    }

    /// Puts `make()` into the current pool thread's slot if that slot is still empty (otherwise
    /// `make` is not called, so what it would move in is dropped with it).
    pub(crate) fn x_seed_slot(&self, make: impl FnOnce() -> W) {
        if let Some((_, slot)) = self.current_thread_slot() {
            let mut guard = slot.lock();
            if guard.is_none() {
                *guard = Some(make());
            }
        }
    }

    /// Borrows this thread's scratch (`make(Some(..))` rebinds it, `make(None)` builds one), taken
    /// from its slot (off the pool's threads: from the list off the slots), back on drop.
    pub(crate) fn x_take_slot(&self, make: impl FnOnce(Option<W>) -> W) -> XSlotted<'_, W> {
        let (slot, existing) = if let Some((tid, slot)) = self.current_thread_slot() {
            (Some(tid), slot.lock().take())
        } else {
            let popped = self
                .fallback_workers
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .pop();
            (None, popped)
        };
        XSlotted {
            board: self,
            slot,
            worker: Some(make(existing)),
        }
    }

    /// Calls `f` on every scratch not borrowed now: the thread slots', then the list off the slots.
    pub(crate) fn x_each_slot(&self, mut f: impl FnMut(&mut W)) {
        for slot in self
            .thread_workers
            .get()
            .into_iter()
            .flat_map(|slots| slots.iter())
        {
            if let Some(worker) = slot.lock().as_mut() {
                f(worker);
            }
        }
        for worker in self
            .fallback_workers
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .iter_mut()
        {
            f(worker);
        }
    }

    /// Frees every scratch not borrowed now (a search that ends before its last queued helper job,
    /// which holds the board: `x_bnunits::XUnits`).
    // (blastn's batch board is made only in a pool build)
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(crate) fn x_clear_slots(&self) {
        for slot in self
            .thread_workers
            .get()
            .into_iter()
            .flat_map(|slots| slots.iter())
        {
            drop(slot.lock().take());
        }
        self.fallback_workers
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .clear();
    }

    /// The list off the slots (tests).
    #[cfg(test)]
    pub(crate) fn x_off_slots(&self) -> std::sync::MutexGuard<'_, Vec<W>> {
        self.fallback_workers
            .lock()
            .unwrap_or_else(|e| e.into_inner())
    }

    /// Claims and evaluates one index from the registered loop (excluding `exclude`) with the most
    /// remaining unclaimed indexes. Returns `true` if an index ran.
    pub(crate) fn run_one(&self, exclude: Option<&Arc<XAheadSet>>) -> bool {
        let min_sets = usize::from(exclude.is_some()) + 1;
        if self.registered.load(Ordering::Acquire) < min_sets {
            return false;
        }
        loop {
            let best = {
                let sets = self.sets.lock().unwrap_or_else(|e| e.into_inner());
                sets.iter()
                    .filter(|set| {
                        !exclude.is_some_and(|ex| Arc::ptr_eq(ex, set))
                            && !set.closing.load(Ordering::Acquire)
                            && set.queue().has_open()
                    })
                    .max_by_key(|set| set.queue().remaining())
                    .cloned()
            };
            let Some(set) = best else {
                return false;
            };
            if set.try_step() {
                return true;
            }
        }
    }
}

impl<W: Send + 'static> XAheadBoard<W> {
    /// Takes a hold on the helpers (see `XHelperHold`) until the returned guard drops.
    pub(crate) fn x_hold(self: &Arc<Self>) -> XHelperHold<W> {
        self.holds.fetch_add(1, Ordering::SeqCst);
        XHelperHold(Arc::clone(self))
    }

    /// Registers an active loop on the board until the returned `XAheadGuard` drops: `queue` is
    /// its ring's progress, `step` claims and evaluates one of its indexes (`false`: none
    /// claimed).
    ///
    /// Callers must let the returned `XAheadGuard` drop (never `mem::forget` it), just as with
    /// `utils::xitems::XSet`, so `step` and `queue` are never used after their stack frame exits.
    pub(crate) fn register<'a>(
        self: &Arc<Self>,
        queue: &'a (dyn XAheadQueue + 'a),
        step: &'a StepFn<'a>,
    ) -> XAheadGuard<'a, W> {
        // SAFETY: `XAheadGuard::drop` takes the set out of `sets` (under the lock its queue is read
        // under), then sets `closing` and waits for `active == 0`, before the caller's frame can
        // exit or unwind, so neither pointer is dereferenced past its lifetime.
        let queue: *const (dyn XAheadQueue + 'static) = unsafe { std::mem::transmute(queue) };
        let step: *const StepFn<'static> = unsafe { std::mem::transmute(step) };
        let set = Arc::new(XAheadSet {
            queue,
            step,
            closing: AtomicBool::new(false),
            active: Mutex::new(0),
            all_done: Condvar::new(),
            panic: Mutex::new(None),
        });
        self.sets
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .push(Arc::clone(&set));
        self.registered.fetch_add(1, Ordering::Release);
        XAheadGuard {
            board: Arc::clone(self),
            set,
            _step: PhantomData,
        }
    }

    /// Ensures helper jobs are queued on the current Rayon pool while open indexes exist and no
    /// hold is out (no-op on single-threaded `wasm32` targets).
    pub(crate) fn spawn_helper(self: &Arc<Self>) {
        Self::spawn_helpers(self);
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,3918-3919,4087-4088
    /// `body` is this loop, run in NCBI's order on the calling thread (`xahead.rs`); the board's
    /// helpers only evaluate its values ahead. EXPERIMENT (LOSAT_X_BNUNITS, blastn's loops,
    /// `x_bnunits::x_ahead_loop`): registers the loop `ahead` on the board for the length of `body`,
    /// with a step that is a helper's whole stay on it: this thread's scratch (`make` builds one
    /// where the thread's slot has none) and `Ahead::x_work_until`, until the loop ends or
    /// `to_claim` says that there is something to claim. `body` gets the offer, which it calls when
    /// it opened new indexes (`announce` returned `true`): helper jobs for the threads idle in
    /// `idle` (`x_offer`), none while there is something to claim; one load where no thread is
    /// idle. The calling thread counts busy meanwhile. The owner never waits for a helper to start
    /// (an index nobody took it evaluates itself), and at the end only for the index a helper is
    /// at: `Finish` ends every wait of a helper before the guard waits for the helpers to leave. A
    /// helper's panic comes out of this call after `body` returns (the index it panicked on went
    /// back on offer, so the owner met it too unless the loop no longer needed it).
    #[cfg(any(not(target_arch = "wasm32"), feature = "wasm-threads"))]
    pub(crate) fn x_run_loop<R: Send, T>(
        self: &Arc<Self>,
        ahead: &Ahead<R>,
        idle: &Arc<XIdle>,
        to_claim: &(impl Fn() -> bool + Sync),
        make: &(impl Fn() -> W + Sync),
        compute: &(impl Fn(usize, &mut W) -> R + Sync),
        body: impl FnOnce(&dyn Fn()) -> T,
    ) -> T {
        let _owner = idle.busy();
        let stay = || -> bool {
            if to_claim() {
                return false;
            }
            let mut scratch = self.x_take_slot(|existing| existing.unwrap_or_else(make));
            ahead.x_work_until(scratch.get_mut(), compute, to_claim)
        };
        let guard = self.register(ahead, &stay);
        // (dropped before `guard`, also when `body` unwinds)
        let finish = crate::utils::xahead::Finish(ahead);
        let offer = || {
            if idle.idle() > 0 && !to_claim() {
                self.x_offer(idle, guard.set(), ahead.open_count());
            }
        };
        let out = body(&offer);
        drop(finish);
        if let Some(panic) = guard.finish() {
            std::panic::resume_unwind(panic);
        }
        out
    }

    /// Spawns a helper job on the current Rayon pool for each idle thread that `idle` gives a token
    /// of, at most `open` (the loop's indexes opened and not claimed) and `threads - 1`. A job
    /// starts on the loop `home`.
    #[cfg(any(not(target_arch = "wasm32"), feature = "wasm-threads"))]
    fn x_offer(self: &Arc<Self>, idle: &Arc<XIdle>, home: &Arc<XAheadSet>, open: usize) {
        // (closed: a helper's evaluation panicked)
        if home.closing.load(Ordering::Acquire) || rayon::current_thread_index().is_none() {
            return;
        }
        let mut spawned = false;
        for _ in 0..open.min(rayon::current_num_threads().saturating_sub(1)) {
            let Some(promise) = XPromise::take(idle) else {
                break;
            };
            #[cfg(test)]
            self.x_jobs.fetch_add(1, Ordering::SeqCst);
            let (board, home) = (Arc::clone(self), Arc::clone(home));
            rayon::spawn(move || promise.keep(|| board.x_help_loops(home)));
            spawned = true;
        }
        if spawned {
            crate::utils::threading::x_flow_wake();
        }
    }

    /// A helper job's run: its stay on `home`, then, as long as a loop ended (not: something can be
    /// claimed), on the open loop with the most indexes left.
    #[cfg(any(not(target_arch = "wasm32"), feature = "wasm-threads"))]
    fn x_help_loops(&self, home: Arc<XAheadSet>) {
        let mut next = Some(home);
        while let Some(set) = next {
            if set.x_try_step() == Some(false) {
                return;
            }
            next = self.x_pick_loop();
        }
    }

    /// The open loop with the most indexes left, if one has any (a loop whose owner is done, and is
    /// about to take it off the board, is not open).
    #[cfg(any(not(target_arch = "wasm32"), feature = "wasm-threads"))]
    fn x_pick_loop(&self) -> Option<Arc<XAheadSet>> {
        let sets = self.sets.lock().unwrap_or_else(|e| e.into_inner());
        sets.iter()
            .filter(|set| {
                !set.closing.load(Ordering::Acquire)
                    && !set.queue().x_ended()
                    && set.queue().remaining() > 0
            })
            .max_by_key(|set| set.queue().remaining())
            .cloned()
    }
}

/// The token of an idle thread (`XIdle::try_take`) on its way to the helper job that takes it up:
/// the job is the pool's, not a scope's, so it may start after the search that spawned it has
/// ended, and holds the count its token is of.
#[cfg(any(not(target_arch = "wasm32"), feature = "wasm-threads"))]
struct XPromise {
    // (before `idle`: a token that no job took up goes back before the count is let go)
    token: Option<XToken<'static>>,
    idle: Arc<XIdle>,
}

#[cfg(any(not(target_arch = "wasm32"), feature = "wasm-threads"))]
impl XPromise {
    fn take(idle: &Arc<XIdle>) -> Option<Self> {
        let token = idle.try_take()?;
        // SAFETY: only the lifetime changes. The token borrows the `XIdle` in the `Arc`, whose
        // place is fixed and which `idle` below keeps alive: the token drops before it (field
        // order), and so does the count it becomes (`keep`: a local, before the parameter).
        let token = unsafe { std::mem::transmute::<XToken<'_>, XToken<'static>>(token) };
        Some(XPromise {
            token: Some(token),
            idle: Arc::clone(idle),
        })
    }

    /// The helper job: `work` with this thread counted helping (`XToken::take_up`). A thread
    /// counted already is not the idle one that was promised (it runs this job inside a wait of a
    /// chunk's stage, which a stay on a loop would hold up): the token goes back, and a later offer
    /// takes it again.
    fn keep(mut self, work: impl FnOnce()) {
        if self.idle.depth_here() > 0 {
            return;
        }
        let _helping = self.token.take().map(XToken::take_up);
        work();
    }
}

#[cfg(not(all(target_arch = "wasm32", not(feature = "wasm-threads"))))]
mod helper_spawn {
    use super::XAheadBoard;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Arc;

    #[derive(Default)]
    pub(super) struct XHelperCounts {
        pub(super) queued: AtomicUsize,
        pub(super) running: AtomicUsize,
    }

    impl<W: Send + 'static> XAheadBoard<W> {
        fn has_any_open(&self) -> bool {
            self.sets
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .iter()
                .any(|set| !set.closing.load(Ordering::Acquire) && set.queue().has_open())
        }

        fn run_helper(self: &Arc<Self>) {
            struct RunningGuard<'a, W>(&'a XAheadBoard<W>);
            impl<W> Drop for RunningGuard<'_, W> {
                fn drop(&mut self) {
                    self.0.helpers.running.fetch_sub(1, Ordering::SeqCst);
                }
            }
            self.helpers.running.fetch_add(1, Ordering::SeqCst);
            let guard = RunningGuard(&**self);
            self.helpers.queued.fetch_sub(1, Ordering::SeqCst);
            while self.holds.load(Ordering::SeqCst) == 0 && self.run_one(None) {}
            drop(guard);
            // Pairs with the fence in `spawn_helpers`: either the announcer sees this job gone
            // and queues another, or this job sees the index it announced.
            std::sync::atomic::fence(Ordering::SeqCst);
            if self.holds.load(Ordering::SeqCst) == 0 && self.has_any_open() {
                self.spawn_helper();
            }
        }

        /// Ensures helper jobs are queued on the current Rayon pool (up to the lesser of open
        /// indexes and `threads - 1`) while open indexes exist and no hold is out.
        pub(super) fn spawn_helpers(board: &Arc<XAheadBoard<W>>) {
            // The announcer's store of a new index (`Ahead::announce`, `Ahead::x_announce_while`,
            // Release) comes before the loads of the helper counts below; with the fence in
            // `run_helper` either side sees the other's write (store-buffer pattern). The fence
            // stays on this path so the other users of `Ahead` keep a plain store per index.
            std::sync::atomic::fence(Ordering::SeqCst);
            if rayon::current_thread_index().is_none() || board.holds.load(Ordering::SeqCst) > 0 {
                return;
            }
            let max_helpers = rayon::current_num_threads().saturating_sub(1);
            if max_helpers == 0
                || board.helpers.queued.load(Ordering::SeqCst)
                    + board.helpers.running.load(Ordering::SeqCst)
                    >= max_helpers
            {
                return;
            }
            let total_open: usize = board
                .sets
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .iter()
                .filter(|set| !set.closing.load(Ordering::Acquire))
                .map(|set| set.queue().open_count())
                .sum();
            let want = total_open.min(max_helpers);
            if want == 0 {
                return;
            }
            let mut spawned = false;
            loop {
                let queued = board.helpers.queued.load(Ordering::SeqCst);
                let running = board.helpers.running.load(Ordering::SeqCst);
                if queued + running >= want || board.holds.load(Ordering::SeqCst) > 0 {
                    break;
                }
                if board
                    .helpers
                    .queued
                    .compare_exchange(queued, queued + 1, Ordering::SeqCst, Ordering::SeqCst)
                    .is_err()
                {
                    continue;
                }
                let next = Arc::clone(board);
                rayon::spawn(move || {
                    next.run_helper();
                });
                spawned = true;
            }
            if spawned {
                crate::utils::threading::x_flow_wake();
            }
        }
    }
}

#[cfg(all(target_arch = "wasm32", not(feature = "wasm-threads")))]
mod helper_spawn {
    use super::XAheadBoard;
    use std::sync::Arc;

    #[derive(Default)]
    pub(super) struct XHelperCounts;

    impl<W: Send + 'static> XAheadBoard<W> {
        /// No-op on single-threaded `wasm32` targets without `wasm-threads`.
        pub(super) fn spawn_helpers(b: &Arc<XAheadBoard<W>>) {
            let _ = &b.helpers;
        }
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
#[path = "xahead_board_tests.rs"]
mod tests;
