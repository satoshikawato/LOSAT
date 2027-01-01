//! EXPERIMENT (LOSAT_X_BNSTREAM): the subjects of a subject set searched by the threads of
//! the search pool, each subject claimed once in OID order, and the results handed over in OID
//! order while the threads go on with the next subjects (by the owner thread with
//! `LOSAT_X_BNHANDANY=0`; by default by one of the threads, at first the one that
//! calls the pass, below). A thread claims a subject only while it is fewer than `window` subjects
//! past the last one handed over, so that at most `window` subjects' results wait to be handed
//! over (no block ends at which the threads wait for the slowest subject of the block).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1427
//! The hand-over keeps the order of NCBI's one-thread loop, so the hit lists are the same.
//!
//! With `assist` (the `-db` path, LOSAT_X_BNDBSTREAM, `database/x_db_stream.rs`), a thread that
//! waits (a helper for room in the window, the owner for the next result) first runs a pending
//! job of the pool (`rayon::yield_now`), so that the chunks of a long subject that another
//! thread's search hands out (a nested parallel stage) are searched by the waiting threads too, as
//! the idle workers of a `par_iter` would; it spins or sleeps only when no job is pending. The jobs
//! it can run are those nested stages' (the loops are broadcast jobs, which no other thread runs),
//! and they end on their own.
//!
//! No item is searched before every thread has started its loop (`wait_for_every_loop`): a
//! thread also runs its own broadcast job inside a wait for a nested job, so a loop started after
//! the thread took a job of an item's nested stage would run above that unfinished job.
//!
//! EXPERIMENT (LOSAT_X_BNHANDANY, a switch of the strict set: on unless it is `0`): no thread is
//! the owner. One of the threads hands over the result at the start of the window and those after it
//! while they are there (`Window::hand_over_ready`; one thread at a time holds the hand-over,
//! `handing`, and looks again after it lets go, so that a result stored meanwhile by a thread that
//! found it held is not left behind). The hand-over belongs to the thread that calls the
//! pass, and then to the one that held it last. Another thread takes it only where that can give a
//! thread an item to claim: where it finds the window full, or, while the window does not reach the
//! last item, after an item it claimed half a window ahead (`Window::hands_over`). The thread that
//! holds it when no item is left hands over the rest. With 336,000 short subjects the hit lists went
//! from core to core for every one of them. With a first holder left to chance they grew in the heap
//! of another thread in every pass. Where a thread also took the hand-over with no item left, or
//! half a window ahead in a window that held every item (a database of a few blocks), they grew in
//! the heaps of several threads in one pass. Every thread runs the loop of the helpers
//! (`Window::participant`):
//! a thread with no item to claim runs a pending job of the pool whatever `assist` says, else
//! sleeps until the window moves (`Window::sleep`: the thread that hands items over wakes it, once
//! for a run of results that are there, and nobody while no thread waits, `Window::wake_for_items`;
//! the sleep ends after 20 us, doubling up to 1 ms, without a wakeup; the same wait in native
//! builds and in the threaded Wasm module, `nap`), and a thread that finds no item left leaves the
//! pass (a free worker of the pool), but the one that holds the hand-over, which stays until every
//! item is handed over. The items, the window, the order of the hand-over and the
//! values handed over are those of the owner's loop; only the thread that calls `hand_over`
//! changes, which was already whichever thread started its broadcast job first. With `=0` the owner
//! hands over and waits for the next result by spinning and yielding (`Window::owner`), as before.
//!
//! A result can have work that needs no order: a long sequence's chunks are checked in ordinal order
//! against the history of NCBI's one-thread table, but the merge of their lists, the filters and the
//! `-ungapped` finish read that sequence only (`diag_spec.rs`). The hand-over has three steps for such
//! an item (`InOrder`): it is settled in item order, by the thread that holds the hand-over;
//! finished by any thread, several items at once (`Window::finish_open`); and saved in item order, again
//! by the thread that holds the hand-over. Items after it are settled while its finish runs, and wait
//! with it in their slots: the window and its bound count from the last item saved. A thread of the
//! pass takes an open finish before it claims an item, and a job of the pool for each one brings
//! the threads that left the pass. With no item left to claim, any thread of the pass settles such
//! items before it takes a finish or leaves (`Window::settle_last`), so that no finish waits for the
//! thread that held the hand-over. Every other item is settled and saved in one step, as the whole
//! hand-over did, while no earlier one waits for its finish.
//!
//! EXPERIMENT (LOSAT_X_BNUNITS, stage D1): with the batch's registry (`Window::units`,
//! `x_bnunits::XUnits`), a participant runs a pending job of the pool before it claims an item
//! while a subject's chunk claims have a claimant job spawned and not yet started
//! (`XUnits::claims_open`, `x_bnunits::x_claim_chunks`; with none, it claims first, as without
//! the registry) and, with nothing to do, waits on the registry's wakeup (`XUnits::wait`, at most
//! 1 ms; `Window::wake` wakes it too) in place of `Window::sleep`; the owner and the helpers of
//! LOSAT_X_BNHANDANY=0 run pending jobs where they find no item to claim, whatever `assist` says.
//! The window is one of the registry's sources of items to claim (`Window::source`, stage D2d): on
//! until its last item is claimed, but off while a thread has found it full for `X_FULL_TURNS`
//! looks (the first look with LOSAT_X_BNHANDANY=0) and on again when it moves, so that the
//! look-ahead helpers (`x_bnunits::x_ahead_loop`), pending jobs that run in
//! `Window::participant`'s wait, leave their loop when the window moves, and their thread claims.

use std::collections::VecDeque;
use std::sync::atomic::{fence, AtomicBool, AtomicUsize, Ordering};
use std::sync::{Mutex, OnceLock};

/// No NCBI counterpart (scheduling only): whether LOSAT_X_BNHANDANY is on (a strict-set switch:
/// on unless it is `0`).
pub(super) fn x_bn_hand_any() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNHANDANY"))
}

use crate::utils::xahead::Padded;

/// No NCBI counterpart (scheduling only): what narrows a window while many bytes of results wait
/// to be handed over. Past `floor` items after the last one handed over, an item is claimed only
/// while `waiting_bytes` (kept by the caller) is at most `max_bytes`. The item at the start of the
/// window is always within `floor`, so it is always claimed and handed over (by the owner, or
/// with LOSAT_X_BNHANDANY by a thread that finds the window full, if none did before, or with no
/// item left by the thread that holds the hand-over).
pub(super) struct WaitingBound<'a> {
    pub(super) floor: usize,
    pub(super) waiting_bytes: &'a AtomicUsize,
    pub(super) max_bytes: usize,
}

/// No NCBI counterpart (scheduling only): the hand-over in item order of results `R` of items `I` (an
/// index, or a database's ordinal id). A closure hands each item over at once.
pub(super) trait InOrder<I, R>: Send {
    /// An item that is settled and not yet saved.
    type Settled: Send;
    type Finish: Finish<I, R, Self::Settled>;

    /// What finishes the items whose `settle_next` says so.
    fn finisher(&self) -> Self::Finish;

    /// Settles and saves item `i`: every item before it is saved, and it has no finish.
    fn hand_over(&mut self, i: I, found: R);

    /// What of item `i` needs the items before it settled: what is left of it, and whether that has
    /// work for `finisher`.
    fn settle_next(&mut self, i: I, found: R) -> (Self::Settled, bool);

    /// Saves item `i`, finished: every item before it is saved.
    fn save(&mut self, i: I, settled: Self::Settled);
}

/// No NCBI counterpart (scheduling only): the work of settled items that needs no order: any thread,
/// several items at once.
pub(super) trait Finish<I, R, U>: Sync + Send {
    /// Whether `found` has such work, and so goes through `InOrder::settle_next`.
    fn has_finish(&self, found: &R) -> bool;

    fn finish(&self, i: I, settled: &mut U);
}

/// The items of a closure have no finish.
pub(super) struct NoFinish;

impl<I, R> Finish<I, R, std::convert::Infallible> for NoFinish {
    fn has_finish(&self, _: &R) -> bool {
        false
    }

    fn finish(&self, _: I, settled: &mut std::convert::Infallible) {
        match *settled {}
    }
}

impl<I, R, F: FnMut(I, R) + Send + ?Sized> InOrder<I, R> for F {
    type Settled = std::convert::Infallible;
    type Finish = NoFinish;

    fn finisher(&self) -> NoFinish {
        NoFinish
    }

    fn hand_over(&mut self, i: I, found: R) {
        self(i, found);
    }

    fn settle_next(&mut self, _: I, _: R) -> (Self::Settled, bool) {
        unreachable!("no item has a finish")
    }

    fn save(&mut self, _: I, settled: Self::Settled) {
        match settled {}
    }
}

/// No NCBI counterpart (scheduling only): hands `results`, all there, over in item order from this
/// thread of the pool (the drivers without a window): the finishes of the items that have one run on
/// the pool once every item is settled.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) fn hand_over_all<R, H: InOrder<usize, R> + ?Sized>(results: Vec<R>, steps: &mut H) {
    use rayon::prelude::*;
    let finish = steps.finisher();
    let mut waiting = Vec::new();
    for (i, found) in results.into_iter().enumerate() {
        if waiting.is_empty() && !finish.has_finish(&found) {
            steps.hand_over(i, found);
        } else {
            waiting.push((i, steps.settle_next(i, found)));
        }
    }
    waiting.par_iter_mut().for_each(|(i, (settled, open))| {
        if *open {
            finish.finish(*i, settled);
        }
    });
    for (i, (settled, _)) in waiting {
        steps.save(i, settled);
    }
}

/// No NCBI counterpart: what a slot of the window holds.
enum Stored<R, U> {
    /// An item's search result.
    Found(R),
    /// An item settled, and finished where it has a finish, that waits for its turn.
    Settled(U),
}

/// No NCBI counterpart (scheduling only): the items settled past the last one saved. Written only
/// where an item has a finish.
struct Ahead {
    /// The items searched that have a finish and are not settled.
    unsettled: AtomicUsize,
    /// The items settled, where that is more than `Window::handed`.
    settled: AtomicUsize,
    /// The finishes that no thread has taken (`Window::open`).
    open: AtomicUsize,
    /// A job of the pool left an open finish alone (`Window::ticket`).
    declined: AtomicBool,
}

/// No NCBI counterpart (scheduling only): the steps of a pass's hand-over, one thread at a time, its
/// finisher, and the start of a job of the pool that takes an open finish (`Window::ticket`; none
/// outside a pool, where the thread that settles an item finishes it).
struct InTurn<'h, R, H: InOrder<usize, R> + ?Sized> {
    steps: Mutex<&'h mut H>,
    finish: H::Finish,
    start_job: Option<&'h (dyn Fn() + Sync)>,
}

impl<'h, R, H: InOrder<usize, R> + ?Sized> InTurn<'h, R, H> {
    fn new(steps: &'h mut H) -> Self {
        Self {
            finish: steps.finisher(),
            steps: Mutex::new(steps),
            start_job: None,
        }
    }
}

/// No NCBI counterpart (scheduling only): items `0..n`, the next one to claim, the count the
/// pass has handed over, and a ring of `window` slots for the results waiting to be handed over
/// (item `i` in slot `i % window`). `next` and `handed` are written for every item (and, with
/// LOSAT_X_BNHANDANY, `handing`; `wakes`, `waiting` and `sleepers` while a thread waits), and
/// every thread reads `n`, `window` and the addresses of the slots for every item: the counters
/// have cache lines of their own, so that a write does not take those fields from the threads'
/// caches, wherever the window lies on the stack.
struct Window<'a, R, U> {
    n: usize,
    window: usize,
    assist: bool,
    bound: Option<WaitingBound<'a>>,
    next: Padded<AtomicUsize>,
    handed: Padded<AtomicUsize>,
    /// The items settled and not saved (module documentation).
    ahead: Padded<Ahead>,
    /// The settled items whose finish no thread has taken, oldest first.
    open: Mutex<VecDeque<(usize, U)>>,
    slots: Vec<Mutex<Option<Stored<R, U>>>>,
    ready: Vec<AtomicBool>,
    failed: AtomicBool,
    /// LOSAT_X_BNHANDANY: a thread holds the hand-over (`hand_over_ready`).
    handing: Padded<AtomicBool>,
    /// LOSAT_X_BNHANDANY: the thread of the pass that held the hand-over last (its index in the
    /// pool; at first the thread that calls the pass, `drive`), with which it stays (`hands_over`).
    holder: Padded<AtomicUsize>,
    /// LOSAT_X_BNHANDANY: advances whenever a sleeping thread may find something new (an item to
    /// claim or none left, `wake_for_items`, a last result for the holder of the hand-over,
    /// `wake_holder`, or a failed search).
    wakes: Padded<AtomicUsize>,
    /// LOSAT_X_BNHANDANY: the threads of the pass between a look that found no item to claim, or a
    /// pending job they ran in place of an item, and their next item (`participant`): while there
    /// is none, handing results over writes and reads no line that every claim uses
    /// (`wake_for_items`).
    waiting: Padded<AtomicUsize>,
    /// LOSAT_X_BNHANDANY: the threads in `sleep`, and their count.
    sleepers: Padded<AtomicUsize>,
    parked: Mutex<Vec<std::thread::Thread>>,
    /// EXPERIMENT (LOSAT_X_BNUNITS, stage D1): the batch's registry (`x_bnunits::XUnits`), with
    /// which a thread of the pass runs a pending job of the pool before it claims an item while a
    /// subject's chunk claims are open (`XUnits::claims_open`), and sleeps until the registry or
    /// the window wakes it (`Window::participant`).
    units: Option<&'a super::x_bnunits::XUnits>,
    /// EXPERIMENT (LOSAT_X_BNUNITS, stage D2d): the window as a source of items to claim
    /// (`XUnits::pass_source`), on a pool with the registry (`drive`).
    source: Option<super::x_bnunits::XSource<'a>>,
}

/// No NCBI counterpart (scheduling only): the turns for which a thread that finds the window full
/// (`Window::participant`) looks again before it turns the window's source off (`XSource`) and takes
/// a pending job, and those for which it looks after that before it sleeps. With many short items the
/// window is full for a moment again and again; a source that went off each time came on again with
/// the next hand-over and woke every thread that waited (336,000 short subjects at 16 threads: 0.6 %
/// of the cycles).
const X_FULL_TURNS: u32 = 64;

/// No NCBI counterpart: what a claim found.
enum Claim {
    Item(usize),
    Full,
    Done,
}

// No NCBI counterpart: marks the window as failed if a search unwinds, so that the owner stops
// waiting for its result (with LOSAT_X_BNHANDANY, so that the threads of the pass leave).
struct Searching<'a, 'b, R, U: Send> {
    window: &'a Window<'b, R, U>,
    done: bool,
}

impl<R, U: Send> Drop for Searching<'_, '_, R, U> {
    fn drop(&mut self) {
        if !self.done {
            self.window.failed.store(true, Ordering::Release);
            self.window.wake();
        }
    }
}

// No NCBI counterpart (LOSAT_X_BNHANDANY): marks the window as failed if `hand_over` unwinds, so
// that the threads of the pass leave; the hand-over stays held, so no thread calls `hand_over`
// again.
struct Handing<'a, 'b, R, U: Send> {
    window: &'a Window<'b, R, U>,
    done: bool,
}

impl<R, U: Send> Drop for Handing<'_, '_, R, U> {
    fn drop(&mut self) {
        if !self.done {
            self.window.failed.store(true, Ordering::SeqCst);
            self.window.wake();
        }
    }
}

// No NCBI counterpart: when the owner leaves its loop (at the end, or unwinding), the helpers
// that wait for room in the window stop waiting.
struct Closing<'a, 'b, R, U: Send>(&'a Window<'b, R, U>);

impl<R, U: Send> Drop for Closing<'_, '_, R, U> {
    fn drop(&mut self) {
        self.0.failed.store(true, Ordering::Release);
    }
}

// No NCBI counterpart (LOSAT_X_BNHANDANY): a thread counted in `Window::waiting`, until it drops.
struct Waiting<'a>(&'a AtomicUsize);

impl<'a> Waiting<'a> {
    fn new(waiting: &'a AtomicUsize) -> Self {
        waiting.fetch_add(1, Ordering::SeqCst);
        Waiting(waiting)
    }
}

impl Drop for Waiting<'_> {
    fn drop(&mut self) {
        self.0.fetch_sub(1, Ordering::SeqCst);
    }
}

impl<'a, R, U: Send> Window<'a, R, U> {
    fn new(n: usize, window: usize, assist: bool, bound: Option<WaitingBound<'a>>) -> Self {
        let window = window.clamp(1, n.max(1));
        Self {
            n,
            window,
            assist,
            bound,
            next: Padded(AtomicUsize::new(0)),
            handed: Padded(AtomicUsize::new(0)),
            ahead: Padded(Ahead {
                unsettled: AtomicUsize::new(0),
                settled: AtomicUsize::new(0),
                open: AtomicUsize::new(0),
                declined: AtomicBool::new(false),
            }),
            open: Mutex::new(VecDeque::new()),
            slots: (0..window).map(|_| Mutex::new(None)).collect(),
            ready: (0..window).map(|_| AtomicBool::new(false)).collect(),
            failed: AtomicBool::new(false),
            handing: Padded(AtomicBool::new(false)),
            holder: Padded(AtomicUsize::new(0)),
            wakes: Padded(AtomicUsize::new(0)),
            waiting: Padded(AtomicUsize::new(0)),
            sleepers: Padded(AtomicUsize::new(0)),
            parked: Mutex::new(Vec::new()),
            units: None,
            source: None,
        }
    }

    /// Whether item `next` is within the window past the `handed` items handed over.
    fn has_room(&self, next: usize, handed: usize) -> bool {
        next < handed + self.window
            && !self.bound.as_ref().is_some_and(|bound| {
                next >= handed + bound.floor
                    && bound.waiting_bytes.load(Ordering::SeqCst) > bound.max_bytes
            })
    }

    /// EXPERIMENT (LOSAT_X_BNUNITS, stage D2d): counts the window as a source of items to claim, or
    /// not, by what it holds now: called where a claim took the pass's last item or found none left,
    /// where a thread of the stage (`participant`) has seen no room in the window for a while, and
    /// where the window moved. It looks again after it set the source, so that of two threads that set it at once the
    /// later one leaves it by what both see.
    fn note_source(&self) {
        let Some(source) = &self.source else {
            return;
        };
        let claimable = || {
            let next = self.next.0.load(Ordering::SeqCst);
            next < self.n && self.has_room(next, self.handed.0.load(Ordering::SeqCst))
        };
        loop {
            let on = claimable();
            source.set(on);
            if claimable() == on {
                return;
            }
        }
    }

    /// The window moved (`handed`, or the waiting bytes went down): a source that is off may have an
    /// item now. One that is on stays on without a look at `next`, which every claim writes. This
    /// leaves no source off: a thread that turns it off looks again after that (`note_source`), and
    /// where this read still found it on, the move came before that second look in the single order
    /// of the sequentially consistent operations (`handed`, the bytes, `on`). Whether the source was
    /// off and is on now.
    fn note_moved(&self) -> bool {
        self.source.as_ref().is_some_and(|source| {
            !source.is_on() && {
                self.note_source();
                source.is_on()
            }
        })
    }

    /// A claim took the last item or found none left, or a thread finds the window full
    /// (`participant`: for a while): the source goes off, unless the window moved meanwhile.
    fn nothing_to_claim(&self) {
        if self.source.as_ref().is_some_and(|source| source.is_on()) {
            self.note_source();
        }
    }

    /// The next item, if it is fewer than `window` items past the `handed` items handed over
    /// (its slot is then empty: the thread that handed item `i - window` over emptied it first).
    /// A full window stays a source here; the caller turns it off (`participant` after it has looked
    /// again for `X_FULL_TURNS` turns).
    fn claim(&self, handed: usize) -> Claim {
        let mut next = self.next.0.load(Ordering::Relaxed);
        loop {
            if next >= self.n {
                self.nothing_to_claim();
                return Claim::Done;
            }
            if !self.has_room(next, handed) {
                return Claim::Full;
            }
            match self.next.0.compare_exchange_weak(
                next,
                next + 1,
                // Before the read of the source below (`nothing_to_claim`), in one order with the
                // reads of `next` in `note_source`: a source left on after the last claim is seen.
                Ordering::SeqCst,
                Ordering::Relaxed,
            ) {
                // The source goes off before the search of the last item: its chunks may take the
                // threads that are free, whether or not one of them has looked here again.
                Ok(_) => {
                    if next + 1 >= self.n {
                        self.nothing_to_claim();
                    }
                    return Claim::Item(next);
                }
                Err(now) => next = now,
            }
        }
    }

    fn search<S>(
        &self,
        i: usize,
        state: &mut S,
        search: &impl Fn(&mut S, usize) -> R,
        finish: &impl Finish<usize, R, U>,
    ) {
        let mut guard = Searching {
            window: self,
            done: false,
        };
        let result = search(state, i);
        if finish.has_finish(&result) {
            self.ahead.0.unsettled.fetch_add(1, Ordering::SeqCst);
        }
        self.store(i, Stored::Found(result));
        guard.done = true;
    }

    /// Stores what the hand-over does next with item `i`, in its slot.
    fn store(&self, i: usize, stored: Stored<R, U>) {
        let slot = i % self.window;
        *self.slots[slot].lock().unwrap_or_else(|e| e.into_inner()) = Some(stored);
        self.ready[slot].store(true, Ordering::Release);
    }

    /// The item that the thread which hands over goes on with, if it is there: the one at the start of
    /// the window, searched or finished, else the next one to settle. Only that thread moves `handed`
    /// and `settled`; for any other thread this is whether there is something to hand over.
    fn next_step(&self) -> Option<usize> {
        let is_ready = |i: usize| self.ready[i % self.window].load(Ordering::SeqCst);
        let handed = self.handed.0.load(Ordering::SeqCst);
        if handed < self.n && is_ready(handed) {
            return Some(handed);
        }
        let settled = self.ahead.0.settled.load(Ordering::SeqCst);
        (settled > handed && settled < self.n.min(handed + self.window) && is_ready(settled))
            .then_some(settled)
    }

    /// One step of the hand-over (`next_step`), by the thread that hands over, which calls `moved`
    /// where the window moved: `false` when there is none. An item without a finish, with every
    /// item before it saved, is settled and saved at once; any other is settled, finished by
    /// whichever thread takes it (`finish_open`), and saved at the start of the window.
    fn step<H: InOrder<usize, R, Settled = U> + ?Sized>(
        &self,
        steps: &mut H,
        in_turn: &InTurn<'_, R, H>,
        mut moved: impl FnMut(),
    ) -> bool {
        let Some(i) = self.next_step() else {
            return false;
        };
        let slot = i % self.window;
        let stored = self.slots[slot]
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .take()
            .expect("search_in_order: a ready slot holds its result");
        self.ready[slot].store(false, Ordering::SeqCst);
        let at_start = i == self.handed.0.load(Ordering::SeqCst);
        let has_finish =
            matches!(&stored, Stored::Found(found) if in_turn.finish.has_finish(found));
        match stored {
            Stored::Found(found) if !at_start || has_finish => {
                let (settled, open) = steps.settle_next(i, found);
                if has_finish {
                    self.ahead.0.unsettled.fetch_sub(1, Ordering::SeqCst);
                }
                self.ahead.0.settled.store(i + 1, Ordering::SeqCst);
                if open {
                    self.open_finish(i, settled, in_turn);
                } else {
                    self.store(i, Stored::Settled(settled));
                }
                // (a step before this one may have left the sleepers to the next, `wake_for_items`)
                moved();
                return true;
            }
            stored => {
                self.handed.0.store(i + 1, Ordering::SeqCst);
                moved();
                match stored {
                    Stored::Found(found) => steps.hand_over(i, found),
                    Stored::Settled(settled) => steps.save(i, settled),
                }
            }
        }
        if self.bound.is_some() {
            // the hand-over may have lowered the waiting bytes
            moved();
        }
        true
    }

    /// Opens the finish of item `i` to every thread: those of the pass take it before they claim an
    /// item, those asleep are woken, and a job of the pool runs on a thread that left the pass.
    fn open_finish<H: InOrder<usize, R, Settled = U> + ?Sized>(
        &self,
        i: usize,
        settled: U,
        in_turn: &InTurn<'_, R, H>,
    ) {
        {
            let mut open = self.open.lock().unwrap_or_else(|e| e.into_inner());
            open.push_back((i, settled));
            self.ahead.0.open.fetch_add(1, Ordering::SeqCst);
        }
        let Some(start_job) = in_turn.start_job else {
            self.finish_open(&in_turn.finish);
            return;
        };
        start_job();
        if self.waiting.0.load(Ordering::SeqCst) > 0 {
            self.wake();
        }
    }

    /// Takes the oldest open finish, if there is one (`true`), runs it and stores the item for its
    /// turn. It holds no lock meanwhile: several run at once.
    fn finish_open(&self, finish: &impl Finish<usize, R, U>) -> bool {
        if self.ahead.0.open.load(Ordering::SeqCst) == 0 {
            return false;
        }
        let taken = {
            let mut open = self.open.lock().unwrap_or_else(|e| e.into_inner());
            let taken = open.pop_front();
            self.ahead.0.open.store(open.len(), Ordering::SeqCst);
            taken
        };
        let Some((i, mut settled)) = taken else {
            return false;
        };
        let _busy = self.busy();
        let mut guard = Searching {
            window: self,
            done: false,
        };
        finish.finish(i, &mut settled);
        self.store(i, Stored::Settled(settled));
        guard.done = true;
        self.wake_holder();
        true
    }

    /// A job of the pool that takes an open finish, if one is left. A thread that holds the hand-over
    /// can come here from a wait inside a chunk's search again, and a finish would keep the
    /// hand-over from the other items: it leaves the finish to the others, and starts the job again
    /// when it lets go (`hand_over_ready`).
    fn ticket(&self, me: Option<usize>, finish: &impl Finish<usize, R, U>) {
        if self.handing.0.load(Ordering::SeqCst)
            && me == Some(self.holder.0.load(Ordering::Relaxed))
        {
            self.ahead.0.declined.store(true, Ordering::SeqCst);
        } else if !self.failed.load(Ordering::SeqCst) {
            self.finish_open(finish);
        }
    }

    /// LOSAT_X_BNHANDANY: called by the thread that holds the hand-over after each of its steps:
    /// wakes the threads that sleep because they found no item to claim (`Claim::Full`), where
    /// they have one now, or none is left and they leave. `woken` is the item at which it woke them
    /// last: while that is still the next item, no thread has looked and gone back to sleep since,
    /// but in a window with a bound, where a search may have added the bytes that sent a thread
    /// back to sleep (there it wakes them again).
    ///
    /// While the next result is there too, the hand-over goes on at once and opens the next item
    /// in a moment, so the threads are woken once for the run (or at half a window), not all of
    /// them for each of its items. A sleep ends after at most 1 ms by itself, so an item opened
    /// before a slow `hand_over` waits no longer than that.
    ///
    /// Only the holder's steps give a sleeper an item (`handed` moves, `hand_over` lowers the
    /// waiting bytes; `next` only grows, a search only adds waiting bytes), and a run's last step
    /// always looks, so a sleeper that is not woken had nothing to claim.
    ///
    /// With no thread `waiting` it leaves at once: a thread counts itself there before it looks for
    /// an item once more and sleeps, and the step (sequentially consistent, as are the count and
    /// the look) came before this read of the count, so a thread this read misses finds the item
    /// itself. `opened`: the window's source came on in this run (`note_moved`), which a thread
    /// that is not `waiting` may sleep for (one that offers itself to a chunk,
    /// `x_bnunits::XChunkClaims::join`); it stays until a wake or the end of the run (a missed
    /// wake costs that thread at most 1 ms).
    fn wake_for_items(&self, woken: &mut Option<usize>, opened: &mut bool) {
        if !*opened && self.waiting.0.load(Ordering::SeqCst) == 0 {
            return;
        }
        let next = self.next.0.load(Ordering::SeqCst);
        // Only the holder moves `handed`.
        let handed = self.handed.0.load(Ordering::SeqCst);
        if (self.bound.is_none() && *woken == Some(next))
            || (next < self.n && !self.has_room(next, handed))
        {
            return;
        }
        let open = (handed + self.window).saturating_sub(next);
        if self.next_step().is_some() && open < self.window / 2 {
            return;
        }
        *woken = Some(next);
        *opened = false;
        self.wake();
    }

    /// LOSAT_X_BNHANDANY: whether thread `me` of the pass, which has just stored the result of item
    /// `i`, claimed when `handed` items were handed over, looks for results to hand over now: the
    /// hand-over stays with the thread that held it last, as it did with the owner, so that what
    /// `hand_over` keeps (the hit lists, and the freed lists of the other threads) stays in one core's
    /// cache, and every pass starts with the thread that calls it, so that they grow in that thread's
    /// heap first; another thread takes it when it claimed half a window or more ahead (the holder
    /// searches a long item), and any thread that finds the window full does before it waits
    /// (`participant`). Both make room for the items past the window. Once the window reaches the last
    /// item a hand-over opens none, unless the waiting bytes narrow the window (`WaitingBound`; a
    /// thread then finds it full), so the holder keeps it to the end of the pass (`leaves`), and a pass
    /// that fits in a window which no bytes narrow is handed over by its caller alone, but for one with
    /// long items (`settle_last`). It reads no line that is written for every item.
    fn hands_over(&self, me: usize, i: usize, handed: usize) -> bool {
        self.holder.0.load(Ordering::Relaxed) == me
            || (i - handed >= (self.window / 2).max(1) && handed + self.window < self.n)
    }

    /// LOSAT_X_BNHANDANY: whether thread `me` of the pass, which found no item left, leaves the pass:
    /// every thread but the one that holds the hand-over, which leaves when every item is handed
    /// over. One thread always stays until then: the holder is the thread of the pass that wrote
    /// `holder` last (at first the one that calls the pass), and that thread reads its own index here,
    /// because it wrote it before it came here and nobody wrote after it.
    fn leaves(&self, me: usize) -> bool {
        self.holder.0.load(Ordering::Relaxed) != me
            || self.handed.0.load(Ordering::SeqCst) >= self.n
    }

    /// LOSAT_X_BNHANDANY: with no item left to claim, thread `me` of the pass hands over what is there
    /// (`hand_over_ready`, whether it took a step) while an item with a finish waits to be settled,
    /// whoever held the hand-over: that one may be in a finish or a long search itself, and this
    /// thread and those that left would have no finish to take meanwhile. It does so before it takes
    /// a finish and before it leaves. Where it took a step it holds the hand-over now and stays
    /// (`leaves`). Where an item before the one that waits is not there yet, the thread that stores it
    /// comes here next: it stores the item (`ready`), then a fence (`wake_holder`), then reads the
    /// count; the other counted its item, then a fence, then read `ready`. One of them sees the other.
    fn settle_last<H: InOrder<usize, R, Settled = U> + ?Sized>(
        &self,
        me: usize,
        in_turn: &InTurn<'_, R, H>,
    ) -> bool {
        self.ahead.0.unsettled.load(Ordering::SeqCst) > 0
            && self.next.0.load(Ordering::SeqCst) >= self.n
            && self.hand_over_ready(me, in_turn)
    }

    /// LOSAT_X_BNHANDANY: a thread leaves the pass: it wakes the holder of the hand-over where that
    /// one waits and there is something to hand over (a missed wake costs it at most 1 ms); or any
    /// thread has finished an item.
    fn wake_holder(&self) {
        fence(Ordering::SeqCst);
        if self.waiting.0.load(Ordering::SeqCst) > 0 && self.next_step().is_some() {
            self.wake();
        }
    }

    /// LOSAT_X_BNHANDANY: called by thread `me` of the pass after it stored a result
    /// (`hands_over`), found the window full, found no item left (`settle_last`, or as the holder), or
    /// after a finish where it held the hand-over last. While there is a step to take (`next_step`: the result at
    /// the start of the window is there, or the next one to settle), it takes the hand-over (if another
    /// thread holds it, that thread takes this step) and hands over the results in item order while
    /// they are there, as the owner did, and looks again after letting go. Whether it took a step.
    ///
    /// No result is left behind: with no item left the holder calls this until every item is handed
    /// over (`leaves`), and before that a thread that finds the window full calls it, whoever holds
    /// the hand-over. Such a thread does not sleep beside a result it stored that nobody hands
    /// over: it stores its result (`ready`), then a sequentially consistent fence, then reads
    /// `handed` and `ready` and tries `handing` (a sequentially consistent swap); the holder lets
    /// go of `handing` (a sequentially consistent store), then reads `handed` and `ready` again. If
    /// the storing thread found `handing` held and the holder read `ready` before the store, the
    /// holder's read would precede the fence, the fence the failed swap, the swap the holder's
    /// letting go, and that the holder's read, in the single order of sequentially consistent
    /// operations: a cycle. The same holds for a thread that read `handed` or `settled` before the
    /// holder moved it to the stored item. A thread that stored a finished item (`finish_open`) comes
    /// through the same fence and reads in `wake_holder`, and then goes on as any thread of the pass,
    /// or is a job's, which needs not come: `handed` is below `n`, so the holder has not left, and the
    /// threads that find the window full call this too.
    fn hand_over_ready<H: InOrder<usize, R, Settled = U> + ?Sized>(
        &self,
        me: usize,
        in_turn: &InTurn<'_, R, H>,
    ) -> bool {
        fence(Ordering::SeqCst);
        let mut handed_any = false;
        while self.next_step().is_some() {
            if self
                .handing
                .0
                .compare_exchange(false, true, Ordering::SeqCst, Ordering::SeqCst)
                .is_err()
            {
                return handed_any;
            }
            // (every thread reads this line after each of its items: written only when it changes)
            if self.holder.0.load(Ordering::Relaxed) != me {
                self.holder.0.store(me, Ordering::Relaxed);
            }
            let mut guard = Handing {
                window: self,
                done: false,
            };
            {
                let mut steps = in_turn.steps.lock().unwrap_or_else(|e| e.into_inner());
                let mut woken = None;
                let mut opened = false;
                while self.step(&mut **steps, in_turn, || {
                    opened |= self.note_moved();
                    self.wake_for_items(&mut woken, &mut opened);
                }) {
                    handed_any = true;
                }
            }
            guard.done = true;
            self.handing.0.store(false, Ordering::SeqCst);
            if self.ahead.0.declined.load(Ordering::SeqCst) {
                self.ahead.0.declined.store(false, Ordering::SeqCst);
                if let Some(start_job) = in_turn.start_job {
                    (0..self.ahead.0.open.load(Ordering::SeqCst)).for_each(|_| start_job());
                }
            }
        }
        handed_any
    }

    /// LOSAT_X_BNHANDANY: wakes the threads in `sleep`.
    fn wake(&self) {
        self.wakes.0.fetch_add(1, Ordering::SeqCst);
        // the threads that sleep on the registry's wakeup (`Window::participant`)
        if let Some(units) = self.units {
            units.wake();
        }
        if self.sleepers.0.load(Ordering::SeqCst) > 0 {
            for thread in self.parked.lock().unwrap_or_else(|e| e.into_inner()).iter() {
                thread.unpark();
            }
        }
    }

    /// LOSAT_X_BNHANDANY: sleeps up to `micros` unless `wake` was called after `wakes` read
    /// `seen`. A `wake` that does not see this thread counted in `sleepers` advanced `wakes`
    /// before the count, and so before this thread reads `wakes` again (sequentially consistent
    /// operations), which then ends the sleep; one that sees it unparks it, and an unpark before
    /// the park makes the park return at once.
    fn sleep(&self, seen: usize, micros: u64) {
        let me = std::thread::current();
        self.parked
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .push(me.clone());
        self.sleepers.0.fetch_add(1, Ordering::SeqCst);
        if self.wakes.0.load(Ordering::SeqCst) == seen && !self.failed.load(Ordering::SeqCst) {
            nap(micros);
        }
        self.sleepers.0.fetch_sub(1, Ordering::SeqCst);
        let mut parked = self.parked.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(at) = parked.iter().position(|thread| thread.id() == me.id()) {
            parked.swap_remove(at);
        }
    }

    /// EXPERIMENT (LOSAT_X_BNUNITS): with the batch's registry, the busy guard of a thread of the
    /// pass (`XUnits::idle`), which it takes with the item it claims and keeps over the search, the
    /// hand-over and its next claims, until it finds no item to claim: between two items it has
    /// work, so no other thread's stage may take it for an idle one (a chunk that has nothing to
    /// share then ran its stage for helpers that never came). The subject's own guard
    /// (`subject_passes`) nests in it.
    fn busy(&self) -> Option<crate::utils::threading::XCount<'_>> {
        self.units.map(|units| units.idle().busy())
    }

    /// LOSAT_X_BNHANDANY: every thread of the pass (`me`: its index in the pool). It searches the
    /// items it claims and, where the hand-over is its own (`hands_over`), hands the results over
    /// while the one at the start of the window is there (`hand_over_ready`); it runs an open finish
    /// before it claims an item (`finish_open`); with the window full
    /// it does so whoever held the hand-over, looks again for `X_FULL_TURNS` turns where the window is
    /// a source, then runs a pending job of the pool, else sleeps until the window moves; it leaves
    /// when no item is left, or when a search or a hand-over failed; the thread that holds the
    /// hand-over then gives its search state back, waits in the same way for the results of the others
    /// and hands them over (`leaves`). EXPERIMENT (LOSAT_X_BNUNITS,
    /// stage D1): with the batch's registry it also runs a pending job before it claims an item while
    /// a subject's chunk claims have a claimant job spawned and not yet started
    /// (`XUnits::claims_open`), and sleeps on the registry's wakeup.
    fn participant<S, H: InOrder<usize, R, Settled = U> + ?Sized>(
        &self,
        me: usize,
        init: &impl Fn() -> S,
        search: &impl Fn(&mut S, usize) -> R,
        in_turn: &InTurn<'_, R, H>,
    ) {
        let mut state: Option<S> = None;
        // spin a little, then sleep 20 us, doubling up to 1 ms, unless woken
        let mut idle = 0u32;
        let mut micros = 20u64;
        let mut busy = None;
        let mut waiting = None;
        loop {
            if self.failed.load(Ordering::SeqCst) {
                return;
            }
            let seen = self.wakes.0.load(Ordering::SeqCst);
            if self.settle_last(me, in_turn) {
                idle = 0;
                micros = 20;
                continue;
            }
            // It frees the lists that wait, and may be what the window waits for.
            if self.finish_open(&in_turn.finish) {
                idle = 0;
                micros = 20;
                if self.holder.0.load(Ordering::Relaxed) == me {
                    self.hand_over_ready(me, in_turn);
                }
                continue;
            }
            // EXPERIMENT (LOSAT_X_BNUNITS, stage D1): while a claimant job of a subject's chunks
            // is spawned and not yet started (`x_bnunits::x_claim_chunks`), a pending job of the
            // pool first (the claimant, or another job queued with it), then a new item; with
            // none open, a new item first and a pending job only where there is none to claim
            // (`Claim::Full`), as without the registry: a thread with a subject to claim claims it
            // before it runs a pending job (such as a helper job of the batch's look-ahead board,
            // `utils::xahead_board`). The registry's
            // generation is read first, so that a subject that hands its chunks out after it ends
            // the sleep below.
            let units_seen = self.units.map(|units| units.seq());
            if self.units.is_some_and(|units| units.claims_open()) {
                // (the job counts its thread itself)
                busy = None;
                waiting.get_or_insert_with(|| Waiting::new(&self.waiting.0));
                if run_pending_job() {
                    idle = 0;
                    micros = 20;
                    continue;
                }
            }
            let handed = self.handed.0.load(Ordering::SeqCst);
            match self.claim(handed) {
                Claim::Item(i) => {
                    idle = 0;
                    micros = 20;
                    waiting = None;
                    if busy.is_none() {
                        busy = self.busy();
                    }
                    let state = state.get_or_insert_with(init);
                    self.search(i, state, search, &in_turn.finish);
                    if self.hands_over(me, i, handed) {
                        self.hand_over_ready(me, in_turn);
                    }
                }
                // (a claimant of a subject's chunks is a job of the pool: a thread that left the
                // pass takes it as a free worker)
                Claim::Done if self.leaves(me) => {
                    self.wake_holder();
                    // (again after the fence of `wake_holder`, and now no item is left)
                    if self.settle_last(me, in_turn) {
                        continue;
                    }
                    return;
                }
                claim @ (Claim::Full | Claim::Done) => {
                    if matches!(claim, Claim::Done) {
                        // (it searches no item of this pass again)
                        state = None;
                    }
                    if self.hand_over_ready(me, in_turn) {
                        continue;
                    }
                    idle = idle.saturating_add(1);
                    if self.source.is_some() && idle < X_FULL_TURNS {
                        std::hint::spin_loop();
                        continue;
                    }
                    // (before the pending job, which may be a helper's: that one leaves at once
                    // while there is an item to claim)
                    self.nothing_to_claim();
                    busy = None;
                    // (counted before the turns below that spin, each of which reads `wakes` and
                    // looks for an item again before the first sleep: `wake_for_items`)
                    waiting.get_or_insert_with(|| Waiting::new(&self.waiting.0));
                    if run_pending_job() {
                        idle = X_FULL_TURNS;
                        micros = 20;
                        continue;
                    }
                    if idle < 2 * X_FULL_TURNS {
                        std::hint::spin_loop();
                    } else if let (Some(units), Some(units_seen)) = (self.units, units_seen) {
                        // until the registry or the window wakes it (`Window::wake` wakes the
                        // registry's sleepers too), at most 1 ms
                        units.wait(units_seen, || {
                            self.wakes.0.load(Ordering::SeqCst) != seen
                                || self.failed.load(Ordering::SeqCst)
                        });
                    } else {
                        self.sleep(seen, micros);
                        micros = (micros * 2).min(1000);
                    }
                }
            }
        }
    }

    /// Helper: runs the open finishes and searches the items it claims until none is left or the
    /// owner stops.
    fn helper<S>(
        &self,
        init: &impl Fn() -> S,
        search: &impl Fn(&mut S, usize) -> R,
        finish: &impl Finish<usize, R, U>,
    ) {
        let mut state: Option<S> = None;
        // spin a little, then sleep 20 us, doubling up to 1 ms (a helper waits only while the
        // owner has not yet handed over the subject at the start of the window)
        let mut idle = 0u32;
        let mut nap = 20u64;
        let mut busy = None;
        loop {
            if self.failed.load(Ordering::Acquire) {
                return;
            }
            if self.finish_open(finish) {
                continue;
            }
            match self.claim(self.handed.0.load(Ordering::Acquire)) {
                Claim::Item(i) => {
                    idle = 0;
                    nap = 20;
                    if busy.is_none() {
                        busy = self.busy();
                    }
                    let state = state.get_or_insert_with(init);
                    self.search(i, state, search, finish);
                }
                Claim::Done => return,
                Claim::Full => {
                    self.nothing_to_claim();
                    busy = None;
                    // EXPERIMENT (LOSAT_X_BNUNITS, stage D1): with the batch's registry also
                    // without `assist` (a claimant of a subject's chunks is a pending job)
                    if (self.assist || self.units.is_some()) && run_pending_job() {
                        idle = 0;
                        nap = 20;
                        continue;
                    }
                    idle = idle.saturating_add(1);
                    if idle < 128 {
                        std::hint::spin_loop();
                    } else {
                        pause(nap);
                        nap = (nap * 2).min(1000);
                    }
                }
            }
        }
    }

    /// Owner: hands the results over in item order; while the next one is not there, it
    /// finishes or searches an item of its own, if one is open or the window has room.
    fn owner<S, H: InOrder<usize, R, Settled = U> + ?Sized>(
        &self,
        init: &impl Fn() -> S,
        search: &impl Fn(&mut S, usize) -> R,
        in_turn: &InTurn<'_, R, H>,
    ) {
        let _closing = Closing(self);
        let mut steps = in_turn.steps.lock().unwrap_or_else(|e| e.into_inner());
        let mut state: Option<S> = None;
        let mut idle = 0u32;
        let mut busy = None;
        loop {
            // Only this thread moves it.
            let handed = self.handed.0.load(Ordering::SeqCst);
            if handed >= self.n {
                break;
            }
            if self.step(&mut **steps, in_turn, || {
                self.note_moved();
            }) {
                idle = 0;
                continue;
            }
            assert!(
                !self.failed.load(Ordering::Acquire),
                "search_in_order: a search of the pass failed"
            );
            if self.finish_open(&in_turn.finish) {
                idle = 0;
                continue;
            }
            match self.claim(handed) {
                Claim::Item(i) => {
                    idle = 0;
                    if busy.is_none() {
                        busy = self.busy();
                    }
                    let state = state.get_or_insert_with(init);
                    self.search(i, state, search, &in_turn.finish);
                }
                Claim::Full | Claim::Done => {
                    self.nothing_to_claim();
                    busy = None;
                    // EXPERIMENT (LOSAT_X_BNUNITS, stage D1): as the helpers'
                    if (self.assist || self.units.is_some()) && run_pending_job() {
                        idle = 0;
                        continue;
                    }
                    idle = idle.saturating_add(1);
                    if idle < 128 {
                        std::hint::spin_loop();
                    } else {
                        std::thread::yield_now();
                    }
                }
            }
        }
    }
}

/// No NCBI counterpart (scheduling only): with `assist`, a waiting thread runs one pending job
/// of the pool it runs in, if there is one (`true`).
pub(super) fn run_pending_job() -> bool {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    return matches!(rayon::yield_now(), Some(rayon::Yield::Executed));
    #[cfg(any(
        not(feature = "parallel"),
        all(target_arch = "wasm32", not(feature = "wasm-threads"))
    ))]
    false
}

/// No NCBI counterpart (scheduling only): each thread of the pass counts itself in `started` and
/// waits until all `threads` have, so that no item is searched (and no nested job of an item can
/// be taken) before every thread has started its loop. rayon-core 1.13 runs a thread's own
/// broadcast job wherever the thread looks for work, also inside a join wait
/// (`WorkerThread::take_local_job` pops the broadcast deque after the local one, and
/// `join_context` calls it): a thread that stole a job of an item's nested parallel stage before
/// it started its loop ran the loop nested above that job, the loop waited for room in the window,
/// the window for that item, and the item for the job below it (the assist test hung for hours on a
/// loaded host). Once every thread has started, none has a loop left to start.
fn wait_for_every_loop(started: &AtomicUsize, threads: usize) {
    started.fetch_add(1, Ordering::AcqRel);
    let mut idle = 0u32;
    while started.load(Ordering::Acquire) < threads {
        idle = idle.saturating_add(1);
        if idle < 128 {
            std::hint::spin_loop();
        } else {
            std::thread::yield_now();
        }
    }
}

/// No NCBI counterpart: a helper's wait for room in the window. A native helper sleeps
/// `micros`; a wasm helper yields instead, because `std::thread::sleep` panics under the
/// browser's WASI shim (@bjorn3/browser_wasi_shim 0.4.2 returns from `poll_oneoff` without
/// writing the event count that std checks: "thread::sleep(): unexpected result of
/// poll_oneoff").
fn pause(micros: u64) {
    #[cfg(not(target_arch = "wasm32"))]
    std::thread::sleep(std::time::Duration::from_micros(micros));
    #[cfg(target_arch = "wasm32")]
    {
        let _ = micros;
        std::thread::yield_now();
    }
}

/// No NCBI counterpart (LOSAT_X_BNHANDANY): a sleep of `Window::sleep`, which `Thread::unpark`
/// ends; the same wait in native builds and in the threaded Wasm module. There std's parker waits
/// on a futex, `memory.atomic.wait32` with the timeout (std 1.92
/// `sys/sync/thread_parking/futex.rs`, `sys/pal/wasm/atomics/futex.rs`), as std's `Mutex` and
/// `Condvar` and rayon's sleeping threads already wait in this module, and does not call WASI's
/// `poll_oneoff`, which makes `std::thread::sleep` panic under the browser's shim (`pause`). The
/// threads of a pass are the pool's: in the Web app the Engine worker, which calls the module's
/// exports (slot 0), and the workers of `wasi.thread-spawn`, where a wait is allowed; the hosts'
/// wait helper ends a wait with a timeout when it is due (`LOSAT/tests/wasi_shared_memory.js`).
fn nap(micros: u64) {
    std::thread::park_timeout(std::time::Duration::from_micros(micros));
}

/// No NCBI counterpart (scheduling only): runs `search` for items `0..n` on every thread of
/// the pool this thread runs in (each thread with its own state from `init`, made when it
/// first claims an item), and `hand_over` for every item in item order: with LOSAT_X_BNHANDANY,
/// on one of the threads at a time, at first this one (`Window::hands_over`); with
/// `=0`, on one thread (the owner). At most `window` items past the last one handed over are
/// claimed. A thread that waits runs the pool's pending jobs first: with LOSAT_X_BNHANDANY
/// always, with `=0` only with `assist` or with the batch's registry `units` (EXPERIMENT
/// LOSAT_X_BNUNITS, stage D1, with which a participant of LOSAT_X_BNHANDANY also runs one
/// before it claims an item while a subject's chunk claims are open; module documentation).
/// Call it from a thread of the search pool (`SearchPool::install`); outside a pool, or in a
/// pool of one thread, the items are searched and handed over one at a time on this thread.
///
/// The threads run their loops as one broadcast job each, not as jobs that a thread may steal:
/// a thread that waits inside a search (a nested parallel stage) runs only stolen jobs that end
/// on their own, never a second loop that would wait for the search it interrupted. No item is
/// searched before every thread has started its loop (`wait_for_every_loop`), so that no thread
/// starts its own loop inside a wait for an item's nested job either. Callers must run one pass
/// at a time per pool (the code does not check it): a pass started inside an item, or beside
/// another pass (from the items of a parallel stage), could start its loops above the other
/// pass's items and wait there, at its start or for its window (a pass inside an item of a pass
/// without `assist` never fills its start, because the outer loops run no pending job).
pub(super) fn search_in_order<S, R: Send, H: InOrder<usize, R> + ?Sized>(
    n: usize,
    window: usize,
    assist: bool,
    units: Option<&super::x_bnunits::XUnits>,
    init: &(impl Fn() -> S + Sync),
    search: &(impl Fn(&mut S, usize) -> R + Sync),
    hand_over: &mut H,
) {
    search_in_order_bounded(n, window, assist, None, units, init, search, hand_over);
}

/// No NCBI counterpart (scheduling only): `search_in_order` with a window that `bound` narrows
/// (`WaitingBound`). `units`: the batch's registry (EXPERIMENT LOSAT_X_BNUNITS, stage D1;
/// `Window::units`).
#[allow(clippy::too_many_arguments)]
pub(super) fn search_in_order_bounded<S, R: Send, H: InOrder<usize, R> + ?Sized>(
    n: usize,
    window: usize,
    assist: bool,
    bound: Option<WaitingBound<'_>>,
    units: Option<&super::x_bnunits::XUnits>,
    init: &(impl Fn() -> S + Sync),
    search: &(impl Fn(&mut S, usize) -> R + Sync),
    hand_over: &mut H,
) {
    if n == 0 {
        return;
    }
    let mut shared = Window::new(n, window, assist, bound);
    shared.units = units;
    drive(x_bn_hand_any(), shared, init, search, hand_over);
}

/// No NCBI counterpart (scheduling only): the pass of `search_in_order_bounded` over the items
/// of `shared`, with LOSAT_X_BNHANDANY's value given (`hand_any`; the tests run both in one
/// process).
fn drive<S, R: Send, H: InOrder<usize, R> + ?Sized>(
    hand_any: bool,
    shared: Window<'_, R, H::Settled>,
    init: &(impl Fn() -> S + Sync),
    search: &(impl Fn(&mut S, usize) -> R + Sync),
    hand_over: &mut H,
) {
    let n = shared.n;
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if rayon::current_thread_index().is_some() && rayon::current_num_threads() > 1 {
        let mut shared = shared;
        // (off when the pass ends, also when it unwinds)
        shared.source = shared.units.map(super::x_bnunits::XUnits::pass_source);
        let shared = &shared;
        let started = AtomicUsize::new(0);
        // A thread that left the pass, or that waits in a nested stage, takes an open finish as a job.
        let finish = hand_over.finisher();
        let job = |_: &rayon::Scope<'_>| shared.ticket(rayon::current_thread_index(), &finish);
        let job = &job;
        let _in_pass = shared.units.map(super::x_bnunits::XUnits::enter_pass);
        if hand_any {
            crate::utils::xreach::x_reach!("LOSAT_X_BNHANDANY", true);
            let caller = rayon::current_thread_index().unwrap_or(0);
            shared.holder.0.store(caller, Ordering::Relaxed);
            rayon::scope(|scope| {
                let start_job = || scope.spawn(job);
                let in_turn = InTurn {
                    start_job: Some(&start_job),
                    ..InTurn::new(hand_over)
                };
                rayon::broadcast(|ctx| {
                    wait_for_every_loop(&started, ctx.num_threads());
                    shared.participant(ctx.index(), init, search, &in_turn);
                });
            });
            // A result left behind would drop a subject's hits without a word.
            assert_eq!(
                shared.handed.0.load(Ordering::SeqCst),
                n,
                "search_in_order: every item is handed over"
            );
            return;
        }
        // The first thread to start its job is the owner.
        rayon::scope(|scope| {
            let start_job = || scope.spawn(job);
            let in_turn = InTurn {
                start_job: Some(&start_job),
                ..InTurn::new(hand_over)
            };
            let owned = AtomicBool::new(false);
            rayon::broadcast(|ctx| {
                let owner = !owned.swap(true, Ordering::AcqRel);
                wait_for_every_loop(&started, ctx.num_threads());
                if owner {
                    shared.owner(init, search, &in_turn);
                } else {
                    shared.helper(init, search, &in_turn.finish);
                }
            });
        });
        return;
    }
    if hand_any {
        shared.participant(0, init, search, &InTurn::new(hand_over));
        assert_eq!(
            shared.handed.0.load(Ordering::SeqCst),
            n,
            "search_in_order: every item is handed over"
        );
        return;
    }
    shared.owner(init, search, &InTurn::new(hand_over));
}

#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "x_bnstream_tests.rs"]
mod tests;
