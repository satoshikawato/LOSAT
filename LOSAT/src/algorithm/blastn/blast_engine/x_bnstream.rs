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

/// No NCBI counterpart (scheduling only): items `0..n`, the next one to claim, the count the
/// pass has handed over, and a ring of `window` slots for the results waiting to be handed over
/// (item `i` in slot `i % window`). `next` and `handed` are written for every item (and, with
/// LOSAT_X_BNHANDANY, `handing`; `wakes`, `waiting` and `sleepers` while a thread waits), and
/// every thread reads `n`, `window` and the addresses of the slots for every item: the counters
/// have cache lines of their own, so that a write does not take those fields from the threads'
/// caches, wherever the window lies on the stack.
struct Window<'a, R> {
    n: usize,
    window: usize,
    assist: bool,
    bound: Option<WaitingBound<'a>>,
    next: Padded<AtomicUsize>,
    handed: Padded<AtomicUsize>,
    slots: Vec<Mutex<Option<R>>>,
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
struct Searching<'a, 'b, R> {
    window: &'a Window<'b, R>,
    done: bool,
}

impl<R> Drop for Searching<'_, '_, R> {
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
struct Handing<'a, 'b, R> {
    window: &'a Window<'b, R>,
    done: bool,
}

impl<R> Drop for Handing<'_, '_, R> {
    fn drop(&mut self) {
        if !self.done {
            self.window.failed.store(true, Ordering::SeqCst);
            self.window.wake();
        }
    }
}

// No NCBI counterpart: when the owner leaves its loop (at the end, or unwinding), the helpers
// that wait for room in the window stop waiting.
struct Closing<'a, 'b, R>(&'a Window<'b, R>);

impl<R> Drop for Closing<'_, '_, R> {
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

impl<'a, R> Window<'a, R> {
    fn new(n: usize, window: usize, assist: bool, bound: Option<WaitingBound<'a>>) -> Self {
        let window = window.clamp(1, n.max(1));
        Self {
            n,
            window,
            assist,
            bound,
            next: Padded(AtomicUsize::new(0)),
            handed: Padded(AtomicUsize::new(0)),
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

    fn search<S>(&self, i: usize, state: &mut S, search: &impl Fn(&mut S, usize) -> R) {
        let mut guard = Searching {
            window: self,
            done: false,
        };
        let result = search(state, i);
        let slot = i % self.window;
        *self.slots[slot].lock().unwrap_or_else(|e| e.into_inner()) = Some(result);
        self.ready[slot].store(true, Ordering::Release);
        guard.done = true;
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
        if self.head_is_ready() && open < self.window / 2 {
            return;
        }
        *woken = Some(next);
        *opened = false;
        self.wake();
    }

    /// LOSAT_X_BNHANDANY: whether the item at the start of the window has its result stored.
    fn head_is_ready(&self) -> bool {
        let handed = self.handed.0.load(Ordering::SeqCst);
        handed < self.n && self.ready[handed % self.window].load(Ordering::SeqCst)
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
    /// that fits in a window which no bytes narrow is handed over by its caller alone. It reads no line
    /// that is written for every item.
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

    /// LOSAT_X_BNHANDANY: a thread leaves the pass: it wakes the holder of the hand-over where that
    /// one waits and the result it waits for is there (a missed wake costs it at most 1 ms).
    fn wake_holder(&self) {
        fence(Ordering::SeqCst);
        if self.waiting.0.load(Ordering::SeqCst) > 0 && self.head_is_ready() {
            self.wake();
        }
    }

    /// LOSAT_X_BNHANDANY: called by thread `me` of the pass after it stored a result
    /// (`hands_over`), found the window full, or holds the hand-over with no item left. While the
    /// result at the start of the window is there, it takes the hand-over (if another thread holds it,
    /// that thread hands this result over) and hands over the results in item order while they are
    /// there, as the owner did, and looks again after letting go. Whether it handed one over.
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
    /// operations: a cycle. The same holds for a thread that read `handed` before the holder moved
    /// it to the stored item.
    fn hand_over_ready(
        &self,
        me: usize,
        hand_over: &Mutex<&mut (dyn FnMut(usize, R) + Send)>,
    ) -> bool {
        fence(Ordering::SeqCst);
        let mut handed_any = false;
        while self.head_is_ready() {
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
                let mut hand_over = hand_over.lock().unwrap_or_else(|e| e.into_inner());
                let mut woken = None;
                let mut opened = false;
                loop {
                    // Only the holder moves `handed`.
                    let handed = self.handed.0.load(Ordering::SeqCst);
                    if handed >= self.n {
                        break;
                    }
                    let slot = handed % self.window;
                    if !self.ready[slot].load(Ordering::SeqCst) {
                        break;
                    }
                    let result = self.slots[slot]
                        .lock()
                        .unwrap_or_else(|e| e.into_inner())
                        .take()
                        .expect("search_in_order: a ready slot holds its result");
                    self.ready[slot].store(false, Ordering::SeqCst);
                    self.handed.0.store(handed + 1, Ordering::SeqCst);
                    opened |= self.note_moved();
                    self.wake_for_items(&mut woken, &mut opened);
                    (*hand_over)(handed, result);
                    handed_any = true;
                    if self.bound.is_some() {
                        // the hand-over may have lowered the waiting bytes
                        opened |= self.note_moved();
                        self.wake_for_items(&mut woken, &mut opened);
                    }
                }
            }
            guard.done = true;
            self.handing.0.store(false, Ordering::SeqCst);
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
    /// while the one at the start of the window is there (`hand_over_ready`); with the window full
    /// it does so whoever held the hand-over, looks again for `X_FULL_TURNS` turns where the window is
    /// a source, then runs a pending job of the pool, else sleeps until the window moves; it leaves
    /// when no item is left, or when a search or a hand-over failed; the thread that holds the
    /// hand-over then gives its search state back, waits in the same way for the results of the others
    /// and hands them over (`leaves`). EXPERIMENT (LOSAT_X_BNUNITS,
    /// stage D1): with the batch's registry it also runs a pending job before it claims an item while
    /// a subject's chunk claims have a claimant job spawned and not yet started
    /// (`XUnits::claims_open`), and sleeps on the registry's wakeup.
    fn participant<S>(
        &self,
        me: usize,
        init: &impl Fn() -> S,
        search: &impl Fn(&mut S, usize) -> R,
        hand_over: &Mutex<&mut (dyn FnMut(usize, R) + Send)>,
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
                    self.search(i, state, search);
                    if self.hands_over(me, i, handed) {
                        self.hand_over_ready(me, hand_over);
                    }
                }
                // (a claimant of a subject's chunks is a job of the pool: a thread that left the
                // pass takes it as a free worker)
                Claim::Done if self.leaves(me) => {
                    self.wake_holder();
                    return;
                }
                claim @ (Claim::Full | Claim::Done) => {
                    if matches!(claim, Claim::Done) {
                        // (it searches no item of this pass again)
                        state = None;
                    }
                    if self.hand_over_ready(me, hand_over) {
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

    /// Helper: searches the items it claims until none is left or the owner stops.
    fn helper<S>(&self, init: &impl Fn() -> S, search: &impl Fn(&mut S, usize) -> R) {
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
            match self.claim(self.handed.0.load(Ordering::Acquire)) {
                Claim::Item(i) => {
                    idle = 0;
                    nap = 20;
                    if busy.is_none() {
                        busy = self.busy();
                    }
                    let state = state.get_or_insert_with(init);
                    self.search(i, state, search);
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
    /// searches an item of its own if the window has room.
    fn owner<S>(
        &self,
        init: &impl Fn() -> S,
        search: &impl Fn(&mut S, usize) -> R,
        hand_over: &mut dyn FnMut(usize, R),
    ) {
        let _closing = Closing(self);
        let mut state: Option<S> = None;
        let mut idle = 0u32;
        let mut handed = 0usize;
        let mut busy = None;
        while handed < self.n {
            let slot = handed % self.window;
            if self.ready[slot].load(Ordering::Acquire) {
                let result = self.slots[slot]
                    .lock()
                    .unwrap_or_else(|e| e.into_inner())
                    .take()
                    .expect("search_in_order: a ready slot holds its result");
                self.ready[slot].store(false, Ordering::Relaxed);
                self.handed.0.store(handed + 1, Ordering::SeqCst);
                self.note_moved();
                hand_over(handed, result);
                if self.bound.is_some() {
                    // the hand-over may have lowered the waiting bytes
                    self.note_moved();
                }
                handed += 1;
                idle = 0;
                continue;
            }
            assert!(
                !self.failed.load(Ordering::Acquire),
                "search_in_order: a search of the pass failed"
            );
            match self.claim(handed) {
                Claim::Item(i) => {
                    idle = 0;
                    if busy.is_none() {
                        busy = self.busy();
                    }
                    let state = state.get_or_insert_with(init);
                    self.search(i, state, search);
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
pub(super) fn search_in_order<S, R: Send>(
    n: usize,
    window: usize,
    assist: bool,
    units: Option<&super::x_bnunits::XUnits>,
    init: &(impl Fn() -> S + Sync),
    search: &(impl Fn(&mut S, usize) -> R + Sync),
    hand_over: &mut (dyn FnMut(usize, R) + Send),
) {
    search_in_order_bounded(n, window, assist, None, units, init, search, hand_over);
}

/// No NCBI counterpart (scheduling only): `search_in_order` with a window that `bound` narrows
/// (`WaitingBound`). `units`: the batch's registry (EXPERIMENT LOSAT_X_BNUNITS, stage D1;
/// `Window::units`).
#[allow(clippy::too_many_arguments)]
pub(super) fn search_in_order_bounded<S, R: Send>(
    n: usize,
    window: usize,
    assist: bool,
    bound: Option<WaitingBound<'_>>,
    units: Option<&super::x_bnunits::XUnits>,
    init: &(impl Fn() -> S + Sync),
    search: &(impl Fn(&mut S, usize) -> R + Sync),
    hand_over: &mut (dyn FnMut(usize, R) + Send),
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
fn drive<S, R: Send>(
    hand_any: bool,
    shared: Window<'_, R>,
    init: &(impl Fn() -> S + Sync),
    search: &(impl Fn(&mut S, usize) -> R + Sync),
    hand_over: &mut (dyn FnMut(usize, R) + Send),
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
        let _in_pass = shared.units.map(super::x_bnunits::XUnits::enter_pass);
        if hand_any {
            crate::utils::xreach::x_reach!("LOSAT_X_BNHANDANY", true);
            let caller = rayon::current_thread_index().unwrap_or(0);
            shared.holder.0.store(caller, Ordering::Relaxed);
            let hand_over = Mutex::new(hand_over);
            rayon::broadcast(|ctx| {
                wait_for_every_loop(&started, ctx.num_threads());
                shared.participant(ctx.index(), init, search, &hand_over);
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
        let owner = Mutex::new(Some(hand_over));
        rayon::broadcast(|ctx| {
            let hand_over = owner.lock().unwrap_or_else(|e| e.into_inner()).take();
            wait_for_every_loop(&started, ctx.num_threads());
            match hand_over {
                Some(hand_over) => shared.owner(init, search, hand_over),
                None => shared.helper(init, search),
            }
        });
        return;
    }
    if hand_any {
        shared.participant(0, init, search, &Mutex::new(hand_over));
        assert_eq!(
            shared.handed.0.load(Ordering::SeqCst),
            n,
            "search_in_order: every item is handed over"
        );
        return;
    }
    shared.owner(init, search, hand_over);
}

#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "x_bnstream_tests.rs"]
mod tests;
