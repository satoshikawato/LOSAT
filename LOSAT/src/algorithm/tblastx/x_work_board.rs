//! EXPERIMENT (LOSAT_X_TBXBOARD): one board per TBLASTX search on which the subjects' units and
//! the linking calls' groups are handed out, groups first, then units by batch and subject order.
//! The windows in which a subject's six frames are translated are handed out as groups are
//! (LOSAT_X_TBXFRAMEPAR, translation.rs `x_each_on_pool`): a subject's units wait for them.
//!
//! No NCBI counterpart: NCBI searches its subjects one after the other on each thread
//! (blast_engine.c:1409-1413) and links each subject's HSP list on that thread
//! (blast_engine.c:870-873); LOSAT splits both into independent items (the units of PAIRPAR, the
//! groups of LINKSLICES), and a subject's translation (blast_util.c:1299-1308) into windows, whose
//! results do not depend on the thread that runs them or on when it runs them (x_pair_par.rs
//! `run_units`, x_link_slices.rs items 2-4, translation.rs `x_frames_on_pool`). This file only
//! chooses which thread runs which item, and when.
//!
//! # Why
//!
//! With rayon's work stealing every subject of a batch (TBXNEXT) runs its units at once, so the
//! subjects of a batch end their seed stage together and their linking chains all start at the
//! end of the batch; a chain's link groups, pushed on its thread's deque, are stolen only by a
//! thread that has run out of its own units. On the genome 3 x 3 input at 16 threads the search
//! ends with one thread linking a self-comparison's largest groups after every unit has run. Here:
//!
//! 1. Units are taken in batch order, then subject order: a batch's first subject ends its seed
//!    stage first, and its chain links while the later subjects' units run.
//! 2. A thread that helps takes groups before units: a chain's groups run on the threads that take
//!    items as soon as they are free, while the remaining units wait, so the chain ends early.
//! 3. A subject's thread takes its own units only. When it took groups and earlier subjects' units
//!    first, the other threads took most of its units meanwhile and it then blocked on them: with
//!    the genome 3 x 3 input's subjects cut into 18,838 pieces of 100 bp the search took longer at
//!    16 threads than without the board.
//!
//! # How (no thread waits in the pool)
//!
//! An owner (a subject's thread with its units, a chain's thread with its groups) puts its items on
//! the board and takes its own items only, until none is left to take, then blocks until
//! the items others took have run. A helper (a thread of the batch's subject loop without a subject)
//! takes items until there is nothing left it may take, and sleeps while a subject of its batch has
//! not yet put its units on the board; a `rayon::spawn` job of the board takes one group.
//! Items are pure work: a unit's scan and a group's kernel make no pool call and wait for nothing
//! (a window of a subject's frames takes the two short locks that hand out the windows, always in the
//! same order), so an item that was taken always ends, and a blocked owner always
//! wakes. Taking an item never runs a pool job, so no subject or chain runs nested inside another
//! (the problem of x_batch_pipe.rs item 6).
//!
//! # The seats (a subject costs its thread nothing shared)
//!
//! A batch may have hundreds of thousands of subjects of a few hundred bases, and while each thread
//! has subjects of its own no thread helps. So a subject's units need no allocation, no lock and no
//! write to memory another thread writes: each thread of the batch's subject loop has one seat
//! (`XSeat`, in cache lines of its own) for the units of the subject it searches, used again by its
//! next subject. The units are on the seat from before the first one runs, so a thread that comes
//! to help takes from the seats at once, also while an owner is inside a long unit.
//!
//! 1. A seat's word `units` holds the number of units and the next one to take. A take adds one and
//!    reads both from the word as it was, so a take counts for the subject that was on the seat at
//!    that moment, however long before the helper chose the seat: either its index is below the number
//!    of units, and the owner cannot leave that subject before the unit has run (2.), or it took
//!    nothing. A helper reads `run` only after such a take, and the owner writes `run` only while the
//!    word holds no units (0), so the closure read is the one of the subject the unit is of.
//! 2. The owner counts the units it ran itself; helpers count theirs under the seat's lock. When the
//!    owner finds no unit left (or unwinds: a panic in a unit it ran) it empties the word, which
//!    says how many units were taken, and those it did not run itself it waits for, under that lock,
//!    where the helper that makes the count complete wakes it. A unit of a helper that panics counts
//!    as run too, and the owner then panics after the wait: the subject's lists are not complete.
//! 3. A subject is closed (`XSeat::closed`) after its units are on the seat, or when its search ends
//!    without any, once per subject. The counts only grow, and add up to the number of subjects only
//!    when every subject of the batch has put its units on a seat; then a seat without units left has
//!    none to come. So `drained`, which reads the counts before the words, never says so too early,
//!    and `help` does not return before every unit of the batch has been taken.
//! 4. A helper that finds nothing sleeps on the bell, which an owner rings after its units are on the
//!    seat and after it closes a subject. A ring that comes between the helper's look and its sleep is
//!    missed; the sleep is bounded (`XBell`), so the helper looks again 1 ms later at most, and
//!    no unit waits for it meanwhile: its owner goes on taking.
//!
//! Lifetimes: an item's closure borrows its owner's frame; the board holds it as a raw pointer
//! that is read only after a successful take, and the owner returns only when every taken item has run
//! (`XHeldSeat`; for groups `XSet::wait`).

use std::cell::{Cell, UnsafeCell};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock};

// The item sets and their owner's hold (`utils/xitems.rs`), shared with BLASTX.
pub(crate) use crate::utils::xitems::{in_item, XTaker};
use crate::utils::xitems::{Run, XInItem, XOwned, XSet};

// No NCBI counterpart: the variable is read once per process; it chooses which thread runs which
// unit and group, not a value NCBI computes.
/// `LOSAT_X_TBXBOARD` (strict set, `utils/xswitch.rs`): native builds with the parallel feature.
pub(crate) fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| {
        cfg!(all(feature = "parallel", not(target_arch = "wasm32")))
            && crate::utils::xswitch::on("LOSAT_X_TBXBOARD")
    })
}

/// Where a thread of a subject loop sleeps while no item is left to take and a subject has not yet
/// put its units on the board (module doc, The seats, 4.). A ring that comes just before the
/// sleeper counts itself is missed, so the sleep is bounded: such a thread wakes 1 ms later at most,
/// and so does a thread whose loop stopped (`XBoard::help`).
#[derive(Default)]
struct XBell {
    lock: Mutex<()>,
    rung: Condvar,
    sleepers: AtomicUsize,
}

impl XBell {
    fn ring(&self) {
        if self.sleepers.load(Ordering::SeqCst) > 0 {
            let _lock = self.lock.lock().unwrap_or_else(|e| e.into_inner());
            self.rung.notify_all();
        }
    }

    fn sleep(&self) {
        let lock = self.lock.lock().unwrap_or_else(|e| e.into_inner());
        self.sleepers.fetch_add(1, Ordering::SeqCst);
        let waited = self
            .rung
            .wait_timeout(lock, std::time::Duration::from_millis(1));
        self.sleepers.fetch_sub(1, Ordering::SeqCst);
        drop(waited);
    }
}

/// Where a thread of a batch's subject loop puts the units of the subject it searches (module doc,
/// The seats). Aligned to two cache lines, which x86-64 cores fetch together: no two threads'
/// seats share one.
#[derive(Default)]
#[repr(align(128))]
struct XSeat {
    /// The number of units on the seat in the high half, the next one to take in the low half; 0:
    /// no units. A thread that finds none left before it adds does not add, so the low half goes
    /// past the number by the threads at most.
    units: AtomicU64,
    /// The subject on the seat, for the helpers' order only.
    subject: AtomicUsize,
    /// What runs a unit of the subject.
    run: UnsafeCell<Option<*const Run<'static>>>,
    /// An owner holds the seat (`XHeldSeat`).
    held: AtomicBool,
    /// The subjects this seat's thread has closed.
    closed: AtomicUsize,
    /// One more than the last of them; its thread's own.
    last_closed: AtomicUsize,
    /// The units of the subject that helpers have run.
    others: Mutex<XOthers>,
    others_ran: Condvar,
}

#[derive(Default)]
struct XOthers {
    ran: usize,
    /// The owner waits for this many.
    wanted: Option<usize>,
    /// One of them panicked.
    panicked: bool,
}

// SAFETY: `run` is written by the seat's one owner (`XHeldSeat::hold`) while the seat has no units,
// and read only after a take of a unit, which the owner waits for before it changes the seat again;
// the closure is `Sync`.
unsafe impl Send for XSeat {}
unsafe impl Sync for XSeat {}

impl XSeat {
    /// The number of units and the next to take, from `units`.
    fn split(units: u64) -> (usize, usize) {
        ((units >> 32) as usize, units as u32 as usize)
    }

    /// A unit is left to take.
    fn any_left(&self) -> bool {
        let (n, next) = Self::split(self.units.load(Ordering::Acquire));
        next < n
    }

    /// Takes the next unit of the subject on the seat; None when none was left.
    fn take(&self) -> Option<usize> {
        if !self.any_left() {
            return None;
        }
        let (n, next) = Self::split(self.units.fetch_add(1, Ordering::AcqRel));
        (next < n).then_some(next)
    }

    /// Takes and runs one unit for the seat's owner; false when none was left.
    fn help(&self, taker: &mut XTaker) -> bool {
        /// A unit that a helper runs: it counts as run when it returns or panics.
        struct Ran<'a>(&'a XSeat);
        impl Drop for Ran<'_> {
            fn drop(&mut self) {
                let mut others = self.0.others.lock().unwrap_or_else(|e| e.into_inner());
                others.ran += 1;
                others.panicked |= std::thread::panicking();
                if others.wanted == Some(others.ran) {
                    self.0.others_ran.notify_one();
                }
            }
        }
        let Some(i) = self.take() else {
            return false;
        };
        let _ran = Ran(self);
        let _in_item = XInItem::enter();
        // SAFETY: a unit was taken, so its owner waits for `_ran` before it writes `run` or leaves the
        // frame the closure borrows (`XHeldSeat`).
        unsafe {
            let run = (*self.run.get()).expect("a seat with units has their closure");
            (*run)(i, taker);
        }
        true
    }
}

/// An owner's hold on its seat, from before its units are on it. The drop, also of an owner that
/// unwinds, takes the units off and returns when every unit a helper took has run.
struct XHeldSeat<'a> {
    seat: &'a XSeat,
    /// The units the owner has started itself.
    own: usize,
}

impl<'a> XHeldSeat<'a> {
    /// Puts the `n` units of subject `s` on `seat`.
    fn hold(seat: &'a XSeat, s: usize, n: usize, run: &Run<'_>) -> Self {
        assert!(
            !seat.held.swap(true, Ordering::Acquire),
            "a thread searches one subject of a batch at a time"
        );
        let n = u32::try_from(n).expect("a subject's units are counted in 32 bits");
        // SAFETY: this owner alone holds the seat, and no helper reads `run`: every take of the
        // subject before has been waited for, and a take of the word 0 gives no unit. The lifetime
        // is erased for the helpers; the drop ends their use of it.
        unsafe {
            *seat.run.get() = Some(std::mem::transmute::<*const Run<'_>, *const Run<'static>>(
                run,
            ));
        }
        seat.subject.store(s, Ordering::Relaxed);
        seat.units.store(u64::from(n) << 32, Ordering::Release);
        Self { seat, own: 0 }
    }

    /// The next unit for the owner to run.
    fn next(&mut self) -> Option<usize> {
        let unit = self.seat.take();
        self.own += usize::from(unit.is_some());
        unit
    }

    /// Takes the units off the seat and returns when every unit a helper took has run: whether one
    /// of them panicked. The seat has no units after it, so a second call waits for nothing.
    fn finish_units(&mut self) -> bool {
        let (n, next) = XSeat::split(self.seat.units.swap(0, Ordering::AcqRel));
        let wanted = next.min(n) - std::mem::take(&mut self.own);
        let mut panicked = false;
        if wanted > 0 {
            let mut others = self.seat.others.lock().unwrap_or_else(|e| e.into_inner());
            others.wanted = Some(wanted);
            while others.ran < wanted {
                others = self
                    .seat
                    .others_ran
                    .wait(others)
                    .unwrap_or_else(|e| e.into_inner());
            }
            panicked = std::mem::take(&mut *others).panicked;
        }
        panicked
    }
}

impl Drop for XHeldSeat<'_> {
    fn drop(&mut self) {
        self.finish_units();
        self.seat.held.store(false, Ordering::Release);
    }
}

/// The units of one batch's subjects, on the seats of its subject loop's threads.
pub(crate) struct XBatch {
    bell: Arc<XBell>,
    subjects: usize,
    /// One per thread of the pool, and one for a subject loop outside it.
    seats: Arc<[XSeat]>,
    /// The last subject is closed. Threads take the subjects in their order, so until then not every
    /// subject is, and `drained` need not read the seats.
    last_closed: AtomicBool,
    /// No subject of the batch puts units on the board (`close_all`).
    without_units: AtomicBool,
}

impl XBatch {
    /// The seat of this thread, which runs the batch's subject loop.
    fn seat(&self) -> &XSeat {
        let outside = self.seats.len() - 1;
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        let index = rayon::current_thread_index().map_or(outside, |thread| thread.min(outside));
        #[cfg(not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )))]
        let index = outside;
        &self.seats[index]
    }

    /// Closes subject `s`, the subject this thread searches on `seat`, unless it is closed.
    fn close(&self, seat: &XSeat, s: usize) {
        // Only the seat's thread writes the two counts, so they need no read-modify-write.
        if seat.last_closed.load(Ordering::Relaxed) == s + 1
            || self.without_units.load(Ordering::Relaxed)
        {
            return;
        }
        seat.last_closed.store(s + 1, Ordering::Relaxed);
        let closed = seat.closed.load(Ordering::Relaxed);
        seat.closed.store(closed + 1, Ordering::Release);
        if s + 1 == self.subjects {
            self.last_closed.store(true, Ordering::Release);
        }
        self.bell.ring();
    }

    /// Every subject has put its units on a seat (or will put none) and none is left to take.
    pub(crate) fn drained(&self) -> bool {
        if self.without_units.load(Ordering::Relaxed) {
            return true;
        }
        if !self.last_closed.load(Ordering::Acquire) {
            return false;
        }
        // The counts before the words (module doc, The seats, 3.).
        let closed: usize = self
            .seats
            .iter()
            .map(|seat| seat.closed.load(Ordering::Acquire))
            .sum();
        closed == self.subjects && !self.seats.iter().any(XSeat::any_left)
    }

    /// Takes and runs one unit of the lowest subject that has one left.
    fn run_one(&self, taker: &mut XTaker) -> bool {
        while let Some(seat) = self
            .seats
            .iter()
            .filter(|seat| seat.any_left())
            .min_by_key(|seat| seat.subject.load(Ordering::Relaxed))
        {
            if seat.help(taker) {
                return true;
            }
        }
        false
    }

    /// The subject `s`, which this thread searches, will put no units on the board (it returned
    /// before its units); nothing when it has put them there.
    pub(crate) fn close_without_units(&self, s: usize) {
        self.close(self.seat(), s);
    }

    /// No subject of the batch puts units on the board (a batch without the unit path); before its
    /// subject loop.
    pub(crate) fn close_all(&self) {
        self.without_units.store(true, Ordering::Relaxed);
    }
}

/// The group sets of one search. The board's helper job holds it, so it outlives the board.
#[derive(Default)]
struct XGroups {
    sets: Mutex<Vec<Arc<XSet>>>,
    /// A helper job waits in a thread's queue (`x_spawn_group_helper`).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    queued: AtomicBool,
}

impl XGroups {
    /// Takes and runs one item of any set; false when there was none.
    fn run_one(&self, taker: &mut XTaker) -> bool {
        loop {
            let set = {
                let mut sets = self.sets.lock().unwrap_or_else(|e| e.into_inner());
                sets.retain(|set| !set.taken());
                sets.first().cloned()
            };
            match set {
                Some(set) => {
                    if set.run_one(taker) {
                        return true;
                    }
                }
                None => return false,
            }
        }
    }

    /// An item of some set is left to take.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn any_left(&self) -> bool {
        self.sets
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .iter()
            .any(|set| !set.taken())
    }
}

/// The board of one search.
#[derive(Default)]
pub(crate) struct XBoard {
    groups: Arc<XGroups>,
    batches: Mutex<Vec<Arc<XBatch>>>,
    bell: Arc<XBell>,
}

impl XBoard {
    /// A batch of `subjects` subjects whose loop runs on a pool of `threads` threads, or outside it;
    /// its units are taken after the batches before it.
    pub(crate) fn batch(&self, subjects: usize, threads: usize) -> Arc<XBatch> {
        let batch = Arc::new(XBatch {
            bell: Arc::clone(&self.bell),
            subjects,
            seats: (0..=threads).map(|_| XSeat::default()).collect(),
            last_closed: AtomicBool::new(false),
            without_units: AtomicBool::new(false),
        });
        self.batches
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .push(Arc::clone(&batch));
        batch
    }

    /// The batch has ended its subject loop.
    pub(crate) fn end_batch(&self, batch: &Arc<XBatch>) {
        self.batches
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .retain(|b| !Arc::ptr_eq(b, batch));
    }

    /// Takes and runs one item: a group of any linking call first, then a unit by batch and
    /// subject order. False when there was none.
    fn run_one(&self, taker: &mut XTaker) -> bool {
        self.groups.run_one(taker) || {
            let batches: Vec<Arc<XBatch>> = self
                .batches
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .clone();
            batches.iter().any(|batch| batch.run_one(taker))
        }
    }

    /// Takes and runs one item (groups first, then units by batch and subject order); false when
    /// there was none. For a thread that waits outside the pool.
    pub(crate) fn take_one(&self, taker: &mut XTaker) -> bool {
        self.run_one(taker)
    }

    /// A subject's units: `run(i, taker)` for every `i < n`, on this thread (which takes this
    /// subject's units only, Why 3.) with its own `taker`, on the board's takers and, for a batch's
    /// only subject, on up to `threads - 1` helper jobs. Returns when every unit has run. The taker's
    /// scratch goes before this thread waits for units that others took: it is not held for
    /// a thread that only waits.
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        expect(dead_code, reason = "used only with `parallel` threads")
    )]
    pub(crate) fn run_units(
        &self,
        batch: &XBatch,
        s: usize,
        n: usize,
        run: &Run<'_>,
        taker: &mut XTaker,
    ) {
        let seat = batch.seat();
        let mut held = XHeldSeat::hold(seat, s, n, run);
        // Closing rings the bell.
        batch.close(seat, s);
        // The seat's own helpers, for the batch's only subject: it has no subject-loop threads to
        // take its units. In a subject loop (TBXNEXT's broadcast) every pool thread is in the loop
        // and takes units from the board (its subjects', then `help`), so helpers there would only
        // wait in the threads' queues until the loop ends. A helper takes this subject's units only,
        // so a thread that runs it inside a pool wait holds it for this subject's units at most.
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        if batch.subjects == 1 {
            for _ in 0..rayon::current_num_threads().min(n).saturating_sub(1) {
                let seats = Arc::clone(&batch.seats);
                rayon::spawn(move || {
                    let mut taker = XTaker::default();
                    while seats.iter().any(|seat| seat.help(&mut taker)) {}
                });
            }
        }
        let in_item = XInItem::enter();
        while let Some(i) = held.next() {
            run(i, taker);
        }
        drop(in_item);
        if held.own < n {
            taker.scratch = None;
        }
        // Waits for the units that others took.
        let panicked = held.finish_units();
        drop(held);
        assert!(
            !panicked,
            "a unit of this subject panicked on another thread"
        );
    }

    /// A linking call's groups, or the windows of a subject's frames: `run(i, taker)` for every
    /// `i < n` (the largest group first is the caller's order), on this thread, on the board's
    /// takers before any unit, and on the board's helper jobs. Returns when every group has run.
    pub(crate) fn run_groups(&self, n: usize, run: &Run<'_>) {
        self.run_set(n, run, true);
    }

    /// `run_groups`, with or without the helper job (a panic in a `rayon::spawn` job aborts, so the
    /// tests of a panicking item run without it).
    fn run_set(
        &self,
        n: usize,
        run: &Run<'_>,
        #[cfg_attr(
            not(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            )),
            expect(
                unused_variables,
                reason = "the helper job is spawned only with `parallel` threads"
            )
        )]
        helper: bool,
    ) {
        let set = XSet::new(run, n);
        let owned = XOwned(&set);
        self.groups
            .sets
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .push(Arc::clone(&set));
        self.bell.ring();
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        if helper && n > 1 {
            x_spawn_group_helper(&self.groups);
        }
        let mut taker = XTaker::default();
        while set.run_one(&mut taker) {}
        set.wait();
        drop(owned);
        // Its set leaves the list here: with every thread an owner nothing else may take from the
        // list, and a batch of N subjects would keep N sets until a helper job runs.
        self.groups
            .sets
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .retain(|other| !Arc::ptr_eq(other, &set));
    }

    /// A thread of `batch`'s subject loop without a subject: takes items until the batch's units
    /// are all taken (it waits, without the pool, while a subject has not yet put its units), or
    /// the loop stopped (`stopped`: a subject's search panicked, so the subjects not yet taken will
    /// never close).
    #[cfg_attr(
        not(all(feature = "parallel", not(target_arch = "wasm32"))),
        expect(
            dead_code,
            reason = "used only by the subject loop's helper, with `parallel` off wasm32"
        )
    )]
    pub(crate) fn help(&self, batch: &XBatch, stopped: &AtomicBool) {
        let mut taker = XTaker::default();
        loop {
            if self.run_one(&mut taker) {
                continue;
            }
            if batch.drained() || stopped.load(Ordering::Relaxed) {
                return;
            }
            self.bell.sleep();
        }
    }
}

/// The board's helper job, one in the threads' queues at a time: a thread that runs it spawns the
/// next while groups are left, so idle threads join one after the other, and sets whose items
/// were all taken by others leave at most this one job behind, however many subjects a batch has.
/// One item per job: a job that a thread runs inside a pool wait (nested) holds that thread for one
/// item at most.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_spawn_group_helper(groups: &Arc<XGroups>) {
    if groups.queued.swap(true, Ordering::AcqRel) {
        return;
    }
    let groups = Arc::clone(groups);
    rayon::spawn(move || {
        groups.queued.store(false, Ordering::Release);
        if groups.any_left() {
            x_spawn_group_helper(&groups);
        }
        let mut taker = XTaker::default();
        groups.run_one(&mut taker);
    });
}

thread_local! {
    // The board and batch of the subject this thread searches (`enter`).
    static CURRENT: Cell<Option<(*const XBoard, *const XBatch)>> = const { Cell::new(None) };
}

/// The board and batch of this thread's subject until the guard drops.
pub(crate) struct XEntered(Option<(*const XBoard, *const XBatch)>);

impl Drop for XEntered {
    fn drop(&mut self) {
        CURRENT.with(|current| current.set(self.0));
    }
}

/// This thread searches a subject of `batch` on `board` until the guard drops.
pub(crate) fn enter(board: &XBoard, batch: &XBatch) -> XEntered {
    XEntered(CURRENT.with(|current| current.replace(Some((board, batch)))))
}

/// The board and batch of this thread's subject (`enter`), if any.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) fn current<'a>() -> Option<(&'a XBoard, &'a XBatch)> {
    // SAFETY: the pointers are set by `enter` from references that outlive its guard, and the
    // guard restores the value before them on drop; the subject's work that reads them runs
    // inside the guard's life on this thread.
    CURRENT
        .with(Cell::get)
        .map(|(board, batch)| unsafe { (&*board, &*batch) })
}

#[cfg(all(test, feature = "parallel", not(target_arch = "wasm32")))]
#[path = "x_work_board_tests.rs"]
mod tests;
