//! No NCBI counterpart: a set of independent items that its owner runs with the idle threads of the
//! pool, where the owner never runs a pool job while it waits.
//!
//! The items are independent pieces of one NCBI loop (the groups of a TBLASTX linking call and the
//! windows of a subject's six frames, `tblastx/x_work_board.rs` and `tblastx/translation.rs`; the
//! contexts of a BLASTX query batch that SEG filters and whose statistical blocks are computed, and
//! the chunks of a split query that are set up, `blastx/query_setup.rs`, `blastx/parameters.rs`,
//! `blastx/split.rs`; the queries of a BLASTN gapped stage and the alignments made ahead of its
//! loop, `blastn/blast_engine/x_qgroup_par.rs`, `prelim_hsp_list.rs`, `traceback_hsp.rs`,
//! `traceback_list.rs`), whose results do not depend on the thread that runs them or on when it runs
//! them. This file only chooses which thread runs which item, and when.
//!
//! # Why
//!
//! A thread that waits in a pool call (`join`, `par_iter`, the end of a `scope`) runs other jobs of
//! the pool meanwhile, from its own queue or stolen from another thread's, and returns only when the
//! job it took has ended. Inside a flow of long tasks (BLASTX searches every query batch as a task,
//! `blastx/native.rs` `x_flow`, and its composition redo hands out helpers that run until the loop is
//! claimed) such a job is another batch's search or helper: the 120 contexts of one 80,000-letter
//! batch, 5 ms of SEG on one thread, took seconds to filter at 16 threads (`q200k`, `BATCH_SIZE`
//! 40000, `-use_sw_tback`: 19.6 to 52.8 s of SEG for 5 batches), and the batch started its search
//! that much later. The `-db` traceback of BLASTN runs its sequences in a `par_iter`: a worker that
//! waited in the pool for one sequence's queries started another sequence, with its letters and
//! scratch, on top of the first.
//!
//! # How (no thread waits in the pool)
//!
//! An owner (a chain's thread with its groups, a subject's thread with its frames' windows, a
//! batch's thread with its contexts) puts an item set on the board and takes its set's items only,
//! until none is left to take, then blocks until the items others took have run. A helper of the
//! board (a thread of the batch's subject loop without a subject) takes items until there is nothing
//! left it may take, and a `rayon::spawn` job of the board takes one group; a helper job of an
//! `x_each` set queues the next helper job and takes one item (one job per owner thread waits at a
//! time, `XPlace`). Items are pure work: they make no pool call and wait for no other item (a window
//! of a subject's frames takes the two short locks that hand out the windows, always in the same
//! order), so an item that was taken always ends, and a blocked owner always wakes. The items of
//! `x_beside` are helpers that work beside the owner's own loop: they may last until that loop ends
//! (it makes no pool call either), and the owner takes none of them.
//! `x_each_state` is `x_beside` whose helpers take indexes from the owner's counter, each with one
//! state. Taking an item never runs a pool job, so no long task runs nested inside an owner's wait
//! (the problem of `tblastx/x_batch_pipe.rs` item 6).
//!
//! Lifetimes: an item set's closure borrows its owner's frame; the set holds it as a raw pointer
//! that is read only for an index below the set's length, after a successful take, and the owner
//! returns only when every taken index has run (`XSet::wait`, `XSet::close`). A helper job that
//! starts after its owner returned finds no index left to take and reads nothing of the frame.

use std::any::Any;
use std::cell::Cell;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};

/// What a taker lends the items it runs: the unit path keeps its scratch here, made by the first
/// unit the taker runs. A helper's goes when it stops; a subject loop's worker keeps its own
/// for its next subject, but not while it waits for units that others took, and from the merge of a
/// subject with init HSPs on only the merge's lists (`tblastx/x_pair_par.rs` `XScratch`).
#[derive(Default)]
pub(crate) struct XTaker {
    pub(crate) scratch: Option<Box<dyn Any>>,
}

pub(crate) type Run<'a> = dyn Fn(usize, &mut XTaker) + Sync + 'a;

/// A set of independent items: a linking call's groups, the windows of a subject's frames, a batch's
/// contexts. (A TBLASTX subject's units go on their thread's seat, `tblastx/x_work_board.rs` `XSeat`.)
pub(crate) struct XSet {
    run: *const Run<'static>,
    n: usize,
    next: AtomicUsize,
    done: Mutex<usize>,
    all_done: Condvar,
}

// SAFETY: `run` is a `Sync` closure; it is called only for a taken index below `n`, and its owner
// does not return before every such call has returned (`XSet::wait`, `XSet::close`).
unsafe impl Send for XSet {}
unsafe impl Sync for XSet {}

impl XSet {
    pub(crate) fn new(run: &Run<'_>, n: usize) -> Arc<Self> {
        // SAFETY: the lifetime is erased for the takers; see the type's `Send` / `Sync`.
        let run: *const Run<'static> = unsafe { std::mem::transmute(run) };
        Arc::new(Self {
            run,
            n,
            next: AtomicUsize::new(0),
            done: Mutex::new(0),
            all_done: Condvar::new(),
        })
    }

    /// Takes the next index; None when none was left to take.
    fn take(&self) -> Option<usize> {
        if self.next.load(Ordering::Acquire) >= self.n {
            return None;
        }
        let i = self.next.fetch_add(1, Ordering::AcqRel);
        (i < self.n).then_some(i)
    }

    /// Takes and runs one item; false when none was left to take.
    pub(crate) fn run_one(&self, taker: &mut XTaker) -> bool {
        let Some(i) = self.take() else {
            return false;
        };
        let _ran = XRan::start(self);
        // SAFETY: see the type's `Send` / `Sync`.
        unsafe { (*self.run)(i, taker) };
        true
    }

    /// `run_one` for a helper job, which must not unwind: a panic of the item goes to `on_panic`
    /// before the item counts as run, so an owner that wakes because every item has run finds it.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn run_one_catching(
        &self,
        taker: &mut XTaker,
        on_panic: impl FnOnce(Box<dyn Any + Send>),
    ) -> bool {
        let Some(i) = self.take() else {
            return false;
        };
        let _ran = XRan::start(self);
        if let Err(panic) = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            // SAFETY: see the type's `Send` / `Sync`.
            unsafe { (*self.run)(i, taker) }
        })) {
            on_panic(panic);
        }
        true
    }

    /// Every item has been taken.
    pub(crate) fn taken(&self) -> bool {
        self.next.load(Ordering::Acquire) >= self.n
    }

    /// Blocks until every item has run.
    pub(crate) fn wait(&self) {
        let mut done = self.done.lock().unwrap_or_else(|e| e.into_inner());
        while *done < self.n {
            done = self.all_done.wait(done).unwrap_or_else(|e| e.into_inner());
        }
    }

    /// Lets no item be taken any more and blocks until every taken one has run. The items nobody
    /// took count as run, so the last taken item to end wakes this wait as it wakes `wait`.
    fn close(&self) {
        let taken = self.next.fetch_max(self.n, Ordering::AcqRel).min(self.n);
        *self.done.lock().unwrap_or_else(|e| e.into_inner()) += self.n - taken;
        self.wait();
    }
}

/// An item being run: it counts as run when it returns or panics (the drop), so its owner never
/// waits for it forever, and `in_item` holds on its thread meanwhile.
struct XRan<'a>(&'a XSet, Option<XInItem>);

impl<'a> XRan<'a> {
    fn start(set: &'a XSet) -> Self {
        Self(set, Some(XInItem::enter()))
    }
}

impl Drop for XRan<'_> {
    fn drop(&mut self) {
        self.1 = None;
        let mut done = self.0.done.lock().unwrap_or_else(|e| e.into_inner());
        *done += 1;
        if *done == self.0.n {
            self.0.all_done.notify_all();
        }
    }
}

/// The owner's hold on its set: if the owner unwinds (a panic in an item it ran, or in the body of
/// `x_beside`), no item is taken any more and the guard waits for the items others took, which
/// borrow the owner's frame, before the panic goes on (`XSet::close`).
pub(crate) struct XOwned<'a>(pub(crate) &'a XSet);

impl Drop for XOwned<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.close();
        }
    }
}

thread_local! {
    // This thread runs an item: the item's own parallel steps stay on the thread (no pool, no
    // board, no set of its own).
    static IN_ITEM: Cell<bool> = const { Cell::new(false) };
}

/// `in_item` holds on this thread until the guard drops, which gives it the value it had before.
pub(crate) struct XInItem(bool);

impl XInItem {
    pub(crate) fn enter() -> Self {
        Self(IN_ITEM.with(|flag| flag.replace(true)))
    }
}

impl Drop for XInItem {
    fn drop(&mut self) {
        IN_ITEM.with(|flag| flag.set(self.0));
    }
}

/// Whether this thread is running an item (an item makes no pool call).
pub(crate) fn in_item() -> bool {
    IN_ITEM.with(Cell::get)
}

/// A set of `x_each` or `x_beside` that helper jobs may join.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct XHelped {
    set: Arc<XSet>,
    /// The first panic of an item that a helper job ran, raised again by the owner (a panic in a
    /// `rayon::spawn` job would end the process).
    panic: Mutex<Option<Box<dyn Any + Send>>>,
}

/// Where a thread's helper jobs find the set it owns now. One helper job per owner thread waits in
/// the pool's queues at a time, for whichever set is open when a thread runs it, so the sets that
/// nobody came to leave no job each behind (a search of many small stages opens hundreds of
/// thousands of sets, and a busy pool would keep a job of each).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[derive(Default)]
struct XPlace {
    /// A helper job waits in a thread's queue.
    queued: std::sync::atomic::AtomicBool,
    open: Mutex<Option<Arc<XHelped>>>,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
thread_local! {
    static PLACE: Arc<XPlace> = Arc::default();
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl XPlace {
    fn open(&self) -> std::sync::MutexGuard<'_, Option<Arc<XHelped>>> {
        self.open.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// Queues the place's helper job unless one waits. The job queues the next one while items are
    /// left, so idle threads join one after the other. It takes one item: a job that a thread runs
    /// inside a pool wait holds that thread for one item (of `x_beside`, up to its owner's whole
    /// loop).
    ///
    /// No set is missed: its owner opens it before it looks at `queued`, and a job clears `queued`
    /// before it looks at `open`, both through the lock of `open`. So either the job sees the set,
    /// or the owner sees that no job waits and queues one.
    fn invite(self: &Arc<Self>) {
        if self.queued.swap(true, Ordering::AcqRel) {
            return;
        }
        let place = Arc::clone(self);
        rayon::spawn(move || {
            place.queued.store(false, Ordering::Release);
            let Some(helped) = place.open().clone() else {
                return;
            };
            if helped.set.taken() {
                return;
            }
            place.invite();
            let mut taker = XTaker::default();
            // The payload is stored before the item counts as run (`run_one_catching`), so the
            // owner, which reads it once every item has run, cannot miss it.
            helped.set.run_one_catching(&mut taker, |panic| {
                helped
                    .panic
                    .lock()
                    .unwrap_or_else(|e| e.into_inner())
                    .get_or_insert(panic);
            });
        });
        crate::utils::threading::x_flow_wake();
    }
}

/// The owner's set while helper jobs may join it; the drop, also when the owner unwinds, takes it
/// out of the thread's place and puts back the one that was there.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct XOpen {
    place: Arc<XPlace>,
    helped: Arc<XHelped>,
    outer: Option<Arc<XHelped>>,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl XOpen {
    fn new(set: &Arc<XSet>) -> Self {
        let place = PLACE.with(Arc::clone);
        let helped = Arc::new(XHelped {
            set: Arc::clone(set),
            panic: Mutex::new(None),
        });
        let outer = place.open().replace(Arc::clone(&helped));
        place.invite();
        Self {
            place,
            helped,
            outer,
        }
    }

    /// Raises the first panic of an item that a helper job ran; called once every item has run.
    fn raise(&self) {
        let panic = self
            .helped
            .panic
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .take();
        if let Some(panic) = panic {
            std::panic::resume_unwind(panic);
        }
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl Drop for XOpen {
    fn drop(&mut self) {
        let outer = self.outer.take();
        let invites = outer.is_some();
        *self.place.open() = outer;
        if invites {
            self.place.invite();
        }
    }
}

/// `run(i)` for every `i < n`; returns when every item has run. In a pool of 2+ threads this thread
/// takes the items in index order and the pool's idle threads take the next ones (helper
/// jobs); this thread never runs a pool job, and once no item is left to take it blocks until the
/// items other threads took have run. Outside a pool, in a pool of one thread, and inside an item
/// (`in_item`) the items run here one after the other. A panic of an item is raised here.
pub(crate) fn x_each(n: usize, run: &(dyn Fn(usize) + Sync)) {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if n > 1
        && !in_item()
        && rayon::current_thread_index().is_some()
        && rayon::current_num_threads() > 1
    {
        let item = |i: usize, _: &mut XTaker| run(i);
        let set = XSet::new(&item, n);
        let owned = XOwned(&set);
        let open = XOpen::new(&set);
        let mut taker = XTaker::default();
        while set.run_one(&mut taker) {}
        set.wait();
        drop(owned);
        open.raise();
        return;
    }
    for i in 0..n {
        run(i);
    }
}

/// The threads that may share this thread's work: its pool's, or 1 outside a pool and inside an
/// item.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_threads() -> usize {
    if in_item() || rayon::current_thread_index().is_none() {
        1
    } else {
        rayon::current_num_threads()
    }
}

/// `body()` on this thread, with `item(0)` to `item(n - 1)` beside it on the pool's idle threads
/// (helper jobs, one item each). This thread takes no item and runs no pool job: once
/// `body` has returned, or unwinds, no item is taken any more, and it blocks until the taken ones
/// have run. An item may wait for the end of `body` only if `body` always announces that end, also
/// when it unwinds. `body` makes no pool call (this thread could then take an item that waits for
/// `body`). Outside a pool, in a pool of one thread and inside an item no item runs. A panic of an
/// item is raised here, after `body`.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) fn x_beside<T>(n: usize, item: &(dyn Fn(usize) + Sync), body: impl FnOnce() -> T) -> T {
    if n == 0 || x_threads() < 2 {
        return body();
    }
    let run = |i: usize, _: &mut XTaker| item(i);
    let set = XSet::new(&run, n);
    let owned = XOwned(&set);
    let open = XOpen::new(&set);
    let value = body();
    set.close();
    drop(owned);
    open.raise();
    value
}

/// A thread taking the indexes of `x_each_state`: `in_item` holds on it meanwhile, and when it
/// stops, also by a panic, no index is left for the others.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct XTaking<'a> {
    next: &'a AtomicUsize,
    n: usize,
    was_in_item: bool,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl Drop for XTaking<'_> {
    fn drop(&mut self) {
        IN_ITEM.with(|flag| flag.set(self.was_in_item));
        self.next.fetch_max(self.n, Ordering::Relaxed);
    }
}

/// `run(state, i)` for every `i < n`; returns when every one has run. `x_each`, except that each
/// thread that takes part makes one state when it takes its first index, takes indexes (in order)
/// until none is left, and then drops the state. A panic is raised here, and the indexes not yet
/// taken then do not run.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) fn x_each_state<S>(
    n: usize,
    new_state: &(dyn Fn() -> S + Sync),
    run: &(dyn Fn(&mut S, usize) + Sync),
) {
    let next = AtomicUsize::new(0);
    let take_all = || {
        let _taking = XTaking {
            next: &next,
            n,
            was_in_item: IN_ITEM.with(|flag| flag.replace(true)),
        };
        let mut state: Option<S> = None;
        loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= n {
                break;
            }
            run(state.get_or_insert_with(new_state), i);
        }
    };
    let helpers = x_threads().min(n).saturating_sub(1);
    x_beside(helpers, &|_| take_all(), take_all);
}

/// `f(i)` for every `i < n` (`x_each`), in index order.
#[cfg_attr(
    not(feature = "parallel"),
    expect(dead_code, reason = "its callers are the parallel steps of BLASTX")
)]
pub(crate) fn x_map<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let slots: Vec<Mutex<Option<T>>> = (0..n).map(|_| Mutex::new(None)).collect();
    x_each(n, &|i| {
        let value = f(i);
        *slots[i].lock().unwrap_or_else(|e| e.into_inner()) = Some(value);
    });
    slots
        .into_iter()
        .map(|slot| {
            slot.into_inner()
                .unwrap_or_else(|e| e.into_inner())
                .expect("every item ran")
        })
        .collect()
}

#[cfg(all(test, feature = "parallel", not(target_arch = "wasm32")))]
#[path = "xitems_tests.rs"]
mod tests;
