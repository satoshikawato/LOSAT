//! The request of a library call's caller to stop its search, and the one place that reads it.
//!
//! NCBI's engine calls the caller's `TInterruptFnPtr` between its units of work, and a search
//! whose callback says so ends with `BLASTERR_INTERRUPTED`. LOSAT's caller sets a
//! [`StopSignal`] from any thread, and the engine reads it at the same places and at some more
//! ([`Stop`]).
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_message.h:159

use std::cell::RefCell;
use std::fmt;
use std::mem::ManuallyDrop;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

/// Asks a running search to stop. The caller gives it to a search with
/// [`Inputs::stop`](crate::api::Inputs::stop), keeps it or a clone (every clone is the same
/// signal), and calls [`stop`](Self::stop) from any thread; the call then returns
/// [`Error::Stopped`](crate::api::Error::Stopped).
///
/// A signal that was set stays set: a new search takes a new signal. One signal may be given to
/// several searches, which it stops together.
#[derive(Clone, Debug, Default)]
pub struct StopSignal(Arc<Signal>);

/// The flag of a [`StopSignal`]. It is only ever set: a look that saw it set is followed by no look
/// that does not.
#[derive(Debug, Default)]
pub(crate) struct Signal {
    asked: AtomicBool,
    /// The looks so far, and the look that sets the flag (0: none).
    #[cfg(test)]
    looks: std::sync::atomic::AtomicUsize,
    #[cfg(test)]
    at: usize,
    /// The path whose first use sets the flag (`Stop::note`).
    #[cfg(test)]
    at_path: Option<&'static str>,
    /// The engine's paths that the search took, each with the looks before its first use and the
    /// number of its uses (`Stop::note`).
    #[cfg(test)]
    took: std::sync::Mutex<std::collections::BTreeMap<&'static str, (usize, usize)>>,
}

impl StopSignal {
    /// A signal that nobody has set.
    pub fn new() -> Self {
        Self::default()
    }

    /// Asks the searches that hold this signal to stop. It returns at once; the searches end at
    /// their next look.
    pub fn stop(&self) {
        self.0.asked.store(true, Ordering::Relaxed);
    }

    /// Whether [`stop`](Self::stop) was called.
    pub fn is_stopped(&self) -> bool {
        self.0.asked.load(Ordering::Relaxed)
    }

    /// The look before a write of a report in a call with this signal: once the caller asked to
    /// stop, the write fails, so that a long report ends too. The error's kind is never
    /// `Interrupted`, which `write_all` repeats.
    pub(crate) fn check_write(&self) -> std::io::Result<()> {
        let stop = Stop(Some(self));
        if stop.asked() {
            return Err(std::io::Error::other(Stopped));
        }
        #[cfg(test)]
        stop.note("writes");
        Ok(())
    }

    /// The signal that the `look`-th look (1-based) of the engine sets.
    #[cfg(test)]
    pub(crate) fn at_look(look: usize) -> Self {
        StopSignal(Arc::new(Signal {
            at: look,
            ..Signal::default()
        }))
    }

    /// The signal that the engine's first use of `path` sets: the next look is the first to see it,
    /// whatever the other threads do.
    #[cfg(test)]
    pub(crate) fn at_path(path: &'static str) -> Self {
        StopSignal(Arc::new(Signal {
            at_path: Some(path),
            ..Signal::default()
        }))
    }

    /// The looks of the engine so far.
    #[cfg(test)]
    pub(crate) fn looks(&self) -> usize {
        self.0.looks.load(Ordering::SeqCst)
    }

    /// The engine's paths that the searches took, each with the looks before its first use.
    #[cfg(test)]
    pub(crate) fn took(&self) -> std::collections::BTreeMap<&'static str, usize> {
        let took = self.0.took.lock().expect("the paths");
        took.iter()
            .map(|(&path, &(looks, _))| (path, looks))
            .collect()
    }

    /// How many times the searches took `path`: the work that a stop left.
    #[cfg(test)]
    pub(crate) fn times(&self, path: &str) -> usize {
        let took = self.0.took.lock().expect("the paths");
        took.get(path).map_or(0, |&(_, times)| times)
    }
}

impl Signal {
    #[inline]
    fn look(&self) -> bool {
        #[cfg(test)]
        if self.looks.fetch_add(1, Ordering::SeqCst) + 1 == self.at {
            self.asked.store(true, Ordering::Relaxed);
        }
        self.asked.load(Ordering::Relaxed)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:571, 851
// NCBI's engine tests that the caller gave `interrupt_search` and that it answers TRUE.
/// What the engine holds of its call's signal: the one owner of a look at it. `NONE` is NCBI's
/// NULL callback (the command line, LOSAT Web, a library call without a signal).
///
/// A search that is asked to stop leaves its loops as at their normal end, and its results are
/// dropped at the next `check`:
///
/// 1. A thread never leaves by `return`, `?` or `break` where another waits for it: the unit is
///    taken, its work skipped, and it is reported done (`unit`).
/// 2. After a stage's join, `check` comes before anything reads the stage's results.
/// 3. Where the reader runs beside the makers, it asks (`asked`) after it received an item and
///    before it uses it. Relaxed loads are enough: the hand-over of the item (a lock, or Release
///    and Acquire) orders the maker's look before the reader's, and a later look at a flag that is
///    only ever set cannot say no.
#[derive(Clone, Copy, Debug)]
pub struct Stop<'a>(Option<&'a StopSignal>);

impl<'a> Stop<'a> {
    /// Nobody can ask.
    pub const NONE: Stop<'static> = Stop(None);

    /// The looks at `signal`, the call's (`current`).
    pub(crate) fn of(signal: &'a Option<StopSignal>) -> Self {
        Stop(signal.as_ref())
    }

    /// The signal, for a thread that the search starts and that outlives the borrow (tblastx's
    /// writer thread, under the same `cfg`).
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    pub(crate) fn owned(self) -> Option<StopSignal> {
        self.0.cloned()
    }

    /// Whether the caller asked to stop.
    #[inline]
    pub(crate) fn asked(self) -> bool {
        match self.0 {
            None => false,
            Some(signal) => signal.0.look(),
        }
    }

    /// Whether anybody can ask: a long unit is cut into parts with a look before each only then.
    #[inline]
    pub(crate) fn can_be_asked(self) -> bool {
        self.0.is_some()
    }

    /// The search takes `path`: a test asserts that its input reaches it.
    #[cfg(test)]
    pub(crate) fn note(self, path: &'static str) {
        if let Some(StopSignal(signal)) = self.0 {
            let looks = signal.looks.load(Ordering::SeqCst);
            let mut took = signal.took.lock().expect("the paths");
            took.entry(path).or_insert((looks, 0)).1 += 1;
            if signal.at_path == Some(path) {
                signal.asked.store(true, Ordering::Relaxed);
            }
        }
    }

    /// `work()`, or `empty()` once the caller asked to stop: for each unit of a loop whose place
    /// must be filled or counted.
    #[inline]
    pub(crate) fn unit<T>(self, empty: impl FnOnce() -> T, work: impl FnOnce() -> T) -> T {
        if self.asked() {
            empty()
        } else {
            work()
        }
    }

    // No NCBI counterpart: NCBI does not look at the callback after its traceback.
    /// `work` of `items` in parts of at most `step`, with the index of a part's first item, a look
    /// before each part; the results in order, those of the parts left once the caller asked to
    /// stop left out (a `check` comes after it). Where nobody can ask, `work` of all at once.
    pub(crate) fn parts<T, R>(
        self,
        items: &[T],
        step: usize,
        mut work: impl FnMut(usize, &[T]) -> Vec<R>,
    ) -> Vec<R> {
        if self.0.is_none() {
            return work(0, items);
        }
        let mut made = Vec::with_capacity(items.len());
        for (part, items) in items.chunks(step).enumerate() {
            if self.asked() {
                break;
            }
            made.append(&mut work(part * step, items));
        }
        made
    }

    /// `parts` of items that `work` takes, whose first error ends it, as a stop does.
    pub(crate) fn owned_parts<T, R>(
        self,
        items: Vec<T>,
        step: usize,
        mut work: impl FnMut(Vec<T>) -> anyhow::Result<Vec<R>>,
    ) -> anyhow::Result<Vec<R>> {
        if self.0.is_none() {
            return work(items);
        }
        let mut made = Vec::with_capacity(items.len());
        let mut items = items.into_iter();
        while items.len() > 0 {
            self.check()?;
            made.append(&mut work(items.by_ref().take(step).collect())?);
        }
        Ok(made)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:150-262
    /// [`Stopped`] once the caller asked to stop: after the join of a stage.
    pub(crate) fn check(self) -> anyhow::Result<()> {
        if self.asked() {
            return Err(Stopped.into());
        }
        Ok(())
    }
}

/// The rows (HSPs, Seq-aligns) that one thread of a report stage makes between two looks: a few
/// milliseconds' work. The tests' few rows take several looks too.
pub(crate) const LOOK_ROWS: usize = if cfg!(test) { 4 } else { 4096 };

/// The error of a search that its caller stopped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Stopped;

impl Stopped {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_message.c:178-181
    /// NCBI's text of `BLASTERR_INTERRUPTED`.
    pub(crate) const MESSAGE: &'static str = "BLAST search interrupted at user's request";
}

impl fmt::Display for Stopped {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(Self::MESSAGE)
    }
}

impl std::error::Error for Stopped {}

thread_local! {
    /// The signal of the library call whose code this thread runs (`enter`), whose guard takes it
    /// back before the thread ends. Without a destructor the first use on a thread registers none
    /// with the system (about 540 instructions in a small search).
    static CURRENT: RefCell<ManuallyDrop<Option<StopSignal>>> =
        const { RefCell::new(ManuallyDrop::new(None)) };
}

/// The signal of the library call that this thread runs for; `None` without one.
/// `utils::threading::with_search_pool` reads it once for each search, and the engine's code gets
/// it from its pool (`SearchPool::stop`). The reads of a database and the other steps that follow a
/// search, without its pool, read it once each, on a thread that has it
/// (`common::database::HeaderReader`, blastp's `x_read_shown`, `check`). A thread that the engine
/// starts itself and that opens a pool enters its parent's first.
pub(crate) fn current() -> Option<StopSignal> {
    CURRENT.with_borrow(|current| Option::clone(current))
}

/// [`Stopped`] once the caller of the library call that this thread runs for asked to stop: the
/// look between two steps of the code that follows a search, without its pool. A step that leaves
/// its own loop early (its doc says so) is followed by one before anything reads what it gave.
pub(crate) fn check() -> anyhow::Result<()> {
    CURRENT.with_borrow(|current| Stop::of(current).check())
}

/// `Stop::note` of the call that this thread runs.
#[cfg(test)]
pub(crate) fn note(path: &'static str) {
    Stop::of(&current()).note(path);
}

/// Puts `signal` in this thread's place for it, and gives back what was there.
fn replace(signal: Option<StopSignal>) -> Option<StopSignal> {
    ManuallyDrop::into_inner(CURRENT.replace(ManuallyDrop::new(signal)))
}

/// This thread runs a call with `signal` until the guard is dropped, which gives the thread back
/// the signal it had.
pub(crate) fn enter(signal: Option<StopSignal>) -> StopGuard {
    StopGuard {
        before: replace(signal),
    }
}

/// The guard of `enter`.
pub(crate) struct StopGuard {
    before: Option<StopSignal>,
}

impl Drop for StopGuard {
    fn drop(&mut self) {
        drop(replace(self.before.take()));
    }
}

// No NCBI counterpart: NCBI's formatter does not look at the callback.
/// A report's writer in a call with a signal, which looks before each write
/// (`StopSignal::check_write`).
pub(crate) struct StoppingWriter<W> {
    inner: W,
    signal: StopSignal,
}

impl<W: std::io::Write> StoppingWriter<W> {
    pub(crate) fn new(inner: W, signal: StopSignal) -> Self {
        StoppingWriter { inner, signal }
    }
}

impl<W: std::io::Write> std::io::Write for StoppingWriter<W> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.signal.check_write()?;
        self.inner.write(buf)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

// No NCBI counterpart: NCBI's applications give the search no callback.
/// The diagnostics of a call with a signal: what is written once the caller asked to stop is
/// dropped, but for the rest of a line that was begun before. So they hold lines of the whole call
/// alone, whatever the code after the stop makes of it. It asks without a look (`Signal::look`),
/// as nothing ends here.
pub(crate) struct StoppingLines<'a> {
    inner: &'a mut (dyn std::io::Write + Send),
    signal: StopSignal,
    /// Whether the last byte written is not a line's last.
    in_line: bool,
}

impl<'a> StoppingLines<'a> {
    pub(crate) fn new(inner: &'a mut (dyn std::io::Write + Send), signal: StopSignal) -> Self {
        StoppingLines {
            inner,
            signal,
            in_line: false,
        }
    }
}

impl std::io::Write for StoppingLines<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let kept = if !self.signal.is_stopped() {
            buf
        } else if self.in_line {
            buf.split_inclusive(|&byte| byte == b'\n')
                .next()
                .unwrap_or_default()
        } else {
            &[]
        };
        if kept.is_empty() {
            return Ok(buf.len());
        }
        let written = self.inner.write(kept)?;
        if let Some(last) = kept[..written].last() {
            self.in_line = *last != b'\n';
        }
        // The rest of `buf` after a whole `kept` is dropped.
        Ok(if written == kept.len() {
            buf.len()
        } else {
            written
        })
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

#[cfg(test)]
#[path = "stop_tests.rs"]
mod tests;
