//! A test's wait for a step that another thread makes. The threads that make the step change a
//! state and wake its waiters (`Signal::update`); a waiter blocks until the state it waits for
//! holds (`Signal::wait_until`), however late the other thread comes, and takes no CPU from it
//! meanwhile. The only time is a hang guard: a wait that has lasted `GUARD` in vain sets the
//! signal's `gave_up`, which ends every wait of the signal and which the test asserts false (or
//! its own assertions then fail), so that a loop that never makes the step fails the test instead
//! of hanging its shard. The guard can only fail a test, never pass one. `wait_for` waits for a
//! state of the product that no test code announces: it reads it again every millisecond, asleep
//! in between, and fails the test after `GUARD`.
//!
//! No NCBI counterpart: test plumbing.

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Condvar, Mutex, MutexGuard};
use std::time::{Duration, Instant};

/// How long a wait lasts at most; then the test fails.
pub(crate) const GUARD: Duration = Duration::from_secs(60);

/// A state that the threads of a test change and wait on.
#[derive(Default)]
pub(crate) struct Signal<T> {
    state: Mutex<T>,
    changed: Condvar,
    gave_up: AtomicBool,
}

impl<T> Signal<T> {
    /// Changes the state and wakes every waiter.
    pub(crate) fn update<R>(&self, change: impl FnOnce(&mut T) -> R) -> R {
        let mut state = self.lock();
        let result = change(&mut state);
        self.changed.notify_all();
        result
    }

    /// Reads the state.
    pub(crate) fn read<R>(&self, look: impl FnOnce(&T) -> R) -> R {
        look(&self.lock())
    }

    /// Blocks until `done` holds for the state, or until a wait of this signal has given up: this
    /// one after `GUARD`, or another one before.
    pub(crate) fn wait_until(&self, mut done: impl FnMut(&T) -> bool) {
        let deadline = Instant::now() + GUARD;
        let mut state = self.lock();
        while !done(&state) && !self.gave_up.load(Ordering::SeqCst) {
            let left = deadline.saturating_duration_since(Instant::now());
            if left.is_zero() {
                self.gave_up.store(true, Ordering::SeqCst);
                self.changed.notify_all();
                return;
            }
            state = self
                .changed
                .wait_timeout(state, left)
                .unwrap_or_else(|e| e.into_inner())
                .0;
        }
    }

    /// A wait of this signal lasted `GUARD` in vain.
    pub(crate) fn gave_up(&self) -> bool {
        self.gave_up.load(Ordering::SeqCst)
    }

    fn lock(&self) -> MutexGuard<'_, T> {
        self.state.lock().unwrap_or_else(|e| e.into_inner())
    }
}

/// Blocks until `done()` holds, for a state of the product that no test code announces: reads it
/// again every millisecond, asleep in between, and fails the test (waiting for `what`) after
/// `GUARD`.
#[cfg(not(target_arch = "wasm32"))]
pub(crate) fn wait_for(done: impl Fn() -> bool, what: &str) {
    let deadline = Instant::now() + GUARD;
    while !done() {
        assert!(Instant::now() < deadline, "waited a minute for {what}");
        std::thread::sleep(Duration::from_millis(1));
    }
}
