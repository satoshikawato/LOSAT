use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, MutexGuard, PoisonError};

static CUT_AT: AtomicUsize = AtomicUsize::new(usize::MAX);
static LOCK: Mutex<()> = Mutex::new(());

pub(super) fn get() -> Option<usize> {
    let at = CUT_AT.load(Ordering::Relaxed);
    (at != usize::MAX).then_some(at)
}

/// Holds the hook for one test at a time; dropping it gives the question back.
pub(in super::super) struct CutAt {
    _held: MutexGuard<'static, ()>,
}

impl CutAt {
    pub(in super::super) fn hold() -> CutAt {
        CutAt {
            _held: LOCK.lock().unwrap_or_else(PoisonError::into_inner),
        }
    }

    /// Loops that start from now on stop at `idx` (never at their last hit).
    pub(in super::super) fn set(&self, idx: usize) {
        CUT_AT.store(idx, Ordering::Relaxed);
    }
}

impl Drop for CutAt {
    fn drop(&mut self) {
        CUT_AT.store(usize::MAX, Ordering::Relaxed);
    }
}
