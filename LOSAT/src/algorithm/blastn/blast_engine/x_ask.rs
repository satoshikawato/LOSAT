//! The question of a gapped preliminary loop that runs on its owner thread: has another thread of
//! the pool nothing to do? `prelim_hsp_list::gapped_score_list` asks it before each hit
//! (`Ask::now`) and stops at the first yes; the rest then runs per query on the pool
//! (`prelim_hsp_list::cut_rest`).
//!
//! A loop with look-ahead helpers (`utils/xahead.rs`) has the answer at hand: a helper has claimed
//! an index. Any other loop posts an empty job to the pool, at most one per `POST_EVERY` and
//! thread and never a second one while one waits; a job that starts on another thread is the yes.
//! The answer is a hint: it moves the hit at which the loop stops, and no result depends on that
//! hit (`cut_rest`), so its accesses are `Relaxed`.
//!
//! No NCBI counterpart (scheduling only).

use crate::utils::xahead::Ahead;

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
mod pool {
    use std::cell::Cell;
    use std::sync::atomic::{AtomicU64, AtomicU8, Ordering};
    use std::sync::Arc;
    use std::time::{Duration, Instant};

    /// The least time between two posts of a thread. Waking a sleeping thread takes microseconds,
    /// so a post per stage would cost a search of many small stages more than it gains.
    pub(super) const POST_EVERY: Duration = Duration::from_millis(1);

    /// The states of a thread's post. The owner alone leaves `IDLE` and `ASKED`, and the one job
    /// in flight alone leaves `POSTED`, so no store meets another.
    pub(super) const IDLE: u8 = 0;
    pub(super) const POSTED: u8 = 1;
    pub(super) const ASKED: u8 = 2;

    /// The jobs posted (`LOSAT_X_STATS`).
    pub(super) static POSTS: AtomicU64 = AtomicU64::new(0);

    thread_local! {
        static ASKER: Asker = Asker {
            post: Arc::new(AtomicU8::new(IDLE)),
            last: Cell::new(None),
        };
    }

    /// A thread's post and the time of its last one.
    pub(super) struct Asker {
        pub(super) post: Arc<AtomicU8>,
        pub(super) last: Cell<Option<Instant>>,
    }

    impl Asker {
        /// Runs `f` with this thread's asker, an answer to an earlier loop forgotten.
        pub(super) fn with<T>(f: impl FnOnce(&Asker) -> T) -> T {
            ASKER.with(|asker| {
                if asker.post.load(Ordering::Relaxed) == ASKED {
                    asker.post.store(IDLE, Ordering::Relaxed);
                }
                f(asker)
            })
        }

        /// Whether another thread has taken the post; posts when none waits.
        #[inline(always)]
        pub(super) fn asked(&self) -> bool {
            match self.post.load(Ordering::Relaxed) {
                POSTED => false,
                ASKED => true,
                _ => {
                    self.post();
                    false
                }
            }
        }

        /// Posts the job, unless the last post is less than `POST_EVERY` old.
        #[inline(never)]
        fn post(&self) {
            let now = Instant::now();
            if let Some(last) = self.last.get() {
                if now.duration_since(last) < POST_EVERY {
                    return;
                }
            }
            self.last.set(Some(now));
            self.post.store(POSTED, Ordering::Relaxed);
            POSTS.fetch_add(1, Ordering::Relaxed);
            let post = Arc::clone(&self.post);
            let owner = rayon::current_thread_index();
            rayon::spawn(move || {
                // The owner itself takes the job inside a join of its own: nobody was idle.
                let answer = if rayon::current_thread_index() == owner {
                    IDLE
                } else {
                    ASKED
                };
                post.store(answer, Ordering::Relaxed);
            });
            crate::utils::threading::x_flow_wake();
        }
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use pool::Asker;
/// Without a pool nobody can come: no `Ask` but `Ask::NEVER`.
#[cfg(not(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
)))]
type Asker = std::convert::Infallible;

/// Whether and how a loop asks for an idle thread.
#[derive(Clone, Copy)]
pub(super) struct Ask<'a>(Option<&'a Asker>);

impl Ask<'_> {
    /// The loop runs to its end.
    pub(super) const NEVER: Ask<'static> = Ask(None);

    /// Whether another thread has nothing to do, asked at index `idx` of the loop, whose
    /// look-ahead is `ahead`.
    #[inline(always)]
    pub(super) fn now<R>(self, idx: usize, ahead: Option<&Ahead<R>>) -> bool {
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        if let Some(asker) = self.0 {
            #[cfg(test)]
            if let Some(at) = cut_at::get() {
                return idx == at;
            }
            return match ahead {
                Some(ahead) => ahead.claimed(),
                None => asker.asked(),
            };
        }
        let _ = (self.0, idx, ahead);
        false
    }
}

/// Runs `f`, a loop on this thread, with its `Ask`: `NEVER` unless `demand` holds and this is a
/// thread of a pool of two or more (`rayon::spawn` elsewhere would start the global pool).
pub(super) fn with_ask<T>(demand: bool, f: impl FnOnce(Ask<'_>) -> T) -> T {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if demand && rayon::current_thread_index().is_some() && rayon::current_num_threads() > 1 {
        return Asker::with(|asker| f(Ask(Some(asker))));
    }
    let _ = demand;
    f(Ask::NEVER)
}

/// The jobs posted so far (`LOSAT_X_STATS`).
pub(super) fn posts() -> u64 {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    return pool::POSTS.load(std::sync::atomic::Ordering::Relaxed);
    #[cfg(not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )))]
    0
}

/// Test hook: the index at which every asking loop of the process stops, in place of the answer.
#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) mod cut_at {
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
}

#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "x_ask_tests.rs"]
mod tests;
