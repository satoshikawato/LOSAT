use super::cut_at::CutAt;
use super::pool::{ASKED, IDLE, POSTED, POST_EVERY};
use super::*;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;
use std::time::{Duration, Instant};

/// A pool of the test's own: its threads have posted nothing yet.
fn pool(threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("a pool")
}

/// Waits, without running the pool's jobs, until `done` holds.
fn wait(mut done: impl FnMut() -> bool) {
    let start = Instant::now();
    while !done() {
        assert!(start.elapsed() < Duration::from_secs(60), "nothing came");
        std::thread::yield_now();
    }
}

/// Lets the held thread go, at the latest when the test's body ends or panics.
struct Release<'a>(&'a AtomicBool);

impl Release<'_> {
    fn now(&self) {
        self.0.store(true, Ordering::SeqCst);
    }
}

impl Drop for Release<'_> {
    fn drop(&mut self) {
        self.now();
    }
}

/// Runs `body` on one thread of a new pool of two while the other is busy.
fn with_the_other_thread_held(body: impl FnOnce(&Release<'_>) + Send) {
    let held = AtomicBool::new(false);
    let released = AtomicBool::new(false);
    pool(2).scope(|scope| {
        let release = Release(&released);
        scope.spawn(|_| {
            held.store(true, Ordering::SeqCst);
            while !released.load(Ordering::SeqCst) {
                std::thread::yield_now();
            }
        });
        wait(|| held.load(Ordering::SeqCst));
        body(&release);
    });
}

fn state(asker: &Asker) -> u8 {
    asker.post.load(Ordering::Relaxed)
}

// No NCBI counterpart: with nobody idle, any number of loops leaves one job queued (each queued
// job holds a clone of `post`) and none is told to stop; once the other thread is free it takes
// that job and the loop that asks then stops. The next loop asks anew.
// Fails if a loop posts while a post waits, if `with` forgets a waiting post, or if it keeps an
// earlier loop's yes.
#[test]
fn loops_leave_one_post_waiting_while_every_thread_is_busy() {
    with_the_other_thread_held(|other| {
        let start = Instant::now();
        let mut loops = 0;
        while loops < 10_000 || start.elapsed() < 5 * POST_EVERY {
            Asker::with(|asker| assert!(!asker.asked()));
            loops += 1;
        }
        Asker::with(|asker| {
            assert_eq!(state(asker), POSTED);
            assert_eq!(Arc::strong_count(&asker.post), 2);
            other.now();
            wait(|| asker.asked());
            assert_eq!(state(asker), ASKED);
        });
        Asker::with(|asker| assert_eq!(state(asker), IDLE));
    });
}

// No NCBI counterpart: a job that the poster runs itself is no yes, and the next post comes no
// earlier than `POST_EVERY` after the last.
// Fails if the job does not look at its thread, or if the posts are not paced.
#[test]
fn a_post_run_by_its_own_thread_is_no_answer_and_posts_are_paced() {
    with_the_other_thread_held(|_| {
        Asker::with(|asker| {
            let mut posts: Vec<Instant> = Vec::new();
            wait(|| {
                assert!(!asker.asked());
                let last = asker.last.get();
                if last != posts.last().copied() {
                    posts.extend(last);
                    assert_eq!(state(asker), POSTED);
                    assert!(matches!(rayon::yield_now(), Some(rayon::Yield::Executed)));
                }
                assert_eq!(state(asker), IDLE);
                posts.len() == 5
            });
            for pair in posts.windows(2) {
                assert!(pair[1].duration_since(pair[0]) >= POST_EVERY);
            }
        });
    });
}

// No NCBI counterpart: who may ask. Fails if a loop outside a pool asks (its post would start
// rayon's global pool), or one that has no other thread to wait for or was told not to.
#[test]
fn only_a_loop_with_demand_in_a_pool_of_two_asks() {
    let asks = |demand| with_ask(demand, |ask| ask.0.is_some());
    assert!(!asks(true));
    assert!(!pool(1).install(|| asks(true)));
    pool(2).install(|| {
        assert!(!asks(false));
        assert!(asks(true));
    });
}

// No NCBI counterpart: a loop with look-ahead takes its answer from the helpers' claims and posts
// nothing. Fails if it posts, or if an announced index counts as a claimed one.
#[test]
fn a_loop_with_look_ahead_waits_for_a_claim_and_posts_nothing() {
    // Held but not set: no other test's cut stands in for the answer.
    let _cut = CutAt::hold();
    pool(2).install(|| {
        with_ask(true, |ask| {
            let asker = ask.0.expect("a pool of two asks");
            let ahead = Ahead::<u8>::new(16);
            assert!(!ask.now(0, Some(&ahead)));
            ahead.announce(0, 40, |_| true);
            assert!(!ask.now(0, Some(&ahead)));
            assert_eq!(ahead.claim(), Some(0));
            assert!(ask.now(0, Some(&ahead)));
            assert_eq!(state(asker), IDLE);
            assert_eq!(asker.last.get(), None);
        });
    });
}

// No NCBI counterpart: the question before a stage's sort. With the other thread free, the pass
// over the hits meets it; with the other thread busy, without demand or outside a pool of two the
// answer is no, and the pass runs once in every case.
// Fails if the post comes after the pass, or if a loop's hook stands in for no answer.
#[test]
fn an_idle_thread_comes_during_the_pass_before_the_sort() {
    let _cut = CutAt::hold();
    let passes = std::sync::atomic::AtomicUsize::new(0);
    let quick = |demand| {
        idle_meanwhile(demand, || {
            passes.fetch_add(1, Ordering::SeqCst);
        })
    };
    let came = pool(2).install(|| {
        idle_meanwhile(true, || {
            wait(|| ASKED == Asker::with_state());
        })
    });
    assert!(came);
    assert!(!quick(true));
    assert!(!pool(1).install(|| quick(true)));
    assert!(!pool(2).install(|| quick(false)));
    with_the_other_thread_held(|_| assert!(!quick(true)));
    assert_eq!(passes.load(Ordering::SeqCst), 4);
}
