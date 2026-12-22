use super::*;
use std::sync::atomic::AtomicBool;
use std::time::Duration;

fn work(i: usize) -> u64 {
    let rounds = 500 + (i * 7_919) % 5_000;
    (0..rounds as u64).fold(i as u64, |acc, x| {
        acc.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(x)
    })
}

fn pool(threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap()
}

/// That the other thread's item has started: set by that item, waited for by the owner's item.
/// The wait gives up after a minute (`gave_up`, which the test asserts false), so that a set whose
/// items no helper takes fails the test instead of hanging it; a helper that comes ends the wait
/// whenever it comes.
#[derive(Default)]
struct Started {
    started: Mutex<bool>,
    wake: Condvar,
    gave_up: AtomicBool,
}

impl Started {
    fn start(&self) {
        *self.started.lock().unwrap_or_else(|e| e.into_inner()) = true;
        self.wake.notify_all();
    }

    fn wait(&self) {
        let started = self.started.lock().unwrap_or_else(|e| e.into_inner());
        let (started, wait) = self
            .wake
            .wait_timeout_while(started, Duration::from_secs(60), |started| !*started)
            .unwrap_or_else(|e| e.into_inner());
        drop(started);
        if wait.timed_out() {
            self.gave_up.store(true, Ordering::SeqCst);
        }
    }

    fn started(&self) -> bool {
        *self.started.lock().unwrap_or_else(|e| e.into_inner())
    }
}

// Every item runs once and the values come back in index order: outside a pool and in pools of
// 1, 2, 4 and 8 threads, for sets of none, one, a few and many items.
#[test]
fn every_item_runs_once_in_index_order() {
    for n in [0, 1, 2, 3, 17, 200] {
        let want: Vec<u64> = (0..n).map(work).collect();
        let runs: Vec<AtomicUsize> = (0..n).map(|_| AtomicUsize::new(0)).collect();
        let got = x_map(n, |i| {
            runs[i].fetch_add(1, Ordering::Relaxed);
            work(i)
        });
        assert_eq!(got, want, "outside a pool, n {n}");
        assert!(runs.iter().all(|r| r.load(Ordering::Relaxed) == 1));
        for threads in [1, 2, 4, 8] {
            let runs: Vec<AtomicUsize> = (0..n).map(|_| AtomicUsize::new(0)).collect();
            let got = pool(threads).install(|| {
                x_map(n, |i| {
                    runs[i].fetch_add(1, Ordering::Relaxed);
                    work(i)
                })
            });
            assert_eq!(got, want, "{threads} threads, n {n}");
            assert!(runs.iter().all(|r| r.load(Ordering::Relaxed) == 1));
        }
    }
}

// The other thread of a pool of two takes one of the two items and runs it for a while; meanwhile
// the owner, which has run the other item, has a job of the pool in its own queue (pushed by its
// item). A thread that waited in the pool (`join`, `par_iter`) would run that job before it
// returned; the owner blocks instead, and the job runs on the other thread once its item has ended
// (or after the owner returned). The roles go by thread, not by index: the helper job is queued
// before the owner's first take, so either thread may take item 0. The owner's item waits until
// the other thread's item has started (`Started`), whenever that comes.
#[test]
fn the_owner_runs_no_pool_job_while_it_waits() {
    let pool = pool(2);
    pool.install(|| {
        let owner = rayon::current_thread_index();
        let in_map = Arc::new(AtomicBool::new(false));
        let ran_on_owner_in_map = Arc::new(AtomicBool::new(false));
        let helper_started = Started::default();
        let job_spawned = AtomicBool::new(false);
        in_map.store(true, Ordering::SeqCst);
        let got = x_map(2, |i| {
            if rayon::current_thread_index() == owner {
                if !job_spawned.load(Ordering::SeqCst) {
                    // Wait for the other thread to take the other item, then push a job of the
                    // pool on this thread's queue.
                    helper_started.wait();
                    let (in_map, ran) = (Arc::clone(&in_map), Arc::clone(&ran_on_owner_in_map));
                    rayon::spawn(move || {
                        if rayon::current_thread_index() == owner && in_map.load(Ordering::SeqCst) {
                            ran.store(true, Ordering::SeqCst);
                        }
                    });
                    job_spawned.store(true, Ordering::SeqCst);
                }
            } else {
                helper_started.start();
                std::thread::sleep(Duration::from_millis(100));
            }
            i
        });
        in_map.store(false, Ordering::SeqCst);
        assert_eq!(got, vec![0, 1]);
        assert!(
            !helper_started.gave_up.load(Ordering::SeqCst),
            "no helper took an item"
        );
        assert!(helper_started.started() && job_spawned.load(Ordering::SeqCst));
        assert!(!ran_on_owner_in_map.load(Ordering::SeqCst));
    });
}

// A panic of an item is raised by the owner, whether the owner ran the item or a helper job did
// (the item the other thread takes while the owner's item waits for it); the owner waits for the
// items the helpers took before it raises it, and the payload is the item's own. The roles go by
// thread, not by index (either thread may take item 0). The owner's item waits until the other
// thread's item has started (`Started`), and that item panics: the helper job is queued before
// the owner's first take and the pool's other thread is free to run it, so a helper's panic is
// raised in every run, whatever the scheduling.
#[test]
fn a_panicking_item_is_raised_by_the_owner() {
    let pool = pool(2);
    pool.install(|| {
        let result =
            std::panic::catch_unwind(|| x_map(4, |i| if i == 0 { panic!("item 0") } else { i }));
        let panic = result.expect_err("item 0 panicked");
        assert_eq!(panic.downcast_ref::<&str>(), Some(&"item 0"));
        let owner = rayon::current_thread_index();
        let helper_started = Started::default();
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            x_map(2, |i| {
                if rayon::current_thread_index() == owner {
                    helper_started.wait();
                } else {
                    helper_started.start();
                    panic!("an item on a helper");
                }
                i
            })
        }));
        assert!(
            !helper_started.gave_up.load(Ordering::SeqCst),
            "no helper took an item"
        );
        let panic = result.expect_err("the helper's item panicked");
        assert_eq!(panic.downcast_ref::<&str>(), Some(&"an item on a helper"));
    });
}

// An item's own set runs on the item's thread, one item after the other (an item makes no pool
// call), and gives the same values.
#[test]
fn an_items_own_set_runs_on_its_thread() {
    let got = pool(4).install(|| {
        x_map(8, |i| {
            let here = rayon::current_thread_index();
            let inner = x_map(16, |j| {
                assert_eq!(rayon::current_thread_index(), here);
                assert!(in_item());
                work(i * 16 + j)
            });
            inner.into_iter().fold(0u64, u64::wrapping_add)
        })
    });
    let want: Vec<u64> = (0..8)
        .map(|i| {
            (0..16)
                .map(|j| work(i * 16 + j))
                .fold(0u64, u64::wrapping_add)
        })
        .collect();
    assert_eq!(got, want);
    assert!(!in_item());
}
