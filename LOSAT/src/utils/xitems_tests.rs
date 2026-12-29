use super::*;
use crate::utils::thread_wait_tests::Signal;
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
// the other thread's item has started (`Signal`), whenever that comes.
#[test]
fn the_owner_runs_no_pool_job_while_it_waits() {
    let pool = pool(2);
    pool.install(|| {
        let owner = rayon::current_thread_index();
        let in_map = Arc::new(AtomicBool::new(false));
        let ran_on_owner_in_map = Arc::new(AtomicBool::new(false));
        let helper_started = Signal::<bool>::default();
        let job_spawned = AtomicBool::new(false);
        in_map.store(true, Ordering::SeqCst);
        let got = x_map(2, |i| {
            if rayon::current_thread_index() == owner {
                if !job_spawned.load(Ordering::SeqCst) {
                    // Wait for the other thread to take the other item, then push a job of the
                    // pool on this thread's queue.
                    helper_started.wait_until(|&started| started);
                    let (in_map, ran) = (Arc::clone(&in_map), Arc::clone(&ran_on_owner_in_map));
                    rayon::spawn(move || {
                        if rayon::current_thread_index() == owner && in_map.load(Ordering::SeqCst) {
                            ran.store(true, Ordering::SeqCst);
                        }
                    });
                    job_spawned.store(true, Ordering::SeqCst);
                }
            } else {
                helper_started.update(|started| *started = true);
                std::thread::sleep(Duration::from_millis(100));
            }
            i
        });
        in_map.store(false, Ordering::SeqCst);
        assert_eq!(got, vec![0, 1]);
        assert!(!helper_started.gave_up(), "no helper took an item");
        assert!(helper_started.read(|&started| started) && job_spawned.load(Ordering::SeqCst));
        assert!(!ran_on_owner_in_map.load(Ordering::SeqCst));
    });
}

// A panic of an item is raised by the owner, whether the owner ran the item or a helper job did
// (the item the other thread takes while the owner's item waits for it); the owner waits for the
// items the helpers took before it raises it, and the payload is the item's own. The roles go by
// thread, not by index (either thread may take item 0). The owner's item waits until the other
// thread's item has started (`Signal`), and that item panics: the helper job is queued before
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
        let helper_started = Signal::<bool>::default();
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            x_map(2, |i| {
                if rayon::current_thread_index() == owner {
                    helper_started.wait_until(|&started| started);
                } else {
                    helper_started.update(|started| *started = true);
                    panic!("an item on a helper");
                }
                i
            })
        }));
        assert!(!helper_started.gave_up(), "no helper took an item");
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

// `close` lets no item be taken any more and waits for the taken ones: with none, some and all of
// five items taken before it, and with an item that another thread still runs. The items nobody
// took count as run, so a later `wait` ends too.
#[test]
fn close_waits_for_the_taken_items_only() {
    for taken in [0, 2, 5] {
        let ran = AtomicUsize::new(0);
        let item = |_: usize, _: &mut XTaker| {
            ran.fetch_add(1, Ordering::SeqCst);
        };
        let set = XSet::new(&item, 5);
        let mut taker = XTaker::default();
        for _ in 0..taken {
            assert!(set.run_one(&mut taker));
        }
        set.close();
        assert!(set.taken() && !set.run_one(&mut taker), "{taken} taken");
        set.wait();
        set.close();
        assert_eq!(ran.load(Ordering::SeqCst), taken);
    }
    let started = Signal::<bool>::default();
    let ended = AtomicBool::new(false);
    let item = |_: usize, _: &mut XTaker| {
        started.update(|started| *started = true);
        std::thread::sleep(Duration::from_millis(50));
        ended.store(true, Ordering::SeqCst);
    };
    let set = XSet::new(&item, 3);
    std::thread::scope(|scope| {
        scope.spawn(|| set.run_one(&mut XTaker::default()));
        started.wait_until(|&started| started);
        set.close();
        assert!(ended.load(Ordering::SeqCst), "the taken item had not ended");
    });
    assert!(!started.gave_up());
}

// The items of `x_beside` run beside the body, all at the same time where the pool has the
// threads (each helper job queues the next before it runs its item), and none on the body's
// thread. Without a pool of two threads the body runs alone.
#[test]
fn the_items_run_beside_the_body() {
    let running = Signal::<usize>::default();
    let value = pool(4).install(|| {
        let owner = rayon::current_thread_index();
        x_beside(
            3,
            &|_| {
                assert_ne!(rayon::current_thread_index(), owner);
                assert!(in_item());
                running.update(|running| *running += 1);
                running.wait_until(|&running| running == 3);
            },
            || {
                running.wait_until(|&running| running == 3);
                7
            },
        )
    });
    assert!(!running.gave_up(), "fewer than 3 helpers came");
    assert_eq!(value, 7);
    let alone = || x_beside(3, &|_| panic!("an item without a pool"), || 8);
    assert_eq!(alone(), 8);
    assert_eq!(pool(1).install(alone), 8);
}

// A body that panics waits for the items the helpers took, which borrow its frame, before the
// panic goes on; a panic of an item is raised after the body; and the pool runs the next set.
#[test]
fn a_panic_beside_the_body_is_raised_after_the_taken_items() {
    let pool = pool(2);
    pool.install(|| {
        let started = Signal::<bool>::default();
        let ended = AtomicBool::new(false);
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            x_beside::<()>(
                1,
                &|_| {
                    started.update(|started| *started = true);
                    std::thread::sleep(Duration::from_millis(50));
                    ended.store(true, Ordering::SeqCst);
                },
                || {
                    started.wait_until(|&started| started);
                    panic!("the body");
                },
            )
        }));
        assert!(!started.gave_up(), "no helper took the item");
        assert!(ended.load(Ordering::SeqCst), "the item had not ended");
        let panic = result.expect_err("the body panicked");
        assert_eq!(panic.downcast_ref::<&str>(), Some(&"the body"));

        let started = Signal::<bool>::default();
        let body_ended = AtomicBool::new(false);
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            x_beside::<()>(
                1,
                &|_| {
                    started.update(|started| *started = true);
                    panic!("the item");
                },
                || {
                    started.wait_until(|&started| started);
                    body_ended.store(true, Ordering::SeqCst);
                },
            )
        }));
        assert!(!started.gave_up(), "no helper took the item");
        assert!(body_ended.load(Ordering::SeqCst));
        let panic = result.expect_err("the item panicked");
        assert_eq!(panic.downcast_ref::<&str>(), Some(&"the item"));
        assert_eq!(x_map(5, |i| i), [0, 1, 2, 3, 4]);
    });
}

// `x_each_state` runs every index once, each thread with one state at most, and `in_item` holds in
// each run and no longer after it: outside a pool and in pools of 1, 2, 4 and 8 threads.
#[test]
fn each_thread_makes_one_state() {
    let check = |threads: usize| {
        for n in [0, 1, 2, 3, 200] {
            let runs: Vec<AtomicUsize> = (0..n).map(|_| AtomicUsize::new(0)).collect();
            let states = Mutex::new(Vec::new());
            x_each_state(
                n,
                &|| states.lock().unwrap().push(std::thread::current().id()),
                &|_, i| {
                    assert!(in_item());
                    runs[i].fetch_add(1, Ordering::Relaxed);
                    std::hint::black_box(work(i));
                },
            );
            assert!(!in_item());
            assert!(runs.iter().all(|r| r.load(Ordering::Relaxed) == 1));
            let states = states.into_inner().unwrap();
            let distinct: std::collections::HashSet<_> = states.iter().collect();
            assert_eq!(distinct.len(), states.len(), "{threads} threads, n {n}");
            assert!(states.len() <= threads.min(n), "{threads} threads, n {n}");
            assert_eq!(states.is_empty(), n == 0);
        }
    };
    check(1);
    for threads in [1, 2, 4, 8] {
        pool(threads).install(|| check(threads));
    }
}

// A panic in `x_each_state`, on the owner or on a helper, is raised by the owner with its own
// payload, and the indexes nobody had taken do not run. The panicking run waits until both
// threads hold an index; the other thread's run ends only once the panicking thread has stopped
// the set, which the test sees as its state's drop.
#[test]
fn a_panic_with_a_state_stops_the_other_threads() {
    struct State<'a>(&'a Signal<usize>);
    impl Drop for State<'_> {
        fn drop(&mut self) {
            self.0.update(|dropped| *dropped += 1);
        }
    }
    let pool = pool(2);
    for on_owner in [true, false] {
        pool.install(|| {
            let owner = rayon::current_thread_index();
            let (held, dropped) = (Signal::<usize>::default(), Signal::<usize>::default());
            let ran = AtomicUsize::new(0);
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                x_each_state(1_000_000, &|| State(&dropped), &|_, _| {
                    ran.fetch_add(1, Ordering::SeqCst);
                    held.update(|held| *held += 1);
                    held.wait_until(|&held| held >= 2);
                    if (rayon::current_thread_index() == owner) == on_owner {
                        panic!("a run");
                    }
                    dropped.wait_until(|&dropped| dropped >= 1);
                    // The indexes are closed right after the state's drop.
                    std::thread::sleep(Duration::from_millis(50));
                });
            }));
            assert!(!held.gave_up() && !dropped.gave_up(), "no helper came");
            let panic = result.expect_err("a run panicked");
            assert_eq!(panic.downcast_ref::<&str>(), Some(&"a run"));
            assert_eq!(dropped.read(|&dropped| dropped), 2, "both states dropped");
            assert!(ran.load(Ordering::SeqCst) < 1_000, "the set went on");
            assert_eq!(x_map(3, |i| i), [0, 1, 2]);
        });
    }
}

// An owner that waits inside an item of a parallel iterator starts no other item of it on its
// stack: the depth of items per thread stays 1. (A nested `par_iter` in the place of
// `x_each_state` lets the waiting thread take another item: depth 2 and more.)
#[test]
fn an_owner_in_a_parallel_iterator_starts_no_other_item() {
    use rayon::prelude::*;
    thread_local! {
        static DEPTH: Cell<usize> = const { Cell::new(0) };
    }
    let deepest = AtomicUsize::new(0);
    pool(4).install(|| {
        (0..64usize).into_par_iter().for_each(|item| {
            let depth = DEPTH.with(|depth| {
                depth.set(depth.get() + 1);
                depth.get()
            });
            deepest.fetch_max(depth, Ordering::SeqCst);
            x_each_state(4, &|| (), &|_, i| {
                std::thread::sleep(Duration::from_micros(200 * ((item + i) % 4) as u64));
            });
            DEPTH.with(|depth| depth.set(depth.get() - 1));
        });
    });
    assert_eq!(deepest.load(Ordering::SeqCst), 1);
}

// While every other thread is busy, the sets an owner opens leave one waiting helper job, not one
// each; and a set opened while that job still waits is the one it joins.
#[test]
fn an_owner_leaves_one_waiting_job() {
    let pool = pool(2);
    let (busy, free, joined) = (
        Signal::<bool>::default(),
        Signal::<bool>::default(),
        Signal::<bool>::default(),
    );
    pool.scope(|scope| {
        scope.spawn(|_| {
            let owner = rayon::current_thread_index();
            rayon::scope(|other| {
                other.spawn(|_| {
                    assert_ne!(rayon::current_thread_index(), owner);
                    busy.update(|busy| *busy = true);
                    free.wait_until(|&free| free);
                });
                busy.wait_until(|&busy| busy);
                for round in 0..100 {
                    x_each(3, &|_| {});
                    assert_eq!(x_beside(1, &|_| panic!("a thread came"), || round), round);
                }
                // The thread's own hold on its place and the one of the waiting job.
                assert_eq!(PLACE.with(Arc::strong_count), 2);
                assert!(PLACE.with(|place| place.open().is_none()));
                x_beside(1, &|_| joined.update(|joined| *joined = true), || {
                    free.update(|free| *free = true);
                    joined.wait_until(|&joined| joined);
                });
            });
        });
    });
    assert!(
        !busy.gave_up() && !free.gave_up(),
        "the pool's other thread"
    );
    assert!(!joined.gave_up(), "the waiting job joined no later set");
}

// A set opened inside the body of another takes the thread's place until it ends; then helpers
// join the outer one again. The pool's other thread is held until the inner set is open, so the
// waiting job joins that one, and only the place given back brings it to the outer one.
#[test]
fn a_set_inside_a_body_gives_the_place_back() {
    let (busy, free) = (Signal::<bool>::default(), Signal::<bool>::default());
    let (inner, outer) = (Signal::<bool>::default(), Signal::<bool>::default());
    let too_early = std::sync::atomic::AtomicBool::new(false);
    pool(2).scope(|scope| {
        scope.spawn(|_| {
            rayon::scope(|other| {
                other.spawn(|_| {
                    busy.update(|busy| *busy = true);
                    free.wait_until(|&free| free);
                });
                busy.wait_until(|&busy| busy);
                let done = std::sync::atomic::AtomicBool::new(false);
                let outer_item = |_: usize| {
                    too_early.fetch_or(!done.load(Ordering::SeqCst), Ordering::SeqCst);
                    outer.update(|outer| *outer = true);
                };
                x_beside(1, &outer_item, || {
                    x_beside(1, &|_| inner.update(|inner| *inner = true), || {
                        free.update(|free| *free = true);
                        inner.wait_until(|&inner| inner);
                        done.store(true, Ordering::SeqCst);
                    });
                    outer.wait_until(|&outer| outer);
                });
            });
        });
    });
    assert!(
        !busy.gave_up() && !free.gave_up() && !inner.gave_up(),
        "the pool's other thread"
    );
    assert!(!outer.gave_up(), "nobody joined the outer set");
    assert!(
        !too_early.load(Ordering::SeqCst),
        "a helper joined the outer set while the inner one was open"
    );
}
