use super::*;
use crate::utils::thread_wait_tests::{wait_for, Signal, GUARD};
use std::sync::atomic::AtomicU64;

fn work(s: usize, i: usize) -> u64 {
    let rounds = 2_000 + ((s * 7_919 + i * 104_729) % 20_000);
    (0..rounds as u64).fold((s * 1_000 + i) as u64, |acc, x| {
        acc.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(x)
    })
}

// Subjects that put their units on the board from the threads of a broadcast (the TBXNEXT
// loop), the other threads helping, and each subject linking a few groups on the board after its
// units: every unit and group runs once, each subject gets its own results in unit order, and
// the run ends at 1, 2, 4 and 8 threads with fewer, as many and more subjects than threads.
#[test]
fn every_item_runs_once_and_every_owner_gets_its_results() {
    for threads in [1usize, 2, 4, 8] {
        for subjects in [1usize, 2, 3, threads, threads + 3] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .expect("test pool");
            let board = XBoard::default();
            let batch = board.batch(subjects, threads);
            let next = AtomicUsize::new(0);
            let ran = AtomicU64::new(0);
            let checked = AtomicUsize::new(0);
            pool.install(|| {
                rayon::broadcast(|_| {
                    let mut taker = XTaker::default();
                    loop {
                        let s = next.fetch_add(1, Ordering::Relaxed);
                        if s >= subjects {
                            break;
                        }
                        let _entered = enter(&board, &batch);
                        if s % 5 == 4 {
                            // A subject too short to search: no units.
                            batch.close_without_units(s);
                            checked.fetch_add(1, Ordering::Relaxed);
                            continue;
                        }
                        let units = 3 + (s * 11) % 40;
                        let out: Vec<OnceLock<u64>> = (0..units).map(|_| OnceLock::new()).collect();
                        let unit = |i: usize, taker: &mut XTaker| {
                            taker.scratch.get_or_insert_with(|| Box::new(0u64));
                            ran.fetch_add(1, Ordering::Relaxed);
                            out[i].set(work(s, i)).expect("a unit runs once");
                        };
                        board.run_units(&batch, s, units, &unit, &mut taker);
                        for (i, cell) in out.iter().enumerate() {
                            assert_eq!(cell.get(), Some(&work(s, i)), "subject {s} unit {i}");
                        }
                        let groups: Vec<OnceLock<u64>> = (0..4).map(|_| OnceLock::new()).collect();
                        board.run_groups(4, &|g, _| {
                            groups[g].set(work(s + 100, g)).expect("a group runs once");
                        });
                        for (g, cell) in groups.iter().enumerate() {
                            assert_eq!(cell.get(), Some(&work(s + 100, g)));
                        }
                        checked.fetch_add(1, Ordering::Relaxed);
                    }
                    board.help(&batch, &AtomicBool::new(false));
                });
            });
            board.end_batch(&batch);
            let expected: u64 = (0..subjects)
                .filter(|s| s % 5 != 4)
                .map(|s| (3 + (s * 11) % 40) as u64)
                .sum();
            assert_eq!(
                ran.load(Ordering::Relaxed),
                expected,
                "{threads} threads, {subjects} subjects"
            );
            assert_eq!(checked.load(Ordering::Relaxed), subjects);
        }
    }
}

// `drained` is true only when every subject is closed, each counted once (also one that put its
// units on the seat and is closed again when its search ends), and no unit is left; the last
// subject's close alone does not make it true. The seat is free for the thread's next subject.
#[test]
fn drained_waits_for_every_subject() {
    let board = XBoard::default();
    let batch = board.batch(4, 1);
    batch.close_without_units(0);
    batch.close_without_units(3);
    assert!(!batch.drained());
    let ran = AtomicUsize::new(0);
    let mut taker = XTaker::default();
    for s in [1, 2] {
        assert!(!batch.drained());
        let unit = |_: usize, _: &mut XTaker| {
            ran.fetch_add(1, Ordering::Relaxed);
            // The units left are on the seat while one runs.
            assert!(!batch.drained() || s == 2);
        };
        board.run_units(&batch, s, 3, &unit, &mut taker);
        batch.close_without_units(s);
    }
    assert_eq!(ran.load(Ordering::Relaxed), 6);
    assert!(batch.drained());
    assert!(!batch.run_one(&mut taker));
}

// An item that panics on another thread counts as run, so its owner returns, and the panic
// reaches the caller. The owner's items wait until the other thread has taken one (`Signal`), and
// that item panics: the other thread takes items from the board until the owner is done, so it
// takes one while the owner's item waits, whatever the scheduling. The waits give up only after a
// minute, and the test then fails; an owner that waits for the panicked item for ever stops the
// test after two.
#[test]
fn a_panicking_item_on_another_thread_does_not_hang_its_owner() {
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .expect("test pool");
        let board = XBoard::default();
        let other_took = Signal::<bool>::default();
        let owner_done = AtomicBool::new(false);
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            pool.install(|| {
                rayon::broadcast(|ctx| {
                    if ctx.index() == 0 {
                        board.run_set(
                            4,
                            &|_, _| {
                                if rayon::current_thread_index() != Some(0) {
                                    other_took.update(|took| *took = true);
                                    panic!("an item panics on the other thread");
                                }
                                other_took.wait_until(|&took| took);
                            },
                            false,
                        );
                        owner_done.store(true, Ordering::SeqCst);
                    } else {
                        let mut taker = XTaker::default();
                        while !owner_done.load(Ordering::SeqCst) {
                            if !board.take_one(&mut taker) {
                                std::thread::yield_now();
                            }
                        }
                    }
                });
            });
        }));
        let _ = tx.send((
            result.is_err(),
            other_took.read(|&took| took),
            other_took.gave_up(),
        ));
    });
    let (panicked, other_took, gave_up) = rx.recv_timeout(GUARD * 2).expect("the owner returned");
    assert!(!gave_up && other_took, "the other thread took no item");
    assert!(panicked, "the item's panic reaches the caller");
}

// An owner whose own item panics while another thread runs an item of its set waits for that
// item (it borrows the owner's frame), then unwinds: an item that ends below the set's length
// notifies nobody, so a wait without a timeout would hang here. The owner's item panics only once
// the other thread's item has started (`Signal`): the other thread takes items from the board
// until one of them has started, so it does while the owner's item waits, whatever the
// scheduling. The other item then runs 50 ms, which an owner that unwinds without waiting would
// have to outlast to pass: that time can only let such an owner pass unseen, never fail one that
// waits. The wait gives up only after a minute, and the test then fails.
#[test]
fn an_owner_that_unwinds_waits_for_the_item_on_another_thread() {
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .expect("test pool");
        let board = XBoard::default();
        let other_running = Signal::<bool>::default();
        let other_ended = AtomicBool::new(false);
        let owner_done = AtomicBool::new(false);
        let ended_at_unwind = AtomicBool::new(false);
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            pool.install(|| {
                rayon::broadcast(|ctx| {
                    if ctx.index() == 0 {
                        struct Done<'a>(&'a AtomicBool, &'a AtomicBool, &'a AtomicBool);
                        impl Drop for Done<'_> {
                            fn drop(&mut self) {
                                self.2
                                    .store(self.1.load(Ordering::SeqCst), Ordering::SeqCst);
                                self.0.store(true, Ordering::SeqCst);
                            }
                        }
                        let _done = Done(&owner_done, &other_ended, &ended_at_unwind);
                        board.run_set(
                            4,
                            &|_, _| {
                                if rayon::current_thread_index() != Some(0) {
                                    other_running.update(|running| *running = true);
                                    std::thread::sleep(std::time::Duration::from_millis(50));
                                    other_ended.store(true, Ordering::SeqCst);
                                    return;
                                }
                                other_running.wait_until(|&running| running);
                                panic!("the owner's own item panics");
                            },
                            false,
                        );
                    } else {
                        let mut taker = XTaker::default();
                        while !owner_done.load(Ordering::SeqCst) {
                            if !other_running.read(|&running| running) {
                                let _ = board.take_one(&mut taker);
                            }
                            std::thread::yield_now();
                        }
                    }
                });
            });
        }));
        let _ = tx.send((
            result.is_err(),
            other_running.read(|&running| running),
            other_running.gave_up(),
            ended_at_unwind.load(Ordering::SeqCst),
        ));
    });
    let (panicked, other_ran, gave_up, ended_at_unwind) =
        rx.recv_timeout(GUARD * 2).expect("the owner returned");
    assert!(panicked, "the owner's panic reaches the caller");
    assert!(!gave_up && other_ran, "the other thread ran no item");
    assert!(
        ended_at_unwind,
        "the owner waited for the other thread's item"
    );
}

// Subject after subject puts a group set on the board inside a subject loop, whose threads take
// no pool job: one helper job waits in the queues, not one per set, and no set stays listed.
#[test]
fn group_sets_leave_one_helper_job_in_the_queues() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .expect("test pool");
    let board = XBoard::default();
    let checked = AtomicBool::new(false);
    pool.install(|| {
        rayon::broadcast(|ctx| {
            if ctx.index() == 0 {
                for _ in 0..1_000 {
                    board.run_groups(6, &|_, _| {});
                }
                let jobs = Arc::strong_count(&board.groups) - 1;
                let sets = board.groups.sets.lock().unwrap().len();
                checked.store(true, Ordering::SeqCst);
                assert_eq!((jobs, sets), (1, 0));
            } else {
                while !checked.load(Ordering::SeqCst) {
                    std::thread::yield_now();
                }
            }
        });
    });
}

// A thread that helps stays, asleep, until a subject puts its units on the board, and takes one;
// a stopped loop wakes it without a ring. The units come only once the helper sleeps (the board's
// bell counts it), and the owner's units wait until the helper has taken one (`Signal`); the stop
// comes only once the other board's helper sleeps. The waits give up only after a minute, and the
// test then fails.
#[test]
fn a_helper_sleeps_until_the_units_come() {
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let board = XBoard::default();
        let batch = board.batch(2, 1);
        let helper_took = Signal::<bool>::default();
        let helper = std::sync::Mutex::new(None);
        std::thread::scope(|scope| {
            scope.spawn(|| {
                *helper.lock().unwrap() = Some(std::thread::current().id());
                board.help(&batch, &AtomicBool::new(false));
            });
            wait_for(
                || board.bell.sleepers.load(Ordering::SeqCst) > 0,
                "the helper to sleep",
            );
            let helper_id = helper.lock().unwrap().expect("set before it helps");
            let unit = |_: usize, _: &mut XTaker| {
                if std::thread::current().id() == helper_id {
                    helper_took.update(|took| *took = true);
                    return;
                }
                helper_took.wait_until(|&took| took);
            };
            board.run_units(&batch, 0, 8, &unit, &mut XTaker::default());
            batch.close_without_units(1);
        });
        let stopped_board = XBoard::default();
        let stopped_batch = stopped_board.batch(1, 1);
        let stopped = AtomicBool::new(false);
        std::thread::scope(|scope| {
            scope.spawn(|| stopped_board.help(&stopped_batch, &stopped));
            wait_for(
                || stopped_board.bell.sleepers.load(Ordering::SeqCst) > 0,
                "the stopped loop's helper to sleep",
            );
            stopped.store(true, Ordering::SeqCst);
        });
        let _ = tx.send((helper_took.read(|&took| took), helper_took.gave_up()));
    });
    let (helper_took, gave_up) = rx.recv_timeout(GUARD * 2).expect("the helpers returned");
    assert!(!gave_up && helper_took, "the helper stayed for the units");
}
