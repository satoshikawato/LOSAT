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

/// Runs `test` on a thread of its own: a panic in it is the test's, and a wait in it that never
/// ends (a lost wake-up of an owner has no time limit of its own) fails the test after two minutes.
fn within_the_guard<T: Send + 'static>(test: impl FnOnce() -> T + Send + 'static) -> T {
    let (tx, rx) = std::sync::mpsc::channel();
    let thread = std::thread::spawn(move || {
        let _ = tx.send(test());
    });
    match rx.recv_timeout(GUARD * 2) {
        Ok(result) => result,
        Err(std::sync::mpsc::RecvTimeoutError::Timeout) => panic!("a thread waits for ever"),
        Err(_) => std::panic::resume_unwind(thread.join().expect_err("it sent nothing")),
    }
}

// A thread that comes to help while the owner is inside its subject's first unit takes all the
// others at once: that unit ends only when they have run (`Signal`), so the owner gives none of
// them out itself. The owner's scratch goes before it waits for units that others took; a subject
// that nobody helped with leaves it to the next.
#[test]
fn a_late_helper_takes_the_rest_of_a_long_subject() {
    const UNITS: usize = 200;
    let (runs, gave_up, kept) = within_the_guard(|| {
        let board = XBoard::default();
        let batch = board.batch(2, 1);
        let runs: Vec<AtomicUsize> = (0..UNITS).map(|_| AtomicUsize::new(0)).collect();
        // The owner is inside its first unit; the units the helper has run.
        let state = Signal::<(bool, usize)>::default();
        let mut taker = XTaker::default();
        std::thread::scope(|scope| {
            scope.spawn(|| {
                state.wait_until(|&(inside, _)| inside);
                board.help(&batch, &AtomicBool::new(false));
            });
            let owner = std::thread::current().id();
            let unit = |i: usize, taker: &mut XTaker| {
                taker.scratch.get_or_insert_with(|| Box::new(0u64));
                runs[i].fetch_add(1, Ordering::Relaxed);
                if std::thread::current().id() != owner {
                    state.update(|(_, ran)| *ran += 1);
                    return;
                }
                state.update(|(inside, _)| *inside = true);
                state.wait_until(|&(_, ran)| ran == UNITS - 1);
            };
            board.run_units(&batch, 0, UNITS, &unit, &mut taker);
            batch.close_without_units(1);
        });
        let dropped = taker.scratch.is_none();
        let alone = board.batch(2, 1);
        let unit = |_: usize, taker: &mut XTaker| {
            taker.scratch.get_or_insert_with(|| Box::new(0u64));
        };
        board.run_units(&alone, 0, 3, &unit, &mut taker);
        let runs: Vec<usize> = runs.iter().map(|n| n.load(Ordering::Relaxed)).collect();
        (runs, state.gave_up(), dropped && taker.scratch.is_some())
    });
    assert!(!gave_up, "the helper did not take the units");
    assert_eq!(runs, [1; UNITS]);
    assert!(kept, "the scratch goes only before a wait");
}

// The batch's last subject may close first: the helper stays, asleep, for the subject before it,
// takes its units, and leaves by itself once none is left, while the owner is still inside one.
#[test]
fn a_helper_leaves_after_the_last_units_and_not_before() {
    let (ran, gave_up) = within_the_guard(|| {
        let board = XBoard::default();
        let batch = board.batch(2, 1);
        batch.close_without_units(1);
        // The units the helper has run; it has left.
        let state = Signal::<(usize, bool)>::default();
        std::thread::scope(|scope| {
            scope.spawn(|| {
                board.help(&batch, &AtomicBool::new(false));
                state.update(|(_, left)| *left = true);
            });
            wait_for(
                || board.bell.sleepers.load(Ordering::SeqCst) > 0,
                "the helper to sleep",
            );
            assert!(!batch.drained() && !state.read(|&(_, left)| left));
            let owner = std::thread::current().id();
            let unit = |_: usize, _: &mut XTaker| {
                if std::thread::current().id() == owner {
                    state.wait_until(|&(_, left)| left);
                } else {
                    state.update(|(ran, _)| *ran += 1);
                }
            };
            board.run_units(&batch, 0, 8, &unit, &mut XTaker::default());
        });
        assert!(batch.drained());
        (state.read(|&(ran, _)| ran), state.gave_up())
    });
    assert!(!gave_up, "the helper did not leave");
    // All but the unit the owner was inside (all, when the helper was the faster one).
    assert!((7..=8).contains(&ran), "the helper ran {ran} units");
}

/// What `a_unit_panics` saw.
struct XPanicked {
    /// The panic reached the caller of the subject loop.
    caller: bool,
    gave_up: bool,
    /// The units that had begun when the owner left `run_units`, and those that had ended.
    begun: usize,
    ended: usize,
    /// The owner's own call panicked.
    owner: bool,
    /// The owner's next subject ran on the seat, all of it.
    seat_is_free: bool,
}

/// A subject loop on two threads: thread 0 owns a subject of 50 units, thread 1 helps. The first
/// unit of each runs at the same time as the other's (`Signal`); then the owner's panics
/// (`owner_panics`) while the helper's runs 50 ms more, or the helper's panics.
fn a_unit_panics(owner_panics: bool) -> XPanicked {
    within_the_guard(move || {
        /// Counts a unit as ended when it returns or panics.
        struct Ended<'a>(&'a AtomicUsize);
        impl Drop for Ended<'_> {
            fn drop(&mut self) {
                self.0.fetch_add(1, Ordering::SeqCst);
            }
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .expect("test pool");
        let board = XBoard::default();
        let batch = board.batch(3, 2);
        let both = Signal::<[bool; 2]>::default();
        let stopped = AtomicBool::new(false);
        let (begun, ended) = (AtomicUsize::new(0), AtomicUsize::new(0));
        let left = Mutex::new((0, 0));
        let owner = AtomicBool::new(false);
        let seat_is_free = AtomicBool::new(false);
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            pool.broadcast(|ctx| {
                if ctx.index() == 1 {
                    board.help(&batch, &stopped);
                    return;
                }
                let unit = |_: usize, _: &mut XTaker| {
                    begun.fetch_add(1, Ordering::SeqCst);
                    let _ended = Ended(&ended);
                    let me = rayon::current_thread_index().expect("a pool thread");
                    let first = both.update(|here| !std::mem::replace(&mut here[me], true));
                    if !first {
                        return;
                    }
                    both.wait_until(|&here| here == [true, true]);
                    if (me == 0) == owner_panics {
                        panic!("a unit panics (the test's)");
                    }
                    if owner_panics {
                        // Only lets an owner that does not wait pass unseen, never fails one.
                        std::thread::sleep(std::time::Duration::from_millis(50));
                    }
                };
                let mut taker = XTaker::default();
                let owned = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    board.run_units(&batch, 0, 50, &unit, &mut taker);
                }));
                owner.store(owned.is_err(), Ordering::SeqCst);
                *left.lock().unwrap() =
                    (begun.load(Ordering::SeqCst), ended.load(Ordering::SeqCst));
                // The seat takes the thread's next subject, with nothing left of this one.
                let next = AtomicUsize::new(0);
                board.run_units(
                    &batch,
                    1,
                    5,
                    &|_, _| {
                        next.fetch_add(1, Ordering::SeqCst);
                    },
                    &mut taker,
                );
                seat_is_free.store(
                    next.load(Ordering::SeqCst) == 5 && !in_item(),
                    Ordering::SeqCst,
                );
                // Subject 2 never closes: the loop stops, as when a subject's search panics.
                stopped.store(true, Ordering::SeqCst);
                if let Err(panic) = owned {
                    std::panic::resume_unwind(panic);
                }
            });
        }));
        let (begun, ended) = *left.lock().unwrap();
        XPanicked {
            caller: result.is_err(),
            gave_up: both.gave_up(),
            begun,
            ended,
            owner: owner.load(Ordering::SeqCst),
            seat_is_free: seat_is_free.load(Ordering::SeqCst),
        }
    })
}

// An owner whose own unit panics takes the units off the seat, waits for the one a helper runs
// (it borrows the owner's frame) and passes the panic on.
#[test]
fn a_panic_in_an_owners_unit_waits_for_the_helpers_unit() {
    let seen = a_unit_panics(true);
    assert!(!seen.gave_up, "the helper took no unit");
    assert!(seen.caller, "the panic reaches the caller");
    assert_eq!(seen.begun, seen.ended, "a unit outlived its owner");
    assert!(seen.seat_is_free);
}

// A helper's unit that panics counts as run: the owner runs the others, waits, and then panics
// itself, so that nobody reads the subject's incomplete lists.
#[test]
fn a_panic_in_a_helpers_unit_does_not_hang_the_owner() {
    let seen = a_unit_panics(false);
    assert!(!seen.gave_up, "the helper took no unit");
    assert!(seen.caller, "the panic reaches the caller");
    assert!(seen.owner, "the owner goes on without the unit's list");
    assert_eq!((seen.begun, seen.ended), (50, 50));
    assert!(seen.seat_is_free);
}

// A helper chooses a seat, and adds to its word only after the subject it saw there is gone (step
// by step, on one thread but for the unit it runs): on the empty word, and past the last unit, it
// takes nothing and the owner waits for nothing; on the next subject's word it takes a unit of
// that subject, and runs it with that subject's closure.
#[test]
fn a_stale_helper_takes_nothing_or_a_unit_of_the_next_subject() {
    within_the_guard(|| {
        let seat = XSeat::default();
        let add = || XSeat::split(seat.units.fetch_add(1, Ordering::AcqRel));
        let nothing = |_: usize, _: &mut XTaker| panic!("nobody runs this subject's units");
        let mut first = XHeldSeat::hold(&seat, 0, 2, &nothing);
        assert_eq!((first.next(), first.next()), (Some(0), Some(1)));
        assert_eq!(first.next(), None);
        // Three helpers saw the last unit and add after it was taken.
        assert_eq!([add(), add(), add()], [(2, 2), (2, 3), (2, 4)]);
        drop(first);
        // One adds on the empty word.
        assert_eq!(add(), (0, 0));
        assert!(!seat.any_left() && seat.take().is_none());
        let mut taker = XTaker::default();
        assert!(!seat.help(&mut taker));

        let ran = Mutex::new(Vec::new());
        let second = |i: usize, _: &mut XTaker| ran.lock().unwrap().push(i);
        let mut held = XHeldSeat::hold(&seat, 1, 3, &second);
        assert_eq!(held.next(), Some(0));
        std::thread::scope(|scope| {
            scope.spawn(|| assert!(seat.help(&mut XTaker::default())));
        });
        assert_eq!(held.next(), Some(2));
        assert_eq!(held.own, 2);
        drop(held);
        assert_eq!(*ran.lock().unwrap(), [1]);
        // Nothing of the subject stays on the seat.
        let others = seat.others.lock().unwrap();
        assert_eq!((others.ran, others.wanted), (0, None));
        assert_eq!(seat.units.load(Ordering::Relaxed), 0);
        assert!(!seat.held.load(Ordering::Relaxed));
    });
}

// Two owners arm their seats again and again with subjects of one to four short units, while two
// threads help: helpers choose seats whose subject has changed when they add, and the last unit of
// a subject ends on a helper just when its owner goes to wait. Every unit runs once, before its
// owner leaves the subject, with the closure of its own subject (whose frame holds the subject's
// number and is overwritten when the owner leaves it), and no owner waits for ever.
#[test]
fn seats_armed_again_under_stale_helpers_lose_and_mix_nothing() {
    const SUBJECTS: usize = 6_000;
    let helped = within_the_guard(|| {
        let board = XBoard::default();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .expect("test pool");
        let batch = board.batch(SUBJECTS, 4);
        let next = AtomicUsize::new(0);
        let helped = AtomicUsize::new(0);
        let stopped = AtomicBool::new(false);
        pool.broadcast(|ctx| {
            /// The loop stops when an owner's check fails: the helpers leave, the test fails.
            struct Stop<'a>(&'a AtomicBool);
            impl Drop for Stop<'_> {
                fn drop(&mut self) {
                    if std::thread::panicking() {
                        self.0.store(true, Ordering::SeqCst);
                    }
                }
            }
            let _stop = Stop(&stopped);
            let me = ctx.index();
            if me >= 2 {
                board.help(&batch, &stopped);
                return;
            }
            let mut taker = XTaker::default();
            loop {
                let s = next.fetch_add(1, Ordering::Relaxed);
                if s >= SUBJECTS {
                    break;
                }
                let units = 1 + s % 4;
                let subject = AtomicUsize::new(s);
                let ran: [AtomicUsize; 4] = Default::default();
                let unit = |i: usize, _: &mut XTaker| {
                    let by = rayon::current_thread_index();
                    helped.fetch_add(usize::from(by != Some(me)), Ordering::Relaxed);
                    if s == 3 && by == Some(me) {
                        // Units are left on the seat: the test ends with a unit helped with.
                        wait_for(|| helped.load(Ordering::Relaxed) > 0, "a helper");
                    }
                    if s.is_multiple_of(64) {
                        // The other thread gets the processor inside a unit.
                        std::thread::yield_now();
                    }
                    ran[i].fetch_add(1 + subject.load(Ordering::Relaxed), Ordering::Relaxed);
                };
                board.run_units(&batch, s, units, &unit, &mut taker);
                subject.store(usize::MAX / 2, Ordering::Relaxed);
                for (i, ran) in ran.iter().enumerate() {
                    let want = if i < units { 1 + s } else { 0 };
                    assert_eq!(ran.load(Ordering::Relaxed), want, "subject {s} unit {i}");
                }
            }
            board.help(&batch, &stopped);
        });
        assert!(batch.drained());
        helped.load(Ordering::Relaxed)
    });
    assert!(helped > 0, "no helper took a unit");
}
