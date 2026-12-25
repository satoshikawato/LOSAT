use super::*;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,3918-3919
// The tests below run a stand-in for this ordered loop: a value that depends on the
// index alone, consumed in order.
// The owner's result must not depend on what the helpers do.
#[cfg(feature = "parallel")]
fn value_of(index: usize) -> u64 {
    let mut x = index as u64 ^ 0x9E37_79B9_7F4A_7C15;
    for _ in 0..(index % 7) * 3000 {
        x = x
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
    }
    x
}

#[cfg(feature = "parallel")]
fn ordered_sum(n: usize, window: usize, helpers: usize, form: &str) -> (u64, Vec<usize>) {
    let compute = |index: usize, scratch: &mut u64| -> u64 {
        *scratch += 1;
        value_of(index)
    };
    let ahead = match form {
        "leaving" => Ahead::x_new_leaving(window),
        "napping" => Ahead::x_new_napping(window),
        "flow" => Ahead::x_new_flow_napping(window, false),
        _ => Ahead::new(window),
    };
    let mut kept: Vec<usize> = Vec::new();
    let mut sum = 0u64;
    let mut owner_scratch = 0u64;
    let scratches: Vec<u64> = vec![0; helpers];
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(helpers + 1)
        .build()
        .unwrap();
    pool.install(|| {
        let mut body = |offer: &dyn Fn()| {
            for index in 0..n {
                // What the owner knows changes with every value it keeps.
                let live = |j: usize, sum: u64| !(j as u64).wrapping_add(sum).is_multiple_of(3);
                if ahead.announce(index, n, |j| live(j, sum)) {
                    offer();
                }
                if !live(index, sum) {
                    ahead.skip(index);
                    continue;
                }
                let value = ahead
                    .take(index, &mut owner_scratch, &compute)
                    .unwrap_or_else(|| compute(index, &mut owner_scratch));
                sum = sum.wrapping_mul(31).wrapping_add(value);
                kept.push(index);
            }
        };
        // Look-ahead units (LOSAT_X_BNUNITS): at most one scratch per thread of the pool, and no
        // thread counted helping once the loop is over (the units exist where the pool runs).
        #[cfg(any(not(target_arch = "wasm32"), feature = "wasm-threads"))]
        if form == "units" {
            let units = XUnitPool::new(|| 0u64);
            let idle = crate::utils::threading::XIdle::new(helpers + 1);
            x_with_units(&ahead, &units, Some(&idle), helpers, &compute, body);
            assert!(units.made() <= helpers + 1, "{} scratches", units.made());
            assert_eq!(idle.idle(), helpers + 1);
            return;
        }
        with_helpers(Some(&ahead), scratches, &compute, || body(&|| {}));
    });
    let (evaluated, taken) = ahead.counts();
    assert!(taken <= evaluated);
    eprintln!("window {window} helpers {helpers} form {form}: evaluated ahead {evaluated}, taken {taken}, kept {}", kept.len());
    (sum, kept)
}

#[cfg(feature = "parallel")]
#[test]
fn x_ahead_owner_result_is_independent_of_helpers() {
    let serial = {
        let mut kept = Vec::new();
        let mut sum = 0u64;
        for index in 0..5000usize {
            if (index as u64).wrapping_add(sum).is_multiple_of(3) {
                continue;
            }
            sum = sum.wrapping_mul(31).wrapping_add(value_of(index));
            kept.push(index);
        }
        (sum, kept)
    };
    for &(window, helpers) in &[(2, 1), (8, 1), (64, 1), (64, 3), (5, 2), (256, 7)] {
        for _ in 0..3 {
            assert_eq!(ordered_sum(5000, window, helpers, "staying"), serial);
            // Helpers that leave once every index is claimed (the owner takes the rest).
            assert_eq!(ordered_sum(5000, window, helpers, "leaving"), serial);
            // And whose waits nap (BLASTX's composition redo).
            assert_eq!(ordered_sum(5000, window, helpers, "napping"), serial);
            // Whose waits nap and whose helpers stay (the flow across BLASTX chunks).
            assert_eq!(ordered_sum(5000, window, helpers, "flow"), serial);
            // Look-ahead units (LOSAT_X_BNUNITS, `x_with_units`).
            assert_eq!(ordered_sum(5000, window, helpers, "units"), serial);
        }
    }
}

#[test]
fn x_ahead_without_pool_is_the_plain_loop() {
    let compute = |index: usize, _: &mut ()| index * 2;
    let ahead = Ahead::new(8);
    let total = with_helpers(Some(&ahead), vec![(), ()], &compute, || {
        let mut total = 0;
        for index in 0..100 {
            ahead.announce(index, 100, |_| true);
            total += ahead
                .take(index, &mut (), &compute)
                .unwrap_or_else(|| compute(index, &mut ()));
        }
        total
    });
    assert_eq!(total, 9900);
    assert_eq!(ahead.counts(), (0, 0));
}

// No NCBI counterpart (scheduling only): a guess of "not yet" (`x_announce_while`, BLASTX's
// composition redo) stops the offers at its index; a later call starts there, and the helpers that
// leave once every index is claimed stay while the offers are stopped.
#[test]
fn x_ahead_stopped_offers_resume_where_they_stopped() {
    let ahead: Ahead<usize> = Ahead::new(8);
    let mut asked = Vec::new();
    ahead.x_announce_while(0, 20, |j| {
        asked.push(j);
        (j < 3).then_some(true)
    });
    assert_eq!(asked, [0, 1, 2, 3]);
    assert_eq!(ahead.announced.0.load(Ordering::Relaxed), 3);
    asked.clear();
    // The owner at 1: the window [1, 9) from the stopped index 3 on.
    ahead.x_announce_while(1, 20, |j| {
        asked.push(j);
        Some(j != 5)
    });
    assert_eq!(asked, [3, 4, 5, 6, 7, 8]);
    assert_eq!(ahead.announced.0.load(Ordering::Relaxed), 9);
    let claimed: Vec<usize> = std::iter::from_fn(|| ahead.claim()).collect();
    assert_eq!(claimed, (0..9).collect::<Vec<_>>());
    // Index 5 was closed: nobody evaluates it; the others are on offer.
    let compute = |index: usize, _: &mut ()| index * 10;
    ahead.evaluate(5, &mut (), &compute);
    ahead.evaluate(4, &mut (), &compute);
    assert_eq!(ahead.take(5, &mut (), &compute), None);
    assert_eq!(ahead.take(4, &mut (), &compute), Some(40));
    // `announce` and `x_announce_until` are the same loop: `until` stops the offers there.
    let ahead: Ahead<usize> = Ahead::new(8);
    ahead.x_announce_until(0, 2, 20, |_| true);
    assert_eq!(ahead.announced.0.load(Ordering::Relaxed), 2);
    ahead.announce(0, 20, |_| true);
    assert_eq!(ahead.announced.0.load(Ordering::Relaxed), 8);
}

// The helper's values are a state of `Ahead` that no test code announces: the test waits for them
// with `wait_for` (a minute at most; then it fails). The 20 ms sleep only gives a helper that
// leaves wrongly the time to leave: it can let such a helper pass unseen, never fail a correct one.
#[cfg(feature = "parallel")]
#[test]
fn x_ahead_helpers_stay_while_the_offers_are_stopped() {
    use crate::utils::thread_wait_tests::wait_for;
    let compute = |index: usize, _: &mut ()| index + 100;
    // Helpers that leave once every index is claimed, and nap (BLASTX's composition redo).
    let ahead: Ahead<usize> = Ahead::x_new_napping(8);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap();
    pool.install(|| {
        with_helpers(Some(&ahead), [()], &compute, || {
            // Offers 0 and 1, then "not yet" at 2 of a loop of 6.
            ahead.x_announce_while(0, 6, |j| (j < 2).then_some(true));
            wait_for(|| ahead.counts().0 == 2, "the helper's first two values");
            // Every offered index is claimed; the helper must not leave.
            std::thread::sleep(std::time::Duration::from_millis(20));
            ahead.x_announce_while(2, 6, |_| Some(true));
            // The owner claims nothing here: only the helper evaluates the later four.
            wait_for(|| ahead.counts().0 == 6, "the helper's later values");
            for index in 0..6 {
                assert_eq!(ahead.take(index, &mut (), &compute), Some(index + 100));
            }
        })
    });
    assert_eq!(ahead.counts(), (6, 6));
}

// No NCBI counterpart (scheduling only): runs `test` on a thread of its own and fails if it does
// not end within a minute (a unit test of a schedule that must not hang).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn within_a_minute(test: impl FnOnce() + Send + 'static) {
    let (done, ended) = std::sync::mpsc::channel();
    let runner = std::thread::spawn(move || {
        test();
        let _ = done.send(());
    });
    match ended.recv_timeout(std::time::Duration::from_secs(60)) {
        Ok(()) => runner.join().unwrap(),
        // The test panicked: its thread ended without sending; join gives its panic.
        Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => {
            std::panic::resume_unwind(runner.join().unwrap_err())
        }
        Err(std::sync::mpsc::RecvTimeoutError::Timeout) => panic!("hung for a minute"),
    }
}

// No NCBI counterpart (scheduling only): a look-ahead unit (LOSAT_X_BNUNITS) evaluates what it can
// claim, then gives its scratch back, stops counting its thread helping and returns, so that the
// thread runs another job of the pool while the loop goes on; the owner's next offer spawns a unit
// again, which evaluates the newly opened indexes with the same scratch. A helper held to the
// loop's end (`with_helpers`) keeps its thread: the other job would not run.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn x_ahead_units_leave_and_are_offered_again() {
    use crate::utils::thread_wait_tests::wait_for;
    within_a_minute(|| {
        let compute = |index: usize, scratch: &mut u64| {
            *scratch += 1;
            index + 100
        };
        let ahead: Ahead<usize> = Ahead::new(8);
        let units = XUnitPool::new(|| 0u64);
        let idle = crate::utils::threading::XIdle::new(2);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        pool.install(|| {
            x_with_units(&ahead, &units, Some(&idle), 1, &compute, |offer| {
                // Offers 0 and 1, then "not yet" at 2 of a loop of 6.
                assert!(ahead.x_announce_while(0, 6, |j| (j < 2).then_some(true)));
                offer();
                wait_for(|| ahead.counts().0 == 2, "the unit's first two values");
                wait_for(|| lock(&units.free).len() == 1, "the unit's scratch back");
                wait_for(|| idle.idle() == 2, "the unit's thread no longer helping");
                // The other thread is free: it runs a job spawned now (the owner never runs it,
                // it only sleeps in `wait_for`).
                let ran = std::sync::Arc::new(AtomicBool::new(false));
                let flag = std::sync::Arc::clone(&ran);
                rayon::spawn(move || flag.store(true, Ordering::SeqCst));
                wait_for(
                    || ran.load(Ordering::SeqCst),
                    "another job on the unit's thread",
                );
                // New indexes: the offer spawns a unit, which evaluates the later four.
                assert!(ahead.x_announce_while(2, 6, |_| Some(true)));
                offer();
                wait_for(|| ahead.counts().0 == 6, "the later values");
                for index in 0..6 {
                    assert_eq!(ahead.take(index, &mut 0, &compute), Some(index + 100));
                }
            })
        });
        assert_eq!(ahead.counts(), (6, 6));
        assert_eq!(units.made(), 1);
        assert_eq!(lock(&units.free).as_slice(), [6u64]);
    });
}

// No NCBI counterpart (scheduling only): the owner never waits for a unit to start. The pool's
// other thread is held by another job until the loop is over, so no unit runs: the owner evaluates
// every index itself, and the loop ends (the unit it spawned runs on its thread at the scope's end
// and claims nothing: the loop is over).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn x_ahead_owner_never_waits_for_a_unit() {
    use crate::utils::thread_wait_tests::wait_for;
    within_a_minute(|| {
        let compute = |index: usize, _: &mut u64| index * 2;
        let ahead: Ahead<usize> = Ahead::new(8);
        let units = XUnitPool::new(|| 0u64);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let started = std::sync::Arc::new(AtomicBool::new(false));
        let release = std::sync::Arc::new(AtomicBool::new(false));
        let (held, free) = (
            std::sync::Arc::clone(&started),
            std::sync::Arc::clone(&release),
        );
        pool.spawn(move || {
            held.store(true, Ordering::SeqCst);
            while !free.load(Ordering::SeqCst) {
                std::thread::sleep(std::time::Duration::from_millis(1));
            }
        });
        wait_for(
            || started.load(Ordering::SeqCst),
            "the job that holds a thread",
        );
        let total = pool.install(|| {
            x_with_units(&ahead, &units, None, 1, &compute, |offer| {
                let mut total = 0;
                for index in 0..100 {
                    if ahead.announce(index, 100, |_| true) {
                        offer();
                    }
                    total += ahead
                        .take(index, &mut 0, &compute)
                        .unwrap_or_else(|| compute(index, &mut 0));
                }
                total
            })
        });
        release.store(true, Ordering::SeqCst);
        assert_eq!(total, 9900);
        assert_eq!(ahead.counts(), (0, 0));
        assert_eq!(units.made(), 0);
    });
}

// No NCBI counterpart (scheduling only): a unit whose evaluation panics puts its index back on
// offer (`Reopen`); the owner evaluates it itself, later units go on with the later indexes, the
// loop ends with the serial result, and the unit's panic comes out of `x_with_units` after it.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn x_ahead_unit_panic_is_evaluated_by_the_owner() {
    use crate::utils::thread_wait_tests::wait_for;
    within_a_minute(|| {
        let ahead: Ahead<usize> = Ahead::new(8);
        let units = XUnitPool::new(|| 0u64);
        let idle = crate::utils::threading::XIdle::new(2);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let panicked = AtomicBool::new(false);
        let total = std::sync::Mutex::new(None);
        let unwound = pool.install(|| {
            let owner = rayon::current_thread_index();
            let compute = |index: usize, _: &mut u64| {
                if index == 5 && rayon::current_thread_index() != owner {
                    panicked.store(true, Ordering::SeqCst);
                    panic!("a unit's evaluation of 5");
                }
                index * 3
            };
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                x_with_units(&ahead, &units, Some(&idle), 1, &compute, |offer| {
                    let mut sum = 0;
                    for index in 0..40 {
                        if ahead.announce(index, 40, |_| true) {
                            offer();
                        }
                        if index == 0 {
                            wait_for(|| panicked.load(Ordering::SeqCst), "the unit's panic");
                        }
                        sum += ahead
                            .take(index, &mut 0, &compute)
                            .unwrap_or_else(|| compute(index, &mut 0));
                    }
                    *total.lock().unwrap() = Some(sum);
                })
            }))
        });
        assert_eq!(*total.lock().unwrap(), Some((0..40).map(|i| i * 3).sum()));
        let payload = unwound.expect_err("the unit's panic");
        assert_eq!(
            payload.downcast_ref::<&str>(),
            Some(&"a unit's evaluation of 5")
        );
        assert_eq!(idle.idle(), 2);
        assert!(units.made() <= 2);
    });
}
