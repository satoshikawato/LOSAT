use super::*;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3152-3187
#[test]
fn invalid_request_never_enters_search() {
    assert!(with_search_pool(0, "test", |_| -> Result<()> {
        panic!("invalid request entered search")
    })
    .is_err());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn repeated_pools_include_caller_and_preserve_errors() {
    let caller = std::thread::current().id();
    for n in [1, 2, 4, 2, 1] {
        let error = with_search_pool(n, "test", |search| -> Result<()> {
            assert_eq!(search.threads(), n);
            assert_eq!(std::thread::current().id(), caller);
            if let Some(pool) = search.pool {
                let workers = pool.broadcast(|_| std::thread::current().id());
                assert_eq!(workers.len(), n);
                assert_eq!(workers.iter().filter(|id| **id == caller).count(), 1);
            }
            anyhow::bail!("original search error")
        })
        .unwrap_err();
        assert_eq!(format!("{error:#}"), "original search error");
        assert_eq!(rayon::current_thread_index(), None);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:172-180
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn caller_registration_is_cleared_after_panic() {
    let failed = std::panic::catch_unwind(|| {
        let _ = with_search_pool(2, "test", |_| -> Result<()> { panic!("search panic") });
    });
    assert!(failed.is_err());
    assert_eq!(rayon::current_thread_index(), None);
    with_search_pool(4, "test", |_| Ok(())).unwrap();
    assert_eq!(rayon::current_thread_index(), None);
}

// The log of the probe opens once, before a thread of the pool starts, and stays open: a thread
// that starts while a search holds as many files as the process may open cannot open it.
#[test]
#[cfg(all(
    feature = "blastx-worker-probe",
    feature = "parallel",
    target_os = "linux"
))]
fn the_log_of_the_probe_stays_open() {
    // Without the variable the probe has no log.
    let Some(log) = std::env::var_os("LOSAT_BLASTX_WORKER_LOG") else {
        return;
    };
    with_search_pool(2, "test", |_| {
        let log = std::fs::canonicalize(&log)?;
        let open = std::fs::read_dir("/proc/self/fd")?
            .filter_map(|entry| std::fs::read_link(entry.ok()?.path()).ok())
            .filter(|path| *path == log)
            .count();
        assert_eq!(open, 1, "{}", log.display());
        Ok(())
    })
    .unwrap();
}

// The searches of a run share its pool: the same worker threads, no pool of their own; a
// search of another size cannot start inside it, and after the run a search builds its pool.
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn searches_of_a_run_share_its_pool() {
    let workers = |search: &SearchPool<'_>| {
        let mut ids = search
            .pool
            .expect("a pool")
            .broadcast(|_| format!("{:?}", std::thread::current().id()));
        ids.sort();
        ids
    };
    let (first, second) = with_run_pool(3, "test", || {
        let first = with_search_pool(3, "test", |search| Ok(workers(search))).unwrap();
        let second = with_search_pool(3, "test", |search| Ok(workers(search))).unwrap();
        assert!(with_search_pool(2, "test", |_| Ok(())).is_err());
        assert!(!with_search_pool(1, "test", |search| Ok(search.enabled())).unwrap());
        (first, second)
    });
    assert_eq!(first.len(), 3);
    assert_eq!(first, second);
    // A search after the run builds its pool: new threads besides the caller.
    let caller = format!("{:?}", std::thread::current().id());
    let after = with_search_pool(3, "test", |search| Ok(workers(search))).unwrap();
    assert!(after
        .iter()
        .filter(|id| **id != caller)
        .all(|id| !first.contains(id)));
    // A run of one thread has no pool, and its searches none either.
    assert!(
        !with_run_pool(1, "test", || with_search_pool(1, "test", |search| Ok(
            search.enabled()
        )))
        .unwrap()
    );
    // A run whose pool cannot be built runs without it: its search fails as on its own.
    let too_many = rayon::max_num_threads() + 1;
    let mut ran = false;
    let error = with_run_pool(too_many, "test", || {
        ran = true;
        with_search_pool(too_many, "test", |_| Ok(()))
    })
    .unwrap_err();
    assert!(ran);
    assert_eq!(
        format!("{error:#}"),
        format!(
            "{:#}",
            with_search_pool(too_many, "test", |_| Ok(())).unwrap_err()
        )
    );
}

// No NCBI counterpart (scheduling only): the wait of `blastx::native::x_flow`'s writing thread
// (`x_flow_wait`; line RG item X-K1, PR #1893 review 2). A wakeup after `seen` ends it before it
// asks for a result; a ready result ends it; a sleeper is woken by `x_flow_wake` (the sleeps here
// last up to `LONG`, not `FALLBACK_TIMEOUT`, so a lost wakeup fails the test); without a wakeup it
// ends after `FALLBACK_TIMEOUT`. Other tests of the process may wake it too, which only ends a wait
// sooner.
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn flow_wait_ends_at_a_wakeup_or_a_ready_result() {
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    use std::time::{Duration, Instant};
    const LONG: Duration = Duration::from_secs(60);
    const SOON: Duration = Duration::from_secs(30);

    let seen = x_flow_seq();
    x_flow_wake();
    assert_ne!(x_flow_seq(), seen, "a wakeup advances the generation");
    let t0 = Instant::now();
    x_flow_signal::wait_up_to(
        seen,
        || -> bool { panic!("a wakeup after `seen` ends the wait first") },
        LONG,
    );
    assert!(t0.elapsed() < SOON, "a wakeup before the wait");

    let t0 = Instant::now();
    x_flow_signal::wait_up_to(x_flow_seq(), || true, LONG);
    assert!(t0.elapsed() < SOON, "a ready result");

    // `has_ready`'s second call is made under the signal's lock with the sleeper counted, right
    // before it sleeps; the wakeup takes that lock, so it comes while the sleeper sleeps.
    let sleeping = AtomicBool::new(false);
    let calls = AtomicUsize::new(0);
    let seen = x_flow_seq();
    let slept = std::thread::scope(|scope| {
        let sleeper = scope.spawn(|| {
            let t0 = Instant::now();
            x_flow_signal::wait_up_to(
                seen,
                || {
                    if calls.fetch_add(1, Ordering::SeqCst) == 1 {
                        sleeping.store(true, Ordering::SeqCst);
                    }
                    false
                },
                LONG,
            );
            t0.elapsed()
        });
        while !sleeping.load(Ordering::SeqCst) && !sleeper.is_finished() {
            std::thread::yield_now();
        }
        x_flow_wake();
        sleeper.join().expect("the sleeper")
    });
    assert!(slept < SOON, "the sleeper slept {slept:?} after the wakeup");

    let t0 = Instant::now();
    x_flow_wait(x_flow_seq(), || false);
    assert!(t0.elapsed() < SOON, "no wakeup: the fallback timeout");
}

// No NCBI counterpart (scheduling only): EXPERIMENT (LOSAT_X_BNUNITS), the idle count.
// Many threads take tokens at once: never more than the idle threads (here 4, then 2 while two
// threads are counted busy) are out at any time, and every one goes back.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn idle_tokens_never_exceed_the_idle_threads_under_contention() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let idle = XIdle::new(4);
    for busy in [0usize, 2] {
        let held = AtomicUsize::new(0);
        let most = AtomicUsize::new(0);
        let ready = std::sync::Barrier::new(busy + 1);
        let done = std::sync::atomic::AtomicBool::new(false);
        std::thread::scope(|scope| {
            for _ in 0..busy {
                scope.spawn(|| {
                    let _busy = idle.busy();
                    ready.wait();
                    while !done.load(Ordering::Acquire) {
                        std::thread::yield_now();
                    }
                });
            }
            ready.wait();
            assert_eq!(idle.idle(), 4 - busy);
            let takers: Vec<_> = (0..16)
                .map(|_| {
                    scope.spawn(|| {
                        for _ in 0..2000 {
                            if let Some(token) = idle.try_take() {
                                let now = held.fetch_add(1, Ordering::SeqCst) + 1;
                                most.fetch_max(now, Ordering::SeqCst);
                                std::hint::spin_loop();
                                held.fetch_sub(1, Ordering::SeqCst);
                                drop(token);
                            }
                        }
                    })
                })
                .collect();
            for taker in takers {
                taker.join().unwrap();
            }
            done.store(true, Ordering::Release);
        });
        let most = most.load(Ordering::SeqCst);
        assert!(
            most <= 4 - busy,
            "{most} tokens out with {busy} threads busy"
        );
        assert!(most > 0);
        assert_eq!(idle.idle(), 4);
    }
}

// A token that no job takes up goes back when it drops; while every thread is promised, none
// is handed out.
#[test]
fn an_idle_token_goes_back_when_it_drops() {
    let idle = XIdle::new(3);
    let tokens: Vec<_> = (0..3)
        .map(|_| idle.try_take().expect("an idle thread"))
        .collect();
    assert_eq!(idle.idle(), 0);
    assert!(idle.try_take().is_none());
    drop(tokens);
    assert_eq!(idle.idle(), 3);
    let token = idle.try_take().expect("an idle thread");
    assert_eq!(idle.idle(), 2);
    drop(token);
    assert_eq!(idle.idle(), 3);
}

// While a pass has an item to claim no thread is idle, so no stage takes a token; once it has none
// (two passes: none in either) the idle threads are there again. Catches a chunk shared in strips
// beside whole items to claim.
#[test]
fn no_thread_is_idle_while_a_pass_has_an_item_to_claim() {
    let idle = XIdle::new(3);
    let _busy = idle.busy();
    idle.claimable_add(1);
    idle.claimable_add(1);
    assert_eq!(idle.idle(), 0);
    assert!(idle.try_take().is_none());
    let helpers = XHelpers::new(&idle);
    assert_eq!(helpers.top_up(2), 0);
    assert!(!helpers.split());
    idle.claimable_add(-1);
    assert_eq!(idle.idle(), 0, "the other pass has one");
    idle.claimable_add(-1);
    assert_eq!(idle.idle(), 2);
    assert!(helpers.split(), "an idle thread");
}

// Nested guards on one thread (a chunk task in its subject's search, a pending helper job run in
// a wait) count the thread once; a token taken up on a thread already counted only goes back,
// and one taken up on another thread counts that thread for the job.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn nested_idle_guards_count_a_thread_once() {
    let idle = XIdle::new(4);
    {
        let _busy = idle.busy();
        assert_eq!(idle.idle(), 3);
        {
            let _task = idle.busy();
            let _help = idle.helping();
            assert_eq!(idle.idle(), 3);
        }
        assert_eq!(idle.idle(), 3);
        let token = idle.try_take().expect("an idle thread");
        assert_eq!(idle.idle(), 2);
        let up = token.take_up();
        assert_eq!(
            idle.idle(),
            3,
            "taken up on a counted thread: only the token goes back"
        );
        drop(up);
        assert_eq!(idle.idle(), 3);
        let token = idle.try_take().expect("an idle thread");
        std::thread::scope(|scope| {
            scope.spawn(|| {
                let _job = token.take_up();
                assert_eq!(
                    idle.idle(),
                    2,
                    "the helper's thread counted, the token back"
                );
            });
        });
        assert_eq!(idle.idle(), 3);
        // a guard of another batch's count on this thread counts there too
        let other = XIdle::new(2);
        {
            let _other = other.helping();
            assert_eq!(other.idle(), 1);
            let _again = idle.busy();
            assert_eq!(idle.idle(), 2);
        }
        assert_eq!((idle.idle(), other.idle()), (3, 2));
    }
    assert_eq!(idle.idle(), 4);
}

// A scope that unwinds gives back its thread and its tokens, and leaves the thread's depth so
// that the next guard counts again.
#[test]
fn idle_counts_return_after_a_panic() {
    let idle = XIdle::new(2);
    let unwound = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _busy = idle.busy();
        let _nested = idle.helping();
        let _token = idle.try_take().expect("an idle thread");
        assert_eq!(idle.idle(), 0);
        panic!("a guarded scope unwinds");
    }));
    assert!(unwound.is_err());
    assert_eq!(idle.idle(), 2);
    let _busy = idle.busy();
    assert_eq!(idle.idle(), 1);
}

// A real search of several subjects on 4 threads counts its threads (each subject's search, the
// chunk tasks, the helper jobs) and ends its batch with none counted and no token out (the
// count's drop records an unbalanced end; a debug build also asserts it).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn a_multi_thread_subject_search_ends_with_no_thread_counted() {
    use std::sync::atomic::Ordering;
    fn letters(length: usize, seed: u64) -> String {
        let mut state = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (0..length)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(state >> 33) as usize % 4] as char
            })
            .collect()
    }
    let query = letters(600, 1);
    let mut subjects = String::new();
    for index in 0..6u64 {
        let (head, tail) = (letters(3000, 10 + index), letters(2000, 20 + index));
        subjects.push_str(&format!(">s{index}\n{head}{query}{tail}\n"));
    }
    let dir = crate::utils::test_dir::temp_dir();
    let stem = format!("losat_xidle_{}", crate::utils::test_dir::process_id());
    let (query_path, subject_path, out) = (
        dir.join(format!("{stem}_q.fa")),
        dir.join(format!("{stem}_s.fa")),
        dir.join(format!("{stem}_out")),
    );
    std::fs::write(&query_path, format!(">q\n{query}\n")).unwrap();
    std::fs::write(&subject_path, subjects).unwrap();
    let entered = X_IDLE_ENTERED.load(Ordering::SeqCst);
    let argv = [
        "losat",
        "blastn",
        "-query",
        query_path.to_str().unwrap(),
        "-subject",
        subject_path.to_str().unwrap(),
        "-num_threads",
        "4",
        "-outfmt",
        "6",
        "-out",
        out.to_str().unwrap(),
    ];
    let args = crate::cli::try_parse_from(argv).unwrap().blastn();
    let result = crate::algorithm::blastn::run(
        args,
        crate::blastinput::ncbi_environment::ApplicationSettings::default(),
    );
    let report = std::fs::read_to_string(&out).unwrap_or_default();
    for path in [query_path, subject_path, out] {
        let _ = std::fs::remove_file(path);
    }
    result.unwrap();
    assert!(
        report
            .lines()
            .filter(|line| line.starts_with("q\t"))
            .count()
            >= 6
    );
    assert!(X_IDLE_ENTERED.load(Ordering::SeqCst) > entered);
    assert_eq!(X_IDLE_UNBALANCED.load(Ordering::SeqCst), 0);
}

// A stage's top-up takes tokens only of idle threads, never more than it needs, and is `wanted`
// only when it found none; a second stage on the same count gets what the first left.
#[test]
fn helpers_top_up_only_from_idle_threads() {
    let idle = XIdle::new(4);
    let _busy = idle.busy();
    let first = XHelpers::new(&idle);
    assert_eq!(first.top_up(2), 2);
    assert_eq!(idle.idle(), 1);
    assert_eq!(
        first.top_up(2),
        2,
        "a stage that holds its need takes no more"
    );
    assert_eq!(first.top_up(8), 3, "at most the idle threads");
    assert_eq!(idle.idle(), 0);
    assert!(!first.wanted());
    let second = XHelpers::new(&idle);
    assert_eq!(second.top_up(3), 0);
    assert!(second.wanted(), "no idle thread: the stage is wanted");
    assert!(second.splittable(), "its scan takes the split hook");
    let third = XHelpers::new(&idle);
    assert_eq!(third.top_up(0), 0);
    assert!(
        third.wanted() && !third.splittable(),
        "a scan of one strip: the reference without the hook"
    );
    drop(third);
    assert!(!second.split(), "no idle thread: no split");
    drop(first);
    assert_eq!(idle.idle(), 3, "the tokens no job took up went back");
    assert_eq!(second.top_up(1), 1);
    assert_eq!(idle.idle(), 2);
    drop(second);
    assert_eq!(idle.idle(), 3);
}

// `keep` gives the tokens past the jobs back at once; `take_up` in a job on another thread
// counts that thread helping before its token goes back (the idle count never rises in
// between), and a job past the tokens kept is counted helping only.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn helpers_keep_and_take_up_hand_over_each_token_once() {
    let idle = XIdle::new(4);
    let _busy = idle.busy();
    let helpers = XHelpers::new(&idle);
    assert_eq!(helpers.top_up(3), 3);
    assert_eq!(helpers.keep(5), 3, "keep never adds tokens");
    assert_eq!(helpers.keep(1), 1);
    assert_eq!(idle.idle(), 2, "the extras went back at once");
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let _job = helpers.take_up();
            assert_eq!(idle.idle(), 2, "the job's thread counted, its token back");
            let _again = helpers.take_up();
            assert_eq!(idle.idle(), 2, "nested on a counted thread: counted once");
        });
    });
    assert_eq!(idle.idle(), 3);
    assert_eq!(helpers.keep(1), 0, "the token was taken up");
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let _job = helpers.take_up();
            assert_eq!(idle.idle(), 2, "no token left: counted helping only");
        });
    });
    assert_eq!(idle.idle(), 3);
    // taken up on the stage's own thread (already counted busy): only the token goes back
    assert_eq!(helpers.top_up(1), 1);
    assert_eq!(idle.idle(), 2);
    let up = helpers.take_up();
    assert_eq!(idle.idle(), 3);
    drop(up);
    drop(helpers);
    assert_eq!(idle.idle(), 3);
}

// A split takes a token only while a thread is idle; the tests' held helpers take none at the
// top-up (so the stage is wanted) and run with the tokens a split pushed or forced.
#[test]
fn helpers_split_and_held_take_tokens_only_when_given() {
    let idle = XIdle::new(2);
    let _busy = idle.busy();
    let helpers = XHelpers::new(&idle);
    let other = idle.try_take().expect("an idle thread");
    assert!(!helpers.split(), "every thread counted or promised");
    drop(other);
    assert!(helpers.split());
    assert_eq!(idle.idle(), 0);
    assert!(!helpers.split(), "the split's token is out");
    assert_eq!(helpers.keep(4), 1);
    drop(helpers);
    assert_eq!(idle.idle(), 1);
    let held = XHelpers::held(&idle);
    assert_eq!(held.top_up(1), 0, "held: the top-up takes nothing");
    assert!(held.wanted());
    assert_eq!(idle.idle(), 1);
    held.force();
    held.force();
    assert_eq!(
        idle.idle(),
        0,
        "a forced token is out even past the idle threads"
    );
    assert_eq!(
        held.top_up(1),
        2,
        "held: the top-up keeps what it was given"
    );
    assert_eq!(held.keep(1), 1);
    drop(held);
    assert_eq!(idle.idle(), 1);
}

// Stage D2c: a claimant that offers itself is not idle, and its offer goes back when it stops
// offering. A stage takes offers before tokens, at its start, at a split and late, one job each:
// `keep` gives back the tokens first, and the job of an offer counts its thread helping only.
// Catches a claimant that another subject's chunk could take as an idle thread (stage D2b counted
// it idle while it waited), a token taken while a claimant stands, and an offer counted twice.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_stage_takes_offers_before_tokens() {
    let idle = XIdle::new(4);
    let _busy = idle.busy();
    let offers = XOffers::new();
    let _claim = XOffersHeld::hold(offers.clone());
    let helpers = XHelpers::new(&idle);
    let now = || (offers.standing(), idle.idle());
    {
        let _claimant = offers.offer();
        assert_eq!(now(), (1, 3), "an offer stands, and no thread more is idle");
    }
    assert_eq!(now(), (0, 3), "taken back");
    let first = offers.offer();
    assert_eq!(helpers.top_up(2), 2);
    assert_eq!(now(), (0, 2), "the offer, then a token");
    drop(first);
    assert_eq!(now(), (0, 2), "an offer taken up is not taken back");
    let _second = offers.offer();
    assert!(helpers.split());
    assert_eq!(now(), (0, 2), "a split takes the offer");
    let _third = offers.offer();
    assert!(helpers.late());
    assert_eq!(now(), (0, 2), "a late helper takes the offer");
    assert!(helpers.late());
    assert_eq!(now(), (0, 1), "then a token");
    assert_eq!(helpers.joined(), 2);
    assert_eq!(
        helpers.keep(4),
        4,
        "three offers and two tokens for four jobs"
    );
    assert_eq!(now(), (0, 2), "a token went back");
    assert_eq!(helpers.keep(3), 3);
    assert_eq!(now(), (0, 3), "and the other");
    #[cfg(not(target_arch = "wasm32"))]
    std::thread::scope(|scope| {
        scope.spawn(|| {
            let _job = helpers.take_up();
            assert_eq!(idle.idle(), 2, "the job of an offer counts its thread");
        });
    });
    assert_eq!(idle.idle(), 3);
}

// Stage D2c: a chunk's offers are open from its claim and close for good on each path: a scan with
// nothing to share (`top_up(0)`), a chunk no stage wants (`close_unless_wanted`, which keeps a
// wanted one open), the helpers' drop, and the claim's end when no helpers took them over, also by
// a panic, which takes the offers back too. Catches a chunk left open, at which claimants would
// offer themselves for ever, and one that takes over the offers of the chunk around it.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_chunks_offers_close_on_every_path() {
    let idle = XIdle::new(1);
    let _busy = idle.busy();
    let claimed = |search: &dyn Fn(&XOffers)| {
        let offers = XOffers::new();
        assert!(offers.is_open(), "open from the claim");
        let claim = XOffersHeld::hold(offers.clone());
        search(&offers);
        drop(claim);
        assert!(!offers.is_open(), "closed at the claim's end");
        assert_eq!(offers.standing(), 0);
    };
    claimed(&|_| {});
    claimed(&|offers| {
        drop(XHelpers::new(&idle));
        assert!(!offers.is_open(), "the helpers' drop");
    });
    claimed(&|offers| {
        let helpers = XHelpers::new(&idle);
        assert_eq!(helpers.top_up(1), 0);
        helpers.close_unless_wanted();
        assert!(offers.is_open(), "wanted: a split may take an offer");
        let _claimant = offers.offer();
        assert_eq!(helpers.top_up(0), 0, "a scan of one strip takes no offer");
        assert!(!offers.is_open());
    });
    claimed(&|offers| {
        let helpers = XHelpers::new(&idle);
        helpers.close_unless_wanted();
        assert!(!offers.is_open(), "no stage wants the chunk");
    });
    claimed(&|outer| {
        claimed(&|_| {});
        let helpers = XHelpers::new(&idle);
        assert!(outer.is_open(), "the inner claim closed its own offers");
        drop(XHelpers::new(&idle));
        assert!(outer.is_open(), "the first helpers took them over");
        drop(helpers);
        assert!(!outer.is_open());
    });
    for helped in [false, true] {
        let offers = XOffers::new();
        let unwound = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let _claimant = offers.offer();
            let _claim = XOffersHeld::hold(offers.clone());
            let _helpers = helped.then(|| XHelpers::new(&idle));
            panic!("a search fails");
        }));
        assert!(unwound.is_err());
        assert_eq!((offers.is_open(), offers.standing()), (false, 0));
        assert!(XHelpers::new(&idle).offers.is_none(), "none left behind");
    }
}

// Stage D2b: a paused thread (`XIdle::pause`) is idle, a job it runs meanwhile counts it once, and
// its guards are back at their depth afterwards, also after a panic. Catches a subject's thread
// that is counted twice, or no more, after it waited.
#[test]
fn a_pause_sets_the_guards_of_a_thread_aside() {
    let idle = XIdle::new(3);
    let now = || (idle.idle(), idle.depth_here());
    drop(idle.pause());
    assert_eq!(now(), (3, 0), "not counted: nothing to set aside");
    let _item = idle.busy();
    let _chunk = idle.busy();
    assert_eq!(now(), (2, 2));
    {
        let _pause = idle.pause();
        assert_eq!(now(), (3, 0));
        {
            let _job = idle.helping();
            assert_eq!(now(), (2, 1));
        }
        assert_eq!(now(), (3, 0));
    }
    assert_eq!(now(), (2, 2));
    let unwound = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _pause = idle.pause();
        let _job = idle.helping();
        panic!("a job fails");
    }));
    assert!(unwound.is_err());
    assert_eq!(now(), (2, 2));
}

// No NCBI counterpart (scheduling only): a token on its way to a helper job goes back once,
// whatever becomes of the job: never run, refused by a thread that is counted already, run (the
// thread counted helping meanwhile, no token out), or unwound; and none is made with no thread
// idle. Catches a token lost (the count then never reaches 0) or given back twice (it underflows).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_promised_token_goes_back_once() {
    let idle = std::sync::Arc::new(XIdle::new(2));
    let promise = || XPromise::try_take(&idle).expect("an idle thread");
    let now = || (idle.idle(), idle.tokens_out(), idle.depth_here());
    let (one, two) = (promise(), promise());
    assert_eq!(now(), (0, 2, 0));
    assert!(XPromise::try_take(&idle).is_none());
    drop((one, two));
    assert_eq!(now(), (2, 0, 0), "never run");
    {
        let _busy = idle.busy();
        promise().run(|| panic!("run on a thread counted already"));
        assert_eq!(now(), (1, 0, 1), "refused");
    }
    let mut inside = None;
    promise().run(|| inside = Some(now()));
    assert_eq!(inside, Some((1, 0, 1)), "taken up");
    assert_eq!(now(), (2, 0, 0), "run");
    let unwound = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        promise().run(|| panic!("a job fails"));
    }));
    assert!(unwound.is_err());
    assert_eq!(now(), (2, 0, 0), "unwound");
}

// A chunk whose thread has more sequences of its block to search (`XItemsLeft`) takes no idle thread
// at its start nor at a split until its scan has a segment behind it (`wait_over`); the block's last
// sequence, and a chunk that a claimant took (it has offers), do not wait. Catches a stage for every
// short sequence at the end of a database pass, and a thread left waiting for its whole block.
#[test]
fn a_chunk_waits_while_its_thread_has_more_sequences() {
    let idle = XIdle::new(3);
    let _busy = idle.busy();
    {
        let left = XItemsLeft::here();
        left.set(true);
        let helpers = XHelpers::new(&idle);
        assert_eq!(helpers.top_up(2), 0, "idle threads wait");
        assert!(helpers.wanted() && helpers.splittable());
        assert!(!helpers.split());
        assert_eq!(idle.idle(), 2);
        helpers.wait_over();
        assert!(helpers.split());
        assert_eq!(helpers.top_up(2), 2);
        drop(helpers);
        left.set(false);
        assert_eq!(XHelpers::new(&idle).top_up(2), 2, "the last sequence");
        left.set(true);
    }
    assert_eq!(XHelpers::new(&idle).top_up(2), 2, "after the block");
}
