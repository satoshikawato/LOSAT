use super::{for_each_subject, on_this_thread};
use crate::utils::thread_wait_tests::Signal;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

fn pool(threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("a test pool")
}

// A few slow subjects first (a genome's chromosomes), then many fast ones.
fn work(i: usize) -> u64 {
    let rounds = if i < 4 {
        2_000_000
    } else {
        200 + (i * 7919) % 500
    };
    (0..rounds as u64).fold(i as u64, |acc, x| acc.wrapping_mul(31).wrapping_add(x))
}

#[test]
fn searches_every_subject_once_with_one_state_per_thread() {
    for (threads, n) in [(1, 10), (4, 0), (4, 1), (4, 3), (4, 500), (8, 1000), (3, 7)] {
        let inits = AtomicUsize::new(0);
        let seen = Mutex::new(vec![0usize; n]);
        let threads_used = Mutex::new(std::collections::BTreeSet::new());
        pool(threads).install(|| {
            for_each_subject(
                n,
                &|| {
                    inits.fetch_add(1, Ordering::Relaxed);
                    Vec::<usize>::new()
                },
                &|mine: &mut Vec<usize>, i| {
                    std::hint::black_box(work(i));
                    mine.push(i);
                    seen.lock().unwrap()[i] += 1;
                    threads_used
                        .lock()
                        .unwrap()
                        .insert(rayon::current_thread_index());
                },
                None,
            );
        });
        let seen = seen.into_inner().unwrap();
        assert!(
            seen.iter().all(|&c| c == 1),
            "threads {threads}, n {n}: {seen:?}"
        );
        let inits = inits.into_inner();
        assert!(
            inits <= threads.min(n),
            "threads {threads}, n {n}: {inits} states"
        );
        assert_eq!(inits, threads_used.into_inner().unwrap().len());
    }
}

#[test]
fn the_first_subjects_are_searched_at_once_on_different_threads() {
    // Each of the first four subjects waits until all four have started (`Signal`): only threads
    // that take the next subject when they are free get there (one thread searching the four in
    // order would wait for ever; the wait gives up after a minute and the test fails).
    let threads = 4;
    let started = Signal::<usize>::default();
    let owner = Mutex::new(vec![None; 64]);
    pool(threads).install(|| {
        for_each_subject(
            64,
            &|| (),
            &|_: &mut (), i| {
                if i < threads {
                    started.update(|started| *started += 1);
                    started.wait_until(|&started| started >= threads);
                    let count = started.read(|&started| started);
                    assert!(count >= threads, "{count} of the first subjects started");
                }
                owner.lock().unwrap()[i] = rayon::current_thread_index();
            },
            None,
        );
    });
    let owner = owner.into_inner().unwrap();
    let first: std::collections::BTreeSet<_> = owner[..threads].iter().collect();
    assert_eq!(first.len(), threads, "the first subjects ran on {owner:?}");
}

// A panic in a search reaches the caller, and once the panicking loop has set the stop
// (`StopOnPanic`, as it unwinds) no thread takes another subject. The first `threads - 1`
// subjects each hold the thread that took them until they are released, so the one thread left
// takes subject `threads - 1`, which queues the release on that thread's own deque
// (`rayon::spawn` on a thread of the pool) and panics. No other thread of the pool is free to
// take the release, and a thread takes a job only between jobs (its broadcast job waits for
// nothing on the pool), so the release runs after the panicking loop has unwound and set the
// stop; the release orders the stop before each held thread's next look at it, and those threads
// take nothing more: exactly the first `threads` subjects are searched, however the threads are
// scheduled. A loop that does not stop takes all `N`. The wait for the release (`Signal`) gives
// up only after a minute (a loop that does not hand the first subjects to different threads would
// wait for ever), and the test then fails.
#[test]
fn a_panic_reaches_the_caller_and_stops_the_other_threads() {
    const N: usize = 1000;
    for threads in [2, 4, 8] {
        let release = Arc::new(Signal::<bool>::default());
        let searched = Mutex::new(Vec::new());
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            pool(threads).install(|| {
                for_each_subject(
                    N,
                    &|| (),
                    &|_: &mut (), i| {
                        searched.lock().unwrap().push(i);
                        if i + 1 < threads {
                            release.wait_until(|&open| open);
                        } else if i + 1 == threads {
                            let release = Arc::clone(&release);
                            rayon::spawn(move || release.update(|open| *open = true));
                            panic!("subject {i}");
                        }
                    },
                    None,
                );
            })
        }));
        assert!(
            !release.gave_up(),
            "threads {threads}: the held subjects were not released"
        );
        let panic = result.expect_err("the panic reaches the caller");
        assert_eq!(
            panic.downcast_ref::<String>(),
            Some(&format!("subject {}", threads - 1)),
            "threads {threads}"
        );
        let mut searched = searched.into_inner().unwrap();
        searched.sort_unstable();
        assert_eq!(
            searched,
            (0..threads).collect::<Vec<_>>(),
            "threads {threads}"
        );
    }
}

#[test]
fn outside_a_pool_the_subjects_run_in_order_on_this_thread() {
    let order = Mutex::new(Vec::new());
    for_each_subject(
        5,
        &|| (),
        &|_: &mut (), i| order.lock().unwrap().push(i),
        None,
    );
    assert_eq!(order.into_inner().unwrap(), vec![0, 1, 2, 3, 4]);
}

// A batch of one subject may be searched on a thread of the pool (the batch pipe): the loop of one
// worker calls no other thread of the pool, and takes the subjects in their order with one state.
#[test]
fn one_worker_on_a_thread_of_a_pool_searches_in_order_with_one_state() {
    for n in [0, 1, 5] {
        let inits = AtomicUsize::new(0);
        let order = Mutex::new(Vec::new());
        let caller = pool(4).install(|| {
            on_this_thread(
                n,
                &|| {
                    inits.fetch_add(1, Ordering::Relaxed);
                    0usize
                },
                &|searched: &mut usize, i| {
                    order
                        .lock()
                        .unwrap()
                        .push((i, *searched, rayon::current_thread_index()));
                    *searched += 1;
                },
            );
            rayon::current_thread_index()
        });
        assert!(caller.is_some());
        let want: Vec<_> = (0..n).map(|i| (i, i, caller)).collect();
        assert_eq!(order.into_inner().unwrap(), want, "n {n}");
        assert_eq!(inits.into_inner(), n.min(1), "n {n}");
    }
}
