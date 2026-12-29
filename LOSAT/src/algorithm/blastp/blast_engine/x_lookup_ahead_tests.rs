use super::*;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use crate::algorithm::blastp::args::{BlastpApp, BlastpArgs};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use crate::algorithm::blastp::x_query_blocks::XBlockSubjects;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::x_assert_same_flat_tables_as;
use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::XFlatCompressedLookup;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use crate::algorithm::tblastx::lookup::x_pair_lut::x_assert_same_contexts_as;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use crate::algorithm::tblastx::lookup::{x_assert_same_table_as, x_same_table};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use crate::utils::thread_wait_tests::Signal;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use std::path::PathBuf;

// No NCBI counterpart: a check of the unit tests; it changes no value NCBI computes.
/// The first difference between two query frame sets (every field), or `None`.
fn x_frames_difference(got: &[Vec<QueryFrame>], want: &[Vec<QueryFrame>]) -> Option<String> {
    if got.len() != want.len() {
        return Some(format!(
            "{} queries' frames built ahead, {} inline",
            got.len(),
            want.len()
        ));
    }
    for (query, (got, want)) in got.iter().zip(want).enumerate() {
        let same = got.len() == want.len()
            && got.iter().zip(want).all(|(a, b)| {
                a.frame == b.frame
                    && a.aa_seq == b.aa_seq
                    && a.aa_seq_nomask == b.aa_seq_nomask
                    && a.aa_len == b.aa_len
                    && a.orig_len == b.orig_len
                    && a.seg_masks == b.seg_masks
            });
        if !same {
            return Some(format!("the frames of query {query} differ"));
        }
    }
    None
}

// No NCBI counterpart: a check of the unit tests; it changes no value NCBI computes.
/// Whether two flat tables are equal, field for field and slot for slot
/// (`x_assert_same_flat_tables_as` names the first difference).
fn x_same_flat_tables(a: &XFlatCompressedLookup, b: &XFlatCompressedLookup) -> bool {
    a.word_length == b.word_length
        && a.compressed_alphabet_size == b.compressed_alphabet_size
        && a.reciprocal_alphabet_size == b.reciprocal_alphabet_size
        && a.longest_chain == b.longest_chain
        && a.pv_array_bts == b.pv_array_bts
        && a.scaled_compress_table_u8 == b.scaled_compress_table_u8
        && a.pv == b.pv
        && a.starts == b.starts
        && a.hits == b.hits
}

// No NCBI counterpart: a check of the unit tests; it changes no value NCBI computes.
/// Whether two context sets are equal, every field, the Karlin blocks bit for bit
/// (`x_assert_same_contexts_as` names the first difference).
fn x_same_contexts(a: &[QueryContext], b: &[QueryContext]) -> bool {
    let bits = |context: &QueryContext| {
        let p = &context.karlin_params;
        [
            p.lambda.to_bits(),
            p.k.to_bits(),
            p.h.to_bits(),
            p.alpha.to_bits(),
            p.beta.to_bits(),
        ]
    };
    a.len() == b.len()
        && a.iter().zip(b).all(|(a, b)| {
            a.q_idx == b.q_idx
                && a.frame == b.frame
                && a.aa_seq == b.aa_seq
                && a.aa_seq_nomask == b.aa_seq_nomask
                && a.aa_len == b.aa_len
                && a.orig_len == b.orig_len
                && a.frame_base == b.frame_base
                && a.is_valid == b.is_valid
                && bits(a) == bits(b)
        })
}

// Nested parallel work (two levels of `par_iter`) of block `block`, as a block's search and a
// build run it on the pool.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn nested_work(block: usize) -> u64 {
    use rayon::prelude::*;
    (0..48u64)
        .into_par_iter()
        .map(|x| {
            (0..x + block as u64)
                .into_par_iter()
                .map(|y| std::hint::black_box(y * y))
                .sum::<u64>()
        })
        .sum()
}

/// How `fake_loop` builds a block's "table": inline, ahead in one task (`x_run_with_build_ahead`,
/// exact blastp's), or ahead in two phases (`x_run_with_two_phase_ahead`, blastp-fast's) with the
/// block's table given back after the block's nested work (Phase 1 may end before or after), before
/// Phase 1 starts (the table comes first and starts it), or once Phase 1 has ended.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[derive(Clone, Copy, Debug, PartialEq)]
enum XFakeAhead {
    Inline,
    Whole,
    TwoPhase,
    TwoPhaseTableFirst,
    TwoPhasePass1First,
}

/// Marks a step in the signal (the second field) when dropped (also on a panic), which wakes its
/// waiters. The tests' waits (`Signal::wait_until`) block their thread without taking a task of the
/// pool.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct XEndedOnDrop<'a, T>(&'a Signal<T>, fn(&mut T));

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl<T> Drop for XEndedOnDrop<'_, T> {
    fn drop(&mut self) {
        self.0.update(self.1);
    }
}

/// A block loop with fake blocks, as `search_after_formatter` drives the blocks: block b's "table"
/// is `build(b)` (an `Err` for a failing or refused build; it may panic), made by its search
/// inline, or ahead, during block b - 1, as `ahead` says (in two phases: `build(b)` in Phase 1,
/// nested work in Phase 2); the search then starts the next block's build, runs nested parallel
/// work (its "scan"), gives a flat table back to Phase 2 of a build in two phases, fails where
/// `fails` says, and writes its row to `rows`. Returns the loop's outcome (the first error ends
/// it); a panic leaves the loop.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn fake_loop(
    threads: usize,
    blocks: usize,
    ahead: XFakeAhead,
    build: &(dyn Fn(usize) -> Result<u64, String> + Sync),
    fails: Option<usize>,
    rows: &Mutex<Vec<String>>,
) -> Result<(), String> {
    crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
        let mut next: Option<XBuilt<u64>> = None;
        let largest_hits = Cell::new(0);
        for block in 0..blocks {
            let prebuilt = x_take_built(next.take());
            let took = prebuilt.is_some();
            let phase1_ended = Signal::<bool>::default();
            // `spawn`: the build's start, and for a build in two phases the hand-back of the
            // block's flat table (`start_phase2`).
            type Give<'g> = &'g dyn Fn(XFlatCompressedLookup);
            let search = |spawn: Option<(&dyn Fn(), Option<Give<'_>>)>| -> Result<(), String> {
                let value = match prebuilt {
                    Some(value) => value,
                    None => build(block)?,
                };
                let (start, give) = spawn.unzip();
                let give = give.flatten();
                let give_back = || {
                    if let Some(give) = give {
                        give(table(vec![0; 4]));
                    }
                };
                if ahead == XFakeAhead::TwoPhaseTableFirst {
                    give_back();
                }
                if let Some(start) = start {
                    start();
                }
                if ahead == XFakeAhead::TwoPhasePass1First && give.is_some() {
                    // (a minute at most: then this run panics and differs from the others)
                    phase1_ended.wait_until(|&ended| ended);
                    assert!(
                        !phase1_ended.gave_up(),
                        "block {block}: Phase 1 did not end within a minute"
                    );
                }
                let work = nested_work(block);
                if ahead != XFakeAhead::TwoPhaseTableFirst {
                    give_back();
                }
                if fails == Some(block) {
                    return Err(format!("block {block} failed"));
                }
                rows.lock()
                    .unwrap()
                    .push(format!("block {block} table {value} work {work}"));
                Ok(())
            };
            let outcome = match ahead {
                _ if block + 1 == blocks => search(None),
                XFakeAhead::Inline => search(None),
                XFakeAhead::Whole => {
                    let (outcome, built) = x_run_with_build_ahead(
                        move || {
                            nested_work(block + 1);
                            build(block + 1).ok()
                        },
                        |spawn| search(Some((spawn, None))),
                    );
                    next = built;
                    outcome
                }
                XFakeAhead::TwoPhase
                | XFakeAhead::TwoPhaseTableFirst
                | XFakeAhead::TwoPhasePass1First => {
                    let phase1_ended = &phase1_ended;
                    let (outcome, built) = x_run_with_two_phase_ahead(
                        pool,
                        &largest_hits,
                        |_: &u64| 0,
                        move || {
                            let _ended = XEndedOnDrop(phase1_ended, |ended| *ended = true);
                            nested_work(block + 1);
                            build(block + 1).ok()
                        },
                        |value| {
                            nested_work(block + 2);
                            Some(value)
                        },
                        |start, give| Ok(search(Some((start, Some(give))))),
                    );
                    next = built;
                    outcome.expect("the fake search's own outcome")
                }
            };
            assert!(!took || block > 0, "the first block is never built ahead");
            if let Err(error) = outcome {
                return Ok(Err(error));
            }
        }
        Ok(Ok(()))
    })
    .expect("pool")
}

/// The loop of `fake_loop` without and with the builds ahead (in one task and in two phases): the
/// rows written, the outcome, and a panic's message (`None` without one); all runs must agree.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn same_loops(
    threads: usize,
    blocks: usize,
    build: &(dyn Fn(usize) -> Result<u64, String> + Sync),
    fails: Option<usize>,
) -> (Vec<String>, Result<(), String>, Option<String>) {
    let run = |ahead: XFakeAhead| {
        let rows = Mutex::new(Vec::new());
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            fake_loop(threads, blocks, ahead, build, fails, &rows)
        }));
        let rows = rows.into_inner().unwrap();
        match outcome {
            Ok(outcome) => (rows, outcome, None),
            Err(payload) => {
                let message = payload
                    .downcast_ref::<String>()
                    .cloned()
                    .or_else(|| payload.downcast_ref::<&str>().map(|text| text.to_string()))
                    .unwrap_or_default();
                (rows, Ok(()), Some(message))
            }
        }
    };
    let off = run(XFakeAhead::Inline);
    for ahead in [
        XFakeAhead::Whole,
        XFakeAhead::TwoPhase,
        XFakeAhead::TwoPhaseTableFirst,
        XFakeAhead::TwoPhasePass1First,
    ] {
        let on = run(ahead);
        assert_eq!(
            on, off,
            "threads {threads}, {blocks} blocks, fails {fails:?}, {ahead:?}"
        );
    }
    off
}

// Every block after the first takes the values built ahead during the block before it; the rows
// are those of the loop without the build ahead, at 2, 3 and 7 threads, with one block (nothing
// built ahead), two and six; nested parallel work in the searches and the builds ends.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn blocks_take_the_values_built_ahead_and_write_the_same_rows() {
    let build = |block: usize| -> Result<u64, String> { Ok(10 * block as u64 + 7) };
    for threads in [2, 3, 7] {
        for blocks in [1, 2, 6] {
            let (rows, outcome, panic) = same_loops(threads, blocks, &build, None);
            assert_eq!(rows.len(), blocks);
            assert_eq!(outcome, Ok(()));
            assert_eq!(panic, None);
        }
    }
}

// A build that fails (an error, a refusal) gives no values ahead; its block builds inline and its
// error ends the loop where it ends without the build ahead: after the rows of the blocks before
// it, before its own. The first block's error, and the last block's, too.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_failing_build_ahead_fails_in_its_block_after_the_rows_before_it() {
    for failing in [0, 1, 3, 5] {
        let build = move |block: usize| -> Result<u64, String> {
            if block == failing {
                Err(format!("build {block} refused"))
            } else {
                Ok(block as u64)
            }
        };
        for threads in [2, 7] {
            let (rows, outcome, panic) = same_loops(threads, 6, &build, None);
            assert_eq!(rows.len(), failing);
            assert_eq!(outcome, Err(format!("build {failing} refused")));
            assert_eq!(panic, None);
        }
    }
}

// A build that panics: its panic is kept and resumed where its block's search would start, after
// the rows of the blocks before it, with the same payload as the inline build's panic.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_panic_of_a_build_ahead_surfaces_where_its_block_would_raise_it() {
    for panicking in [1, 4] {
        let build = move |block: usize| -> Result<u64, String> {
            if block == panicking {
                panic!("build {block} panicked");
            }
            Ok(block as u64)
        };
        for threads in [2, 3] {
            let (rows, outcome, panic) = same_loops(threads, 5, &build, None);
            assert_eq!(rows.len(), panicking);
            assert_eq!(outcome, Ok(()));
            assert_eq!(panic, Some(format!("build {panicking} panicked")));
        }
    }
}

// A block whose search fails ends the loop with its error; the values built ahead for the next
// block, an error of that build or its panic are dropped (no panic is resumed).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_failing_block_drops_what_was_built_ahead_for_the_next() {
    let fine = |block: usize| -> Result<u64, String> { Ok(block as u64) };
    let failing = |block: usize| -> Result<u64, String> {
        if block == 3 {
            Err("build 3 refused".to_string())
        } else {
            Ok(block as u64)
        }
    };
    let panicking = |block: usize| -> Result<u64, String> {
        if block == 3 {
            panic!("build 3 panicked");
        }
        Ok(block as u64)
    };
    let builds: [&(dyn Fn(usize) -> Result<u64, String> + Sync); 3] = [&fine, &failing, &panicking];
    for build in builds {
        for threads in [2, 7] {
            let (rows, outcome, panic) = same_loops(threads, 5, build, Some(2));
            assert_eq!(rows.len(), 2);
            assert_eq!(outcome, Err("block 2 failed".to_string()));
            assert_eq!(panic, None);
        }
    }
}

// `x_run_with_build_ahead` spawns the build once, on the first call of `spawn` only, and gives no
// outcome when `spawn` is not called.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn the_build_ahead_is_spawned_once_when_asked() {
    use std::sync::atomic::AtomicUsize;
    crate::utils::threading::with_search_pool(3, "blastp", |_pool| {
        let builds = AtomicUsize::new(0);
        let (result, built) = x_run_with_build_ahead(
            || Some(builds.fetch_add(1, Ordering::Relaxed)),
            |spawn| {
                spawn();
                spawn();
                5
            },
        );
        assert_eq!(result, 5);
        assert!(matches!(built, Some(XBuilt::Values(0))));
        assert_eq!(builds.load(Ordering::Relaxed), 1);
        let (_, built) = x_run_with_build_ahead(|| Some(1u8), |_spawn| ());
        assert!(built.is_none());
        let (_, built) = x_run_with_build_ahead(|| None::<u8>, |spawn| spawn());
        assert!(matches!(built, Some(XBuilt::Dropped)));
        Ok(())
    })
    .expect("pool");
}

// Item 3a: `x_run_with_two_phase_ahead` (blastp-fast's build ahead) runs Phase 1 and Phase 2 once
// each, Phase 2 with Phase 1's values, whatever the order of Phase 1's end and the block's table
// coming back (`start_phase2`): Phase 1 ended first, the table while Phase 1 runs, the table first
// (it starts Phase 1), or no table (Phase 2 then runs once the scope has ended); a second call of
// either start starts nothing. Where the table comes back before Phase 1 ends and the next table's
// hits pass the room of the table given back while their own room (1.25 times them, 4 bytes each)
// stays below `X_MAPPED_BYTES` (`needs_main_hits_grow`: 1,000 hits, and the most below the bound),
// Phase 2 runs on the calling thread once `run` has returned; where they fit (no hits) or their
// room reaches `X_MAPPED_BYTES` (one hit more than the most below it), it runs in Phase 1's task
// while `run` goes on. No values where Phase 1 or Phase 2 gives none; a panic of either phase is
// kept; no outcome where Phase 1 is not started, or where `run` fails before the table comes.
// The test's threads wait on one `Signal` for each order, which gives up only after a minute and
// then ends every wait of the order, and the test fails.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn the_two_phase_build_ahead_runs_each_phase_once_and_keeps_its_outcome() {
    use std::sync::atomic::{AtomicBool, AtomicUsize};
    #[derive(Clone, Copy, Debug, PartialEq)]
    enum Order {
        Pass1First,
        TableWhilePass1,
        TableFirst,
        NoTable,
    }
    /// Phase 1 started and ended, the table given back while it runs, Phase 2 run.
    #[derive(Default)]
    struct Steps {
        started: bool,
        ended: bool,
        given: bool,
        second_ran: bool,
    }
    fn hits_of(next_hits: &usize) -> usize {
        *next_hits
    }
    fn no_hits(_: &u8) -> usize {
        0
    }
    crate::utils::threading::with_search_pool(3, "blastp", |pool| {
        let caller = std::thread::current().id();
        let largest_hits = Cell::new(0);
        // The most hits whose room (`x_ensure_hits_room`: 1.25 times them, 4 bytes each) stays
        // below `X_MAPPED_BYTES`.
        let room_bytes = |hits: usize| (hits + hits / 4) * std::mem::size_of::<i32>();
        let mut most_below = X_MAPPED_BYTES / 5;
        while room_bytes(most_below + 1) < X_MAPPED_BYTES {
            most_below += 1;
        }
        assert!(room_bytes(most_below) < X_MAPPED_BYTES);
        // Whether Phase 2 waits for `run` (on the calling thread, to grow the hits there): no hits
        // fit the table given back (4 hits); the others pass it, the last with a room of
        // `X_MAPPED_BYTES`.
        for (next_hits, waits) in [
            (0usize, false),
            (1000, true),
            (most_below, true),
            (most_below + 1, false),
        ] {
            for order in [
                Order::Pass1First,
                Order::TableWhilePass1,
                Order::TableFirst,
                Order::NoTable,
            ] {
                let what = format!("{order:?}, next hits {next_hits}");
                let (firsts, seconds) = (AtomicUsize::new(0), AtomicUsize::new(0));
                let steps = Signal::<Steps>::default();
                let returned = AtomicBool::new(false);
                let phase1_on = Mutex::new(None);
                let phase2_on = Mutex::new(None);
                let (result, built) = x_run_with_two_phase_ahead(
                    pool,
                    &largest_hits,
                    hits_of,
                    || {
                        let _ended = XEndedOnDrop(&steps, |steps| steps.ended = true);
                        *phase1_on.lock().unwrap() = Some(std::thread::current().id());
                        steps.update(|steps| steps.started = true);
                        if order == Order::TableWhilePass1 {
                            steps.wait_until(|steps| steps.given);
                        }
                        firsts.fetch_add(1, Ordering::Relaxed);
                        Some(next_hits)
                    },
                    |next| {
                        *phase2_on.lock().unwrap() = Some((
                            std::thread::current().id(),
                            returned.load(Ordering::Acquire),
                        ));
                        let value = next + 7 + 10 * seconds.fetch_add(1, Ordering::Relaxed);
                        steps.update(|steps| steps.second_ran = true);
                        Some(value)
                    },
                    |start_phase1, start_phase2| {
                        match order {
                            Order::Pass1First => {
                                start_phase1();
                                start_phase1();
                                steps.wait_until(|steps| steps.ended);
                                nested_work(3);
                                start_phase2(table(vec![0; 4]));
                                start_phase2(table(vec![0; 4]));
                            }
                            Order::TableWhilePass1 => {
                                start_phase1();
                                steps.wait_until(|steps| steps.started);
                                start_phase2(table(vec![0; 4]));
                                steps.update(|steps| steps.given = true);
                                steps.wait_until(|steps| steps.ended);
                            }
                            Order::TableFirst => {
                                start_phase2(table(vec![0; 4]));
                                start_phase1();
                                steps.wait_until(|steps| steps.ended);
                            }
                            Order::NoTable => {
                                start_phase1();
                                start_phase1();
                                steps.wait_until(|steps| steps.ended);
                            }
                        }
                        assert!(
                            !steps.gave_up(),
                            "{what}: a wait of the test lasted a minute"
                        );
                        // Where Phase 2 does not wait, it runs in Phase 1's task during the block.
                        let during = matches!(order, Order::TableWhilePass1 | Order::TableFirst);
                        if !waits && during {
                            steps.wait_until(|steps| steps.second_ran);
                            assert!(
                                steps.read(|steps| steps.second_ran),
                                "{what}: Phase 2 waited for the block"
                            );
                        }
                        returned.store(true, Ordering::Release);
                        Ok(5)
                    },
                );
                assert_eq!(result.expect("run's own result"), 5, "{what}");
                match built {
                    Some(XBuilt::Values(value)) => assert_eq!(value, next_hits + 7, "{what}"),
                    _ => panic!("{what}: no values"),
                }
                assert_eq!(firsts.load(Ordering::Relaxed), 1, "{what}: Phase 1 runs");
                assert_eq!(seconds.load(Ordering::Relaxed), 1, "{what}: Phase 2 runs");
                let phase1_on = phase1_on.into_inner().unwrap().expect("Phase 1's thread");
                let (phase2_thread, after_run) = phase2_on.into_inner().unwrap().expect("Phase 2");
                assert_ne!(
                    phase1_on, caller,
                    "{what}: Phase 1 ran on the block's thread"
                );
                match order {
                    // The scope's end runs what is left: on the calling thread, after `run`.
                    Order::NoTable => {
                        assert!(after_run, "{what}");
                        assert_eq!(phase2_thread, caller, "{what}");
                    }
                    Order::TableWhilePass1 | Order::TableFirst if waits => {
                        assert!(after_run, "{what}: Phase 2 did not wait for the block");
                        assert_eq!(
                            phase2_thread, caller,
                            "{what}: Phase 2 not on the block's thread"
                        );
                    }
                    Order::TableWhilePass1 | Order::TableFirst => {
                        assert!(!after_run, "{what}: Phase 2 waited for the block");
                        assert_eq!(phase2_thread, phase1_on, "{what}: not in Phase 1's task");
                    }
                    Order::Pass1First => {}
                }
            }
        }
        let both = |start_phase1: &dyn Fn(), start_phase2: &dyn Fn(XFlatCompressedLookup)| {
            start_phase1();
            start_phase2(table(vec![0; 4]));
            Ok(())
        };
        let (_, built) =
            x_run_with_two_phase_ahead(pool, &largest_hits, no_hits, || None, Some, both);
        assert!(matches!(built, Some(XBuilt::Dropped)), "Phase 1 gives none");
        let (_, built) = x_run_with_two_phase_ahead(
            pool,
            &largest_hits,
            no_hits,
            || Some(1),
            |_| None::<u8>,
            both,
        );
        assert!(matches!(built, Some(XBuilt::Dropped)), "Phase 2 gives none");
        let seconds = AtomicUsize::new(0);
        let (_, built) = x_run_with_two_phase_ahead(
            pool,
            &largest_hits,
            no_hits,
            || Some(1),
            |value| {
                seconds.fetch_add(1, Ordering::Relaxed);
                Some(value)
            },
            |_, _| Ok(()),
        );
        assert!(built.is_none(), "Phase 1 not started");
        let (result, built) = x_run_with_two_phase_ahead(
            pool,
            &largest_hits,
            no_hits,
            || Some(1),
            |value| {
                seconds.fetch_add(1, Ordering::Relaxed);
                Some(value)
            },
            |start_phase1, _| -> anyhow::Result<()> {
                start_phase1();
                anyhow::bail!("block failed")
            },
        );
        assert!(result.is_err());
        assert!(
            built.is_none(),
            "a failed block before its table: nothing built"
        );
        assert_eq!(
            seconds.load(Ordering::Relaxed),
            0,
            "Phase 2 ran without the table"
        );
        let panics = |built: Option<XBuilt<u8>>, what: &str| match built {
            Some(XBuilt::Panicked(payload)) => {
                assert_eq!(payload.downcast_ref::<&str>(), Some(&what));
            }
            _ => panic!("{what}: no panic kept"),
        };
        for table_first in [false, true] {
            let in_order =
                |start_phase1: &dyn Fn(), start_phase2: &dyn Fn(XFlatCompressedLookup)| {
                    if table_first {
                        start_phase2(table(vec![0; 4]));
                    }
                    start_phase1();
                    nested_work(2);
                    start_phase2(table(vec![0; 4]));
                    Ok(())
                };
            let (_, built) = x_run_with_two_phase_ahead(
                pool,
                &largest_hits,
                no_hits,
                || -> Option<u8> { panic!("Phase 1 panicked") },
                Some,
                in_order,
            );
            panics(built, "Phase 1 panicked");
            let (_, built) = x_run_with_two_phase_ahead(
                pool,
                &largest_hits,
                no_hits,
                || Some(1u8),
                |_| -> Option<u8> { panic!("Phase 2 panicked") },
                in_order,
            );
            panics(built, "Phase 2 panicked");
        }
        Ok(())
    })
    .expect("pool");
}

fn context(lambda: f64) -> QueryContext {
    QueryContext {
        q_idx: 1,
        frame: 0,
        aa_seq: vec![0, 4, 7, 0].into(),
        aa_seq_nomask: None,
        aa_len: 2,
        orig_len: 2,
        frame_base: 3,
        is_valid: true,
        karlin_params: crate::stats::KarlinParams {
            lambda,
            ..Default::default()
        },
    }
}

fn table(hits: Vec<i32>) -> XFlatCompressedLookup {
    XFlatCompressedLookup {
        word_length: 5,
        compressed_alphabet_size: 15,
        reciprocal_alphabet_size: 7,
        longest_chain: 2,
        pv: vec![1, 0],
        pv_array_bts: 5,
        scaled_compress_table_u8: [-1; 256],
        starts: vec![0, 2, 2],
        hits,
    }
}

// The comparisons see a difference in one slot of the table's hits, in one bit of a Karlin
// block, and in one letter of a frame; equal values pass.
#[test]
fn the_comparisons_see_one_slot_one_bit_and_one_letter() {
    assert!(x_same_flat_tables(&table(vec![3, 9]), &table(vec![3, 9])));
    assert!(!x_same_flat_tables(&table(vec![3, 9]), &table(vec![3, 8])));
    let lambda = 0.3176;
    assert!(x_same_contexts(&[context(lambda)], &[context(lambda)]));
    let next = f64::from_bits(lambda.to_bits() + 1);
    assert!(!x_same_contexts(&[context(lambda)], &[context(next)]));
    assert!(!x_same_contexts(&[context(lambda)], &[]));
    let frame = crate::algorithm::blastp::encoding::encode_protein_query_frame_with_seg(
        b"MKVLAAGIVG",
        None,
    );
    let mut other = frame.clone();
    assert!(x_frames_difference(&[vec![frame.clone()]], &[vec![other.clone()]]).is_none());
    let mut letters = other.aa_seq.to_vec();
    letters[3] ^= 1;
    other.aa_seq = letters.into();
    assert!(x_frames_difference(&[vec![frame.clone()]], &[vec![other]]).is_some());
    assert!(x_frames_difference(&[vec![frame]], &[]).is_some());
}

/// The arguments of `losat blastp -task <task>` (SEG on) with the search matrix `matrix`
/// (`-matrix`; `None`: the default, BLOSUM62) as the search resolves them.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn test_args_of(task: &str, matrix: Option<&str>) -> ResolvedBlastpArgs {
    BlastpArgs {
        query: PathBuf::from("query.faa"),
        subject: Some(PathBuf::from("subject.faa")),
        db: None,
        db_filter: Default::default(),
        db_mask: Default::default(),
        dbsize: None,
        show_gis: false,
        html: false,
        parse_deflines: false,
        id_scope: None,
        searchsp: None,
        task: task.to_string(),
        evalue: None,
        threshold: None,
        word_size: None,
        num_threads: 1,
        mt_mode: None,
        out: None,
        max_target_seqs: None,
        num_descriptions: None,
        num_alignments: None,
        max_hsps_per_subject: None,
        qcov_hsp_perc: None,
        culling_limit: None,
        best_hit_overhang: None,
        best_hit_score_edge: None,
        subject_besthit: false,
        ungapped: false,
        xdrop_ungap: None,
        xdrop_gap: None,
        xdrop_gap_final: None,
        window_size: None,
        matrix: matrix.map(std::ffi::OsString::from),
        gap_open: None,
        gap_extend: None,
        comp_based_stats: std::ffi::OsString::from("2"),
        seg: Some(std::ffi::OsString::from("yes")),
        soft_masking: None,
        lcase_masking: false,
        use_sw_tback: false,
        query_loc: None,
        subject_loc: None,
        outfmt: std::ffi::OsString::from("6"),
        archive: None,
        export_search_strategy: None,
        import_search_strategy: None,
        import: None,
        given: Default::default(),
        strategy: None,
        request_inputs: None,
        app: BlastpApp::Blastp,
        taxdb_setting: None,
        matrix_search: None,
        db_handler_writes: Default::default(),
        inclusion_ethresh: None,
        gap_trigger: None,
        sum_stats: false,
        first_query_ordinal: 0,
        one_query_batch: false,
        batch_scope: None,
        psiblast_pssm: None,
        formatting: Default::default(),
        rps: None,
        delta: None,
    }
    .resolve()
    .expect("resolved arguments")
}

/// `count` protein records of 40 to 239 residues from a xorshift generator; every third has a
/// run of one residue (a SEG mask).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn protein_records(seed: u64, count: usize) -> Vec<FastaRecord> {
    let letters = b"ACDEFGHIKLMNPQRSTVWY";
    let mut state = seed;
    let mut below = |n: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % n as u64) as usize
    };
    (0..count)
        .map(|i| {
            let length = 40 + below(200);
            let mut sequence: Vec<u8> = (0..length).map(|_| letters[below(20)]).collect();
            if i % 3 == 0 {
                let at = below(length - 30);
                let run = letters[below(20)];
                sequence[at..at + 24].fill(run);
            }
            FastaRecord::new(format!("Query_{}", i + 1), b"q", &sequence)
        })
        .collect()
}

/// `protein_records` with a query of 20,000 letters in their middle, which NCBI splits (19,800
/// letters or more at the default CHUNK_SIZE, `split_protein_batch`): the table of the block holds
/// no word of its batch (`CallTableWords`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn protein_records_with_split(seed: u64, count: usize) -> Vec<FastaRecord> {
    let letters = b"ACDEFGHIKLMNPQRSTVWY";
    let mut records = protein_records(seed, count);
    let mut state = seed ^ 0x5851_f42d_4c95_7f2d;
    let sequence: Vec<u8> = (0..20_000)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            letters[(state % 20) as usize]
        })
        .collect();
    records.insert(
        count / 2,
        FastaRecord::new(format!("Query_{}", count + 1), b"q", &sequence),
    );
    records
}

/// The table and contexts of a block as its own search builds them (`run_resolved_in_pool`):
/// `blastp_aa_lookup` for exact blastp, `blastp_compressed_lookup` with the block's batches and
/// lengths for blastp-fast.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn own_build(
    args: &ResolvedBlastpArgs,
    records: &[FastaRecord],
    frames: &[Vec<QueryFrame>],
    batch_size: u32,
    pool: &SearchPool<'_>,
) -> (BlastpRuntimeLookup, Vec<QueryContext>) {
    match args.lookup_table_type {
        BlastpLookupTableType::AaLookupTable => {
            let lengths: Vec<usize> = records.iter().map(|record| record.seq().len()).collect();
            let batches = seq_range::QueryInput::whole(records).batches(batch_size);
            let words = super::super::CallTableWords::of(args, &batches, &lengths, false).unwrap();
            super::super::blastp_aa_lookup(args, frames, words.words(), false, pool)
        }
        BlastpLookupTableType::CompressedAaLookupTable => {
            let lengths: Vec<usize> = records.iter().map(|record| record.seq().len()).collect();
            let batches = seq_range::QueryInput::whole(records).batches(batch_size);
            super::super::blastp_compressed_lookup(
                args,
                frames,
                &batches,
                &lengths,
                pool,
                XLookupFor::Search,
                0,
            )
            .expect("the block's own build")
        }
    }
}

// Exact blastp: a block's values built ahead (`x_build_ahead`, a task of the pool, on the spare
// vectors that `x_make_room` made ready once the block before it had its table) are the values the
// block's own search builds: the query frames, the table and the contexts, with the Karlin blocks
// bit for bit, on a pool of three threads, SEG masks included. The next block holds a batch that
// NCBI splits, whose words neither table holds (`CallTableWords`). blastp-fast's blocks:
// `blocks_closed_in_the_build_hold_the_values_each_block_builds_itself`.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn values_built_ahead_are_the_values_the_block_builds_itself() {
    let batch_size = 3000;
    let (task, matrix) = ("blastp", None::<&str>);
    let args = test_args_of(task, matrix);
    let task = format!("{task} {matrix:?}");
    let first = protein_records(0x9e37_79b9_7f4a_7c15, 24);
    let next = protein_records_with_split(0xd1b5_4a32_d192_ed03, 30);
    let next_lengths: Vec<usize> = next.iter().map(|record| record.seq().len()).collect();
    let next_input = seq_range::QueryInput::whole(&next);
    let next_batches = next_input.batches(batch_size);
    assert!(
        super::super::CallTableWords::of(&args, &next_batches, &next_lengths, false)
            .expect("split sizes")
            .splits(),
        "{task}: no split batch in the fixture"
    );
    crate::utils::threading::with_search_pool(3, "blastp", |pool| {
        let subjects = XBlockSubjects::new(&[], Vec::new());
        let pool = pool.x_with_ext(&subjects);
        let no_spares = "no spares in the pool (LOSAT_X_BPCLUT or LOSAT_X_BPLKPFLAT is \
                             set to 0)";
        // The block loop: the first block's own table is ready.
        let first_frames = blastp_query_frames(&args, &first);
        let (first_lookup, _) = own_build(&args, &first, &first_frames, batch_size, &pool);
        // The vectors for the next block's table are made ready, and its build is spawned.
        assert!(
            x_make_room(&pool, &first_lookup, &Cell::new(0), 0),
            "{no_spares}"
        );
        let built = x_run_with_build_ahead(
            || x_build_ahead(&args, &next, &next_input, batch_size, &pool),
            |spawn| spawn(),
        )
        .1;
        let Some(XBuilt::Values(ahead)) = built else {
            panic!(
                "{task}: no values built ahead (LOSAT_X_BPLKPAHEAD is 0, LOSAT_X_BPQBLOCK \
                     is changed or LOSAT_DIAGNOSTICS is set)"
            );
        };
        // The next block's own search.
        let frames = blastp_query_frames(&args, &next);
        assert!(
            frames
                .iter()
                .flatten()
                .any(|frame| !frame.seg_masks.is_empty()),
            "{task}: no SEG mask in the fixture"
        );
        if let Some(difference) = x_frames_difference(&ahead.query_frames, &frames) {
            panic!("{task}: {difference}");
        }
        let (table, contexts) = own_build(&args, &next, &frames, batch_size, &pool);
        assert!(!contexts.is_empty(), "{task}: no contexts");
        match (&ahead.table, &table) {
            (BlastpRuntimeLookup::Aa(got), BlastpRuntimeLookup::Aa(want)) => {
                assert!(
                    want.backbone.iter().any(|cell| cell.num_used > 0) || !want.overflow.is_empty(),
                    "{task}: the table has no hits"
                );
                if !x_same_table(got, want) {
                    x_assert_same_table_as("ahead:", got, want);
                    panic!("{task}: the tables differ");
                }
            }
            // LOSAT_X_BPLK16: the tables of 16-bit hits, field by field as
            // `x_same_table`.
            (BlastpRuntimeLookup::Aa16(got), BlastpRuntimeLookup::Aa16(want)) => {
                assert!(
                    want.backbone.iter().any(|cell| cell.num_used > 0) || !want.overflow.is_empty(),
                    "{task}: the table has no hits"
                );
                assert!(
                    got.backbone.len() == want.backbone.len()
                        && got
                            .backbone
                            .iter()
                            .zip(&want.backbone)
                            .all(|(a, b)| { a.num_used == b.num_used && a.entries == b.entries })
                        && got.overflow == want.overflow
                        && got.pv == want.pv
                        && got.frame_bases == want.frame_bases
                        && got.num_contexts == want.num_contexts
                        && got.query_length == want.query_length
                        && got.word_length == want.word_length
                        && got.alphabet_size == want.alphabet_size
                        && got.charsize == want.charsize
                        && got.mask == want.mask
                        && got.longest_chain == want.longest_chain
                        && got.threshold == want.threshold
                        && got.row_max == want.row_max,
                    "{task}: the tables of 16-bit hits differ"
                );
            }
            _ => panic!("{task}: the tables are of different kinds"),
        }
        if !x_same_contexts(&ahead.contexts, &contexts) {
            x_assert_same_contexts_as("ahead:", &ahead.contexts, &contexts);
            panic!("{task}: the contexts differ");
        }
        Ok(())
    })
    .expect("pool");
}

// blastp-fast: the blocks of the block search closed in their builds (`run_compressed_blocks`:
// Block 0 built from the default state, every later block built ahead in two phases from the state
// its block before left, `all_batches`, the record fill on the spare's vectors) hold the values
// each block's own search builds: the query frames, the table and the contexts, with the Karlin
// blocks bit for bit, on a pool of three threads, SEG masks included, a batch that NCBI splits
// among the queries (41,812 letters in 8 batches; the split batch holds 21,005). BLOSUM62 at a
// threshold of 14 passes the words of a block (4 hits per cell of the 15^5 cells and the largest
// batch) in the other batches' 20,807 letters, so its blocks close on their words: with no letter
// bound (two blocks or more), and with blocks of 7,000 letters (letter windows of 3, 1, 3 and 1
// batches), whose leftover windows are topped up. BLOSUM45 and PAM250 (their contexts have their
// Karlin blocks before the build) close at least on the letters: the windows before the split
// batch, with it and after it. Every block after the first takes the values built ahead for it, on
// the vectors of the table before it.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn blocks_closed_in_the_build_hold_the_values_each_block_builds_itself() {
    let batch_size = 3000;
    let records = protein_records_with_split(0xd1b5_4a32_d192_ed03, 150);
    let all_batches = seq_range::QueryInput::whole(&records).batches(batch_size);
    for (matrix, threshold, block_letters, fewest_blocks) in [
        (None, Some(14.0), usize::MAX, 2),
        (None, Some(14.0), 7_000, 3),
        (Some("BLOSUM45"), None, 7_000, 3),
        (Some("PAM250"), None, 7_000, 3),
    ] {
        let mut args = test_args_of("blastp-fast", matrix);
        if let Some(threshold) = threshold {
            args.threshold = threshold;
        }
        let what = format!("{matrix:?} threshold {threshold:?} blocks of {block_letters} letters");
        crate::utils::threading::with_search_pool(3, "blastp", |pool| {
            let subjects = XBlockSubjects::new(&[], Vec::new());
            let pool = pool.x_with_ext(&subjects);
            let mut ahead = XLookupAhead::new(&args, &pool, batch_size);
            assert!(
                ahead.acts,
                "{what}: no build ahead (LOSAT_X_BPLKPAHEAD, LOSAT_X_BPFFILL, LOSAT_X_BPCLUT or \
                 LOSAT_X_BPLKPFLAT is set to 0)"
            );
            let mut blocks: Vec<std::ops::Range<usize>> = Vec::new();
            let mut last_starts = 0usize;
            ahead.run_compressed_blocks(
                None,
                &records,
                &all_batches,
                block_letters,
                |index, block, is_last, mut x_block| {
                    let what = format!("{what}, block {index} ({block:?})");
                    let queries = &records[block.clone()];
                    assert_eq!(is_last, block.end == records.len(), "{what}");
                    assert_eq!(
                        x_block.counted_prebuilt,
                        index > 0,
                        "{what}: not built ahead"
                    );
                    let built = x_block.take_prebuilt(queries).expect("the block's values");
                    let frames = blastp_query_frames(&args, queries);
                    if let Some(difference) = x_frames_difference(&built.query_frames, &frames) {
                        panic!("{what}: {difference}");
                    }
                    let (table, contexts) = own_build(&args, queries, &frames, batch_size, &pool);
                    let (
                        BlastpRuntimeLookup::CompressedFlat(got),
                        BlastpRuntimeLookup::CompressedFlat(want),
                    ) = (&built.table, &table)
                    else {
                        panic!("{what}: not flat tables");
                    };
                    if index > 0 {
                        assert_eq!(
                            got.starts.as_ptr() as usize,
                            last_starts,
                            "{what}: the table is not on the vectors of the table before it"
                        );
                    }
                    last_starts = got.starts.as_ptr() as usize;
                    if !x_same_flat_tables(got, want) {
                        x_assert_same_flat_tables_as("ahead:", got, want);
                        panic!("{what}: the tables differ");
                    }
                    if !x_same_contexts(&built.contexts, &contexts) {
                        x_assert_same_contexts_as("ahead:", &built.contexts, &contexts);
                        panic!("{what}: the contexts differ");
                    }
                    // The block's search: its table starts the next block's build, its scan
                    // runs, and its table goes back to the spare for the next block's Phase 2.
                    x_block.lookup_ready(&built.table);
                    nested_work(index);
                    let _ = x_block.after_prelim(built.table);
                    blocks.push(block);
                    Ok(())
                },
            )?;
            let starts: Vec<usize> = blocks.iter().map(|block| block.start).collect();
            let ends: Vec<usize> = blocks.iter().map(|block| block.end).collect();
            assert_eq!(starts[0], 0, "{what}");
            assert_eq!(&starts[1..], &ends[..ends.len() - 1], "{what}: {blocks:?}");
            assert_eq!(ends.last(), Some(&records.len()), "{what}");
            assert!(blocks.len() >= fewest_blocks, "{what}: {blocks:?}");
            Ok(())
        })
        .expect("pool");
    }
}

// Item X-wasmcell of line RG-X: the allocator's refusal of the build of a block closed in the
// build (`X_TEST_REFUSED_BYTES`, set on this thread, which makes every build of a one-thread
// search: from the start, or once block 0 is searched) ends the block search with the
// out-of-memory error after the blocks before it: no block is searched without its values (the
// queries left as one block whose own build may take the reference builder). Limits 4^1..4^13
// bytes; without a refusal the blocks tile the queries. A one-thread search builds each block
// itself (no build ahead); a refused build ahead:
// `a_refused_build_ahead_leaves_the_block_to_build_its_own_table`.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_block_build_ends_the_block_search_out_of_memory() {
    use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::X_TEST_REFUSED_BYTES;
    let batch_size = 3000;
    let records = protein_records_with_split(0xd1b5_4a32_d192_ed03, 150);
    let all_batches = seq_range::QueryInput::whole(&records).batches(batch_size);
    let mut args = test_args_of("blastp-fast", None);
    args.threshold = 14.0;
    let out_of_memory = crate::cli::NativeError::out_of_memory().to_string();
    let mut refusals = [0usize; 2];
    for refused_from in [0usize, 1] {
        for limit in (1..=13).map(|k| 4usize.pow(k)).chain([usize::MAX]) {
            let what = format!("refused from block {refused_from} at {limit} bytes");
            X_TEST_REFUSED_BYTES.set(if refused_from == 0 { limit } else { usize::MAX });
            let mut blocks: Vec<std::ops::Range<usize>> = Vec::new();
            let result = crate::utils::threading::with_search_pool(1, "blastp", |pool| {
                let subjects = XBlockSubjects::new(&[], Vec::new());
                let pool = pool.x_with_ext(&subjects);
                let mut ahead = XLookupAhead::new(&args, &pool, batch_size);
                Ok(ahead.run_compressed_blocks(
                    None,
                    &records,
                    &all_batches,
                    usize::MAX,
                    |index, block, _, mut x_block| {
                        assert!(
                            x_block.take_prebuilt(&records[block.clone()]).is_some(),
                            "{what}: block {index} ({block:?}) without its values"
                        );
                        blocks.push(block);
                        if index + 1 == refused_from {
                            X_TEST_REFUSED_BYTES.set(limit);
                        }
                        Ok(())
                    },
                ))
            })
            .expect("pool");
            X_TEST_REFUSED_BYTES.set(usize::MAX);
            match result {
                Ok(()) => {
                    let ends: Vec<usize> = blocks.iter().map(|block| block.end).collect();
                    assert!(
                        blocks.len() >= 2
                            && blocks[0].start == 0
                            && blocks[1..]
                                .iter()
                                .map(|block| block.start)
                                .eq(ends[..ends.len() - 1].iter().copied())
                            && ends.last() == Some(&records.len()),
                        "{what}: {blocks:?}"
                    );
                }
                Err(error) => {
                    assert_eq!(error.to_string(), out_of_memory, "{what}");
                    assert!(blocks.len() >= refused_from, "{what}: {blocks:?}");
                    refusals[refused_from] += 1;
                }
            }
        }
    }
    assert!(
        refusals.iter().all(|&count| count > 0),
        "no refusal reached: {refusals:?}"
    );
}

/// A copy of `table` (`XFlatCompressedLookup` has no `Clone`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_flat_copy(table: &XFlatCompressedLookup) -> XFlatCompressedLookup {
    XFlatCompressedLookup {
        word_length: table.word_length,
        compressed_alphabet_size: table.compressed_alphabet_size,
        reciprocal_alphabet_size: table.reciprocal_alphabet_size,
        longest_chain: table.longest_chain,
        pv: table.pv.clone(),
        pv_array_bts: table.pv_array_bts,
        scaled_compress_table_u8: table.scaled_compress_table_u8,
        starts: table.starts.clone(),
        hits: table.hits.clone(),
    }
}

// Item X-wasmcell of line RG-X (review REV3AM finding 1): the allocator's refusal of a build ahead
// does not end the block search; as item SC2d's rule for a refused build ahead, the block builds
// its table itself once the block before it is done, and only the refusal of that build ends the
// search out of memory. On a pool of three threads, each block's search runs the build
// ahead of the next block on its own thread while the pool's two other threads are held (Phase 1
// where this thread takes it, `rayon::yield_local`, then Phase 2 likewise), with the refusal
// (`X_TEST_REFUSED_BYTES`, 4^1..4^13 bytes) set on this thread for Phase 1 alone or for both
// phases: the search ends with the blocks and the values (tables and contexts) of the search
// without a refusal, in which every block after the first is built ahead, and some limit refuses
// a build ahead (its block is then not counted as built ahead). With the refusal left on this
// thread after the build ahead of block 1 (so the block's own build meets it too), the search ends
// so or with the out-of-memory error after block 0, and some limit ends it. blastp-fast at a
// threshold of 14 (the queries of
// `blocks_closed_in_the_build_hold_the_values_each_block_builds_itself`), with no letter bound and
// with blocks of 7,000 letters: the builds ahead start from a window that carries records of the
// block before it, from a window that is topped up and from a new window, which the blocks' own
// builds one after the other show.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_build_ahead_leaves_the_block_to_build_its_own_table() {
    use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::X_TEST_REFUSED_BYTES;
    #[derive(Clone, Copy, Debug, PartialEq)]
    enum Armed {
        Nothing,
        Pass1,
        BothPhases,
        AndOwnBuild,
    }
    type XValues = (
        std::ops::Range<usize>,
        XFlatCompressedLookup,
        Vec<QueryContext>,
    );
    let (threads, batch_size) = (3, 3000);
    let records = protein_records_with_split(0xd1b5_4a32_d192_ed03, 150);
    let all_batches = seq_range::QueryInput::whole(&records).batches(batch_size);
    let mut args = test_args_of("blastp-fast", None);
    args.threshold = 14.0;
    let out_of_memory = crate::cli::NativeError::out_of_memory().to_string();
    crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
        let subjects = XBlockSubjects::new(&[], Vec::new());
        let pool = pool.x_with_ext(&subjects);
        // Where the builds after the first start: a window carrying records, a window topped up,
        // a new window.
        let mut starts_seen = [false; 3];
        for block_letters in [usize::MAX, 7_000] {
            let mut own_blocks = Vec::new();
            let mut state = XCompressedBlockState::default();
            loop {
                let built = x_build_next_compressed_block(
                    &args,
                    &records,
                    &all_batches,
                    block_letters,
                    &pool,
                    state,
                )
                .expect("the block's values")
                .expect("no refusal");
                own_blocks.push(built.block_range);
                state = built.next_state;
                if !state.has_more(&all_batches) {
                    break;
                }
                match &state.active {
                    Some(window) => {
                        let letters: usize = records[window.queries_range.clone()]
                            .iter()
                            .map(|record| record.seq().len())
                            .sum();
                        starts_seen[0] |= window.carry.is_some();
                        starts_seen[1] |=
                            letters < block_letters && state.next_batch < all_batches.len();
                    }
                    None => starts_seen[2] = true,
                }
            }
            // The block search with the refusal `armed` at `limit` bytes: its outcome, whether
            // each block searched was built ahead, and (with no values to match, `want` empty)
            // each block's values.
            let search = |limit: usize, armed: Armed, want: &[XValues]| {
                let what = format!("{block_letters} letters, {armed:?} at {limit} bytes");
                let mut ahead = XLookupAhead::new(&args, &pool, batch_size);
                assert!(
                    ahead.acts,
                    "{what}: no build ahead (LOSAT_X_BPLKPAHEAD, LOSAT_X_BPFFILL, LOSAT_X_BPCLUT \
                     or LOSAT_X_BPLKPFLAT is set to 0)"
                );
                let mut built_ahead: Vec<bool> = Vec::new();
                let mut values: Vec<XValues> = Vec::new();
                let result = ahead.run_compressed_blocks(
                    None,
                    &records,
                    &all_batches,
                    block_letters,
                    |index, block, is_last, mut x_block| {
                        let what = format!("{what}, block {index} ({block:?})");
                        let built = x_block
                            .take_prebuilt(&records[block.clone()])
                            .unwrap_or_else(|| panic!("{what}: without its values"));
                        let BlastpRuntimeLookup::CompressedFlat(table) = &built.table else {
                            panic!("{what}: not a flat table");
                        };
                        if want.is_empty() {
                            values.push((
                                block.clone(),
                                x_flat_copy(table),
                                built.contexts.clone(),
                            ));
                        } else {
                            let (range, want_table, want_contexts) =
                                want.get(index).unwrap_or_else(|| {
                                    panic!("{what}: more blocks than {}", want.len())
                                });
                            assert_eq!(&block, range, "{what}");
                            if !x_same_flat_tables(table, want_table) {
                                x_assert_same_flat_tables_as("refused:", table, want_table);
                                panic!("{what}: the tables differ");
                            }
                            if !x_same_contexts(&built.contexts, want_contexts) {
                                x_assert_same_contexts_as(
                                    "refused:",
                                    &built.contexts,
                                    want_contexts,
                                );
                                panic!("{what}: the contexts differ");
                            }
                        }
                        built_ahead.push(x_block.counted_prebuilt);
                        if is_last {
                            let _ = x_block.after_prelim(built.table);
                            return Ok(());
                        }
                        let _held = x_hold_other_threads(threads);
                        if armed != Armed::Nothing {
                            X_TEST_REFUSED_BYTES.set(limit);
                        }
                        x_block.lookup_ready(&built.table);
                        let ran = rayon::yield_local();
                        assert!(
                            matches!(ran, Some(rayon::Yield::Executed)),
                            "{what}: Phase 1 did not run here ({ran:?})"
                        );
                        if armed == Armed::Pass1 {
                            X_TEST_REFUSED_BYTES.set(usize::MAX);
                        }
                        let _ = x_block.after_prelim(built.table);
                        let ran = rayon::yield_local();
                        assert!(
                            matches!(ran, Some(rayon::Yield::Executed)),
                            "{what}: Phase 2 did not run here ({ran:?})"
                        );
                        if armed != Armed::AndOwnBuild {
                            X_TEST_REFUSED_BYTES.set(usize::MAX);
                        }
                        Ok(())
                    },
                );
                X_TEST_REFUSED_BYTES.set(usize::MAX);
                (result, built_ahead, values)
            };
            let (result, built_ahead, want) = search(usize::MAX, Armed::Nothing, &[]);
            result.expect("the block search without a refusal");
            let blocks: Vec<std::ops::Range<usize>> =
                want.iter().map(|(block, ..)| block.clone()).collect();
            assert_eq!(blocks, own_blocks, "{block_letters} letters");
            assert!(
                blocks.len() >= 2 && !built_ahead[0] && built_ahead[1..].iter().all(|&a| a),
                "{block_letters} letters: built ahead {built_ahead:?}"
            );
            for armed in [Armed::Pass1, Armed::BothPhases, Armed::AndOwnBuild] {
                let mut reached = 0usize;
                for limit in (1..=13).map(|k| 4usize.pow(k)) {
                    let what = format!("{block_letters} letters, {armed:?} at {limit} bytes");
                    let (result, built_ahead, _) = search(limit, armed, &want);
                    match result {
                        Ok(()) => {
                            assert_eq!(built_ahead.len(), want.len(), "{what}");
                            // At the smallest limit every build ahead is refused, so each kind of
                            // start (carry, topped-up and new window) goes through the restored path.
                            assert!(
                                limit != 4
                                    || armed == Armed::AndOwnBuild
                                    || built_ahead[1..].iter().all(|&ahead| !ahead),
                                "{what}: built ahead {built_ahead:?}"
                            );
                            if armed != Armed::AndOwnBuild
                                && built_ahead[1..].iter().any(|&ahead| !ahead)
                            {
                                reached += 1;
                            }
                        }
                        Err(error) => {
                            assert_eq!(armed, Armed::AndOwnBuild, "{what}: {error}");
                            assert_eq!(error.to_string(), out_of_memory, "{what}");
                            assert!(!built_ahead.is_empty(), "{what}: {built_ahead:?}");
                            reached += 1;
                        }
                    }
                }
                assert!(
                    reached > 0,
                    "{block_letters} letters, {armed:?}: no refusal reached"
                );
            }
        }
        assert_eq!(
            starts_seen, [true; 3],
            "builds ahead from [a window carrying records, a window topped up, a new window]"
        );
        Ok(())
    })
    .expect("pool");
}

/// The pool's threads but the caller's, held by `x_hold_other_threads` until this is dropped (also
/// on a panic); the signal holds the number of threads held and their release. The drop fails the
/// test if the hold let its threads go before (a held task's wait gave up after a minute): what
/// the test did after that ran without the hold it asked for.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct XHeldThreads(Arc<Signal<(usize, bool)>>);

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl Drop for XHeldThreads {
    fn drop(&mut self) {
        self.0.update(|(_, release)| *release = true);
        if !std::thread::panicking() {
            assert!(
                !self.0.gave_up(),
                "the hold let the pool's threads go after a minute"
            );
        }
    }
}

/// Holds the pool's threads but this one (`threads` in all) in tasks that wait until the returned
/// hold is dropped, so that a task spawned on this thread runs only where this thread takes it
/// (`rayon::yield_local`). The waits block (`Signal`) and give up only after a minute: this
/// thread's wait for the held threads then fails the test, and a hold that has lasted a minute
/// lets its threads go and fails the test when it is dropped.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_hold_other_threads(threads: usize) -> XHeldThreads {
    let hold = Arc::new(Signal::<(usize, bool)>::default());
    for _ in 1..threads {
        let hold = Arc::clone(&hold);
        rayon::spawn(move || {
            hold.update(|(held, _)| *held += 1);
            hold.wait_until(|&(_, release)| release);
        });
    }
    hold.wait_until(|&(held, _)| held + 1 >= threads);
    assert!(
        !hold.gave_up(),
        "the pool's other threads were not held within a minute"
    );
    XHeldThreads(hold)
}

// Item 3a: blastp-fast's build ahead in two phases with the real phases (Phase 1
// x_prepare_compressed_block, Phase 2 x_finish_compressed_block, as run_compressed_block drives
// them through x_run_with_two_phase_ahead), in each order that the block loop leaves to its timing,
// forced: Phase 1 ends before the table comes back (its records are done: the block's thread grows
// the hits to the next table's, x_ensure_hits_room, and Phase 2 runs on them), the table comes back
// while Phase 1 runs, the table comes back before Phase 1 starts. The next table's hits pass the
// room of the table given back and stay below X_MAPPED_BYTES, so in the last two orders Phase 2
// runs on the block's thread after the block's search (needs_main_hits_grow): at a threshold of 20
// (about 0.6 million hits a batch of 3,000 letters), Block 0 is closed at 3,000 letters (one batch
// of the three) and the next block at 7,000 (the two others). The values must be the ones the block
// builds itself, on the `starts` of the table given back. The pool's two other threads are held, so
// that Phase 1 runs where this thread takes it (yield_local), not when a thread happens to take it.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn values_built_in_two_phases_in_each_order_are_the_values_the_block_builds_itself() {
    use std::sync::atomic::AtomicBool;
    #[derive(Clone, Copy, Debug, PartialEq)]
    enum Order {
        Pass1First,
        TableWhilePass1,
        TableFirst,
    }
    let (threads, batch_size) = (3, 3000);
    let (first_letters, block_letters) = (3_000, 7_000);
    let records = protein_records(0x9e37_79b9_7f4a_7c15, 60);
    let all_batches = seq_range::QueryInput::whole(&records).batches(batch_size);
    let mut args = test_args_of("blastp-fast", None);
    args.threshold = 20.0;
    crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
        let caller = std::thread::current().id();
        let subjects = XBlockSubjects::new(&[], Vec::new());
        let pool = pool.x_with_ext(&subjects);
        assert!(
            x_bp_lookup_spare(&pool).is_some(),
            "no spare (LOSAT_X_BPCLUT or LOSAT_X_BPLKPFLAT is set to 0)"
        );
        for order in [Order::Pass1First, Order::TableWhilePass1, Order::TableFirst] {
            let what = format!("{order:?}");
            let XCompressedBlockBuilt {
                lookup, next_state, ..
            } = x_build_next_compressed_block(
                &args,
                &records,
                &all_batches,
                first_letters,
                &pool,
                XCompressedBlockState::default(),
            )
            .expect("block 0's values")
            .expect("no refusal");
            assert!(next_state.has_more(&all_batches), "{what}: one block");
            let BlastpRuntimeLookup::CompressedFlat(given) = lookup.table else {
                panic!("{what}: block 0's table is not flat");
            };
            let (given_starts, given_hits, given_room) = (
                given.starts.as_ptr() as usize,
                given.hits.len(),
                given.hits.capacity(),
            );
            let largest_hits = Cell::new(0);
            let next_hits = Mutex::new(None);
            let phase2_on = Mutex::new(None);
            let (ended, returned) = (Signal::<bool>::default(), AtomicBool::new(false));
            let (result, built) = x_run_with_two_phase_ahead(
                &pool,
                &largest_hits,
                XPreparedCompressedBlock::next_hits_len,
                || {
                    let _ended = XEndedOnDrop(&ended, |ended| *ended = true);
                    let prepared = x_prepare_compressed_block(
                        &args,
                        &records,
                        &all_batches,
                        block_letters,
                        &pool,
                        next_state,
                    );
                    *next_hits.lock().unwrap() = prepared
                        .as_ref()
                        .map(XPreparedCompressedBlock::next_hits_len);
                    prepared
                },
                |prepared| {
                    *phase2_on.lock().unwrap() = Some((
                        std::thread::current().id(),
                        returned.load(Ordering::Acquire),
                    ));
                    x_finish_compressed_block(prepared, &args, &records, &pool)
                },
                |start_phase1, start_phase2| {
                    let _held = x_hold_other_threads(threads);
                    let phase1 = || {
                        let ran = rayon::yield_local();
                        assert!(
                            matches!(ran, Some(rayon::Yield::Executed))
                                && ended.read(|&ended| ended),
                            "{what}: Phase 1 did not run here ({ran:?})"
                        );
                    };
                    match order {
                        Order::Pass1First => {
                            start_phase1();
                            phase1();
                            start_phase2(given);
                        }
                        Order::TableWhilePass1 => {
                            start_phase1();
                            start_phase2(given);
                            phase1();
                        }
                        Order::TableFirst => {
                            start_phase2(given);
                            phase1();
                        }
                    }
                    returned.store(true, Ordering::Release);
                    Ok(())
                },
            );
            result.expect("the block's own result");
            let next_hits = next_hits.into_inner().unwrap().expect("Phase 1's values");
            assert!(
                next_hits > given_room
                    && (next_hits + next_hits / 4) * std::mem::size_of::<i32>() < X_MAPPED_BYTES,
                "{what}: the fixture: the next table's {next_hits} hits against the room of \
                 {given_room} given back"
            );
            let (phase2_thread, after_run) = phase2_on.into_inner().unwrap().expect("Phase 2 ran");
            if order == Order::Pass1First {
                assert_eq!(
                    largest_hits.get(),
                    next_hits,
                    "{what}: the table was not given back with the next table's hits"
                );
            } else {
                assert_eq!(largest_hits.get(), given_hits, "{what}");
                assert!(
                    after_run && phase2_thread == caller,
                    "{what}: Phase 2 did not wait for the block's search (after it: {after_run})"
                );
            }
            let Some(XBuilt::Values(Ok(next))) = built else {
                panic!("{what}: no values built ahead");
            };
            let queries = &records[next.block_range.clone()];
            let frames = blastp_query_frames(&args, queries);
            if let Some(difference) = x_frames_difference(&next.lookup.query_frames, &frames) {
                panic!("{what}: {difference}");
            }
            let (table, contexts) = own_build(&args, queries, &frames, batch_size, &pool);
            let (
                BlastpRuntimeLookup::CompressedFlat(got),
                BlastpRuntimeLookup::CompressedFlat(want),
            ) = (&next.lookup.table, &table)
            else {
                panic!("{what}: not flat tables");
            };
            assert_eq!(
                got.starts.as_ptr() as usize,
                given_starts,
                "{what}: the table is not on the vectors given back"
            );
            if !x_same_flat_tables(got, want) {
                x_assert_same_flat_tables_as("ahead:", got, want);
                panic!("{what}: the tables differ");
            }
            if !x_same_contexts(&next.lookup.contexts, &contexts) {
                x_assert_same_contexts_as("ahead:", &next.lookup.contexts, &contexts);
                panic!("{what}: the contexts differ");
            }
        }
        Ok(())
    })
    .expect("pool");
}

// The room that the next block's words give its exact table (`x_make_room`: `next_words`, the most
// overflow entries the table can hold, `x_query_blocks::x_block_appends`) holds the table's
// overflow and the zero hits that its width keeps after it (`XCell::PAD_HITS`, 24 for 16-bit hits):
// a next table with as many overflow entries as `next_words`, more than the floor of the room and
// twice the table before it, takes the values built ahead. Before, the room was the words alone and
// such a build was dropped after its count pass (X-sb2p-4 gate 3, the titin's split block then 52
// SicyWSV queries at 4 threads: 1,321,017 overflow entries of 1,321,027 words, 24 hits of padding).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn the_room_of_the_next_words_holds_an_exact_table_and_its_padding() {
    let batch_size = 3000;
    let args = test_args_of("blastp", None);
    let first = protein_records(0x9e37_79b9_7f4a_7c15, 4);
    let next = protein_records(0xd1b5_4a32_d192_ed03, 80);
    let next_input = seq_range::QueryInput::whole(&next);
    crate::utils::threading::with_search_pool(3, "blastp", |pool| {
        let subjects = XBlockSubjects::new(&[], Vec::new());
        let pool = pool.x_with_ext(&subjects);
        let first_frames = blastp_query_frames(&args, &first);
        let (first_lookup, _) = own_build(&args, &first, &first_frames, batch_size, &pool);
        let next_frames = blastp_query_frames(&args, &next);
        let (own, _) = own_build(&args, &next, &next_frames, batch_size, &pool);
        // The overflow entries of each table, without the padding of its width.
        let entries = |lookup: &BlastpRuntimeLookup| match lookup {
            BlastpRuntimeLookup::Aa(table) => table.overflow.len() - BackboneCell::PAD_HITS,
            BlastpRuntimeLookup::Aa16(table) => table.overflow.len() - BackboneCell16::PAD_HITS,
            _ => panic!("not an exact table"),
        };
        let (first_entries, next_entries) = (entries(&first_lookup), entries(&own));
        assert!(
            next_entries > X_MIN_HITS_ROOM && next_entries > 2 * (first_entries + 24),
            "the fixture's next table ({next_entries} overflow entries) does not pass the floor \
             ({X_MIN_HITS_ROOM}) and twice the first ({first_entries})"
        );
        drop(own);
        assert!(
            x_make_room(&pool, &first_lookup, &Cell::new(0), next_entries),
            "no spares in the pool (LOSAT_X_BPCLUT or LOSAT_X_BPLKPFLAT is set to 0)"
        );
        let built = x_run_with_build_ahead(
            || x_build_ahead(&args, &next, &next_input, batch_size, &pool),
            |spawn| spawn(),
        )
        .1;
        assert!(
            matches!(built, Some(XBuilt::Values(_))),
            "the next table was not built on the room of its words (LOSAT_X_BPLKPAHEAD is 0 or \
             LOSAT_DIAGNOSTICS is set?)"
        );
        Ok(())
    })
    .expect("pool");
}

// A block's search takes values built ahead only for its own records (the same slice); others are
// dropped and the search builds its own.
#[test]
fn values_built_ahead_are_taken_only_by_their_block() {
    let records = FastaRecord::new("Query_1", b"q1", b"MKVLAAGIVG");
    let records = vec![records.clone(), records];
    let values = |key| XAheadLookup {
        key,
        query_frames: Vec::new(),
        table: BlastpRuntimeLookup::CompressedFlat(table(Vec::new())),
        contexts: Vec::new(),
    };
    let mut block = XAheadBlock {
        prebuilt: Some(values(x_key(&records))),
        counted_prebuilt: true,
        start_next: None,
        after_prelim_flat: None,
        table_taken_later: true,
    };
    assert!(block.take_prebuilt(&records[..1]).is_none());
    let mut block = XAheadBlock {
        prebuilt: Some(values(x_key(&records))),
        counted_prebuilt: true,
        start_next: None,
        after_prelim_flat: None,
        table_taken_later: true,
    };
    assert!(block.take_prebuilt(&records).is_some());
    assert!(block.take_prebuilt(&records).is_none());
    assert!(XAheadBlock::none().take_prebuilt(&records).is_none());
}
