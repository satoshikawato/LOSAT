use super::{offsets_stay_below_2_30, XSplit, XSplits, XTasks};
use crate::algorithm::blastx::{input::FastaRecord, subjects::Subjects};

fn records(lengths: &[usize]) -> Vec<FastaRecord> {
    lengths
        .iter()
        .enumerate()
        .map(|(i, &length)| FastaRecord {
            internal_id: format!("s{i}"),
            title: Vec::new(),
            sequence: vec![b'A'; length],
            lowercase_masks: Vec::new(),
            source: None,
            around: None,
            skipped: None,
        })
        .collect()
}

// The cut covers the subjects in order, no task holds more than `k` subjects, and a task of
// two or more subjects holds at most `k` times the mean length; equal lengths keep the grid.
#[test]
fn the_tasks_cut_by_residues_cover_the_subjects_in_order() {
    let mut lengths = vec![300; 1_000];
    for length in &mut lengths[400..420] {
        *length = 20_000;
    }
    lengths[999] = 7;
    for k in [1, 2, 7, 64, 2_000] {
        let set = records(&lengths);
        let tasks = XTasks::cut(k, Subjects::Fasta(&set)).unwrap();
        let budget = (k * lengths.iter().sum::<usize>()).div_ceil(lengths.len());
        let mut next = 0;
        for task in 0..tasks.count() {
            let range = tasks.range(task);
            assert_eq!(range.start, next, "k {k} task {task}");
            assert!(!range.is_empty() && range.len() <= k, "k {k} task {task}");
            let residues: usize = lengths[range.clone()].iter().sum();
            assert!(range.len() == 1 || residues <= budget, "k {k} task {task}");
            next = range.end;
        }
        assert_eq!(next, lengths.len(), "k {k}");
        if k == 64 {
            // The twenty long subjects (subjects 400-419 of the grid's task 384..448): two per
            // task under the budget of 64 x the mean length (693.707), 26 tasks for the grid's
            // 16.
            assert_eq!(budget, 44_398);
            assert_eq!(tasks.count(), 26);
            assert_eq!(tasks.range(6), 384..401);
            assert_eq!(tasks.range(7), 401..403);
            assert_eq!(tasks.range(16), 419..483);
        }
    }
    let set = records(&[300; 1_000]);
    let tasks = XTasks::cut(64, Subjects::Fasta(&set)).unwrap();
    assert_eq!(tasks.count(), 16);
    assert_eq!(tasks.range(15), 960..1_000);
    assert!(XTasks::cut(64, Subjects::Fasta(&[])).is_none());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-175
// The offset a subject is scanned at is below INT4_MAX / 4 plus the previous subject and a
// window; its entries add at most the subject's own length.
#[test]
fn the_flow_is_kept_only_where_no_offset_passes_2_30() {
    assert!(offsets_stay_below_2_30(40, 5_000_000));
    assert!(offsets_stay_below_2_30((1 << 28) - 2 * 35_000, 35_000));
    assert!(!offsets_stay_below_2_30((1 << 28) - 2 * 35_000 + 1, 35_000));
    assert!(!offsets_stay_below_2_30(536_870_000, 4_910));
    assert!(!offsets_stay_below_2_30(-1, 10));
    // The bound holds for the worst history: INT4_MAX / 4 - 1 plus two subjects and a
    // window stays below 2^30.
    let worst = i64::from(i32::MAX / 4) - 1 + (1 << 28);
    assert!(worst < 1 << 30);
}

// No NCBI counterpart (scheduling only): a subject of the fake tasks below: no result for every
// third oid, an error at `bad`.
fn fake_subject(oid: usize, bad: Option<usize>) -> anyhow::Result<Option<u64>> {
    if Some(oid) == bad {
        anyhow::bail!("subject {oid}");
    }
    Ok((!oid.is_multiple_of(3)).then_some(oid as u64 * 7))
}

// The task of `range` searched in oid order on one thread: its subjects with results up to the
// first error, and the error's oid.
fn searched_serially(
    range: std::ops::Range<usize>,
    bad: Option<usize>,
) -> (Vec<(usize, u64)>, Option<usize>) {
    let mut kept = Vec::new();
    for oid in range {
        match fake_subject(oid, bad) {
            Ok(Some(value)) => kept.push((oid, value)),
            Ok(None) => {}
            Err(_) => return (kept, Some(oid)),
        }
    }
    (kept, None)
}

// The task of `range` searched as the flow across chunks searches it (`XSplit`): its own thread
// searches part 0 and finishes the task, `threads - 1` helpers split it (`run_chunks`'s idle).
// The own thread waits at its first subject until a helper has split the task, so that every
// run with helpers has parts. `leave`: a helper lets go of every other part it takes; `unwind`:
// a helper's first subject unwinds. Checks that no thread holds `W` once the value is returned.
fn searched_in_parts(
    range: std::ops::Range<usize>,
    bad: Option<usize>,
    threads: usize,
    leave: bool,
    unwind: bool,
) -> (Vec<(usize, u64)>, Option<usize>) {
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    use std::sync::Arc;
    let with = Arc::new(range.start);
    let splits = XSplits::new();
    let task = Arc::new(XSplit::new(Arc::clone(&with), range.clone()));
    let (done, split, unwound) = (
        AtomicBool::new(false),
        AtomicUsize::new(0),
        AtomicBool::new(!unwind),
    );
    let first = range.start;
    let subject = |oid: usize| {
        if oid == first && threads > 1 {
            while split.load(Ordering::Acquire) == 0 {
                std::thread::yield_now();
            }
        }
        std::thread::yield_now();
        fake_subject(oid, bad)
    };
    let (kept, error) = std::thread::scope(|scope| {
        for _ in 1..threads {
            scope.spawn(|| {
                while !done.load(Ordering::Acquire) {
                    let Some(task) = splits.widest() else {
                        std::thread::yield_now();
                        continue;
                    };
                    let Some((part, with)) = task.split() else {
                        std::thread::yield_now();
                        continue;
                    };
                    let taken = split.fetch_add(1, Ordering::AcqRel);
                    if leave && taken.is_multiple_of(2) {
                        drop(with);
                        task.leave(part);
                        continue;
                    }
                    let fails = !unwound.swap(true, Ordering::AcqRel);
                    let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        task.search(part, with, |_, oid| {
                            assert!(!fails, "the first subject of a helper unwinds");
                            subject(oid)
                        })
                    }));
                }
            });
        }
        let listed = splits.list(&task);
        task.search(0, Arc::clone(&with), |_, oid| subject(oid));
        let value = task.finish(|part, with| task.search(part, with, |_, oid| subject(oid)));
        assert_eq!(
            Arc::strong_count(&with),
            1,
            "a thread holds W after the task's value"
        );
        drop(listed);
        done.store(true, Ordering::Release);
        value
    });
    (kept, error.map(|(oid, _)| oid))
}

// A task searched in parts on several threads, split while it is searched, with parts let go of
// or unwound and an error anywhere, has the value of the task searched on one thread.
#[test]
fn a_task_searched_in_parts_has_the_value_searched_on_one_thread() {
    let range = 40..240;
    for bad in [None, Some(40), Some(41), Some(139), Some(140), Some(239)] {
        let serial = searched_serially(range.clone(), bad);
        for (threads, leave, unwind, rounds) in [
            (1, false, false, 1),
            (2, false, false, 4),
            (4, false, false, 4),
            (4, true, false, 4),
            (2, false, true, 1),
        ] {
            for _ in 0..rounds {
                assert_eq!(
                    searched_in_parts(range.clone(), bad, threads, leave, unwind),
                    serial,
                    "bad {bad:?}, {threads} threads, leave {leave}, unwind {unwind}"
                );
            }
        }
    }
}
