#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use super::super::SeqRanges;
use super::*;

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn chunk(length: usize) -> SubjectChunk {
    SubjectChunk {
        offset: 0,
        length,
        seq_ranges: SeqRanges::Inline {
            range: (0, length as i32),
        },
        masked: true,
        overlap: 0,
    }
}

/// The batches of `next_chunk_batch` of the chunks of `lengths` with at most `max_jobs` jobs
/// each: per batch the lengths of each job's chunks. Fails if a batch is empty or the chunks
/// come out of order, or if `next_chunk` is called after it ended.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn batches(lengths: &[usize], max_jobs: usize) -> Vec<Vec<Vec<usize>>> {
    let mut source = lengths.iter().enumerate();
    let mut ended = false;
    let (mut chunks, mut job_ends, mut kept) = (Vec::new(), Vec::new(), None);
    let mut found = Vec::new();
    let mut order = Vec::new();
    loop {
        let done = next_chunk_batch(&mut chunks, &mut job_ends, &mut kept, max_jobs, || {
            assert!(!ended, "a chunk asked for after the last");
            let next = source.next().map(|(index, &length)| SubjectChunk {
                offset: index,
                ..chunk(length)
            });
            ended = next.is_none();
            next
        });
        if chunks.is_empty() {
            assert!(done && kept.is_none());
            break;
        }
        assert!(job_ends.len() <= max_jobs && job_ends.last() == Some(&chunks.len()));
        order.extend(chunks.iter().map(|chunk| chunk.offset));
        found.push(
            batch_jobs(&chunks, &job_ends)
                .iter()
                .map(|job| job.iter().map(|chunk| chunk.length).collect())
                .collect(),
        );
        if done {
            assert!(kept.is_none());
            break;
        }
    }
    assert_eq!(order, (0..lengths.len()).collect::<Vec<_>>());
    found
}

// The batches of the pool's chunk jobs (review F4 of M4a-2b, review 2 S2 and T2): jobs are
// runs of consecutive chunks of at most MAX_DBSEQ_LEN letters in all, at least one chunk
// each, and a batch holds up to `max_jobs` of them; the chunk that would start one more job
// is kept for the next batch. A hard-masked subject's short chunks (chunks of no letters
// too) are one job, searched serially; full chunks are a job each, as are the chunks of a
// range over MAX_DBSEQ_LEN letters after a short one (`hard1` of
// `tests/blastn_db_hard_long.rs`: 1,001, 5,000,000 and 299,100 letters).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn chunk_batches_hold_jobs_of_at_most_ncbi_s_chunk_length() {
    const MAX: usize = MAX_DBSEQ_LEN;
    assert_eq!(batches(&[1000, 0, 2000], 4), [vec![vec![1000, 0, 2000]]]);
    assert_eq!(
        batches(&[MAX, MAX, 500_100], 8),
        [vec![vec![MAX], vec![MAX], vec![500_100]]]
    );
    assert_eq!(
        batches(&[MAX - 10, 10, 0, 1], 4),
        [vec![vec![MAX - 10, 10, 0], vec![1]]]
    );
    assert_eq!(
        batches(&[1001, MAX, 299_100], 4),
        [vec![vec![1001], vec![MAX], vec![299_100]]]
    );
    assert!(batches(&[], 4).is_empty());
    // The kept chunk: five jobs at two jobs per batch (two threads' worth of the probe `jb`
    // of review 2 at one thread), the chunk that starts the third job of a batch opens the
    // next one, with the chunks that join it.
    assert_eq!(
        batches(&[MAX, MAX, MAX - 5, 5, 3, MAX, 7], 2),
        [
            vec![vec![MAX], vec![MAX]],
            vec![vec![MAX - 5, 5], vec![3]],
            vec![vec![MAX], vec![7]],
        ]
    );
    assert_eq!(
        batches(&[2, 3, MAX, 4], 1),
        [vec![vec![2, 3]], vec![vec![MAX]], vec![vec![4]]]
    );
    // Random lengths: the jobs are the greedy runs (a chunk opens a new job only when the job
    // before cannot take it), every batch but the last is full.
    let mut seed = 0x9E37_79B9_7F4A_7C15u64;
    let mut next = |bound: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % bound) as usize
    };
    for _ in 0..2000 {
        let lengths: Vec<usize> = (0..next(30))
            .map(|_| match next(4) {
                0 => MAX,
                1 => next(MAX as u64 + 1),
                _ => next(5_000),
            })
            .collect();
        let max_jobs = 1 + next(6);
        let found = batches(&lengths, max_jobs);
        let jobs: Vec<&Vec<usize>> = found.iter().flatten().collect();
        for (index, batch) in found.iter().enumerate() {
            assert!(!batch.is_empty() && batch.len() <= max_jobs);
            assert!(index + 1 == found.len() || batch.len() == max_jobs);
        }
        for (index, job) in jobs.iter().enumerate() {
            let letters: usize = job.iter().sum();
            assert!(job.len() == 1 || letters <= MAX, "{lengths:?}");
            if let Some(following) = jobs.get(index + 1) {
                assert!(letters + following[0] > MAX, "{lengths:?} {max_jobs}");
            }
        }
    }
}

// No NCBI counterpart (X_HITS_MAX, decision X-68-3): a chunk whose list of initial hits is full
// (here this thread's bound of 100, `XHitsMaxGuard`; pushed through `x_push_ungapped`, which
// drops the hits past it) records LOSAT's out-of-memory report, exit status 4, for its subject
// in the batch's error cell and frees the list (`record_full_hit_list`, which `chunk_hsp_list`
// calls before the sort numbers the hits or groups them by query, so for the chunk's sort and the
// query group tasks alike); the cell keeps the first subject by ordinal id, a score
// past the limit included. On the code before the bound the list took all 150 hits, and a list past
// 2^32 hits ended in the sort's panic.
#[test]
fn a_full_list_of_initial_hits_records_the_out_of_memory_report() {
    let _bound = super::super::XHitsMaxGuard::set(100);
    let ctx = QueryContext {
        query_idx: 0,
        frame: 1,
        query_offset: 0,
        len: 1_000,
        masks: Vec::new(),
    };
    let mut hits = Vec::new();
    for index in 0..150 {
        let ungapped = super::super::UngappedData {
            q_start: index,
            s_start: index,
            length: 10,
            score: 20,
        };
        super::super::x_push_ungapped(
            &mut hits,
            UngappedHit::saved(0, &ctx, index, index, &ungapped),
        );
    }
    assert_eq!(hits.len(), 100);
    assert!(x_hits_full(&hits));

    let cell: ErrorCell = std::sync::Mutex::new(None);
    record_full_hit_list(&mut hits, &cell, 7, 0);
    assert_eq!((hits.len(), hits.capacity()), (0, 0), "the list is freed");
    let expected = crate::cli::NativeError::out_of_memory();
    {
        let guard = cell.lock().unwrap();
        let (at, error) = guard.as_ref().expect("recorded ordinal 7");
        assert_eq!(*at, (7, 0));
        let native = error
            .downcast_ref::<crate::cli::NativeError>()
            .expect("LOSAT's out-of-memory report");
        assert_eq!(native.exit, 4);
        assert_eq!(native.message, expected.message);
    }
    // a later subject keeps the first; an earlier one replaces it, and a score past the limit of
    // a later one does not
    record_full_hit_list(&mut Vec::new(), &cell, 9, 0);
    assert_eq!(
        cell.lock().unwrap().as_ref().map(|entry| entry.0),
        Some((7, 0))
    );
    record_full_hit_list(&mut Vec::new(), &cell, 3, 0);
    record_first_error(&cell, (5, 0), score_limit_error());
    assert_eq!(
        cell.lock().unwrap().as_ref().map(|entry| entry.0),
        Some((3, 0))
    );
}

// No NCBI counterpart (review R2 F1 of RG-X C4; origin/dev AGENTS.md rule 8): the error a search
// reports does not depend on the thread count. A subject whose chunk at offset `C` has a score past
// the limit and whose next chunk (offset `2C`) has a full list: the one-thread loop meets the
// score and ends the subject, so the full list is never searched; the threads search the
// batch's chunks before they merge them, so the out-of-memory report of the chunk at `2C` is
// recorded before the score. Both report the score, the first by chunk (`ErrorAt`). Every
// order of recording a set of errors (scores past the limit, full lists, a failed read of a
// subject's masks at offset 0, `read_db_seq_ranges`) keeps the one of the smallest ordinal id and
// chunk offset. On the code before (the first by ordinal id only) the threads' order kept the
// out-of-memory report, exit status 4, where one thread reported the score.
#[test]
fn the_error_reported_is_the_first_chunks_at_any_thread_count() {
    // the second chunk's offset in a long subject (`MAX_DBSEQ_LEN - DBSEQ_CHUNK_OVERLAP`)
    const C: usize = 4_999_900;
    #[derive(Clone, Copy)]
    enum Met {
        Score,
        Full,
        Read,
    }
    let record = |cell: &ErrorCell, (met, s_idx, offset): (Met, usize, usize)| match met {
        Met::Score => record_first_error(cell, (s_idx as u32, offset), score_limit_error()),
        Met::Full => record_full_hit_list(&mut Vec::new(), cell, s_idx, offset),
        Met::Read => record_first_error(
            cell,
            (s_idx as u32, offset),
            anyhow::anyhow!("the masks of {s_idx} were not read"),
        ),
    };
    // the error kept: where, its text, and its exit status where it is LOSAT's own report
    let report = |cell: ErrorCell| {
        let (at, error) = cell.into_inner().unwrap().expect("an error");
        let exit = error
            .downcast_ref::<crate::cli::NativeError>()
            .map(|native| native.exit);
        (at, format!("{error:#}"), exit)
    };
    let one: ErrorCell = std::sync::Mutex::new(None);
    record(&one, (Met::Score, 7, C));
    let threads: ErrorCell = std::sync::Mutex::new(None);
    record(&threads, (Met::Full, 7, 2 * C));
    record(&threads, (Met::Score, 7, C));
    let (one, threads) = (report(one), report(threads));
    assert_eq!(one, threads);
    assert_eq!(one.0, (7, C));
    assert_eq!(one.2, Some(3), "the score, not the out-of-memory report");

    // every order of each set keeps its smallest
    let sets: [(&[(Met, usize, usize)], (u32, usize), Option<i32>); 3] = [
        (
            &[
                (Met::Full, 7, 2 * C),
                (Met::Score, 7, C),
                (Met::Read, 9, 0),
                (Met::Score, 7, 3 * C),
                (Met::Full, 8, C),
            ],
            (7, C),
            Some(3),
        ),
        (
            &[
                (Met::Score, 7, 2 * C),
                (Met::Full, 7, C),
                (Met::Score, 7, 0),
            ],
            (7, 0),
            Some(3),
        ),
        (
            &[(Met::Score, 7, 2 * C), (Met::Full, 7, 0), (Met::Read, 8, 0)],
            (7, 0),
            Some(4),
        ),
    ];
    // every order of `n` errors
    fn orders(n: usize) -> Vec<Vec<usize>> {
        if n == 0 {
            return vec![Vec::new()];
        }
        let mut all = Vec::new();
        for order in orders(n - 1) {
            for at in 0..=order.len() {
                let mut next = order.clone();
                next.insert(at, n - 1);
                all.push(next);
            }
        }
        all
    }
    for (errors, first, exit) in sets {
        let reports: Vec<_> = orders(errors.len())
            .iter()
            .map(|order| {
                let cell: ErrorCell = std::sync::Mutex::new(None);
                for &index in order {
                    record(&cell, errors[index]);
                }
                report(cell)
            })
            .collect();
        assert!(reports.iter().all(|got| *got == reports[0]), "{reports:?}");
        assert_eq!((reports[0].0, reports[0].2), (first, exit));
    }
}
