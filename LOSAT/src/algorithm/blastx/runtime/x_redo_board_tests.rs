//! Unit tests for BLASTX's layer on the look-ahead board (`XRedoBoard`): per-thread `KappaState`
//! workers and their release at a batch's end. The board's own tests (scheduling, holds, help in
//! `Ahead::take_or`, panics) are `utils/xahead_board_tests.rs`.

use super::XRedoBoard;
use std::sync::{Arc, Barrier};

fn test_pool(threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap()
}

fn new_board() -> Arc<XRedoBoard> {
    Arc::new(XRedoBoard::new())
}

#[test]
fn per_thread_slots_keep_workers_pinned_without_migration() {
    use crate::algorithm::blastx::input::FastaRecord;
    use crate::algorithm::blastx::kappa::KappaState;
    use crate::algorithm::blastx::parameters::score_block;
    use crate::algorithm::blastx::query_setup::prepare_queries;
    use crate::algorithm::blastx::stage_c_tests::options;

    let mut opts = options();
    opts.gapped = true;
    opts.composition = 2;
    let rec = FastaRecord {
        internal_id: "q0".to_string(),
        title: b"q0".to_vec(),
        sequence: b"ATGGCTAGCATGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG".to_vec(),
        lowercase_masks: Vec::new(),
        source: None,
        around: None,
        skipped: None,
    };
    let batch = prepare_queries(&[rec], &opts).unwrap();
    let full = score_block(&batch);
    let make_state = || KappaState::new(&batch, &full, &opts).unwrap();

    let pool = test_pool(2);
    let board = new_board();
    let template = make_state().x_template();
    let borrow_ptr = |on_hold: Option<&Barrier>| -> usize {
        let mut worker = board.take_worker(&template);
        if let Some(barrier) = on_hold {
            barrier.wait();
        }
        worker.as_mut() as *mut KappaState as usize
    };

    pool.install(|| {
        let tid0 = rayon::current_thread_index().unwrap();
        board.seed_thread_worker(make_state());
        let ptr0_first = borrow_ptr(None);
        // Seeding a second state on the same thread must keep the existing slot worker.
        board.seed_thread_worker(make_state());
        let ptr0_second = borrow_ptr(None);
        assert_eq!(ptr0_first, ptr0_second);

        // Concurrent checkouts on both pool threads must pin each thread to its own worker pointer.
        let gate = Barrier::new(2);
        let run_pinned = || {
            let p1 = borrow_ptr(Some(&gate));
            let p2 = borrow_ptr(None);
            (rayon::current_thread_index().unwrap(), p1, p2)
        };
        let (a_ptrs, b_ptrs) = rayon::join(run_pinned, run_pinned);
        assert_ne!(a_ptrs.0, b_ptrs.0);
        assert_eq!(a_ptrs.1, a_ptrs.2);
        assert_eq!(b_ptrs.1, b_ptrs.2);
        assert_ne!(a_ptrs.1, b_ptrs.1);
        if a_ptrs.0 == tid0 {
            assert_eq!(a_ptrs.1, ptr0_first);
        } else {
            assert_eq!(b_ptrs.1, ptr0_first);
        }
        assert!(board.x_off_slots().is_empty());
    });
}

#[test]
fn released_batch_lets_pooled_workers_drop_its_query_infos() {
    use crate::algorithm::blastx::input::FastaRecord;
    use crate::algorithm::blastx::kappa::KappaState;
    use crate::algorithm::blastx::parameters::score_block;
    use crate::algorithm::blastx::query_setup::prepare_queries;
    use crate::algorithm::blastx::stage_c_tests::options;

    let mut opts = options();
    opts.gapped = true;
    opts.composition = 2;
    let rec = FastaRecord {
        internal_id: "q0".to_string(),
        title: b"q0".to_vec(),
        sequence: b"ATGGCTAGCATGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG".to_vec(),
        lowercase_masks: Vec::new(),
        source: None,
        around: None,
        skipped: None,
    };
    let batch = prepare_queries(&[rec], &opts).unwrap();
    let full = score_block(&batch);
    let make_state = || KappaState::new(&batch, &full, &opts).unwrap();

    let pool = test_pool(2);
    let board = new_board();
    // Two batches of one run: `ended` ends, `running` goes on.
    let ended = make_state().x_template();
    let running = make_state().x_template();
    assert_eq!(ended.x_infos_holders(), 1);
    pool.install(|| {
        board.seed_thread_worker(make_state());
        drop(board.take_worker(&ended));
        assert_eq!(
            ended.x_infos_holders(),
            2,
            "the pooled worker keeps the batch bound"
        );
        // A worker off the thread slots (the fallback list) is released too.
        board
            .x_off_slots()
            .push(super::super::XKappaWorker(ended.build()));
        assert_eq!(ended.x_infos_holders(), 3);
        board
            .x_off_slots()
            .push(super::super::XKappaWorker(running.build()));
        assert_eq!(running.x_infos_holders(), 2);

        board.x_release_batch(&ended);
        assert_eq!(
            ended.x_infos_holders(),
            1,
            "only the batch's own template is left"
        );
        assert_eq!(
            running.x_infos_holders(),
            2,
            "another batch's worker keeps its binding"
        );

        // The released worker is rebound before its next match.
        let mut worker = board.take_worker(&running);
        let _ = worker.as_mut();
        assert_eq!(running.x_infos_holders(), 3);
    });
}
