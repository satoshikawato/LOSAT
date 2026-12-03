use super::*;

fn record(letters: usize) -> FastaRecord {
    FastaRecord {
        internal_id: String::new(),
        title: Vec::new(),
        sequence: vec![b'A'; letters],
        lowercase_masks: Vec::new(),
        source: None,
        around: None,
        skipped: None,
    }
}

/// One unit's result for `queries` queries, skipped or not.
fn unit_results(queries: usize, skipped: bool) -> Vec<BatchResults> {
    let records: Vec<_> = (0..queries).map(|_| record(30)).collect();
    vec![BatchResults {
        query_ordinal: 0,
        in_report_order: false,
        queries: vec![Vec::new(); queries],
        prepared: super::super::query_setup::prepare_queries(
            &records,
            &super::super::stage_c_tests::options(),
        )
        .unwrap(),
        parameters: Vec::new(),
        search_skipped: skipped,
        request_space: None,
        unlisted: Vec::new(),
        unlisted_subject_row_throws: false,
        shown: Vec::new(),
        gapped_k: None,
        fetched_utf8: None,
    }]
}

/// A reader batch (any `BATCH_SIZE`) is split into units that end at the first query that brings
/// them to 10002 letters, as a run without `BATCH_SIZE` batches its queries; the last unit is
/// marked, and the units cover the batch in order; each takes one place in the flow.
#[test]
fn a_reader_batch_is_split_into_units_of_10002_letters() {
    let batch = [4000, 4000, 4000, 100, 10002, 5, 20000, 1]
        .map(record)
        .to_vec();
    let options = super::super::stage_c_tests::options();
    let subjects: Subjects<'_> = (&batch[..1]).into();
    let units = XUnit::split(batch.clone(), &options, subjects, false, None);
    let ranges: Vec<_> = units.iter().map(|unit| unit.range.clone()).collect();
    // 4000 + 4000 + 4000 reaches 10002 at the third record; 100 + 10002 at the fifth;
    // 5 + 20000 at the seventh; the rest is the last unit.
    assert_eq!(ranges, vec![0..3, 3..5, 5..7, 7..8]);
    assert_eq!(
        units.iter().map(|unit| unit.last).collect::<Vec<_>>(),
        [false, false, false, true]
    );
    assert_eq!(units[1].queries().len(), 2);
    // A reader batch whose last query is the first to bring it to 10002 letters (the default,
    // or a smaller `BATCH_SIZE`) is one unit.
    let small = XUnit::split(batch[..3].to_vec(), &options, subjects, false, None);
    assert_eq!(small.len(), 1);
    assert!(small[0].last);
    assert!(units.iter().chain(&small).all(|unit| unit.places == 1));
}

/// A reader batch searched whole (`query_setup::searches_batch_whole`, here `-use_sw_tback`) is
/// one unit that takes the places of the units the split would make of it in the flow
/// (`XUnit::places`, line NP item M4b-3b fix round 6); a batch the split leaves whole takes one.
#[test]
fn a_reader_batch_searched_whole_takes_the_places_of_its_units() {
    let batch = [4000, 4000, 4000, 100, 10002, 5, 20000, 1]
        .map(record)
        .to_vec();
    let mut options = super::super::stage_c_tests::options();
    options.use_sw_tback = true;
    let subjects: Subjects<'_> = (&batch[..1]).into();
    let whole = XUnit::split(batch.clone(), &options, subjects, false, None);
    assert_eq!(whole.len(), 1);
    assert_eq!(whole[0].range, 0..8);
    assert!(whole[0].last);
    assert_eq!(whole[0].places, 4);
    let small = XUnit::split(batch[..3].to_vec(), &options, subjects, false, None);
    assert_eq!((small.len(), small[0].places), (1, 1));
}

/// A unit whose phase 1 did not end with a preparation (it failed) is prepared again with
/// the reader batch's layout, so its error is the batch's: here a batch without a valid
/// context, whose two empty records are in different units.
#[test]
fn a_unit_without_its_phase_1_fails_as_its_reader_batch() {
    let batch: Vec<_> = [0]
        .into_iter()
        .chain([2; 5001])
        .chain([0])
        .map(record)
        .collect();
    let options = super::super::stage_c_tests::options();
    let subjects: Subjects<'_> = (&batch[1..2]).into();
    let units = XUnit::split(batch.clone(), &options, subjects, false, None);
    assert_eq!(units.len(), 2);
    for unit in &units {
        let error = unit
            .take_prep(&options, subjects)
            .err()
            .expect("a reader batch without a valid context");
        assert_eq!(
            error.to_string(),
            "Warning: Sequence contains no data ".repeat(2)
        );
    }
}

/// The results of the units become the reader batch's at its last unit: ordinals count from
/// the batch's first query, and a unit with no valid context is skipped only when no unit
/// had one.
#[test]
fn the_units_results_are_the_reader_batchs() {
    let mut pending = ReaderBatchResults::default();
    assert!(pending.add(0, false, unit_results(3, false)).is_none());
    assert!(pending.add(3, false, unit_results(1, true)).is_none());
    let results = pending.add(4, true, unit_results(2, false)).unwrap();
    let ordinals: Vec<_> = results.iter().map(|r| r.query_ordinal).collect();
    assert_eq!(ordinals, [0, 3, 4]);
    assert!(results.iter().all(|r| !r.search_skipped));
    // Nothing is left for the next reader batch, and a batch of skipped units is skipped.
    let results = pending
        .add(0, false, unit_results(1, true))
        .or_else(|| pending.add(1, true, unit_results(1, true)))
        .unwrap();
    assert_eq!(results.len(), 2);
    assert!(results.iter().all(|r| r.search_skipped));
}

/// A unit of several places gives them back when its scan ends (`x_flow`, line NP item M4b-3b fix
/// round 8): three reader batches of 4 places each on 4 places are scanned one at a time, the next
/// one's search starts during the batch end of the one before it (each batch end here waits for
/// it), and the reports are written in the reader's order.
#[test]
fn a_unit_gives_back_its_places_when_its_scan_ends() {
    use std::sync::{Condvar, Mutex};
    const UNITS: usize = 3;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("a pool of 4 threads");
    let batches: Vec<Vec<FastaRecord>> = (0..UNITS)
        .map(|index| {
            let mut query = record(30);
            query.internal_id = index.to_string();
            vec![query]
        })
        .collect();
    // The units whose search started, and the number whose scan has not ended.
    let started = (Mutex::new((Vec::<usize>::new(), 0usize)), Condvar::new());
    let written = Mutex::new(Vec::<usize>::new());
    let result = pool.install(|| {
        let split = |queries: Vec<FastaRecord>, _: Option<usize>| {
            let len = queries.len();
            vec![XUnit {
                batch: std::sync::Arc::new(queries),
                range: 0..len,
                last: true,
                places: 4,
                prep: None,
            }]
        };
        let prepare = |_: &[FastaRecord],
                       _: Option<&std::sync::Arc<ReaderBatchShape>>|
         -> Result<UnitPrep> { unreachable!("no unit is prepared ahead") };
        let search = |unit: &XUnit, _alone: bool, scan_end: &dyn Fn()| {
            let index: usize = unit.batch[0].internal_id.parse().expect("a unit's number");
            let (lock, wake) = &started;
            {
                let mut state = lock.lock().expect("the units started");
                state.0.push(index);
                state.1 += 1;
                assert_eq!(state.1, 1, "unit {index} scans beside another");
                wake.notify_all();
            }
            lock.lock().expect("the units started").1 -= 1;
            scan_end();
            if index + 1 < UNITS {
                let state = lock.lock().expect("the units started");
                let (state, waited) = wake
                    .wait_timeout_while(state, std::time::Duration::from_secs(60), |state| {
                        !state.0.contains(&(index + 1))
                    })
                    .expect("the units started");
                drop(state);
                assert!(
                    !waited.timed_out(),
                    "unit {} waited for the batch end of unit {index}",
                    index + 1
                );
            }
            Ok(unit_results(1, false))
        };
        // The reader batches, one per call (records in memory: no read waits).
        struct Batches<'b>(std::slice::Iter<'b, Vec<FastaRecord>>, Vec<FastaRecord>);
        impl NextBatch<FastaRecord> for Batches<'_> {
            fn next_batch(
                &mut self,
                _: usize,
                _: &mut dyn FnMut(&[u8]) -> Result<()>,
                _: Wait<'_>,
            ) -> Result<Option<&[FastaRecord]>> {
                match self.0.next() {
                    Some(batch) => {
                        self.1 = batch.clone();
                        Ok(Some(&self.1))
                    }
                    None => Ok(None),
                }
            }

            fn take_batch(&mut self) -> Vec<FastaRecord> {
                std::mem::take(&mut self.1)
            }
        }
        let mut reader = Batches(batches.iter(), Vec::new());
        x_flow(
            2 * UNITS,
            0,
            usize::MAX,
            4,
            None,
            QueryReader::Records(&mut reader),
            1,
            Box::new(|_| 1),
            &mut crate::blastinput::batch_reader::no_wait,
            false,
            &split,
            &prepare,
            &search,
            &mut |batch: &[FastaRecord], _, _, results: Result<Vec<BatchResults>>| {
                results?;
                let index = batch[0].internal_id.parse().expect("a unit's number");
                written.lock().expect("the units written").push(index);
                Ok(())
            },
            &mut |_: &[u8]| Ok(()),
        )
    });
    result.expect("the flow's run");
    assert_eq!(*written.lock().unwrap(), [0, 1, 2]);
    assert_eq!(started.0.lock().unwrap().0, [0, 1, 2]);
}

/// The batch with which the reader's thread saw the input's end is searched alone (with the pool
/// inside, as the input's last batches are), also while its `End` has not come: the reader's next
/// read here gives the end only once the unit's search has started, so that the flow, which holds
/// the unit for its `lookahead` followers, finds no search running and the reader below its bound
/// (the idle rule, which spawns the held units as the others are) before the `End` can come.
#[test]
fn the_batch_read_with_the_inputs_end_is_searched_alone_before_its_end_comes() {
    use std::sync::{Arc, Condvar, Mutex};
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .expect("a pool of 2 threads");
    // Whether the unit's search started, and how (alone or not).
    let started = Arc::new((Mutex::new(None::<bool>), Condvar::new()));
    // One reader batch, read with the input's end; the next read waits for the search.
    struct LastBatch {
        batch: Vec<FastaRecord>,
        given: bool,
        started: Arc<(Mutex<Option<bool>>, Condvar)>,
    }
    impl NextBatch<FastaRecord> for LastBatch {
        fn next_batch(
            &mut self,
            _: usize,
            _: &mut dyn FnMut(&[u8]) -> Result<()>,
            _: Wait<'_>,
        ) -> Result<Option<&[FastaRecord]>> {
            if !std::mem::replace(&mut self.given, true) {
                return Ok(Some(&self.batch));
            }
            let (lock, wake) = &*self.started;
            let state = lock.lock().expect("the search's start");
            let (state, waited) = wake
                .wait_timeout_while(state, std::time::Duration::from_secs(60), |state| {
                    state.is_none()
                })
                .expect("the search's start");
            drop(state);
            assert!(
                !waited.timed_out(),
                "the unit was not searched before the end"
            );
            Ok(None)
        }

        fn take_batch(&mut self) -> Vec<FastaRecord> {
            std::mem::take(&mut self.batch)
        }

        fn ends_reading(&mut self) -> bool {
            self.given
        }
    }
    let reader = LastBatch {
        batch: vec![record(30)],
        given: false,
        started: Arc::clone(&started),
    };
    let result = pool.install(|| {
        let split = |queries: Vec<FastaRecord>, _: Option<usize>| {
            let len = queries.len();
            vec![XUnit {
                batch: std::sync::Arc::new(queries),
                range: 0..len,
                last: true,
                places: 1,
                prep: None,
            }]
        };
        let prepare = |_: &[FastaRecord],
                       _: Option<&std::sync::Arc<ReaderBatchShape>>|
         -> Result<UnitPrep> { unreachable!("no unit is prepared ahead") };
        let search = |_: &XUnit, alone: bool, scan_end: &dyn Fn()| {
            let (lock, wake) = &*started;
            *lock.lock().expect("the search's start") = Some(alone);
            wake.notify_all();
            scan_end();
            Ok(unit_results(1, false))
        };
        x_flow(
            4,
            2,
            usize::MAX,
            2,
            None,
            QueryReader::Input(Box::new(reader)),
            1,
            Box::new(|_| 1),
            &mut crate::blastinput::batch_reader::no_wait,
            false,
            &split,
            &prepare,
            &search,
            &mut |_: &[FastaRecord], _, _, results: Result<Vec<BatchResults>>| results.map(drop),
            &mut |_: &[u8]| Ok(()),
        )
    });
    result.expect("the flow's run");
    assert_eq!(*started.0.lock().unwrap(), Some(true), "searched alone");
}

/// The units spawned while the flow is idle (nothing to write, no search running, the reader
/// reading on below its bound) are searched alone, with the pool inside, as the input's last units
/// are: the reader's second read here gives the input's last batch only once a search has started,
/// so that the first batch's unit, held for its `lookahead` followers, is spawned by the idle rule
/// before its follower is read. Both units of this input of fewer batches than threads are
/// searched alone (the tail), not the first on one thread while the other threads idle.
#[test]
fn a_unit_spawned_before_its_followers_are_read_is_searched_alone() {
    use std::sync::{Arc, Condvar, Mutex};
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .expect("a pool of 2 threads");
    // The units' searches as they started: the unit's query id, and whether it was searched alone.
    let started = Arc::new((Mutex::new(Vec::<(String, bool)>::new()), Condvar::new()));
    // Two reader batches; the read of the second (the input's last) waits for a search's start.
    struct TwoBatches {
        batches: std::vec::IntoIter<Vec<FastaRecord>>,
        batch: Vec<FastaRecord>,
        reads: usize,
        started: Arc<(Mutex<Vec<(String, bool)>>, Condvar)>,
    }
    impl NextBatch<FastaRecord> for TwoBatches {
        fn next_batch(
            &mut self,
            _: usize,
            _: &mut dyn FnMut(&[u8]) -> Result<()>,
            _: Wait<'_>,
        ) -> Result<Option<&[FastaRecord]>> {
            self.reads += 1;
            if self.reads == 2 {
                let (lock, wake) = &*self.started;
                let state = lock.lock().expect("the searches' starts");
                let (state, waited) = wake
                    .wait_timeout_while(state, std::time::Duration::from_secs(60), |state| {
                        state.is_empty()
                    })
                    .expect("the searches' starts");
                drop(state);
                assert!(
                    !waited.timed_out(),
                    "no unit was searched before its follower was read"
                );
            }
            Ok(self.batches.next().map(|batch| {
                self.batch = batch;
                &self.batch[..]
            }))
        }

        fn take_batch(&mut self) -> Vec<FastaRecord> {
            std::mem::take(&mut self.batch)
        }

        fn ends_reading(&mut self) -> bool {
            self.reads == 2
        }
    }
    let batches: Vec<Vec<FastaRecord>> = (0..2)
        .map(|index| {
            let mut query = record(30);
            query.internal_id = index.to_string();
            vec![query]
        })
        .collect();
    let reader = TwoBatches {
        batches: batches.into_iter(),
        batch: Vec::new(),
        reads: 0,
        started: Arc::clone(&started),
    };
    let result = pool.install(|| {
        let split = |queries: Vec<FastaRecord>, _: Option<usize>| {
            let len = queries.len();
            vec![XUnit {
                batch: std::sync::Arc::new(queries),
                range: 0..len,
                last: true,
                places: 1,
                prep: None,
            }]
        };
        let prepare = |_: &[FastaRecord],
                       _: Option<&std::sync::Arc<ReaderBatchShape>>|
         -> Result<UnitPrep> { unreachable!("no unit is prepared ahead") };
        let search = |unit: &XUnit, alone: bool, scan_end: &dyn Fn()| {
            let (lock, wake) = &*started;
            let id = unit.queries()[0].internal_id.clone();
            lock.lock().expect("the searches' starts").push((id, alone));
            wake.notify_all();
            scan_end();
            Ok(unit_results(1, false))
        };
        x_flow(
            4,
            2,
            usize::MAX,
            2,
            None,
            QueryReader::Input(Box::new(reader)),
            1,
            Box::new(|_| 1),
            &mut crate::blastinput::batch_reader::no_wait,
            false,
            &split,
            &prepare,
            &search,
            &mut |_: &[FastaRecord], _, _, results: Result<Vec<BatchResults>>| results.map(drop),
            &mut |_: &[u8]| Ok(()),
        )
    });
    result.expect("the flow's run");
    let mut started = started.0.lock().unwrap().clone();
    started.sort();
    assert_eq!(
        started,
        [("0".to_string(), true), ("1".to_string(), true)],
        "both units searched alone"
    );
}

/// Splits `queries` into one unit per record, each taking one place with no phase-1 preparation.
fn split_one_per_record(queries: Vec<FastaRecord>, _: Option<usize>) -> Vec<XUnit> {
    let count = queries.len();
    let batch = std::sync::Arc::new(queries);
    (0..count)
        .map(|index| XUnit {
            batch: std::sync::Arc::clone(&batch),
            range: index..index + 1,
            last: index + 1 == count,
            places: 1,
            prep: None,
        })
        .collect()
}

fn unused_prepare(
    _: &[FastaRecord],
    _: Option<&std::sync::Arc<ReaderBatchShape>>,
) -> Result<UnitPrep> {
    unreachable!("no unit is prepared ahead")
}

fn numbered_records(range: std::ops::Range<usize>) -> Vec<FastaRecord> {
    range
        .map(|index| {
            let mut query = record(30);
            query.internal_id = index.to_string();
            query
        })
        .collect()
}

type StartedEntry = (String, bool, usize);
type StartedLog = std::sync::Arc<(std::sync::Mutex<Vec<StartedEntry>>, std::sync::Condvar)>;

fn wait_started(
    started: &StartedLog,
    timeout: std::time::Duration,
    done: impl Fn(&[StartedEntry]) -> bool,
    msg: &str,
) {
    let (lock, wake) = &**started;
    let state = lock.lock().expect("the searches' starts");
    let (state, waited) = wake
        .wait_timeout_while(state, timeout, |s| !done(s))
        .expect("the searches' starts");
    drop(state);
    assert!(!waited.timed_out(), "{msg}");
}

/// A mock reader yielding predetermined batches; when `wait_on_read` is
/// `Some((n, min_started, timeout, started))`, the `n`-th read waits up to `timeout` until at least
/// `min_started` searches have recorded their start in `started`. When `fork_before_read` is
/// `Some((n, fork))`, `if_unreadable` returns `Some(fork)` right before the `n`-th read.
struct ScriptedBatches {
    batches: std::vec::IntoIter<Vec<FastaRecord>>,
    batch: Vec<FastaRecord>,
    reads: usize,
    total: usize,
    wait_on_read: Option<(usize, usize, std::time::Duration, StartedLog)>,
    fork_before_read: Option<(usize, Vec<Vec<FastaRecord>>)>,
    reads_taken: Option<std::sync::Arc<(std::sync::Mutex<usize>, std::sync::Condvar)>>,
}

impl ScriptedBatches {
    fn new(
        batches: Vec<Vec<FastaRecord>>,
        wait_on_read: Option<(usize, usize, std::time::Duration, StartedLog)>,
    ) -> Self {
        let total = batches.len();
        Self {
            batches: batches.into_iter(),
            batch: Vec::new(),
            reads: 0,
            total,
            wait_on_read,
            fork_before_read: None,
            reads_taken: None,
        }
    }

    fn with_fork_before_read(mut self, read: usize, fork_batches: Vec<Vec<FastaRecord>>) -> Self {
        self.fork_before_read = Some((read, fork_batches));
        self
    }

    fn with_reads_taken(
        mut self,
        reads_taken: std::sync::Arc<(std::sync::Mutex<usize>, std::sync::Condvar)>,
    ) -> Self {
        self.reads_taken = Some(reads_taken);
        self
    }
}

impl NextBatch<FastaRecord> for ScriptedBatches {
    fn waits_before_next(&self) -> bool {
        self.fork_before_read
            .as_ref()
            .is_some_and(|(target, _)| self.reads + 1 == *target)
    }

    fn if_unreadable(&self) -> Option<Box<dyn NextBatch<FastaRecord> + Send>> {
        self.fork_before_read
            .as_ref()
            .filter(|(target, _)| self.reads + 1 == *target)
            .map(|(_, fork_batches)| {
                Box::new(ScriptedBatches::new(fork_batches.clone(), None))
                    as Box<dyn NextBatch<FastaRecord> + Send>
            })
    }

    fn next_batch(
        &mut self,
        _: usize,
        _: &mut dyn FnMut(&[u8]) -> Result<()>,
        _: Wait<'_>,
    ) -> Result<Option<&[FastaRecord]>> {
        self.reads += 1;
        if let Some((target, min_started, timeout, started)) = &self.wait_on_read {
            if self.reads == *target {
                wait_started(
                    started,
                    *timeout,
                    |s| s.len() >= *min_started,
                    "expected searches did not start before the next read",
                );
            }
        }
        Ok(self.batches.next().map(|batch| {
            self.batch = batch;
            &self.batch[..]
        }))
    }

    fn take_batch(&mut self) -> Vec<FastaRecord> {
        let batch = std::mem::take(&mut self.batch);
        if let Some(counter) = &self.reads_taken {
            let mut n = counter.0.lock().expect("reads_taken lock");
            *n += 1;
            counter.1.notify_all();
        }
        batch
    }

    fn ends_reading(&mut self) -> bool {
        self.reads == self.total
    }
}

fn run_recorded_flow_with_wait(
    threads: usize,
    bound: usize,
    lookahead: usize,
    reader: ScriptedBatches,
    wait: &mut (dyn FnMut() -> Result<bool> + Send),
    started: &StartedLog,
    after_start: &(dyn Fn(&str, usize, &StartedLog) + Sync),
) -> (Vec<StartedEntry>, Vec<String>) {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("a test pool");
    let written_count = AtomicUsize::new(0);
    let mut written_ids = Vec::new();
    let result = pool.install(|| {
        let search = |unit: &XUnit, alone: bool, scan_end: &dyn Fn()| {
            let id = unit.queries()[0].internal_id.clone();
            let order = {
                let mut state = started.0.lock().expect("the searches' starts");
                state.push((id.clone(), alone, written_count.load(Ordering::Acquire)));
                let order = state.len();
                started.1.notify_all();
                order
            };
            after_start(&id, order, started);
            scan_end();
            Ok(unit_results(1, false))
        };
        x_flow(
            bound,
            lookahead,
            usize::MAX,
            threads,
            None,
            QueryReader::Input(Box::new(reader)),
            1,
            Box::new(|queries| queries.len()),
            wait,
            true,
            &split_one_per_record,
            &unused_prepare,
            &search,
            &mut |queries: &[FastaRecord], start, _, results: Result<Vec<BatchResults>>| {
                results?;
                written_ids.push(queries[start].internal_id.clone());
                written_count.fetch_add(1, Ordering::Release);
                Ok(())
            },
            &mut |_: &[u8]| Ok(()),
        )
    });
    result.expect("the flow's run");
    let mut out = started.0.lock().unwrap().clone();
    out.sort_by_key(|(id, _, _)| id.parse::<usize>().unwrap_or(usize::MAX));
    (out, written_ids)
}

fn run_recorded_flow(
    threads: usize,
    bound: usize,
    lookahead: usize,
    reader: ScriptedBatches,
    started: &StartedLog,
    after_start: &(dyn Fn(&str, usize, &StartedLog) + Sync),
) -> (Vec<StartedEntry>, Vec<String>) {
    run_recorded_flow_with_wait(
        threads,
        bound,
        lookahead,
        reader,
        &mut crate::blastinput::batch_reader::no_wait,
        started,
        after_start,
    )
}

/// Only the final `lookahead` units of a multi-unit last reader batch are searched alone: the
/// earlier units of the same batch have at least `lookahead` followers and are spawned normally
/// before `held.ended` is set at the end of the batch.
#[test]
fn only_the_last_lookahead_units_of_a_multi_unit_last_batch_are_searched_alone() {
    let reader = ScriptedBatches::new(vec![numbered_records(0..6)], None);
    let (recorded, _) = run_recorded_flow(2, 16, 2, reader, &StartedLog::default(), &|_, _, _| {});
    let alone_only: Vec<_> = recorded
        .into_iter()
        .map(|(id, alone, _)| (id, alone))
        .collect();
    assert_eq!(
        alone_only,
        [
            ("0".to_string(), false),
            ("1".to_string(), false),
            ("2".to_string(), false),
            ("3".to_string(), false),
            ("4".to_string(), true),
            ("5".to_string(), true),
        ],
        "only the last lookahead units of a multi-unit last batch are searched alone"
    );
}

/// When the idle rule fires with several units held, only the front unit is spawned alone; the
/// remaining held units stay for their `lookahead` followers so that once more batches arrive they
/// are spawned normally instead of all flushing into parallel pool-inside searches at once.
#[test]
fn an_idle_flow_spawns_only_the_first_held_unit_alone() {
    let started: StartedLog = Default::default();
    let reader = ScriptedBatches::new(
        vec![numbered_records(0..2), numbered_records(2..4)],
        Some((
            2,
            1,
            std::time::Duration::from_secs(60),
            std::sync::Arc::clone(&started),
        )),
    );
    // Keep unit 0 live until unit 1 starts so unit 1 is released by the follower batch's lookahead
    // rather than a second idle trigger after unit 0 finishes.
    let (recorded, _) = run_recorded_flow(3, 8, 2, reader, &started, &|id, _, log| {
        if id == "0" {
            wait_started(
                log,
                std::time::Duration::from_secs(60),
                |s| s.iter().any(|(other, _, _)| other == "1"),
                "unit 1 did not start while unit 0 ran",
            );
        }
    });
    let alone_only: Vec<_> = recorded
        .into_iter()
        .map(|(id, alone, _)| (id, alone))
        .collect();
    assert_eq!(
        alone_only,
        [
            ("0".to_string(), true),
            ("1".to_string(), false),
            ("2".to_string(), true),
            ("3".to_string(), true),
        ],
        "only the front held unit is spawned alone on idle"
    );
}

/// A reader batch with more units than `bound` enters the flow one unit at a time while fewer than
/// `bound` units are unwritten, so every unit starts with `index < written + bound` instead of
/// flooding the pool with all units of the batch at once.
#[test]
fn a_reader_batch_enters_the_flow_one_unit_at_a_time_below_the_bound() {
    let bound = 4;
    let lookahead = 1;
    let started: StartedLog = Default::default();
    let reader = ScriptedBatches::new(
        vec![numbered_records(0..12), numbered_records(12..14)],
        None,
    );
    let (recorded, written_ids) =
        run_recorded_flow(2, bound, lookahead, reader, &started, &|_, order, log| {
            if order == 1 {
                wait_started(
                    log,
                    std::time::Duration::from_secs(10),
                    |s| s.len() >= bound - lookahead,
                    "other units within the bound did not start while the first unit waited",
                );
            }
        });
    assert_eq!(
        written_ids,
        (0..14).map(|i| i.to_string()).collect::<Vec<_>>(),
        "all 14 units must be written in order"
    );
    assert_eq!(recorded.len(), 14);
    for (id, _, written_at_start) in &recorded {
        let index: usize = id.parse().expect("numeric unit id");
        assert!(
            index < written_at_start + bound,
            "unit {index} started with only {written_at_start} written (bound {bound}): {recorded:?}"
        );
    }
}

/// Once the reader delivers the batch with which it saw the input's end (`ends_reading` true),
/// worker 0 helps the pool instead of sleeping in `recv()` waiting for `ReadEvent::End`.
#[test]
fn the_loop_helps_the_pool_once_the_last_batch_is_read() {
    let started: StartedLog = Default::default();
    let reader = ScriptedBatches::new(
        vec![numbered_records(0..2)],
        Some((
            2,
            2,
            std::time::Duration::from_secs(10),
            std::sync::Arc::clone(&started),
        )),
    );
    let (recorded, written_ids) = run_recorded_flow(2, 8, 2, reader, &started, &|_, order, log| {
        if order == 1 {
            wait_started(
                log,
                std::time::Duration::from_secs(10),
                |s| s.len() >= 2,
                "the loop slept in recv() instead of helping run the second unit",
            );
        }
    });
    assert_eq!(written_ids, ["0", "1"]);
    let alone_only: Vec<_> = recorded
        .into_iter()
        .map(|(id, alone, _)| (id, alone))
        .collect();
    assert_eq!(
        alone_only,
        [("0".to_string(), true), ("1".to_string(), true)],
        "both units of the last batch searched alone"
    );
}

/// When a `ReadEvent::Wait` fails behind a reader batch with more units than `bound`, both the
/// units already entered after that wait and the units still waiting in the loop's FIFO are
/// dropped, and the reader fork taken at that wait reads on in place.
#[test]
fn a_failed_wait_drops_units_waiting_to_enter_the_flow() {
    let started: StartedLog = Default::default();
    let reader = ScriptedBatches::new(vec![numbered_records(0..1), numbered_records(1..11)], None)
        .with_fork_before_read(2, vec![numbered_records(100..101)]);
    let mut waits = 0usize;
    let mut wait = || {
        waits += 1;
        Ok(waits == 1)
    };
    let (recorded, written_ids) =
        run_recorded_flow_with_wait(2, 4, 1, reader, &mut wait, &started, &|id, _, log| {
            if id == "0" {
                // Wait until a unit of the second batch has entered and started, guaranteeing
                // that the second batch's remaining units (4..11) are waiting in the FIFO when
                // unit 0 finishes and the wait fails.
                wait_started(
                    log,
                    std::time::Duration::from_secs(10),
                    |s| s.iter().any(|(other, _, _)| other != "0"),
                    "no unit of the second batch started before unit 0 finished",
                );
            }
        });
    assert_eq!(
        waits, 2,
        "initial wait plus the wait before the second batch"
    );
    assert_eq!(
        written_ids,
        ["0", "100"],
        "units after the failed wait must be dropped and replaced by the fork"
    );
    for (id, _, _) in &recorded {
        let index: usize = id.parse().expect("numeric unit id");
        assert!(
            !(4..11).contains(&index),
            "waiting FIFO unit {index} must not be searched after a failed wait: {recorded:?}"
        );
    }
}

/// In steady state (after writing unit 0 at `bound`), batch `bound` is already read and waiting
/// in `state.pending`, so `enter()` keeps `in_flight == bound` and the loop does not sleep in
/// `recv()` waiting for the next read: worker 0 immediately helps run unit 2 while worker 1 is
/// busy in unit 1 and read 6 is blocked on unit 2 starting.
#[test]
fn the_loop_does_not_sleep_in_recv_in_steady_state() {
    use std::sync::{Arc, Condvar, Mutex};
    let bound = 4;
    let lookahead = 1;
    let started: StartedLog = Default::default();
    let reads_taken = Arc::new((Mutex::new(0usize), Condvar::new()));
    let batches: Vec<Vec<FastaRecord>> = (0..7).map(|i| numbered_records(i..i + 1)).collect();
    // Read 6 (batch 5) blocks until at least 3 units (0, 1, 2) have started.
    let reader = ScriptedBatches::new(
        batches,
        Some((
            6,
            3,
            std::time::Duration::from_secs(5),
            Arc::clone(&started),
        )),
    )
    .with_reads_taken(Arc::clone(&reads_taken));
    let reads_for_search = Arc::clone(&reads_taken);
    let (_, written_ids) =
        run_recorded_flow(2, bound, lookahead, reader, &started, &move |id, _, log| {
            if id == "0" {
                // Wait until the reader has taken `bound + 1 = 5` batches before unit 0 finishes:
                // fails deterministically when the reader stops at `bound = 4`.
                let (lock, wake) = &*reads_for_search;
                let guard = lock.lock().expect("reads_taken lock");
                let (guard, waited) = wake
                    .wait_timeout_while(guard, std::time::Duration::from_secs(2), |n| {
                        *n < bound + 1
                    })
                    .expect("reads_taken wait");
                drop(guard);
                assert!(
                    !waited.timed_out(),
                    "reader did not read bound + 1 batches ahead before the first write"
                );
            } else if id == "1" {
                // Hold the other worker until unit 2 starts, so worker 0 must help via yield_now
                // instead of sleeping in recv() after writing unit 0.
                wait_started(
                    log,
                    std::time::Duration::from_secs(5),
                    |s| s.iter().any(|(other, _, _)| other == "2"),
                    "the loop slept in recv() in steady state instead of helping run unit 2",
                );
            }
        });
    assert_eq!(
        written_ids,
        (0..7).map(|i| i.to_string()).collect::<Vec<_>>(),
        "all 7 units must be written in order"
    );
}
