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
    let units = XUnit::split(&batch, &options, subjects, false);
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
    let small = XUnit::split(&batch[..3], &options, subjects, false);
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
    let whole = XUnit::split(&batch, &options, subjects, false);
    assert_eq!(whole.len(), 1);
    assert_eq!(whole[0].range, 0..8);
    assert!(whole[0].last);
    assert_eq!(whole[0].places, 4);
    let small = XUnit::split(&batch[..3], &options, subjects, false);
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
    let units = XUnit::split(&batch, &options, subjects, false);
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
    units_scan_one_at_a_time(4, usize::MAX, 4);
}

/// The same for units of one place under the capped flow's bounds at K = 1 with a table of
/// `LOSAT_X_BXW4CAP` (`flow_live`: two live, one place): the places bound the scans (each holds a
/// lookup table) of units of one place too, and the next unit's scan starts during the batch end of
/// the one before it.
#[test]
fn units_of_one_place_scan_one_at_a_time_under_the_cap() {
    units_scan_one_at_a_time(1, 2, 1);
}

/// Where no more units may be live than scan (`flow_live` K with another table, `max_live` =
/// `max_places`) or without the cap (`max_live` unbounded), a unit of one place is bound by
/// `max_live` alone: it starts while the places are taken by a scan (of one place without the cap,
/// of two under it).
#[test]
fn units_of_one_place_start_beside_a_scan_without_the_cap() {
    one_place_unit_starts_beside_a_scan(usize::MAX, 1, 1);
}

/// See `units_of_one_place_start_beside_a_scan_without_the_cap`.
#[test]
fn units_of_one_place_start_beside_a_scan_under_a_cap_of_k_live() {
    one_place_unit_starts_beside_a_scan(2, 2, 2);
}

/// Unit 0 (`first_places` places) holds its scan until unit 1 (one place) has started.
fn one_place_unit_starts_beside_a_scan(max_live: usize, max_places: usize, first_places: usize) {
    use std::sync::{Condvar, Mutex};
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("a pool of 4 threads");
    let batches: Vec<Vec<FastaRecord>> = (0..2)
        .map(|index| {
            let mut query = record(30);
            query.internal_id = index.to_string();
            vec![query]
        })
        .collect();
    let started = (Mutex::new(Vec::<usize>::new()), Condvar::new());
    let written = Mutex::new(Vec::<usize>::new());
    let result = pool.install(|| {
        let split = |queries: &[FastaRecord]| {
            let first = queries[0].internal_id == "0";
            vec![XUnit {
                batch: std::sync::Arc::new(queries.to_vec()),
                range: 0..queries.len(),
                last: true,
                places: if first { first_places } else { 1 },
                prep: None,
            }]
        };
        let prepare = |_: &[FastaRecord],
                       _: Option<&std::sync::Arc<ReaderBatchShape>>|
         -> Result<UnitPrep> { unreachable!("no unit is prepared ahead") };
        let search = |unit: &XUnit, _alone: bool, scan_end: &dyn Fn()| {
            let index: usize = unit.batch[0].internal_id.parse().expect("a unit's number");
            let (lock, wake) = &started;
            let mut state = lock.lock().expect("the units started");
            state.push(index);
            wake.notify_all();
            if index == 0 {
                let (state, waited) = wake
                    .wait_timeout_while(state, std::time::Duration::from_secs(30), |state| {
                        !state.contains(&1)
                    })
                    .expect("the units started");
                drop(state);
                assert!(!waited.timed_out(), "unit 1 waited for the scan of unit 0");
            } else {
                drop(state);
            }
            scan_end();
            Ok(unit_results(1, false))
        };
        let mut read = |deliver: &mut dyn FnMut(&[FastaRecord]) -> Result<()>,
                        _: &mut dyn FnMut(&[u8]) -> Result<()>|
         -> Result<()> {
            for batch in &batches {
                deliver(batch)?;
            }
            Ok(())
        };
        x_flow(
            4,
            0,
            max_live,
            max_places,
            None,
            &mut read,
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
    assert_eq!(*written.lock().unwrap(), [0, 1]);
}

/// How long a unit of the one-at-a-time tests holds its scan for the next unit, which must not start
/// before the scan ends: a flow that started it beside the scan would start it within this time, so
/// those tests fail every time on such a flow (line RG item X-K1, PR #1893 review 2), not only when
/// the next unit happens to start in a window of a few instructions.
const SCAN_HOLD: std::time::Duration = std::time::Duration::from_millis(200);

/// Units of `places` places each, `max_live` and `max_places` as `x_flow`'s: every unit but the last
/// holds its scan for `SCAN_HOLD` and checks that the next one did not start during it, then waits in
/// its batch end until the next one starts; the reports are written in the reader's order.
fn units_scan_one_at_a_time(places: usize, max_live: usize, max_places: usize) {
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
        let split = |queries: &[FastaRecord]| {
            vec![XUnit {
                batch: std::sync::Arc::new(queries.to_vec()),
                range: 0..queries.len(),
                last: true,
                places,
                prep: None,
            }]
        };
        let prepare = |_: &[FastaRecord],
                       _: Option<&std::sync::Arc<ReaderBatchShape>>|
         -> Result<UnitPrep> { unreachable!("no unit is prepared ahead") };
        let search = |unit: &XUnit, _alone: bool, scan_end: &dyn Fn()| {
            let index: usize = unit.batch[0].internal_id.parse().expect("a unit's number");
            let (lock, wake) = &started;
            let mut state = lock.lock().expect("the units started");
            state.0.push(index);
            state.1 += 1;
            let scans = state.1;
            wake.notify_all();
            if scans == 1 && index + 1 < UNITS {
                state = wake
                    .wait_timeout_while(state, SCAN_HOLD, |state| !state.0.contains(&(index + 1)))
                    .expect("the units started")
                    .0;
            }
            let next_started = state.0.contains(&(index + 1));
            state.1 -= 1;
            drop(state);
            assert_eq!(scans, 1, "unit {index} scans beside another");
            assert!(
                !next_started,
                "unit {} started during the scan of unit {index}",
                index + 1
            );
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
        let mut read = |deliver: &mut dyn FnMut(&[FastaRecord]) -> Result<()>,
                        _: &mut dyn FnMut(&[u8]) -> Result<()>|
         -> Result<()> {
            for batch in &batches {
                deliver(batch)?;
            }
            Ok(())
        };
        x_flow(
            2 * UNITS,
            0,
            max_live,
            max_places,
            None,
            &mut read,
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

/// Under the capped K = 1 flow bounds of a `LOSAT_X_BXW4CAP` table (`flow_bound(1) = 4`,
/// `lookahead = 1`, `flow_live(1, ..) = 2`, `max_places = 1`), many units of one place with inner
/// pool work (`xitems::x_map`) keep at most one scan active at a time (the first `HELD` units hold
/// their scans for `SCAN_HOLD`, and the next unit does not start during them), start the next unit's
/// scan during the previous unit's batch end, keep at most two units live, and write every unit in
/// reader order. The wakeup of the flow's waiting thread is checked in `utils::threading`'s tests.
#[test]
fn capped_k1_flow_overlaps_batch_ends_and_wakes_reader_in_order() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::{Condvar, Mutex};

    const UNITS: usize = 12;
    const HELD: usize = 3;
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
    let active_scans = AtomicUsize::new(0);
    let max_scans = AtomicUsize::new(0);
    let active_live = AtomicUsize::new(0);
    let max_live_seen = AtomicUsize::new(0);
    let started = (Mutex::new(Vec::<usize>::new()), Condvar::new());
    let written = Mutex::new(Vec::<usize>::new());
    let result = pool.install(|| {
        let split = |queries: &[FastaRecord]| {
            vec![XUnit {
                batch: std::sync::Arc::new(queries.to_vec()),
                range: 0..queries.len(),
                last: true,
                places: 1,
                prep: None,
            }]
        };
        let prepare = |_: &[FastaRecord],
                       _: Option<&std::sync::Arc<ReaderBatchShape>>|
         -> Result<UnitPrep> { unreachable!("no unit is prepared ahead") };
        let search = |unit: &XUnit, _alone: bool, scan_end: &dyn Fn()| {
            let index: usize = unit.batch[0].internal_id.parse().expect("a unit's number");
            let live_now = active_live.fetch_add(1, Ordering::AcqRel) + 1;
            max_live_seen.fetch_max(live_now, Ordering::AcqRel);
            let scans_now = active_scans.fetch_add(1, Ordering::AcqRel) + 1;
            max_scans.fetch_max(scans_now, Ordering::AcqRel);
            {
                let (lock, wake) = &started;
                lock.lock().expect("started").push(index);
                wake.notify_all();
            }
            // Inner pool work on every unit.
            let sums: Vec<usize> = crate::utils::xitems::x_map(8, |i| index + i);
            assert_eq!(sums.len(), 8);
            let next_started = index < HELD && {
                let (lock, wake) = &started;
                let state = lock.lock().expect("started");
                let (state, _) = wake
                    .wait_timeout_while(state, SCAN_HOLD, |s| !s.contains(&(index + 1)))
                    .expect("started");
                state.contains(&(index + 1))
            };
            active_scans.fetch_sub(1, Ordering::AcqRel);
            assert_eq!(scans_now, 1, "unit {index} scanned beside another");
            assert!(
                !next_started,
                "unit {} started during the scan of unit {index}",
                index + 1
            );
            scan_end();
            // Wait for the next unit to enter its scan during this batch end so overlap is proven.
            if index + 1 < UNITS {
                let (lock, wake) = &started;
                let state = lock.lock().expect("started");
                let (state, waited) = wake
                    .wait_timeout_while(state, std::time::Duration::from_secs(30), |s| {
                        !s.contains(&(index + 1))
                    })
                    .expect("started");
                drop(state);
                assert!(
                    !waited.timed_out(),
                    "unit {} waited for batch end of unit {index}",
                    index + 1
                );
            }
            active_live.fetch_sub(1, Ordering::AcqRel);
            Ok(unit_results(1, false))
        };
        let mut read = |deliver: &mut dyn FnMut(&[FastaRecord]) -> Result<()>,
                        _: &mut dyn FnMut(&[u8]) -> Result<()>|
         -> Result<()> {
            for batch in &batches {
                deliver(batch)?;
            }
            Ok(())
        };
        x_flow(
            super::super::search::x_bx_mem::flow_bound(1),
            1,
            2,
            1,
            None,
            &mut read,
            &split,
            &prepare,
            &search,
            &mut |batch: &[FastaRecord], _, _, results: Result<Vec<BatchResults>>| {
                results?;
                let index = batch[0].internal_id.parse().expect("a unit's number");
                written.lock().expect("written").push(index);
                Ok(())
            },
            &mut |_: &[u8]| Ok(()),
        )
    });
    result.expect("the flow's run");
    assert_eq!(max_scans.load(Ordering::Acquire), 1);
    assert_eq!(max_live_seen.load(Ordering::Acquire), 2);
    let expected: Vec<usize> = (0..UNITS).collect();
    assert_eq!(*written.lock().unwrap(), expected);
}
