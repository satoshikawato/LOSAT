use super::*;
use crate::utils::thread_wait_tests::Signal;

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

/// A call that writes a tabular and a pairwise report checks the pairwise one's sort, whichever
/// is first, and two pairwise reports are checked in the sort of each: outfmt 0's in all its hits,
/// outfmt 1's in those of its description table.
#[test]
fn the_asks_of_several_formats_keep_the_sorts_of_the_pairwise_ones() {
    let asks = |outfmt: u8| {
        let mut options = super::super::stage_c_tests::options();
        options.outfmt = outfmt;
        options.formatting.sort_hits = Some(2);
        options.formatting.sort_hsps = Some(1);
        options.num_descriptions = 3;
        ReportedAsks::at(&options, None)
    };
    let sort = |hsps, hits| {
        Some(crate::report::pairwise::JoiningSort {
            sort: crate::report::hit_sort::ReportSort {
                hits: Some(2),
                hsps,
            },
            hits,
        })
    };
    let (all, table) = (usize::MAX, 3);
    let sorts = |first: u8, later: u8| {
        let pairwise = asks(first).or(asks(later)).pairwise;
        pairwise.map(|reading| reading.sorts())
    };
    assert_eq!(sorts(6, 0), Some([sort(Some(1), all), None]));
    assert_eq!(sorts(0, 6), Some([sort(Some(1), all), None]));
    assert_eq!(sorts(0, 1), Some([sort(Some(1), all), sort(None, table)]));
    assert_eq!(sorts(1, 0), Some([sort(None, table), sort(Some(1), all)]));
    assert_eq!(sorts(6, 7), None);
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

/// A unit of one place is bound by `max_live` alone (the capped flow's K, or unbounded without the
/// cap): it starts while the places are taken by a scan (of one place without the cap, of two
/// under a cap of K = 2).
#[test]
fn units_of_one_place_start_beside_a_scan_without_the_cap() {
    one_place_unit_starts_beside_a_scan(usize::MAX, 1, 1);
}

/// See `units_of_one_place_start_beside_a_scan_without_the_cap`.
#[test]
fn units_of_one_place_start_beside_a_scan_under_a_cap_of_k_live() {
    one_place_unit_starts_beside_a_scan(2, 2, 2);
}

/// Unit 0 (`first_places` places) holds its scan until unit 1 (one place) has started (`Signal`:
/// the wait gives up only after a minute, and the test then fails).
fn one_place_unit_starts_beside_a_scan(max_live: usize, max_places: usize, first_places: usize) {
    use std::sync::Mutex;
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
    let started = Signal::<Vec<usize>>::default();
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
            started.update(|started| started.push(index));
            if index == 0 {
                started.wait_until(|started| started.contains(&1));
                assert!(
                    started.read(|started| started.contains(&1)),
                    "unit 1 waited for the scan of unit 0"
                );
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
/// before the scan ends (the unit sleeps, then looks whether the next one started). On a correct flow
/// the next unit cannot start during the hold, so these tests cannot fail on it, however loaded the
/// runner. A flow that started the next unit beside the scan does so within this time unless the
/// runner delays it by more: the tests then fail on it, but they can also miss it (never fail a
/// correct flow); they are not a guarantee against a broken flow (line RG item X-K1, PR #1893
/// reviews 2 and 3).
const SCAN_HOLD: std::time::Duration = std::time::Duration::from_millis(200);

/// Units of `places` places each, `max_live` and `max_places` as `x_flow`'s: every unit but the last
/// holds its scan for `SCAN_HOLD` and checks that the next one did not start during it, then waits in
/// its batch end until the next one starts (`Signal`: the wait gives up only after a minute, and
/// the test then fails); the reports are written in the reader's order.
fn units_scan_one_at_a_time(places: usize, max_live: usize, max_places: usize) {
    use std::sync::Mutex;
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
    let started = Signal::<(Vec<usize>, usize)>::default();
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
            let scans = started.update(|(started, scans)| {
                started.push(index);
                *scans += 1;
                *scans
            });
            if scans == 1 && index + 1 < UNITS {
                std::thread::sleep(SCAN_HOLD);
            }
            let next_started = started.update(|(started, scans)| {
                *scans -= 1;
                started.contains(&(index + 1))
            });
            assert_eq!(scans, 1, "unit {index} scans beside another");
            assert!(
                !next_started,
                "unit {} started during the scan of unit {index}",
                index + 1
            );
            scan_end();
            if index + 1 < UNITS {
                started.wait_until(|(started, _)| started.contains(&(index + 1)));
                assert!(
                    started.read(|(started, _)| started.contains(&(index + 1))),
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
    assert_eq!(started.read(|(started, _)| started.clone()), [0, 1, 2]);
}

/// Under the bounds the batch flow's call site passes for the K of `LOSAT_X_BXW4CAP`'s tables
/// (`x_bx_mem::flow_bounds(W4_UNIT_CAP)`, K = 1: `flow_bound(1) = 4`, a lookahead of 1, 1 live and
/// 1 place; a 2K written into `flow_bounds` fails this test, a tuple written out again at the call
/// site is not checked here), many units of one place with inner pool work
/// (`xitems::x_map`) are searched one at a time: the first `HELD` units hold their batch ends (after
/// `scan_end`, which gives back the place) for `SCAN_HOLD`, and the next unit does not start during
/// them, so no unit's table is built or scanned beside another's batch end; every unit is written in
/// reader order. The wakeup of the flow's waiting thread is checked in `utils::threading`'s tests.
#[test]
fn capped_k1_flow_searches_one_unit_at_a_time_in_order() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Mutex;

    use super::super::search::x_bx_mem::{flow_bounds, W4_UNIT_CAP};

    const UNITS: usize = 12;
    const HELD: usize = 3;
    // The checks below are those of K = 1 live.
    assert_eq!(W4_UNIT_CAP, 1);
    let (bound, lookahead, max_live, max_places) = flow_bounds(W4_UNIT_CAP);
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
    let active_live = AtomicUsize::new(0);
    let max_live_seen = AtomicUsize::new(0);
    let started = Mutex::new(Vec::<usize>::new());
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
            started.lock().expect("started").push(index);
            // Inner pool work on every unit.
            let sums: Vec<usize> = crate::utils::xitems::x_map(8, |i| index + i);
            assert_eq!(sums.len(), 8);
            scan_end();
            // Hold the batch end: under K live the next unit is not spawned before this search
            // returns, though `scan_end` gave back the place.
            let next_started = index < HELD && {
                std::thread::sleep(SCAN_HOLD);
                started.lock().expect("started").contains(&(index + 1))
            };
            assert_eq!(live_now, 1, "unit {index} was searched beside another");
            assert!(
                !next_started,
                "unit {} started during the batch end of unit {index}",
                index + 1
            );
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
            bound,
            lookahead,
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
                written.lock().expect("written").push(index);
                Ok(())
            },
            &mut |_: &[u8]| Ok(()),
        )
    });
    result.expect("the flow's run");
    assert_eq!(max_live_seen.load(Ordering::Acquire), 1);
    let expected: Vec<usize> = (0..UNITS).collect();
    assert_eq!(*written.lock().unwrap(), expected);
}
