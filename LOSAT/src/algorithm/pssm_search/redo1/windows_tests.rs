//! Tests of the replay of psiblast's windows with jobs whose results a test sets: the matrix that
//! a match found (redone again on the loop's), the early termination test inside a window, the
//! first error in the loop's order, and the one-thread windows (the loop's work).

use super::*;

/// The matrix of the probabilities `value`.
fn m(value: f64) -> MatrixOf {
    Some([value; BLASTAA_SIZE])
}

/// A match's script: its best e-value (of the preliminary list and of its redone list, or an
/// error), whether it reads the matrix it found, and the matrix it adjusts to.
#[derive(Clone)]
struct Plan {
    evalue: f64,
    error: Option<&'static str>,
    reads_found: bool,
    adjusts: MatrixOf,
}

fn ok(evalue: f64) -> Plan {
    Plan {
        evalue,
        error: None,
        reads_found: false,
        adjusts: None,
    }
}

/// Jobs that follow the plans: with `one_run`, one run in the order asked (the calling thread's);
/// else a fresh run for each match (a task's). A redone list tags `query_index` with the matrix
/// the match read (its first probability; 0 for the search's PSSM, or a list that read none).
struct ScriptJobs {
    plans: Vec<Plan>,
    one_run: bool,
    state: MatrixOf,
    computed: Vec<usize>,
    redone_on: Vec<(u32, MatrixOf)>,
}

impl ScriptJobs {
    fn new(plans: Vec<Plan>, one_run: bool) -> Self {
        Self {
            plans,
            one_run,
            state: None,
            computed: Vec::new(),
            redone_on: Vec::new(),
        }
    }

    fn job(&mut self, oid: u32, found: MatrixOf) -> Computed {
        let plan = self.plans[oid as usize].clone();
        let redone = match plan.error {
            Some(error) => Err(anyhow::anyhow!(error)),
            None => {
                let tag = if plan.reads_found {
                    found.map_or(0, |matrix| matrix[0] as u32)
                } else {
                    0
                };
                let list = BlastpHspList {
                    oid,
                    query_index: tag,
                    hsps: Vec::new(),
                    best_evalue: plan.evalue,
                };
                Ok(Some((list, 100, plan.evalue)))
            }
        };
        self.state = plan.adjusts.or(found);
        Computed {
            redone,
            found,
            read_found: plan.reads_found,
            adjusted: plan.adjusts,
        }
    }
}

impl WindowJobs for ScriptJobs {
    fn compute(&mut self, matches: &[Match], positions: &[usize], results: &mut Vec<Computed>) {
        for &position in positions {
            self.computed.push(position);
            let found = if self.one_run { self.state } else { None };
            let computed = self.job(matches[position].0, found);
            results.push(computed);
        }
    }

    fn redo_on(&mut self, matched: &Match, matrix: MatrixOf) -> Computed {
        self.redone_on.push((matched.0, matrix));
        self.job(matched.0, matrix)
    }
}

/// The matches of the plans (subject `i` for plan `i`, one HSP each).
fn matches_of(plans: &[Plan]) -> Vec<Match> {
    plans
        .iter()
        .enumerate()
        .map(|(oid, plan)| {
            let hsp = BlastpPreliminaryHsp {
                query_start: 0,
                query_end: 1,
                subject_start: 0,
                subject_end: 1,
                gapped_query_start: 0,
                gapped_subject_start: 0,
                raw_score: 1,
                query_context: 0,
                query_frame: 0,
                subject_frame: 0,
                query_length: 1,
                q_idx: 0,
                s_idx: oid as u32,
            };
            (oid as u32, plan.evalue, vec![hsp])
        })
        .collect()
}

/// The redo of one query's plans at `limits` with `jobs`: the heap's (subject, tag) pairs sorted,
/// or the error.
fn redo(
    plans: &[Plan],
    limits: WindowLimits,
    jobs: &mut ScriptJobs,
    hitlist_size: usize,
) -> Result<Vec<(u32, u32)>, String> {
    let matches = matches_of(plans);
    let mut heaps = vec![BlastCompoHeap::new(hitlist_size, 0.002)];
    let mut carried = None;
    let mut window = Window::default();
    redo_query(
        &matches,
        0,
        &mut heaps,
        limits,
        &mut carried,
        &mut window,
        jobs,
    )
    .map_err(|error| error.to_string())?;
    let mut kept: Vec<(u32, u32)> = heaps[0]
        .records()
        .iter()
        .filter_map(|record| record.hsplist.as_ref())
        .map(|list| (list.oid, list.query_index))
        .collect();
    kept.sort_unstable();
    Ok(kept)
}

// A match that reads the matrix it found while a task's run held another (a fresh run: the
// search's PSSM) is redone on the loop's matrix (the last adjustment in the loop's order: match
// 0's, then match 2's); a match that found the loop's matrix is not redone.
#[test]
fn a_match_that_read_another_matrix_is_redone_on_the_loops() {
    let reads = |evalue: f64| Plan {
        reads_found: true,
        ..ok(evalue)
    };
    let plans = vec![
        Plan {
            adjusts: m(7.0),
            ..ok(1e-30)
        },
        reads(1e-29),
        Plan {
            adjusts: m(9.0),
            ..reads(1e-28)
        },
        reads(1e-27),
        Plan {
            adjusts: m(0.0),
            ..ok(1e-26)
        },
        reads(1e-25),
    ];
    let mut jobs = ScriptJobs::new(plans.clone(), false);
    let kept = redo(&plans, WindowLimits::of_threads(4), &mut jobs, 500).unwrap();
    // In the loop, matches 1 and 2 find match 0's matrix, 3 finds match 2's, 5 finds match 4's
    // (whose probabilities are all 0, as a tag); the tasks' fresh runs held the search's PSSM.
    assert_eq!(kept, vec![(0, 0), (1, 7), (2, 7), (3, 9), (4, 0), (5, 0)]);
    assert_eq!(
        jobs.redone_on,
        vec![(1, m(7.0)), (2, m(7.0)), (3, m(9.0)), (5, m(0.0))]
    );
    // The loop's run: the same lists, no match redone again.
    let mut one = ScriptJobs::new(plans.clone(), true);
    assert_eq!(
        redo(&plans, WindowLimits::of_threads(1), &mut one, 500),
        Ok(kept)
    );
    assert!(one.redone_on.is_empty());
}

// After an insertion of the window fills the heap (one list within the cutoff), the test ends
// match 1 (e-value 1 > 5 x 0.002), computed at risk in the same window: its result is dropped,
// its error too; match 2 (within five times the cutoff) goes on. In a window after the heap is
// filled, such a match is not computed at all.
#[test]
fn the_test_ends_a_match_inside_a_window_and_its_error() {
    let plans = vec![
        ok(1e-10),
        Plan {
            error: Some("ended"),
            ..ok(1.0)
        },
        ok(1e-3),
    ];
    let mut jobs = ScriptJobs::new(plans.clone(), false);
    assert_eq!(
        redo(&plans, WindowLimits::of_threads(4), &mut jobs, 1),
        Ok(vec![(0, 0), (2, 0)])
    );
    assert_eq!(jobs.computed, vec![0, 1, 2]);
    let mut one = ScriptJobs::new(plans.clone(), true);
    assert_eq!(
        redo(&plans, WindowLimits::of_threads(1), &mut one, 1),
        Ok(vec![(0, 0), (2, 0)])
    );
    assert_eq!(one.computed, vec![0, 2]);
}

// The first error in the loop's order ends the redo, whichever job made its result first.
#[test]
fn the_first_error_in_order_is_reported() {
    let plans = vec![
        ok(1e-10),
        Plan {
            error: Some("first"),
            ..ok(1e-9)
        },
        Plan {
            error: Some("second"),
            ..ok(1e-8)
        },
    ];
    for threads in [1, 4] {
        let mut jobs = ScriptJobs::new(plans.clone(), threads == 1);
        assert_eq!(
            redo(&plans, WindowLimits::of_threads(threads), &mut jobs, 500),
            Err("first".to_string())
        );
        let expected: &[usize] = if threads == 1 { &[0, 1] } else { &[0, 1, 2] };
        assert_eq!(jobs.computed, expected);
    }
}

// The windows of one thread compute one match each, never one that the replay drops; a match
// without HSPs is not computed.
#[test]
fn one_thread_windows_compute_what_the_loop_computes() {
    let limits = WindowLimits::of_threads(1);
    assert_eq!((limits.jobs, limits.at_risk_jobs), (1, 1));
    assert_eq!(WindowLimits::of_threads(16).jobs, 1 + 64 * 15);
    let plans = vec![ok(1e-10), ok(1.0), ok(2.0), ok(1e-4), ok(3.0)];
    let mut matches = matches_of(&plans);
    matches[3].2.clear();
    let mut heaps = vec![BlastCompoHeap::new(1, 0.002)];
    let mut jobs = ScriptJobs::new(plans, true);
    redo_query(
        &matches,
        0,
        &mut heaps,
        limits,
        &mut None,
        &mut Window::default(),
        &mut jobs,
    )
    .unwrap();
    assert_eq!(jobs.computed, vec![0]);
    assert_eq!(heaps[0].n, 1);
}
