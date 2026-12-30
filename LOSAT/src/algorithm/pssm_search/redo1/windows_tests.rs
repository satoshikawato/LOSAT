//! Tests of the replay of psiblast's windows with jobs whose results a test sets: the matrix that
//! a match found (redone again on the loop's), the early termination test inside a window and
//! after it (a left-out match that the test no longer ends), the first error in the loop's order,
//! and the one-thread windows (the loop's work); then of the jobs of the redo itself
//! (`PssmRedo1`): a matrix made again from its probabilities, and a match that reads the matrix
//! it found, at one thread and on a pool of four.

use super::super::smith_waterman::tests::{blosum62_rows, encode, info_of, prelim_list};
use super::super::take_preliminary_matches;
use super::*;
use crate::algorithm::blastp::encoding::EncodedProtein;
use crate::algorithm::blastp::hsp::{fill_results_from_compo_heaps, BlastpHitList};
use crate::algorithm::blastp::x_prelim_compact::XPrelimHsp;
use crate::algorithm::blastp::x_redo_subjects::XRedoSubjects;
use crate::algorithm::pssm_search::evalue::EvalueStats;
use crate::algorithm::pssm_search::rows::QueryPssm;
use crate::algorithm::tblastx::lookup::QueryContext;
use crate::config::ScoringMatrix;
use crate::stats::KarlinParams;
use crate::utils::threading::with_search_pool;

/// The matrix of the probabilities `value`.
fn m(value: f64) -> MatrixOf {
    Some([value; BLASTAA_SIZE])
}

/// A match's script: its best e-value (of the preliminary list, and of its redone list unless
/// `listed` gives that, or an error), whether it reads the matrix it found, and the matrix it
/// adjusts to.
#[derive(Clone)]
struct Plan {
    evalue: f64,
    listed: Option<f64>,
    error: Option<&'static str>,
    reads_found: bool,
    adjusts: MatrixOf,
}

fn ok(evalue: f64) -> Plan {
    Plan {
        evalue,
        listed: None,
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
                let evalue = plan.listed.unwrap_or(plan.evalue);
                let list = BlastpHspList {
                    oid,
                    query_index: tag,
                    hsps: Vec::new(),
                    best_evalue: evalue,
                };
                Ok(Some((list, 100, evalue)))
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
    let mut matches = matches_of(plans);
    let mut heaps = vec![BlastCompoHeap::new(hitlist_size, 0.002)];
    let mut carried = None;
    let mut window = Window::default();
    redo_query(
        &mut matches,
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

// A left-out match is redone once the test no longer ends it. Window 1 computes match 0 and four
// matches at risk (the cap of four threads), which its replay drops once match 0 fills the heap
// (one list within the cutoff). Window 2 leaves out matches 5 and 7 (the test is true at its
// start) and computes match 6, whose redone list has a NaN e-value: it replaces the heap's root,
// so the heap's worst e-value is no longer within the cutoff and the test is false for match 7,
// which the loop redoes (on its matrix, the search's PSSM) and keeps in place of match 6's list.
#[test]
fn a_left_out_match_that_the_test_no_longer_ends_is_redone() {
    let mut plans = vec![ok(1e-10)];
    plans.extend(std::iter::repeat_n(ok(1.0), 5));
    plans.push(Plan {
        listed: Some(f64::NAN),
        ..ok(1e-5)
    });
    plans.push(ok(1.0));
    let mut jobs = ScriptJobs::new(plans.clone(), false);
    assert_eq!(
        redo(&plans, WindowLimits::of_threads(4), &mut jobs, 1),
        Ok(vec![(7, 0)])
    );
    assert_eq!(jobs.computed, vec![0, 1, 2, 3, 4, 6]);
    assert_eq!(jobs.redone_on, vec![(7, None)]);
    let mut one = ScriptJobs::new(plans.clone(), true);
    assert_eq!(
        redo(&plans, WindowLimits::of_threads(1), &mut one, 1),
        Ok(vec![(7, 0)])
    );
    assert_eq!(one.computed, vec![0, 6, 7]);
    assert!(one.redone_on.is_empty());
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
// without HSPs is not computed; a window's HSPs are freed after its replay.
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
        &mut matches,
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
    assert!(matches.iter().all(|(_, _, hsps)| hsps.is_empty()));
}

/// The query of the jobs' tests: 40 letters of a protein, then 24 of D and E (which BLOSUM62
/// scores 4 against B and Z).
const KNOWN: &str = "MQLILSHHLTMAGRVELVTGPMFAGKSTYLKNIYQQENGG";

/// The subjects and preliminary lists of the jobs' tests. Subject 0 is the protein's 40 letters:
/// its adjustment succeeds. Subject 1 is B and Z only, as the fixtures `ps.subj.inpssm.cbs.stale`:
/// its first HSP's adjustment fails (no true amino acid), and its second HSP is redone on the
/// matrix that the match found.
fn stale_case() -> (Vec<u8>, Vec<EncodedProtein>, Vec<BlastpHspList>) {
    let consensus = encode(&format!("{KNOWN}{}", "DE".repeat(12)));
    let subjects: Vec<EncodedProtein> = [KNOWN.to_string(), "BZ".repeat(24)]
        .iter()
        .map(|text| EncodedProtein {
            aa_seq: [vec![0], encode(text), vec![0]].concat(),
            aa_len: text.len(),
        })
        .collect();
    let mut lists = vec![
        prelim_list(0, &[((0, 40), (0, 40))]),
        prelim_list(1, &[((40, 52), (0, 12)), ((52, 64), (24, 36))]),
    ];
    lists[0].best_evalue = 1e-20;
    lists[1].best_evalue = 1e-5;
    (consensus, subjects, lists)
}

/// The preliminary hit list of `lists`.
fn hit_list(lists: Vec<BlastpHspList>) -> BlastpHitList {
    let count = lists.len();
    BlastpHitList {
        hsplist_count: count,
        hsplist_max: count,
        worst_evalue: f64::MAX,
        low_score: 0,
        heapified: false,
        hsplist_array: lists,
        hsplist_current: 0,
        num_hits: 0,
    }
}

/// psiblast's redo (`PssmRedo1`) of `consensus` (BLOSUM62's rows, frequency ratios 0) against
/// `subjects`, handed to `check`.
fn with_redo<R>(
    consensus: &[u8],
    subjects: &[EncodedProtein],
    check: impl FnOnce(&PssmRedo1<'_>) -> R,
) -> R {
    let pssm = QueryPssm::new(blosum62_rows(consensus));
    let info = info_of(consensus);
    let context = QueryContext {
        q_idx: 0,
        frame: 0,
        aa_seq: [vec![0], consensus.to_vec(), vec![0]].concat().into(),
        aa_seq_nomask: None,
        aa_len: consensus.len(),
        orig_len: consensus.len(),
        frame_base: 0,
        is_valid: true,
        karlin_params: KarlinParams::default(),
    };
    let karlin = KarlinParams {
        lambda: 0.267,
        k: 0.041,
        h: 0.14,
        alpha: 1.9,
        beta: -30.0,
    };
    check(&PssmRedo1 {
        pssm: &pssm,
        info: &info,
        context: &context,
        subjects: XRedoSubjects::Encoded(subjects),
        gap_open: 11,
        gap_extend: 1,
        matrix: ScoringMatrix::Blosum62,
        karlin: &karlin,
        x_drop_final: 0,
        x_drop_final_bits: 25.0,
        stats: EvalueStats::new(None, 100_000),
        expect_value: 10.0,
        hitlist_size: 500,
        inclusion_ethresh: 0.002,
        link: None,
    })
}

// `set_matrix` makes the matrix of `redo_one_match`'s adjustment to the same probabilities, cell
// for cell, and the search's PSSM for `None`.
#[test]
fn a_matrix_is_made_again_from_its_probabilities() {
    let (consensus, subjects, lists) = stale_case();
    with_redo(&consensus, &subjects, |redo| {
        let matches = take_preliminary_matches(&mut Some(hit_list(lists)), &mut None);
        let mut run = redo.redo_run();
        let computed = redo.redo_job(&mut run, &matches[0]);
        let prob = computed.adjusted.expect("subject 0's adjustment succeeds");
        assert!(computed.found.is_none() && !computed.read_found);
        let mut other = redo.redo_run();
        assert_ne!(other.matrix.rows, run.matrix.rows);
        redo.set_matrix(&mut other, Some(prob));
        assert_eq!(other.matrix.rows, run.matrix.rows);
        assert!(same_matrix(other.adjusted, Some(prob)));
        redo.set_matrix(&mut run, None);
        assert_eq!(run.matrix.rows, redo.pssm.rows);
        assert!(run.adjusted.is_none());
    });
}

/// `RunJobs`, counting the matches redone again on the loop's matrix.
struct Counted<'r, 'a> {
    jobs: RunJobs<'r, 'a>,
    redone_on: usize,
}

impl WindowJobs for Counted<'_, '_> {
    fn compute(&mut self, matches: &[Match], positions: &[usize], results: &mut Vec<Computed>) {
        self.jobs.compute(matches, positions, results);
    }

    fn redo_on(&mut self, matched: &Match, matrix: MatrixOf) -> Computed {
        self.redone_on += 1;
        self.jobs.redo_on(matched, matrix)
    }
}

// Match 1 reads the matrix it found, and its list on the search's PSSM (a fresh run) is not its
// list on match 0's matrix (the loop's). `PssmRedo1::run` gives the same lists at one thread and
// on a pool of four; so do windows of one match each on the pool, where a task's fresh run
// computes match 1 and the calling thread redoes it on the loop's matrix.
#[test]
fn a_match_that_read_a_stale_matrix_gives_the_loops_lists_on_a_pool() {
    let (consensus, subjects, lists) = stale_case();
    with_redo(&consensus, &subjects, |redo| {
        let matches = take_preliminary_matches(&mut Some(hit_list(lists.clone())), &mut None);
        let mut run = redo.redo_run();
        redo.redo_job(&mut run, &matches[0]);
        let on_loops = redo.redo_job(&mut run, &matches[1]);
        assert!(on_loops.read_found && on_loops.adjusted.is_none());
        let on_fresh = redo.redo_job(&mut redo.redo_run(), &matches[1]);
        assert!(on_fresh.read_found);
        assert_ne!(
            format!("{:?}", on_fresh.redone.unwrap()),
            format!("{:?}", on_loops.redone.unwrap())
        );
        let run_at = |threads: usize| {
            with_search_pool(threads, "psiblast", |pool| {
                let mut preliminary = vec![Some(hit_list(lists.clone()))];
                let mut compact: Vec<Option<BlastpHitList<XPrelimHsp>>> = vec![None];
                let redone = |_: &[BlastCompoHeap]| -> Result<()> { Ok(()) };
                let lists = redo.run(&mut preliminary, &mut compact, pool, &redone)?;
                Ok(format!("{lists:?}"))
            })
            .unwrap()
        };
        let one = run_at(1);
        assert_eq!(run_at(4), one);
        let windowed = with_search_pool(4, "psiblast", |pool| {
            let mut matches = matches.clone();
            let mut heaps = vec![BlastCompoHeap::new(
                redo.hitlist_size,
                redo.inclusion_ethresh,
            )];
            let mut jobs = Counted {
                jobs: RunJobs::new(redo, pool),
                redone_on: 0,
            };
            let limits = WindowLimits {
                jobs: 1,
                at_risk_jobs: 1,
            };
            let mut window = Window::default();
            redo_query(
                &mut matches,
                0,
                &mut heaps,
                limits,
                &mut None,
                &mut window,
                &mut jobs,
            )?;
            if pool.enabled() {
                assert_eq!(jobs.redone_on, 1);
            }
            let lists = fill_results_from_compo_heaps(redo.hitlist_size, &mut heaps);
            Ok(format!("{lists:?}"))
        })
        .unwrap();
        assert_eq!(windowed, one);
    });
}
