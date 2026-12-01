//! The batch loop (`BatchRun`) with a fake program: what a run writes when it stops in each stage
//! of a batch, under each grouping of the searches (`UnitPlan`), by `step` and by `run`, and the
//! table of refusal classes (`tests/fixtures/batch_run/classes.tsv`).

use std::io::Write;
use std::sync::{Arc, Condvar, Mutex};
use std::time::Duration;

use anyhow::{anyhow, Result};

use super::*;
use crate::report::ostream::{ends_at_report_failure, ReportStream, ReportWrite};

/// The table of refusal classes: `program class stage batch case`.
const CLASSES: &str = include_str!("../../tests/fixtures/batch_run/classes.tsv");

/// The batches of the fake program's input.
const BATCHES: usize = 5;

/// One tape for the report's device and the diagnostics: the order of every byte written.
#[derive(Clone, Default)]
struct Tape(Arc<Mutex<Vec<u8>>>);

impl Tape {
    fn text(&self) -> String {
        String::from_utf8(self.0.lock().unwrap().clone()).unwrap()
    }
}

impl Write for Tape {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// The report's device on the tape: a closed pipe once `limit` bytes of the report are written.
struct Device {
    tape: Tape,
    written: usize,
    limit: Option<usize>,
}

impl Write for Device {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        if self
            .limit
            .is_some_and(|limit| self.written + buf.len() > limit)
        {
            return Err(std::io::Error::from(std::io::ErrorKind::BrokenPipe));
        }
        self.written += buf.len();
        self.tape.write(buf)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// Where the fake program fails.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Stage {
    Prolog,
    Read,
    Request,
    Setup,
    Search,
    Report,
    /// The report's device (a closed pipe) at the batch's report.
    Write,
}

impl Stage {
    fn parse(name: &str) -> Option<Self> {
        Some(match name {
            "prolog" => Stage::Prolog,
            "read" => Stage::Read,
            "request" => Stage::Request,
            "setup" => Stage::Setup,
            "search" => Stage::Search,
            "report" => Stage::Report,
            "write" => Stage::Write,
            _ => return None,
        })
    }

    fn name(self) -> &'static str {
        match self {
            Stage::Prolog => "prolog",
            Stage::Read => "read",
            Stage::Request => "request",
            Stage::Setup => "setup",
            Stage::Search => "search",
            Stage::Report => "report",
            Stage::Write => "write",
        }
    }
}

/// The stage `stage` of the batch of ordinal `batch` (from 0) fails.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Fail {
    stage: Stage,
    batch: usize,
}

/// A grouping of the fake program's searches.
#[derive(Clone, Copy, Debug)]
struct Plan {
    name: &'static str,
    window: usize,
    /// The most batches of a unit.
    unit: usize,
    side_by_side: bool,
    /// The batch that does not join the unit before it (`BatchProgram::joins`).
    split_at: Option<usize>,
}

const PLANS: [Plan; 6] = [
    Plan {
        name: "one batch at a time",
        window: 1,
        unit: 1,
        side_by_side: false,
        split_at: None,
    },
    Plan {
        name: "windows of 2",
        window: 2,
        unit: 1,
        side_by_side: false,
        split_at: None,
    },
    Plan {
        name: "windows of 2 side by side",
        window: 2,
        unit: 1,
        side_by_side: true,
        split_at: None,
    },
    Plan {
        name: "units of 2",
        window: 1,
        unit: 2,
        side_by_side: false,
        split_at: None,
    },
    Plan {
        name: "windows of 3 units of 2 side by side",
        window: 3,
        unit: 2,
        side_by_side: true,
        split_at: None,
    },
    Plan {
        name: "units of 3, batch 2 starting a unit",
        window: 1,
        unit: 3,
        side_by_side: false,
        split_at: Some(2),
    },
];

/// Where a search waits for the batch after its own (`Fake::order`).
#[derive(Default)]
struct Order {
    finished: Mutex<Vec<usize>>,
    done: Condvar,
}

/// A program whose every write goes to the tape: the reader's post `W read k`, the request's,
/// the set-up's and the search's posts in the batch's place, then its report's diagnostics
/// `W query k` and its report `R report k`. A stage that fails makes its post, then returns
/// `<stage> error in batch k`; a report that fails writes `R report k part` and its post first.
struct Fake {
    plan: Plan,
    fail: Option<Fail>,
    /// A search of a unit fails as a whole (no result for any of its batches).
    fused: bool,
    /// The search of batch 0 waits until the search of batch 1 is done.
    order: Option<Order>,
    reported: u32,
    setups: Vec<usize>,
}

impl Fake {
    fn new(plan: Plan, fail: Option<Fail>) -> Self {
        Fake {
            plan,
            fail,
            fused: false,
            order: None,
            reported: 0,
            setups: Vec::new(),
        }
    }

    fn fails(&self, stage: Stage, batch: usize) -> bool {
        self.fail == Some(Fail { stage, batch })
    }

    fn stage(&self, stage: Stage, batch: usize) -> Result<()> {
        if self.fails(stage, batch) {
            return Err(anyhow!("{} error in batch {batch}", stage.name()));
        }
        Ok(())
    }

    fn search_unit(&self, unit: &[usize], cx: &mut [BatchCx]) -> Searched<usize> {
        if let (true, Some(first), Some(first_cx)) = (
            self.fused && unit.iter().any(|&batch| self.fails(Stage::Search, batch)),
            unit.first(),
            cx.first_mut(),
        ) {
            first_cx
                .posts()
                .lines(format!("W search {first}\n").as_bytes());
            return Searched::stopped(
                Vec::new(),
                anyhow!("search error in the unit from batch {first}"),
            );
        }
        let mut found = Vec::new();
        for (&batch, cx) in unit.iter().zip(cx.iter_mut()) {
            cx.posts().lines(format!("W search {batch}\n").as_bytes());
            if let Err(error) = self.stage(Stage::Search, batch) {
                return Searched::stopped(found, error);
            }
            found.push(batch);
        }
        Searched::all(found)
    }

    /// The search of batch 0 waits (20 s at most) until the search of batch 1 is done.
    fn wait_turn(&self, unit: &[usize]) {
        let Some(order) = &self.order else { return };
        if unit.contains(&0) {
            let finished = order.finished.lock().unwrap();
            let _finished = order
                .done
                .wait_timeout_while(finished, Duration::from_secs(20), |finished| {
                    !finished.contains(&1)
                })
                .unwrap();
        }
    }

    fn finish_turn(&self, unit: &[usize]) {
        let Some(order) = &self.order else { return };
        order.finished.lock().unwrap().extend_from_slice(unit);
        order.done.notify_all();
    }
}

impl BatchProgram for Fake {
    type Batch = usize;
    type Found = usize;
    type Sink = dyn ReportWrite;

    fn prolog(&mut self, out: &mut Emit<'_, dyn ReportWrite>) -> Result<()> {
        self.stage(Stage::Prolog, 0)?;
        out.report().write_all(b"R prolog\n")?;
        Ok(())
    }

    fn next_size(&mut self) -> u32 {
        100 + self.reported
    }

    fn request(&mut self, cx: &mut BatchCx, batch: &usize) -> Result<()> {
        cx.posts().lines(format!("W request {batch}\n").as_bytes());
        self.stage(Stage::Request, *batch)
    }

    fn setup(&mut self, cx: &mut BatchCx, batch: &usize) -> Result<()> {
        self.setups.push(*batch);
        cx.posts().lines(format!("W setup {batch}\n").as_bytes());
        self.stage(Stage::Setup, *batch)
    }

    fn search(
        &self,
        unit: &[usize],
        cx: &mut [BatchCx],
        _pool: &SearchPool<'_>,
    ) -> Searched<usize> {
        self.wait_turn(unit);
        let searched = self.search_unit(unit, cx);
        self.finish_turn(unit);
        searched
    }

    fn report(
        &mut self,
        cx: &mut BatchCx,
        batch: &usize,
        found: usize,
        out: &mut Emit<'_, dyn ReportWrite>,
    ) -> Result<()> {
        assert_eq!((cx.index(), found), (*batch, *batch));
        writeln!(out.diagnostics(), "W query {batch}")?;
        if self.fails(Stage::Report, *batch) {
            out.report()
                .write_all(format!("R report {batch} part\n").as_bytes())?;
            cx.posts().lines(format!("W report {batch}\n").as_bytes());
            return Err(anyhow!("report error in batch {batch}"));
        }
        out.report()
            .write_all(format!("R report {batch}\n").as_bytes())?;
        self.reported += 1;
        Ok(())
    }

    fn epilog(&mut self, out: &mut Emit<'_, dyn ReportWrite>) -> Result<()> {
        out.report().write_all(b"R epilog\n")?;
        Ok(())
    }

    fn units(&self) -> UnitPlan {
        UnitPlan {
            window: self.plan.window,
        }
    }

    fn unit_open(&self, unit: &[usize]) -> bool {
        unit.len() < self.plan.unit
    }

    fn joins(&self, _unit: &[usize], next: &usize) -> bool {
        self.plan.split_at != Some(*next)
    }

    fn search_units(
        &self,
        units: &mut [Unit<'_, usize>],
        pool: &SearchPool<'_>,
    ) -> Vec<Searched<usize>> {
        if self.plan.side_by_side {
            return side_by_side(self, units, pool);
        }
        units
            .iter_mut()
            .map(|unit| self.search(unit.batches, &mut *unit.cx, pool))
            .collect()
    }
}

/// The input of `batches` batches (the batch is its ordinal), whose reader posts `W read k` and
/// fails as `fail` says; the sizes asked for go to `sizes`.
fn source(
    batches: usize,
    fail: Option<Fail>,
    sizes: &mut Vec<u32>,
) -> impl FnMut(u32) -> ReadResult<usize> + '_ {
    let mut next = 0;
    move |size| {
        sizes.push(size);
        if next == batches {
            return Ok(None);
        }
        let batch = next;
        next += 1;
        let posts = Posts::of_lines(format!("W read {batch}\n").into_bytes());
        if fail
            == Some(Fail {
                stage: Stage::Read,
                batch,
            })
        {
            return Err(ReadFailure {
                posts,
                error: anyhow!("read error in batch {batch}"),
            });
        }
        Ok(Some(Read { batch, posts }))
    }
}

/// What a run wrote and did.
struct Ran {
    tape: String,
    /// What each step committed (empty for a run by `run`).
    committed: Vec<Committed>,
    error: Option<anyhow::Error>,
    /// The sizes the input was asked for, one for each read.
    sizes: Vec<u32>,
    setups: Vec<usize>,
    /// The batches in the order their searches finished (`Fake::order`).
    finished: Vec<usize>,
}

/// The run of `program` over `batches` batches with `pool`, by `step` (`by_step`) or by `run`,
/// writing to a report device that `program.fail` closes at its report.
fn ran(mut program: Fake, batches: usize, by_step: bool, pool: &SearchPool<'_>) -> Ran {
    let limit = match program.fail {
        Some(Fail {
            stage: Stage::Write,
            batch,
        }) => Some(reports_before(batch).len()),
        _ => None,
    };
    let tape = Tape::default();
    let device = Device {
        tape: tape.clone(),
        written: 0,
        limit,
    };
    let mut stream = ReportStream::memory(Box::new(device), "fake");
    let mut diagnostics = tape.clone();
    let mut out = Emit::<dyn ReportWrite>::new(&mut stream, &mut diagnostics, None);
    let mut sizes = Vec::new();
    let mut committed = Vec::new();
    let fail = program.fail;
    let error = if by_step {
        let mut batch_run = BatchRun::new(&mut program, source(batches, fail, &mut sizes), pool);
        let mut error = None;
        while let Some(result) = batch_run.step(&mut out) {
            assert!(error.is_none(), "a step after the run's error");
            match result {
                Ok(step) => committed.push(step),
                Err(failure) => error = Some(failure),
            }
        }
        error
    } else {
        run(
            &mut program,
            source(batches, fail, &mut sizes),
            pool,
            &mut out,
        )
        .err()
    };
    Ran {
        tape: tape.text(),
        committed,
        error,
        sizes,
        setups: program.setups,
        finished: program
            .order
            .map(|order| order.finished.into_inner().unwrap())
            .unwrap_or_default(),
    }
}

/// The report bytes of the prolog and the batches before `batch`.
fn reports_before(batch: usize) -> String {
    let mut text = String::from("R prolog\n");
    for batch in 0..batch {
        text += &format!("R report {batch}\n");
    }
    text
}

/// Everything written for a batch reported.
fn full(batch: usize) -> String {
    format!(
        "W read {batch}\nW request {batch}\nW setup {batch}\nW search {batch}\nW query {batch}\n\
         R report {batch}\n"
    )
}

/// Everything written for a batch that stops at `stage`.
fn partial(batch: usize, stage: Stage) -> String {
    let lines = [
        format!("W read {batch}\n"),
        format!("W request {batch}\n"),
        format!("W setup {batch}\n"),
        format!("W search {batch}\n"),
        format!("W query {batch}\n"),
    ];
    let reached = match stage {
        Stage::Prolog => 0,
        Stage::Read => 1,
        Stage::Request => 2,
        Stage::Setup => 3,
        Stage::Search => 4,
        Stage::Report | Stage::Write => 5,
    };
    let mut text = lines[..reached].concat();
    if stage == Stage::Report {
        text += &format!("R report {batch} part\nW report {batch}\n");
    }
    text
}

/// What a run whose batch `fail.batch` stops at `fail.stage` writes, its steps, and the number of
/// reads NCBI makes (one for each batch through the failing one).
fn expected(fail: Option<Fail>, batches: usize) -> (String, Vec<Committed>, usize) {
    match fail {
        None => {
            let mut tape = String::from("R prolog\n");
            let mut committed = vec![Committed::Prolog];
            for batch in 0..batches {
                tape += &full(batch);
                committed.push(Committed::Batch(batch));
            }
            tape += "R epilog\n";
            committed.push(Committed::Epilog);
            (tape, committed, batches + 1)
        }
        Some(Fail {
            stage: Stage::Prolog,
            ..
        }) => (String::new(), Vec::new(), 0),
        Some(Fail { stage, batch }) => {
            let mut tape = String::from("R prolog\n");
            let mut committed = vec![Committed::Prolog];
            for before in 0..batch {
                tape += &full(before);
                committed.push(Committed::Batch(before));
            }
            tape += &partial(batch, stage);
            (tape, committed, batch + 1)
        }
    }
}

/// Checks the run of the class `fail` over `batches` batches under every plan, by `step` and by
/// `run`, against NCBI's writes; `what` names the class.
fn check_class(what: &str, fail: Option<Fail>, batches: usize) {
    let (tape, committed, reads) = expected(fail, batches);
    let pool = SearchPool::x_serial();
    for plan in PLANS {
        for by_step in [true, false] {
            let ran = ran(Fake::new(plan, fail), batches, by_step, &pool);
            let case = format!("{what}, {}, by step: {by_step}", plan.name);
            assert_eq!(ran.tape, tape, "{case}");
            if by_step {
                assert_eq!(ran.committed, committed, "{case}");
            }
            match (fail, &ran.error) {
                (None, None) => {}
                (
                    Some(Fail {
                        stage: Stage::Write,
                        ..
                    }),
                    Some(error),
                ) => assert!(ends_at_report_failure(error), "{case}: {error:#}"),
                (Some(Fail { stage, batch }), Some(error)) => assert_eq!(
                    error.to_string(),
                    format!("{} error in batch {batch}", stage.name()),
                    "{case}"
                ),
                (_, error) => panic!("{case}: error {error:?}"),
            }
            if plan.window == 1 && plan.unit == 1 {
                // One batch at a time reads no batch ahead of NCBI.
                assert_eq!(ran.sizes.len(), reads, "{case}");
            }
        }
    }
}

/// The rows of the table: `program class stage batch case`.
fn rows() -> Vec<[&'static str; 5]> {
    CLASSES
        .lines()
        .filter(|line| !line.starts_with('#') && !line.starts_with("program\t"))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            fields
                .try_into()
                .unwrap_or_else(|fields| panic!("not 5 columns: {fields:?}"))
        })
        .collect()
}

#[test]
fn every_program_of_the_table_has_every_class() {
    let rows = rows();
    let classes = |program: &str| {
        let mut classes: Vec<&str> = rows
            .iter()
            .filter(|row| row[0] == program)
            .map(|row| row[1])
            .collect();
        classes.sort_unstable();
        classes
    };
    let fake = classes("fake");
    assert!(fake.len() >= 15, "{fake:?}");
    assert!(fake.windows(2).all(|pair| pair[0] != pair[1]), "{fake:?}");
    for row in &rows {
        assert_eq!(classes(row[0]), fake, "the classes of {}", row[0]);
    }
}

#[test]
fn each_class_writes_what_ncbi_writes_before_the_error() {
    let mut checked = 0;
    for [program, class, stage, batch, _] in rows() {
        if program != "fake" {
            continue;
        }
        let batch: usize = batch.parse().unwrap();
        let fail = match stage {
            "none" => None,
            _ => Some(Fail {
                stage: Stage::parse(stage).unwrap_or_else(|| panic!("{class}: stage {stage}")),
                batch: batch.saturating_sub(1),
            }),
        };
        let batches = if class == "empty" { 0 } else { BATCHES };
        check_class(class, fail, batches);
        checked += 1;
    }
    assert!(checked >= 15);
}

#[test]
fn a_closed_pipe_stops_before_the_next_batch_is_read() {
    let fail = Fail {
        stage: Stage::Write,
        batch: 1,
    };
    let pool = SearchPool::x_serial();
    let ran = ran(Fake::new(PLANS[0], Some(fail)), BATCHES, false, &pool);
    let error = ran.error.expect("the run's error");
    assert!(ends_at_report_failure(&error), "{error:#}");
    assert_eq!(
        ran.tape,
        format!("R prolog\n{}{}", full(0), partial(1, Stage::Write))
    );
    assert_eq!(ran.sizes.len(), 2);
    assert_eq!(ran.setups, [0, 1]);
}

#[test]
fn a_fused_search_error_falls_on_the_units_first_batch() {
    let fail = Fail {
        stage: Stage::Search,
        batch: 3,
    };
    let pool = SearchPool::x_serial();
    for by_step in [true, false] {
        let mut program = Fake::new(PLANS[3], Some(fail));
        program.fused = true;
        let ran = ran(program, BATCHES, by_step, &pool);
        assert_eq!(
            ran.error.map(|error| error.to_string()).as_deref(),
            Some("search error in the unit from batch 2")
        );
        assert_eq!(
            ran.tape,
            format!(
                "R prolog\n{}{}{}",
                full(0),
                full(1),
                partial(2, Stage::Search)
            )
        );
    }
}

#[test]
fn the_size_of_each_read_follows_the_reports_before_it() {
    let pool = SearchPool::x_serial();
    let ran = ran(Fake::new(PLANS[0], None), 3, true, &pool);
    assert!(ran.error.is_none());
    assert_eq!(ran.sizes, [100, 101, 102, 103]);
}

#[cfg(feature = "parallel")]
#[test]
fn units_that_finish_out_of_order_commit_in_order() {
    let ran = crate::utils::threading::with_search_pool(2, "fake", |pool| {
        let mut program = Fake::new(PLANS[2], None);
        program.order = Some(Order::default());
        Ok(ran(program, 2, true, pool))
    })
    .unwrap();
    assert!(ran.error.is_none());
    assert_eq!(ran.finished, [1, 0]);
    let (tape, committed, _) = expected(None, 2);
    assert_eq!((ran.tape, ran.committed), (tape, committed));
}
