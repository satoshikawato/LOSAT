//! The batch loop (`BatchRun`) with a fake program: what a run writes when it stops in each stage
//! of a batch, under each grouping of the searches (`UnitPlan`), by `step` and by `run`, and the
//! table of refusal classes (`tests/fixtures/batch_run/classes.tsv`) of every program that runs
//! its batches through the loop.

use std::collections::HashSet;
use std::io::Write;
use std::sync::{Arc, Mutex};

use anyhow::{anyhow, Result};

use super::*;
use crate::report::ostream::{ends_at_report_failure, ReportStream, ReportWrite};
#[cfg(feature = "parallel")]
use crate::utils::thread_wait_tests::Signal;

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
    /// The report's device (a closed pipe) at the epilog.
    Epilog,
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
            "epilog" => Stage::Epilog,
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
            Stage::Epilog => "epilog",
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

/// The fake's search strategy export, under the rule of `StrategyExport::write_with` and
/// `StrategyExport::note_searched` (report/archive/strategy.rs): a batch's request follows the
/// requests and the notes of the batches before it and comes before its own note; the notes come
/// in the run's order.
#[derive(Default)]
struct Export {
    requested: usize,
    noted: usize,
    /// The requests and notes, in the order they were made.
    log: Vec<String>,
}

impl Export {
    fn request(&mut self, batch: usize) -> Result<()> {
        anyhow::ensure!(
            batch == self.requested && self.noted == self.requested,
            "the request of batch {batch} does not follow the requests ({}) and the notes ({})",
            self.requested,
            self.noted
        );
        self.requested += 1;
        self.log.push(format!("request {batch}"));
        Ok(())
    }

    fn note(&mut self, batch: usize) -> Result<()> {
        anyhow::ensure!(
            batch == self.noted,
            "batch {batch} noted after the batches through {}",
            self.noted
        );
        self.noted += 1;
        self.log.push(format!("note {batch}"));
        Ok(())
    }
}

/// A program whose every write goes to the tape: the reader's post `W read k`, the request's,
/// the set-up's and the search's posts in the batch's place, then its report's diagnostics
/// `W query k` and its report `R report k`. A stage that fails makes its post, then returns
/// `<stage> error in batch k`; a report that fails writes `R report k part` and its post first.
struct Fake {
    plan: Plan,
    fail: Option<Fail>,
    /// The report's device and the diagnostics.
    tape: Tape,
    /// A search of a unit fails as a whole (no result for any of its batches).
    fused: bool,
    /// A search of a unit fails after the results of all its batches.
    late: bool,
    /// The search of batch 0 waits until the search of batch 1 is done: the batches in the order
    /// their searches finished.
    #[cfg(feature = "parallel")]
    order: Option<Signal<Vec<usize>>>,
    /// The search strategy export, and the stage that notes each batch (search or report).
    export: Option<(Stage, Mutex<Export>)>,
    /// The tape as each search starts.
    seen: Option<Mutex<Vec<String>>>,
    /// The search of the unit with this batch panics.
    panics: Option<usize>,
    /// The results of a window's searches less its units: 1 for one more (the first unit's
    /// results again, before the others), -1 for one fewer (the last unit's dropped).
    miscount: isize,
    reported: u32,
    setups: Vec<usize>,
}

impl Fake {
    fn new(plan: Plan, fail: Option<Fail>) -> Self {
        Fake {
            plan,
            fail,
            tape: Tape::default(),
            fused: false,
            late: false,
            #[cfg(feature = "parallel")]
            order: None,
            export: None,
            seen: None,
            panics: None,
            miscount: 0,
            reported: 0,
            setups: Vec::new(),
        }
    }

    /// Notes `batch` in the search strategy export where `stage` is the stage that notes.
    fn note(&self, stage: Stage, batch: usize) -> Result<()> {
        match &self.export {
            Some((notes, export)) if *notes == stage => export.lock().unwrap().note(batch),
            _ => Ok(()),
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
        if let Some(batch) = self.panics.filter(|batch| unit.contains(batch)) {
            panic!("search panic in batch {batch}");
        }
        let first = unit.first().copied().unwrap_or_default();
        let fails = unit.iter().any(|&batch| self.fails(Stage::Search, batch));
        if self.fused && fails {
            if let Some(cx) = cx.first_mut() {
                cx.posts().lines(format!("W search {first}\n").as_bytes());
            }
            return Searched::stopped(
                Vec::new(),
                anyhow!("search error in the unit from batch {first}"),
            );
        }
        let mut found = Vec::new();
        for (&batch, cx) in unit.iter().zip(cx.iter_mut()) {
            cx.posts().lines(format!("W search {batch}\n").as_bytes());
            // A search that fails after its results fails at its unit's end.
            let searched = if self.late {
                Ok(())
            } else {
                self.stage(Stage::Search, batch)
            };
            if let Err(error) = searched.and_then(|()| self.note(Stage::Search, batch)) {
                return Searched::stopped(found, error);
            }
            found.push(batch);
        }
        if self.late && fails {
            return Searched::stopped(
                found,
                anyhow!("search error after the unit from batch {first}"),
            );
        }
        Searched::all(found)
    }
}

#[cfg(feature = "parallel")]
impl Fake {
    /// The search of batch 0 waits until the search of batch 1 is done (`Signal`: it gives up only
    /// after a minute, and the run's `finished` then fails the test).
    fn wait_turn(&self, unit: &[usize]) {
        let Some(order) = &self.order else { return };
        if unit.contains(&0) {
            order.wait_until(|finished| finished.contains(&1));
        }
    }

    fn finish_turn(&self, unit: &[usize]) {
        let Some(order) = &self.order else { return };
        order.update(|finished| finished.extend_from_slice(unit));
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
        self.stage(Stage::Request, *batch)?;
        match &self.export {
            Some((_, export)) => export.lock().unwrap().request(*batch),
            None => Ok(()),
        }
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
        if let Some(seen) = &self.seen {
            seen.lock().unwrap().push(self.tape.text());
        }
        #[cfg(feature = "parallel")]
        self.wait_turn(unit);
        let searched = self.search_unit(unit, cx);
        #[cfg(feature = "parallel")]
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
        self.note(Stage::Report, *batch)?;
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
        let first = units.first().map(|unit| unit.batches.to_vec());
        let mut searched: Vec<Searched<usize>> = if self.plan.side_by_side {
            side_by_side(self, units, pool)
        } else {
            units
                .iter_mut()
                .map(|unit| self.search(unit.batches, &mut *unit.cx, pool))
                .collect()
        };
        match self.miscount {
            1 => searched.insert(0, Searched::all(first.unwrap_or_default())),
            -1 => drop(searched.pop()),
            _ => {}
        }
        searched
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
    /// The batches in the order their searches finished (`Fake::order`; a wait that gave up
    /// fails the run here).
    #[cfg(feature = "parallel")]
    finished: Vec<usize>,
    /// The search strategy export's requests and notes (`Fake::export`).
    requests: Vec<String>,
    /// The tape as each search started (`Fake::seen`).
    seen: Vec<String>,
}

/// The run of `program` over `batches` batches with `pool`, by `step` (`by_step`) or by `run`,
/// writing to a report device that `program.fail` closes at its report or at the epilog.
fn ran(mut program: Fake, batches: usize, by_step: bool, pool: &SearchPool<'_>) -> Ran {
    let limit = match program.fail {
        Some(Fail {
            stage: Stage::Write,
            batch,
        }) => Some(reports_before(batch).len()),
        Some(Fail {
            stage: Stage::Epilog,
            ..
        }) => Some(reports_before(batches).len()),
        _ => None,
    };
    let tape = program.tape.clone();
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
        let mut batch_run = BatchRun::new(&mut program, source(batches, fail, &mut sizes));
        let mut error = None;
        while let Some(result) = batch_run.step(pool, &mut out) {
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
        #[cfg(feature = "parallel")]
        finished: program
            .order
            .map(|order| {
                assert!(
                    !order.gave_up(),
                    "the search of batch 1 did not finish within a minute"
                );
                order.read(Vec::clone)
            })
            .unwrap_or_default(),
        requests: program
            .export
            .map(|(_, export)| export.into_inner().unwrap().log)
            .unwrap_or_default(),
        seen: program
            .seen
            .map(|seen| seen.into_inner().unwrap())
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
        Stage::Prolog | Stage::Epilog => 0,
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

/// What a run whose batch `fail.batch` stops at `fail.stage` (or whose epilog fails) writes, its
/// steps, and the number of reads NCBI makes (one for each batch through the failing one).
fn expected(fail: Option<Fail>, batches: usize) -> (String, Vec<Committed>, usize) {
    let stop = match fail {
        Some(Fail {
            stage: Stage::Prolog,
            ..
        }) => return (String::new(), Vec::new(), 0),
        Some(Fail { stage, batch }) if stage != Stage::Epilog => Some((batch, stage)),
        _ => None,
    };
    let reported = stop.map_or(batches, |(batch, _)| batch);
    let mut tape = String::from("R prolog\n");
    let mut committed = vec![Committed::Prolog];
    for batch in 0..reported {
        tape += &full(batch);
        committed.push(Committed::Batch(batch));
    }
    match stop {
        Some((batch, stage)) => tape += &partial(batch, stage),
        None if fail.is_none() => {
            tape += "R epilog\n";
            committed.push(Committed::Epilog);
        }
        None => {}
    }
    (tape, committed, reported + 1)
}

/// Checks the run of the class `fail` over `batches` batches under every plan, by `step` and by
/// `run`, against NCBI's writes; `what` names the class.
fn check_class(what: &str, fail: Option<Fail>, batches: usize) {
    let (tape, committed, reads) = expected(fail, batches);
    let pool = SearchPool::x_serial(crate::utils::stop::Stop::NONE);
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
                        stage: Stage::Write | Stage::Epilog,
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

/// The types under `src` that run their batches through the loop, by name: every
/// `impl BatchProgram for <type>` (`batch_programs`) of a file's code (`code_of`).
fn programs_on_the_loop() -> Vec<String> {
    let mut programs = Vec::new();
    let mut dirs = vec![std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src")];
    while let Some(dir) = dirs.pop() {
        for entry in std::fs::read_dir(&dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
                continue;
            }
            if path.extension().is_none_or(|extension| extension != "rs") {
                continue;
            }
            let text = std::fs::read_to_string(&path)
                .unwrap_or_else(|error| panic!("{}: {error}", path.display()));
            if text.contains("BatchProgram") {
                programs.extend(batch_programs(&code_of(&text)));
            }
        }
    }
    programs.sort_unstable();
    programs.dedup();
    programs
}

/// `text` with its comments (line and block, nested) and literals (strings, raw strings,
/// characters) blanked, newlines kept.
fn code_of(text: &str) -> String {
    let mut code = text.as_bytes().to_vec();
    let mut i = 0;
    while i < code.len() {
        let end = literal_end(text.as_bytes(), i);
        if end == i {
            i += 1;
            continue;
        }
        for byte in code[i..end].iter_mut().filter(|byte| **byte != b'\n') {
            *byte = b' ';
        }
        i = end;
    }
    String::from_utf8_lossy(&code).into_owned()
}

/// The end of the comment or literal that starts at `i` of `s` (`i` where none starts).
fn literal_end(s: &[u8], i: usize) -> usize {
    let at = |k: usize| s.get(k).copied().unwrap_or(0);
    // The end of the first `pattern` from `from`, or of `s`.
    let past = |from: usize, pattern: &[u8]| {
        s.get(from..)
            .and_then(|rest| rest.windows(pattern.len()).position(|w| w == pattern))
            .map_or(s.len(), |k| from + k + pattern.len())
    };
    let word_before = i > 0 && (s[i - 1].is_ascii_alphanumeric() || s[i - 1] == b'_');
    match (at(i), at(i + 1)) {
        (b'/', b'/') => past(i, b"\n"),
        (b'/', b'*') => {
            let (mut depth, mut k) = (0, i);
            while k < s.len() {
                match (at(k), at(k + 1)) {
                    (b'/', b'*') => (depth, k) = (depth + 1, k + 2),
                    (b'*', b'/') if depth == 1 => return k + 2,
                    (b'*', b'/') => (depth, k) = (depth - 1, k + 2),
                    _ => k += 1,
                }
            }
            s.len()
        }
        (b'"', _) => {
            let mut k = i + 1;
            while k < s.len() && s[k] != b'"' {
                k += if s[k] == b'\\' { 2 } else { 1 };
            }
            (k + 1).min(s.len())
        }
        (b'r', _) | (b'b' | b'c', b'r') if !word_before => {
            let open = i + if at(i) == b'r' { 1 } else { 2 };
            let hashes = s[open..].iter().take_while(|&&b| b == b'#').count();
            if at(open + hashes) != b'"' {
                return i;
            }
            let mut close = vec![b'"'];
            close.resize(hashes + 1, b'#');
            past(open + hashes + 1, &close)
        }
        (b'\'', b'\\') => past(i + 3, b"'"),
        (b'\'', c) if c != b'\'' && c != b'\n' && c != 0 => {
            let end = i + 1 + c.leading_ones().max(1) as usize;
            if at(end) == b'\'' {
                end + 1
            } else {
                // A lifetime or a label.
                i
            }
        }
        _ => i,
    }
}

/// The names of the types that `code` (`code_of`) implements `BatchProgram` for: after `impl`
/// and its generics, the trait by any path (or a name it is imported as here), `for` and the
/// type by any path (its last name), wherever the header breaks its lines; not a program lent
/// as `&` or `&mut` (the loop's own impl).
fn batch_programs(code: &str) -> Vec<String> {
    let bytes = code.as_bytes();
    let word = |b: u8| b.is_ascii_alphanumeric() || b == b'_';
    let mut tokens: Vec<&[u8]> = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        let end = if word(bytes[i]) {
            i + bytes[i..].iter().take_while(|&&b| word(b)).count()
        } else if bytes[i..].starts_with(b"::") || bytes[i..].starts_with(b"->") {
            i + 2
        } else {
            i + 1
        };
        if !bytes[i].is_ascii_whitespace() {
            tokens.push(&bytes[i..end]);
        }
        i = end;
    }
    let is = |k: usize, token: &[u8]| tokens.get(k).is_some_and(|t| *t == token);
    // The last name of the path from `k`.
    let last_name = |mut k: usize| {
        k += usize::from(is(k, b"::"));
        while is(k + 1, b"::") {
            k += 2;
        }
        k
    };
    let mut traits: Vec<&[u8]> = vec![b"BatchProgram"];
    for k in 0..tokens.len() {
        if is(k, b"BatchProgram") && is(k + 1, b"as") {
            traits.extend(tokens.get(k + 2));
        }
    }
    let mut programs = Vec::new();
    for start in (0..tokens.len()).filter(|&k| is(k, b"impl")) {
        let mut k = start + 1;
        if is(k, b"<") {
            let mut depth = 0;
            while let Some(&token) = tokens.get(k) {
                k += 1;
                depth += i32::from(token == b"<") - i32::from(token == b">");
                if depth == 0 {
                    break;
                }
            }
        }
        k = last_name(k);
        if !traits.iter().any(|name| is(k, name)) || !is(k + 1, b"for") || is(k + 2, b"&") {
            continue;
        }
        let name = tokens.get(last_name(k + 2)).copied().unwrap_or_default();
        if name
            .first()
            .is_some_and(|b| b.is_ascii_alphabetic() || *b == b'_')
        {
            programs.push(String::from_utf8_lossy(name).into_owned());
        }
    }
    programs
}

#[test]
fn the_program_scan_reads_each_form_of_the_impl_header() {
    let headers: &[(&str, &[&str])] = &[
        ("impl BatchProgram for Fake {", &["Fake"]),
        (
            "impl crate::blastinput::batch_run::BatchProgram for Tblastx<'_> {",
            &["Tblastx"],
        ),
        (
            "impl<'a, R: ReportWrite + ?Sized, S: FnMut(u32) -> ReadResult<Batch>> \
             BatchProgram\n    for Tblastx<'a, R, S>\nwhere\n    R: Send,\n{",
            &["Tblastx"],
        ),
        (
            "impl<T> ::losat::BatchProgram\nfor\nsuper::Blastx<T> {}",
            &["Blastx"],
        ),
        (
            "use super::BatchProgram as Program;\nimpl Program for Rpstblastn {}",
            &["Rpstblastn"],
        ),
        // The loop's own impl, for a program lent as `&mut`, and other impls.
        (
            "impl<P: BatchProgram + ?Sized> BatchProgram for &mut P {",
            &[],
        ),
        ("impl<'p, P: BatchProgram> BatchProgram for &'p P {}", &[]),
        (
            "impl Iterator for Batches {}\nfn run() -> impl BatchProgram {}",
            &[],
        ),
        // Comments and literals.
        (
            "// impl BatchProgram for Ghost {}\n/* impl BatchProgram for Ghost {} */",
            &[],
        ),
        ("/*\nimpl BatchProgram for Ghost {}\n*/", &[]),
        ("const A: &str = \"\nimpl BatchProgram for Ghost {}\";", &[]),
        (
            "/* a /* nested */ impl BatchProgram for Ghost {} */\n\
             impl BatchProgram for Real {}",
            &["Real"],
        ),
        (
            "const A: &str = \"impl BatchProgram for Ghost {}\";\nconst B: char = '\"';\n\
             const C: &str = r#\"\" impl BatchProgram for Ghost\"#;\n\
             impl<'a> BatchProgram for Real<'a> {}",
            &["Real"],
        ),
    ];
    for &(header, programs) in headers {
        assert_eq!(batch_programs(&code_of(header)), programs, "{header}");
    }
}

#[test]
fn every_program_on_the_loop_has_every_class() {
    let rows = rows();
    let programs = programs_on_the_loop();
    let classes = |program: &str| {
        let mut classes: Vec<&str> = rows
            .iter()
            .filter(|row| row[0] == program)
            .map(|row| row[1])
            .collect();
        classes.sort_unstable();
        classes
    };
    let fake = classes("Fake");
    assert!(fake.len() >= 16, "{fake:?}");
    assert!(fake.windows(2).all(|pair| pair[0] != pair[1]), "{fake:?}");
    assert!(
        programs.iter().any(|program| program == "Fake"),
        "{programs:?}"
    );
    for program in &programs {
        assert_eq!(
            classes(program),
            fake,
            "the rows of {program} (`impl BatchProgram for {program}`) in \
             tests/fixtures/batch_run/classes.tsv"
        );
    }
    for row in &rows {
        assert!(
            programs.iter().any(|program| program == row[0]),
            "{}: a program of the table that does not run its batches through the loop",
            row[0]
        );
    }
}

/// The ids of the rows of NCBI's frozen bytes (`kind ncbi`) in `tests/db_search_manifest`.
fn frozen_cases() -> HashSet<String> {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search_manifest");
    let mut cases = HashSet::new();
    for entry in std::fs::read_dir(&dir).unwrap() {
        let path = entry.unwrap().path();
        if path.extension().is_none_or(|extension| extension != "tsv") {
            continue;
        }
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|error| panic!("{}: {error}", path.display()));
        let mut lines = text.lines().filter(|line| !line.starts_with('#'));
        let columns: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
        let column = |name: &str| {
            columns
                .iter()
                .position(|column| *column == name)
                .unwrap_or_else(|| panic!("{}: no column {name}", path.display()))
        };
        let (id, kind) = (column("row_id"), column("kind"));
        for line in lines {
            let cells: Vec<&str> = line.split('\t').collect();
            if cells.get(kind) == Some(&"ncbi") {
                cases.extend(cells.get(id).map(|id| id.to_string()));
            }
        }
    }
    cases
}

/// What is wrong with the cases of the program rows of `rows` (not `Fake`'s): each names a row of
/// NCBI's frozen bytes of `frozen`, and no two classes of a program name the same row.
fn program_case_faults(rows: &[[&str; 5]], frozen: &HashSet<String>) -> Vec<String> {
    let mut faults = Vec::new();
    let mut named = HashSet::new();
    for &[program, class, _, _, case] in rows.iter().filter(|row| row[0] != "Fake") {
        if !frozen.contains(case) {
            faults.push(format!(
                "{program} {class}: {case} is not a `kind ncbi` row of tests/db_search_manifest"
            ));
        }
        if !named.insert((program, case)) {
            faults.push(format!(
                "{program} {class}: {case} is the case of another class"
            ));
        }
    }
    faults
}

#[test]
fn each_program_row_names_a_frozen_case() {
    let frozen = frozen_cases();
    assert!(frozen.len() > 10_000, "{}", frozen.len());
    assert_eq!(program_case_faults(&rows(), &frozen), Vec::<String>::new());
    // A frozen row is a case; a placeholder, a misspelt id, and one row for two classes are not.
    let id = frozen.iter().min().unwrap().as_str();
    let typo = format!("{id}x");
    assert!(!frozen.contains(&typo), "{typo}");
    let good = [["Tblastx", "whole", "none", "0", id]];
    assert_eq!(program_case_faults(&good, &frozen), Vec::<String>::new());
    let bad = [
        ["Tblastx", "search-first", "search", "1", "<anything>"],
        ["Tblastx", "read-later", "read", "2", typo.as_str()],
        ["Tblastx", "whole", "none", "0", id],
        ["Tblastx", "empty", "none", "0", id],
    ];
    let faults = program_case_faults(&bad, &frozen);
    assert_eq!(faults.len(), 3, "{faults:?}");
    assert!(faults[0].starts_with("Tblastx search-first: <anything> is not"));
    assert!(faults[1].starts_with(&format!("Tblastx read-later: {typo} is not")));
    assert_eq!(
        faults[2],
        format!("Tblastx empty: {id} is the case of another class")
    );
}

#[test]
fn each_class_writes_what_ncbi_writes_before_the_error() {
    let mut checked = 0;
    for [program, class, stage, batch, _] in rows() {
        if program != "Fake" {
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
    assert!(checked >= 16);
}

#[test]
fn the_first_batch_of_a_window_is_written_before_its_search() {
    let pool = SearchPool::x_serial(crate::utils::stop::Stop::NONE);
    let mut program = Fake::new(PLANS[0], None);
    program.seen = Some(Mutex::default());
    let ran = ran(program, BATCHES, true, &pool);
    assert!(ran.error.is_none(), "{:?}", ran.error);
    let mut before = String::from("R prolog\n");
    let mut seen = Vec::new();
    for batch in 0..BATCHES {
        seen.push(format!(
            "{before}W read {batch}\nW request {batch}\nW setup {batch}\n"
        ));
        before += &full(batch);
    }
    assert_eq!(ran.seen, seen);
}

#[test]
fn a_closed_pipe_stops_before_the_next_batch_is_read() {
    let fail = Fail {
        stage: Stage::Write,
        batch: 1,
    };
    let pool = SearchPool::x_serial(crate::utils::stop::Stop::NONE);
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
fn a_fused_search_error_falls_on_the_first_batch_of_its_unit() {
    let fail = Fail {
        stage: Stage::Search,
        batch: 3,
    };
    let pool = SearchPool::x_serial(crate::utils::stop::Stop::NONE);
    // Units of 2 ([0, 1], [2, 3], [4]), and units of 3 that batch 2 starts ([0, 1], [2, 3, 4]).
    for plan in [PLANS[3], PLANS[5]] {
        for by_step in [true, false] {
            let mut program = Fake::new(plan, Some(fail));
            program.fused = true;
            let ran = ran(program, BATCHES, by_step, &pool);
            let case = format!("{}, by step: {by_step}", plan.name);
            assert_eq!(
                ran.error.map(|error| error.to_string()).as_deref(),
                Some("search error in the unit from batch 2"),
                "{case}"
            );
            assert_eq!(
                ran.tape,
                format!(
                    "R prolog\n{}{}{}",
                    full(0),
                    full(1),
                    partial(2, Stage::Search)
                ),
                "{case}"
            );
        }
    }
}

#[test]
fn a_search_that_fails_after_its_results_stops_at_the_last_batch_of_its_unit() {
    let fail = Fail {
        stage: Stage::Search,
        batch: 2,
    };
    let pool = SearchPool::x_serial(crate::utils::stop::Stop::NONE);
    // One batch at a time: batch 2's search fails after its result. Units of 2 ([0, 1], [2, 3],
    // [4]): the search of the unit from batch 2 fails after the results of batches 2 and 3.
    for (plan, stops) in [(PLANS[0], 2), (PLANS[3], 3)] {
        for by_step in [true, false] {
            let mut program = Fake::new(plan, Some(fail));
            program.late = true;
            let ran = ran(program, BATCHES, by_step, &pool);
            let case = format!("{}, by step: {by_step}", plan.name);
            assert_eq!(
                ran.error.map(|error| error.to_string()).as_deref(),
                Some("search error after the unit from batch 2"),
                "{case}"
            );
            let stop = Fail {
                stage: Stage::Search,
                batch: stops,
            };
            assert_eq!(ran.tape, expected(Some(stop), BATCHES).0, "{case}");
        }
    }
}

#[test]
fn a_window_search_with_more_or_fewer_results_than_units_is_an_internal_error() {
    let pool = SearchPool::x_serial(crate::utils::stop::Stop::NONE);
    for plan in PLANS {
        // The units of the first window.
        let units = plan.window.min(BATCHES.div_ceil(plan.unit));
        for miscount in [1, -1] {
            for by_step in [true, false] {
                let mut program = Fake::new(plan, None);
                program.miscount = miscount;
                let ran = ran(program, BATCHES, by_step, &pool);
                let case = format!("{miscount:+} results, {}, by step: {by_step}", plan.name);
                let count = units.checked_add_signed(miscount).unwrap();
                assert_eq!(
                    ran.error.map(|error| error.to_string()),
                    Some(format!(
                        "LOSAT internal error: the search of a window gave {count} unit results, \
                         not {units}"
                    )),
                    "{case}"
                );
                // No batch of the window is reported: the run stops at its first batch's search.
                let stop = Fail {
                    stage: Stage::Search,
                    batch: 0,
                };
                assert_eq!(ran.tape, expected(Some(stop), BATCHES).0, "{case}");
            }
        }
    }
}

#[test]
fn a_run_left_by_a_panic_gives_no_more_batches() {
    let pool = SearchPool::x_serial(crate::utils::stop::Stop::NONE);
    for plan in PLANS {
        let mut program = Fake {
            panics: Some(1),
            ..Fake::new(plan, None)
        };
        let tape = program.tape.clone();
        let device = Device {
            tape: tape.clone(),
            written: 0,
            limit: None,
        };
        let mut stream = ReportStream::memory(Box::new(device), "fake");
        let mut diagnostics = tape.clone();
        let mut out = Emit::<dyn ReportWrite>::new(&mut stream, &mut diagnostics, None);
        let mut sizes = Vec::new();
        let mut batch_run = BatchRun::new(&mut program, source(BATCHES, None, &mut sizes));
        let mut committed = Vec::new();
        let panicked = loop {
            let step = std::panic::AssertUnwindSafe(|| batch_run.step(&pool, &mut out));
            match std::panic::catch_unwind(step) {
                Ok(Some(result)) => committed.push(result.unwrap()),
                Ok(None) => break false,
                Err(_) => break true,
            }
        };
        assert!(panicked, "{}", plan.name);
        // The caller caught the panic of batch 1's search: the run has ended.
        assert!(batch_run.step(&pool, &mut out).is_none(), "{}", plan.name);
        assert!(
            committed
                .iter()
                .all(|step| matches!(step, Committed::Prolog | Committed::Batch(0))),
            "{}: {committed:?}",
            plan.name
        );
    }
}

#[test]
fn a_batch_read_ahead_is_requested_after_the_batch_before_is_noted() {
    let pool = SearchPool::x_serial(crate::utils::stop::Stop::NONE);
    let order: Vec<String> = (0..BATCHES)
        .flat_map(|batch| [format!("request {batch}"), format!("note {batch}")])
        .collect();
    // A program that reads batches ahead notes each in its report; with one batch at a time a
    // program may note in its search.
    for (notes, plans) in [(Stage::Report, &PLANS[..]), (Stage::Search, &PLANS[..1])] {
        for &plan in plans {
            for by_step in [true, false] {
                let mut program = Fake::new(plan, None);
                program.export = Some((notes, Mutex::default()));
                let ran = ran(program, BATCHES, by_step, &pool);
                let case = format!(
                    "notes in the {}, {}, by step: {by_step}",
                    notes.name(),
                    plan.name
                );
                assert!(ran.error.is_none(), "{case}: {:?}", ran.error);
                assert_eq!(ran.requests, order, "{case}");
                assert_eq!(ran.tape, expected(None, BATCHES).0, "{case}");
            }
        }
    }
    // A run that stops at batch 1's search, in a window that read batches 0 to 4: the batches
    // read after it are never requested.
    let fail = Fail {
        stage: Stage::Search,
        batch: 1,
    };
    let mut program = Fake::new(PLANS[4], Some(fail));
    program.export = Some((Stage::Report, Mutex::default()));
    let ran = ran(program, BATCHES, true, &pool);
    assert_eq!(
        ran.error.map(|error| error.to_string()).as_deref(),
        Some("search error in batch 1")
    );
    assert_eq!(ran.requests, ["request 0", "note 0", "request 1"]);
    assert_eq!(ran.tape, expected(Some(fail), BATCHES).0);
}

#[test]
fn the_size_of_each_read_follows_the_reports_before_it() {
    let pool = SearchPool::x_serial(crate::utils::stop::Stop::NONE);
    let ran = ran(Fake::new(PLANS[0], None), 3, true, &pool);
    assert!(ran.error.is_none());
    assert_eq!(ran.sizes, [100, 101, 102, 103]);
}

#[cfg(feature = "parallel")]
#[test]
fn units_that_finish_out_of_order_commit_in_order() {
    let ran = crate::utils::threading::with_search_pool(2, "fake", |pool| {
        let mut program = Fake::new(PLANS[2], None);
        program.order = Some(Signal::default());
        Ok(ran(program, 2, true, pool))
    })
    .unwrap();
    assert!(ran.error.is_none());
    assert_eq!(ran.finished, [1, 0]);
    let (tape, committed, _) = expected(None, 2);
    assert_eq!((ran.tape, ran.committed), (tape, committed));
}
