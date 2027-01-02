//! What the tests of a stopped search share (`stop.rs` for TBLASTX and the library's own part, and
//! `stop_*.rs` for the other programs): the inputs, the watchdog, and the stops at the looks of a
//! whole run.
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354

use crate::api::{
    read_fasta, run, run_batches, run_collect, run_to_file, validate, Error, FastaRecord, Inputs,
    Outcome, Program, Role, Search, StopSignal,
};

/// How long a test may go without a step (`step`) before `watched` ends the process: far more than
/// one search takes in a debug build on a machine that is busy with other work.
const STEP_LIMIT: std::time::Duration = std::time::Duration::from_secs(600);

thread_local! {
    /// Where the test of this thread reports its steps to its watchdog.
    static STEPS: std::cell::RefCell<Option<std::sync::mpsc::Sender<()>>> =
        const { std::cell::RefCell::new(None) };
}

/// Tells the watchdog of this thread's test that a search has ended.
pub(in crate::api) fn step() {
    STEPS.with_borrow(|steps| {
        if let Some(steps) = steps {
            let _ = steps.send(());
        }
    });
}

/// Runs `test`, and ends the process with the test's name where a search of it hangs: a stop that
/// leaves a waiter asleep never returns. The limit is for one step, not for the test, so that a
/// slow machine does not end a test that goes on.
pub(in crate::api) fn watched(name: &'static str, test: impl FnOnce()) {
    /// Takes the sender away also where the test panics.
    struct Watch;
    impl Drop for Watch {
        fn drop(&mut self) {
            STEPS.set(None);
        }
    }
    let (steps, seen) = std::sync::mpsc::channel::<()>();
    std::thread::spawn(move || loop {
        match seen.recv_timeout(STEP_LIMIT) {
            Ok(()) => {}
            Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => break,
            Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {
                eprintln!("{name}: no search has ended for {STEP_LIMIT:?}");
                std::process::abort();
            }
        }
    });
    STEPS.set(Some(steps));
    let _watch = Watch;
    test();
}

fn records(program: Program, role: Role, sequences: &[&[u8]]) -> Vec<FastaRecord> {
    let mut fasta = Vec::new();
    for (index, sequence) in sequences.iter().enumerate() {
        fasta.extend_from_slice(format!(">s{index}\n").as_bytes());
        fasta.extend_from_slice(sequence);
        fasta.push(b'\n');
    }
    read_fasta(program, role, &fasta).expect("records")
}

/// A search's program and inputs.
pub(super) struct Case {
    program: Program,
    pub(super) query: Vec<FastaRecord>,
    pub(super) subject: Vec<FastaRecord>,
    /// The `-db` name of `subject`'s sequences, which the case searches instead.
    database: Option<String>,
    /// psiblast's `Inputs::phi_pattern`.
    pub(super) pattern: Option<Vec<u8>>,
    /// The reports that each run of `stop_everywhere` writes.
    pub(super) formats: &'static [&'static str],
}

impl Case {
    pub(super) fn new(program: Program, queries: &[&[u8]], subjects: &[&[u8]]) -> Self {
        Case {
            program,
            query: records(program, Role::Query, queries),
            subject: records(program, Role::Subject, subjects),
            database: None,
            pattern: None,
            formats: &FORMATS,
        }
    }

    /// Queries against the database `name`, which is there already: rpsblast searches profiles,
    /// which no sequences make.
    pub(super) fn of_ready_database(
        program: Program,
        queries: &[&[u8]],
        name: &std::path::Path,
    ) -> Self {
        Case {
            program,
            query: records(program, Role::Query, queries),
            subject: Vec::new(),
            database: Some(name.display().to_string()),
            pattern: None,
            formats: &FORMATS,
        }
    }

    /// The case with one more query before its own, which the search warns of: unknown letters
    /// alone, which find nothing, or for psiblast and deltablast, which end with an error at such a
    /// query, its first query with an `O`.
    pub(super) fn after_query_with_warning(mut self) -> Self {
        let letters = match self.program {
            Program::Psiblast | Program::Deltablast => {
                let mut letters = self.query[0].seq().to_vec();
                letters[10] = b'O';
                letters
            }
            Program::Blastp | Program::Tblastn => b"X".repeat(60),
            _ => b"N".repeat(60),
        };
        let query = records(self.program, Role::Query, &[&letters]);
        self.query.splice(0..0, query);
        self
    }

    /// The case with a database of its subjects, made in `folder`.
    pub(super) fn of_database(self, folder: &std::path::Path) -> Self {
        self.of_made_database(folder, &[], |index| format!("s{index}"))
    }

    /// `of_database` of a database with parsed Seq-ids, by which the reports of TBLASTN and
    /// PSI-BLAST walk the loads of NCBI's data loader: accessions, which a prefetch resolves one
    /// by one (it resolves local ids, whose order LOSAT does not know, as one group).
    pub(super) fn of_parsed_database(self, folder: &std::path::Path) -> Self {
        let protein = self.has_protein_subjects();
        self.of_made_database(folder, &["-parse_seqids"], |index| {
            if protein {
                format!("gb|AAA{:05}.1|", index + 1)
            } else {
                format!("gb|AB{:06}.1|", index + 1)
            }
        })
    }

    fn has_protein_subjects(&self) -> bool {
        matches!(
            self.program,
            Program::Blastp | Program::Blastx | Program::Psiblast | Program::Deltablast
        )
    }

    /// The case with a database of its subjects, which `makeblastdb` makes in `folder` with
    /// `options`, each with the id that `id` gives for its index.
    fn of_made_database(
        self,
        folder: &std::path::Path,
        options: &[&str],
        id: impl Fn(usize) -> String,
    ) -> Self {
        std::fs::create_dir_all(folder).expect("database folder");
        let fasta = folder.join("subject.fa");
        let mut text = Vec::new();
        for (index, record) in self.subject.iter().enumerate() {
            text.extend_from_slice(format!(">{}\n", id(index)).as_bytes());
            text.extend_from_slice(record.seq());
            text.push(b'\n');
        }
        std::fs::write(&fasta, text).expect("subject file");
        let database = folder.join("db").display().to_string();
        let fasta = fasta.display().to_string();
        let kind = if self.has_protein_subjects() {
            "prot"
        } else {
            "nucl"
        };
        let argv = [
            &["-in", &fasta, "-dbtype", kind, "-out", &database],
            options,
        ]
        .concat();
        crate::api::run_makeblastdb(
            &argv,
            &mut std::io::empty(),
            &mut Vec::new(),
            &mut Vec::new(),
        )
        .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
        Case {
            database: Some(database),
            ..self
        }
    }

    pub(super) fn inputs(&self) -> Inputs<'_> {
        let inputs = match &self.database {
            Some(database) => Inputs::database(&self.query, database),
            None => Inputs::new(&self.query, &self.subject),
        };
        match &self.pattern {
            Some(pattern) => inputs.phi_pattern(pattern),
            None => inputs,
        }
    }
}

/// `letters` letters of `sequence` from `start`, both cut to its length.
pub(super) fn part(sequence: &[u8], start: usize, letters: usize) -> &[u8] {
    let start = start.min(sequence.len());
    &sequence[start..(start + letters).min(sequence.len())]
}

/// A search of `program` with `options` at `threads` threads.
pub(super) fn search(program: Program, options: &[&str], threads: usize) -> Search {
    let threads = threads.to_string();
    let argv = [options, &["-num_threads", &threads]].concat();
    validate(program, &argv).expect("argv")
}

pub(super) const FORMATS: [&str; 4] = ["0", "5", "6", "11"];

pub(super) fn collect(search: &Search, case: &Case) -> Outcome {
    let outcome = run_collect(search, case.inputs(), case.formats).expect("search");
    step();
    outcome
}

/// Some of the looks of a whole run, from the first to the last, with the first two inside each of
/// the engine's paths that it took; and these paths.
fn looks(search: &Search, case: &Case, whole: &Outcome) -> (Vec<usize>, Vec<&'static str>) {
    let counting = StopSignal::at_look(0);
    let counted = run_collect(search, case.inputs().stop(&counting), case.formats).expect("search");
    assert_eq!(&counted, whole, "a signal that nobody sets changes nothing");
    let n = counting.looks();
    assert!(n > 2, "{n} looks");
    let mut at = vec![1, 2, n / 4, n / 2, 3 * n / 4, n - 1, n];
    let took = counting.took();
    at.extend(took.values().flat_map(|before| [before + 1, before + 2]));
    at.retain(|&at| at > 0);
    at.sort_unstable();
    at.dedup();
    (at, took.into_keys().collect())
}

/// Stops `search` at some of its looks (`looks`): the call gives `Stopped`, and the same search
/// after it, on the same thread, the result of one on a thread that saw no stop. Of a database, a
/// stop at the first title that the search reads leaves the others unread. Gives the engine's paths
/// that the search took.
pub(super) fn stop_everywhere(name: &str, search: &Search, case: &Case) -> Vec<&'static str> {
    let whole =
        std::thread::scope(|scope| scope.spawn(|| collect(search, case)).join().expect("fresh"));
    assert!(!whole.hsps.is_empty(), "{name}: hits");
    let (at, took) = looks(search, case, &whole);
    for at in at {
        let signal = StopSignal::at_look(at);
        let result = run_collect(search, case.inputs().stop(&signal), case.formats);
        step();
        // The number of looks may differ between two runs of several threads.
        if signal.is_stopped() {
            assert_eq!(result, Err(Error::Stopped), "{name}: look {at}");
        } else {
            assert_eq!(result.as_ref(), Ok(&whole), "{name}: no look {at}");
        }
        assert_eq!(
            collect(search, case),
            whole,
            "{name}: the search after a stop at look {at}"
        );
    }
    if case.database.is_some() {
        let [[all, read]] = times_from_a_stop_at(search, case, "titles", ["titles"]);
        let one = case.subject.len() == 1;
        assert!(
            read == 1 && (all > 1 || one),
            "{name}: {read} of {all} titles"
        );
    }
    took
}

/// How many times `search` takes the engine's path `path`: in a whole run, and in one that is stopped
/// at the first look after it took `path`.
pub(super) fn times_until_a_stop(search: &Search, case: &Case, path: &str) -> [usize; 2] {
    let counting = StopSignal::at_look(0);
    let whole = run_collect(search, case.inputs().stop(&counting), case.formats).expect("search");
    step();
    assert!(!whole.hsps.is_empty(), "{path}: hits");
    let took = counting.took();
    let before = took
        .get(path)
        .unwrap_or_else(|| panic!("no {path}, but {took:?}"));
    let signal = StopSignal::at_look(before + 1);
    let result = run_collect(search, case.inputs().stop(&signal), case.formats);
    step();
    assert_eq!(result, Err(Error::Stopped), "{path}");
    [counting.times(path), signal.times(path)]
}

/// How many times `search` takes each of `paths`: in a whole run, and in one that is stopped where it
/// first takes `at`, whatever its other threads do then.
pub(super) fn times_from_a_stop_at<const N: usize>(
    search: &Search,
    case: &Case,
    at: &'static str,
    paths: [&str; N],
) -> [[usize; 2]; N] {
    let counting = StopSignal::at_look(0);
    let whole = run_collect(search, case.inputs().stop(&counting), case.formats).expect("search");
    step();
    assert!(!whole.hsps.is_empty(), "{at}: hits");
    let took = counting.took();
    assert!(took.contains_key(at), "no {at}, but {took:?}");
    let signal = StopSignal::at_path(at);
    let result = run_collect(search, case.inputs().stop(&signal), case.formats);
    step();
    assert_eq!(result, Err(Error::Stopped), "{at}");
    paths.map(|path| [counting.times(path), signal.times(path)])
}

/// Stops `run_batches` of `search` (of `threads` threads) in the second of the `count` batches of
/// `case`: the first is whole, the second is `Stopped`, and there is no third.
pub(super) fn stop_in_the_second_batch(search: &Search, case: &Case, threads: usize, count: usize) {
    let counting = StopSignal::at_look(0);
    let mut ends = Vec::new();
    let mut whole = Vec::new();
    for batch in run_batches(search, case.inputs().stop(&counting)).expect("start") {
        whole.push(batch.expect("batch"));
        step();
        ends.push(counting.looks());
    }
    assert_eq!(whole.len(), count, "batches");
    // The second look of the second batch: it comes before the batch's end at any threads.
    for at in [ends[0] + 1, ends[0] + 2, (ends[0] + ends[1]) / 2] {
        let signal = StopSignal::at_look(at);
        let mut batches = run_batches(search, case.inputs().stop(&signal)).expect("start");
        let first = batches.next().expect("a batch");
        step();
        if threads == 1 {
            assert_eq!(first.as_ref(), Ok(&whole[0]));
        }
        if first.is_ok() {
            let next = batches.next().expect("the stopped batch");
            if threads == 1 || signal.is_stopped() {
                assert_eq!(next, Err(Error::Stopped));
                assert_eq!(batches.next(), None);
            }
        }
    }
}

/// Stops `search` at some looks of the report `outfmt` of `case`: the writer of `run` and the
/// `-out` file of `run_to_file` hold a prefix of the whole report, and nothing is posted.
pub(super) fn stop_while_written(
    search: &Search,
    case: &Case,
    outfmts: &[&str],
    path: &std::path::Path,
) {
    for &outfmt in outfmts {
        let written = |signal: &StopSignal| {
            let mut report = Vec::new();
            let mut diagnostics = Vec::new();
            let inputs = case.inputs().stop(signal);
            let result = run(
                search,
                inputs,
                &mut [(outfmt, &mut report)],
                &mut diagnostics,
            );
            step();
            assert!(!diagnostics.windows(11).any(|text| text == b"interrupted"));
            (result, report, diagnostics)
        };
        let counting = StopSignal::at_look(0);
        let (result, whole, posts) = written(&counting);
        assert_eq!(result, Ok(()));
        let n = counting.looks();
        for at in [1, n / 3, n / 2, 2 * n / 3, n] {
            let signal = StopSignal::at_look(at);
            let (result, cut, cut_posts) = written(&signal);
            assert_eq!(result.is_err(), signal.is_stopped());
            assert!(
                posts.starts_with(&cut_posts),
                "outfmt {outfmt} at look {at}"
            );
            assert!(whole.starts_with(&cut), "outfmt {outfmt} at look {at}");

            let signal = StopSignal::at_look(at);
            let inputs = case.inputs().stop(&signal);
            let result = run_to_file(search, inputs, outfmt, path, &mut Vec::new());
            if signal.is_stopped() {
                assert_eq!(result, Err(Error::Stopped));
            }
            // A stop before the engine starts makes no file.
            let cut = match std::fs::read(path) {
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
                    assert!(signal.is_stopped(), "no -out file, outfmt {outfmt}");
                    Vec::new()
                }
                read => read.expect("the -out file"),
            };
            let _ = std::fs::remove_file(path);
            assert!(
                whole.starts_with(&cut),
                "-out, outfmt {outfmt} at look {at}"
            );
        }
    }
}
