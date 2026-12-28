//! A search that its caller stops inside a query batch (`Inputs::stop`): the call ends at every
//! look of the engine, gives no part of a result, and leaves the `Search` and the thread as they
//! were.
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354

use super::support::{fixture_sequence, temp_path};
use crate::api::{
    read_fasta, run, run_batches, run_collect, run_to_file, validate, Error, FastaRecord, Inputs,
    Outcome, Program, Role, Search, StopSignal,
};

/// Runs `test`, and ends the process with the test's name where it hangs: a stop that leaves a
/// waiter asleep never returns.
pub(super) fn watched(name: &'static str, test: impl FnOnce()) {
    let (done, waits) = std::sync::mpsc::channel::<()>();
    std::thread::spawn(move || {
        let limit = std::time::Duration::from_secs(120);
        if waits.recv_timeout(limit) == Err(std::sync::mpsc::RecvTimeoutError::Timeout) {
            eprintln!("{name}: still running after {limit:?}");
            std::process::abort();
        }
    });
    test();
    drop(done);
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

pub(super) struct Case {
    program: Program,
    query: Vec<FastaRecord>,
    subject: Vec<FastaRecord>,
    /// The `-db` name of `subject`'s sequences, which the case searches instead.
    database: Option<String>,
}

impl Case {
    fn new(queries: &[&[u8]], subjects: &[&[u8]]) -> Self {
        Self::of(Program::Tblastx, queries, subjects)
    }

    pub(super) fn of(program: Program, queries: &[&[u8]], subjects: &[&[u8]]) -> Self {
        Case {
            program,
            query: records(program, Role::Query, queries),
            subject: records(program, Role::Subject, subjects),
            database: None,
        }
    }

    /// The case with a database of its subjects, made in `folder`.
    pub(super) fn of_database(self, folder: &std::path::Path) -> Self {
        std::fs::create_dir_all(folder).expect("database folder");
        let fasta = folder.join("subject.fa");
        let mut text = Vec::new();
        for (index, record) in self.subject.iter().enumerate() {
            text.extend_from_slice(format!(">s{index}\n").as_bytes());
            text.extend_from_slice(record.seq());
            text.push(b'\n');
        }
        std::fs::write(&fasta, text).expect("subject file");
        let database = folder.join("db").display().to_string();
        crate::api::run_makeblastdb(
            &[
                "-in",
                &fasta.display().to_string(),
                "-dbtype",
                match self.program {
                    Program::Blastn | Program::Tblastn | Program::Tblastx => "nucl",
                    Program::Blastp | Program::Blastx | Program::Psiblast => "prot",
                },
                "-out",
                &database,
            ],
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
        match &self.database {
            Some(database) => Inputs::database(&self.query, database),
            None => Inputs::new(&self.query, &self.subject),
        }
    }
}

/// `letters` letters of `sequence` from `start`, both cut to its length.
fn part(sequence: &[u8], start: usize, letters: usize) -> &[u8] {
    let start = start.min(sequence.len());
    &sequence[start..(start + letters).min(sequence.len())]
}

/// One long pair; several queries and subjects in one batch; three batches of queries (more than
/// 10,002 letters each two).
fn cases() -> [(&'static str, Case); 3] {
    let a = fixture_sequence("LC738884.fasta");
    let b = fixture_sequence("LC741431.fasta");
    let half = a.len() / 2;
    [
        (
            "pair",
            Case::new(&[part(&a, 0, 20_000)], &[part(&b, 0, 20_000)]),
        ),
        (
            "subjects",
            Case::new(
                &[part(&a, 0, 3_000), part(&a, half, 3_000)],
                &[
                    part(&b, 0, 4_000),
                    part(&b, 4_000, 4_000),
                    part(&a, half, 4_000),
                    part(&a, 0, 2_000),
                ],
            ),
        ),
        (
            "batches",
            Case::new(
                &[
                    part(&a, 0, 10_100),
                    part(&b, 0, 10_100),
                    part(&a, half, 10_100),
                ],
                &[part(&a, 0, 9_000), part(&b, 0, 9_000)],
            ),
        ),
    ]
}

fn search(threads: usize) -> Search {
    validate(Program::Tblastx, &["-num_threads", &threads.to_string()]).expect("argv")
}

const FORMATS: [&str; 4] = ["0", "5", "6", "11"];

fn collect(search: &Search, case: &Case) -> Outcome {
    run_collect(search, case.inputs(), &FORMATS).expect("search")
}

/// Some of the looks of a whole run, from the first to the last, with the first two inside each of
/// the engine's paths that it took; and these paths.
fn looks(search: &Search, case: &Case, whole: &Outcome) -> (Vec<usize>, Vec<&'static str>) {
    let counting = StopSignal::at_look(0);
    let counted = run_collect(search, case.inputs().stop(&counting), &FORMATS).expect("search");
    assert_eq!(&counted, whole, "a signal that nobody sets changes nothing");
    let n = counting.looks();
    assert!(n > 10, "{n} looks");
    let mut at = vec![1, 2, n / 4, n / 2, 3 * n / 4, n - 1, n];
    let took = counting.took();
    at.extend(took.values().flat_map(|before| [before + 1, before + 2]));
    at.sort_unstable();
    at.dedup();
    (at, took.into_keys().collect())
}

/// Stops `search` at some of its looks (`looks`): the call gives `Stopped`, and the same search
/// after it, on the same thread, the result of one on a thread that saw no stop. Gives the
/// engine's paths that the search took.
pub(super) fn stop_everywhere(name: &str, search: &Search, case: &Case) -> Vec<&'static str> {
    let whole =
        std::thread::scope(|scope| scope.spawn(|| collect(search, case)).join().expect("fresh"));
    assert!(!whole.hsps.is_empty(), "{name}: hits");
    let (at, took) = looks(search, case, &whole);
    for at in at {
        let signal = StopSignal::at_look(at);
        let result = run_collect(search, case.inputs().stop(&signal), &FORMATS);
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
    took
}

#[test]
fn a_stop_at_any_look_ends_the_call_and_leaves_no_trace() {
    watched(
        "a_stop_at_any_look_ends_the_call_and_leaves_no_trace",
        || {
            for (name, case) in &cases() {
                for threads in [1, 2, 4] {
                    let name = &format!("{name} -num_threads {threads}");
                    let took = stop_everywhere(name, &search(threads), case);
                    // The waits between threads that a stop must not leave asleep: the board of
                    // units (one long subject is always cut into them), the pipe of batches.
                    if threads > 1 && case.subject.len() == 1 {
                        assert!(took.contains(&"board"), "{name}: {took:?}");
                    }
                    if threads > 1 && case.query.len() == 3 {
                        assert!(took.contains(&"pipe"), "{name}: {took:?}");
                    }
                }
            }
        },
    );
}

#[test]
fn a_stop_in_a_database_search_leaves_no_trace() {
    watched("a_stop_in_a_database_search_leaves_no_trace", || {
        let folder = temp_path("tblastx_stop_db");
        let [_, (_, subjects), (_, batches)] = cases();
        for (name, case) in [("subjects", subjects), ("batches", batches)] {
            let case = case.of_database(&folder.join(name));
            for threads in [1, 2, 4] {
                let name = &format!("-db {name} -num_threads {threads}");
                stop_everywhere(name, &search(threads), &case);
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

/// The word finders of the engine, each stopped in its scan. (`x_tbx_qslice_tests.rs` has the scan
/// in slices, which takes a query group of more letters than a test should search.)
#[test]
fn a_stop_in_each_word_finder_leaves_no_trace() {
    watched("a_stop_in_each_word_finder_leaves_no_trace", || {
        let a = fixture_sequence("LC738884.fasta");
        let b = fixture_sequence("LC741431.fasta");
        let short = Case::new(&[part(&a, 0, 2_000)], &[part(&a, 0, 4_000)]);
        let long = Case::new(&[part(&a, 0, 20_000)], &[part(&b, 0, 20_000)]);
        let whole = Case::new(&[&a], &[part(&b, 0, 20_000)]);
        for (path, case, options) in [
            ("reference scan", &short, &[][..]),
            ("one-hit scan", &short, &["-window_size", "0"][..]),
            ("scan", &long, &[][..]),
            #[cfg(target_arch = "x86_64")]
            ("scan with batched extensions", &whole, &[][..]),
        ] {
            let search = validate(Program::Tblastx, options).expect("argv");
            let took = stop_everywhere(path, &search, case);
            assert!(took.contains(&path), "{path}: {took:?}");
        }
    });
}

#[test]
fn a_stopped_batch_gives_no_part_of_its_result() {
    watched("a_stopped_batch_gives_no_part_of_its_result", || {
        let [_, _, (_, case)] = cases();
        for threads in [1, 2] {
            let search = &search(threads);
            let counting = StopSignal::at_look(0);
            let mut ends = Vec::new();
            let mut whole = Vec::new();
            for batch in run_batches(search, case.inputs().stop(&counting)).expect("start") {
                whole.push(batch.expect("batch"));
                ends.push(counting.looks());
            }
            assert_eq!(whole.len(), 3, "batches");
            // The second look of the second batch: it comes before the batch's end at any threads.
            for at in [ends[0] + 1, ends[0] + 2, (ends[0] + ends[1]) / 2] {
                let signal = StopSignal::at_look(at);
                let mut batches = run_batches(search, case.inputs().stop(&signal)).expect("start");
                let first = batches.next().expect("a batch");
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
    });
}

#[test]
fn a_stopped_report_is_a_prefix_of_the_whole_one() {
    watched("a_stopped_report_is_a_prefix_of_the_whole_one", || {
        let [_, _, (_, case)] = cases();
        let path = temp_path("tblastx_stop.out");
        for threads in [1, 2] {
            let search = &search(threads);
            for outfmt in ["0", "6"] {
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
                    assert!(!diagnostics.windows(11).any(|text| text == b"interrupted"));
                    (result, report)
                };
                let counting = StopSignal::at_look(0);
                let (result, whole) = written(&counting);
                assert_eq!(result, Ok(()));
                let n = counting.looks();
                for at in [1, n / 3, n / 2, 2 * n / 3, n] {
                    let signal = StopSignal::at_look(at);
                    let (result, cut) = written(&signal);
                    assert_eq!(result.is_err(), signal.is_stopped());
                    assert!(whole.starts_with(&cut), "outfmt {outfmt} at look {at}");

                    let signal = StopSignal::at_look(at);
                    let inputs = case.inputs().stop(&signal);
                    let result = run_to_file(search, inputs, outfmt, &path, &mut Vec::new());
                    if signal.is_stopped() {
                        assert_eq!(result, Err(Error::Stopped));
                    }
                    let cut = std::fs::read(&path).expect("the -out file");
                    assert!(
                        whole.starts_with(&cut),
                        "-out, outfmt {outfmt} at look {at}"
                    );
                }
            }
        }
        let _ = std::fs::remove_file(&path);
    });
}

#[test]
fn a_stop_is_of_its_own_call() {
    watched("a_stop_is_of_its_own_call", || {
        let [(_, case), ..] = cases();
        let search = &search(2);
        let whole = collect(search, &case);
        // Set before the call: the search does not start.
        let set = StopSignal::new();
        set.stop();
        assert_eq!(
            run_collect(search, case.inputs().stop(&set), &FORMATS),
            Err(Error::Stopped)
        );
        // Two calls at once, one of them stopped.
        std::thread::scope(|scope| {
            let other = scope.spawn(|| {
                let signal = StopSignal::new();
                run_collect(search, case.inputs().stop(&signal), &FORMATS)
            });
            let signal = StopSignal::at_look(5);
            let stopped = run_collect(search, case.inputs().stop(&signal), &FORMATS);
            assert_eq!(stopped, Err(Error::Stopped));
            assert_eq!(other.join().expect("the other call"), Ok(whole));
        });
    });
}

/// `-num_descriptions` gives outfmt 0 and 6 a search each: a stop in the later one ends the call.
#[test]
fn a_stop_in_a_later_search_of_the_call_is_not_held() {
    watched("a_stop_in_a_later_search_of_the_call_is_not_held", || {
        let [_, (_, case), _] = cases();
        let search = &validate(Program::Tblastx, &["-num_descriptions", "3"]).expect("argv");
        let formats = ["0", "6"];
        let counting = StopSignal::at_look(0);
        run_collect(search, case.inputs().stop(&counting), &formats).expect("search");
        let n = counting.looks();
        for at in [n / 4, n / 2, 3 * n / 4, n - 2, n] {
            let signal = StopSignal::at_look(at);
            let result = run_collect(search, case.inputs().stop(&signal), &formats);
            assert_eq!(result, Err(Error::Stopped), "look {at} of {n}");
        }
    });
}

#[test]
fn a_stop_from_a_writer_ends_the_report() {
    struct StopsAt<'a>(&'a StopSignal, Vec<u8>);
    impl std::io::Write for StopsAt<'_> {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            self.0.stop();
            self.1.extend_from_slice(bytes);
            Ok(bytes.len())
        }

        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    watched("a_stop_from_a_writer_ends_the_report", || {
        let [_, (_, case), _] = cases();
        let search = &search(1);
        for outfmt in ["0", "5", "6", "11", "15"] {
            let signal = StopSignal::new();
            let mut writer = StopsAt(&signal, Vec::new());
            let result = run(
                search,
                case.inputs().stop(&signal),
                &mut [(outfmt, &mut writer)],
                &mut Vec::new(),
            );
            assert_eq!(result, Err(Error::Stopped), "outfmt {outfmt}");
            assert!(!writer.1.is_empty());
        }
    });
}
