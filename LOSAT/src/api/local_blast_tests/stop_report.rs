//! A stop between the search and the end of the call: what the programs do there for each
//! reported subject, row and piece of a report ends at the unit after the one that the stop
//! meets (`Stop::note` counts the units).
//!
//! No NCBI counterpart: NCBI does not look at the callback after its traceback.

use std::path::Path;

use super::stop_support::{part, search, step, watched, Case};
use super::support::{fixture_letters, fixture_sequence, read_records, temp_path};
use crate::api::{
    run, run_batches, run_collect, run_collect_written, run_to_file, Error, Program, StopSignal,
};
use crate::lib_child_support;

/// The library's programs that search sequences, each with the options of its searches here
/// (rpsblast's reports are blastp's code: `stop_rpsblast.rs`).
const PROGRAMS: [(Program, &[&str]); 7] = [
    (Program::Blastn, &["-task", "blastn"]),
    (Program::Blastp, &[]),
    (Program::Blastx, &[]),
    (Program::Tblastn, &[]),
    (Program::Tblastx, &[]),
    (Program::Psiblast, &["-num_iterations", "2"]),
    (Program::Deltablast, &["-rpsdb", DOMAINS]),
];

/// deltablast's domain database, whose first domain hit posts the warning of a UTF8String title.
const DOMAINS: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/db_search/delta/deltatest_utf8"
);

/// Two queries of one batch and twelve subjects or more that both queries find.
fn case(program: Program) -> Case {
    let proteins = |name: &str| -> Vec<Vec<u8>> {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fasta")
            .join(name);
        read_records(&path)
            .iter()
            .map(|record| record.seq().to_vec())
            .collect()
    };
    let slices = |sequences: &[Vec<u8>]| -> Case {
        let subjects: Vec<&[u8]> = sequences[2..].iter().map(Vec::as_slice).collect();
        Case::new(program, &[&sequences[0], &sequences[1]], &subjects)
    };
    match program {
        Program::Blastn | Program::Tblastx => {
            let a = fixture_sequence("LC738884.fasta");
            let subjects: Vec<&[u8]> = (0..12).map(|at| part(&a, at * 200, 3_000)).collect();
            Case::new(
                program,
                &[part(&a, 2_000, 1_500), part(&a, 2_200, 1_500)],
                &subjects,
            )
        }
        Program::Tblastn => {
            let letters = fixture_letters("tests/fasta/PemoMJNVA.faa");
            let genome = fixture_sequence("PemoMJNVA.fasta");
            let subjects: Vec<&[u8]> = (0..12).map(|at| part(&genome, at * 100, 9_000)).collect();
            Case::new(
                program,
                &[part(&letters, 0, 1_500), part(&letters, 500, 1_500)],
                &subjects,
            )
        }
        Program::Blastx => {
            let genome = fixture_sequence("AvCLPV.fasta");
            let mut sequences = vec![
                part(&genome, 0, 9_000).to_vec(),
                part(&genome, 500, 9_000).to_vec(),
            ];
            // Pieces of the proteins of these letters, in several subjects each.
            for protein in proteins("AvCLPV.faa").iter().take(20) {
                sequences.push(protein.clone());
                sequences.push(part(protein, 5, 400).to_vec());
            }
            slices(&sequences)
        }
        _ => {
            // Relatives of the two queries, each a piece of one protein (for deltablast a serpin,
            // which has a domain).
            let file = match program {
                Program::Deltablast => "../db_search/delta/q_serpin.faa",
                _ => "PemoMJNVA.faa",
            };
            let protein = proteins(file)
                .into_iter()
                .max_by_key(Vec::len)
                .expect("a protein");
            let mut sequences = vec![
                part(&protein, 0, 300).to_vec(),
                part(&protein, 20, 300).to_vec(),
            ];
            sequences.extend((0..14).map(|at| part(&protein, at * 5, 250).to_vec()));
            slices(&sequences)
        }
    }
}

/// Adds to `wrong` each of `paths` that a whole `call` (at `threads` threads) does not take, or that
/// it takes no oftener than one stopped where it first does: at most once for each thread then.
fn ends_at(
    wrong: &mut Vec<String>,
    name: &str,
    threads: usize,
    paths: &[&'static str],
    call: &dyn Fn(&StopSignal) -> Result<(), Error>,
) {
    let name = format!("{name} -num_threads {threads}");
    let counting = StopSignal::at_look(0);
    assert_eq!(call(&counting), Ok(()), "{name}: the whole call");
    step();
    for path in paths {
        let whole = counting.times(path);
        if whole == 0 {
            wrong.push(format!("{name}: no {path}, but {:?}", counting.took()));
            continue;
        }
        let signal = StopSignal::at_path(path);
        assert_eq!(call(&signal), Err(Error::Stopped), "{name}: {path}");
        step();
        let stopped = signal.times(path);
        if stopped > threads || stopped >= whole {
            wrong.push(format!("{name}: {stopped} of {whole} {path}"));
        }
    }
}

/// Whether `program` follows NCBI's loads of the reported subjects by their Seq-ids: TBLASTN,
/// PSI-BLAST and DELTA-BLAST. The others show each hit as the sequence that it is aligned to
/// (`ParsedSubject::into_own`) and look none up.
fn walks_loads(program: Program) -> bool {
    !matches!(
        program,
        Program::Blastn | Program::Blastp | Program::Blastx | Program::Tblastx
    )
}

/// The units of the report stage that `program` takes through `run_collect`: with `-subject` and
/// several formats, or with a `-db` of parsed Seq-ids, a taxonomy database on the search path and
/// one format (the loads of formats that end apart where a load throws, `FormatThrow::and`, take
/// another walk, `UNORDERED`), whose short report may be one write.
fn paths(program: Program, database: bool) -> Vec<&'static str> {
    let mut paths = vec!["rows", "records"];
    if matches!(
        program,
        Program::Blastp | Program::Psiblast | Program::Deltablast
    ) {
        paths.extend(["recounted subjects", "collected subjects"]);
    }
    if !database {
        paths.push("writes");
    }
    if database {
        paths.extend(["mapped subjects", "library subjects"]);
        if walks_loads(program) {
            paths.extend(["walked reports", "prefetched subjects"]);
        }
        paths.extend(match program {
            Program::Tblastx | Program::Tblastn => &["reported subjects", "reported sequences"][..],
            Program::Blastn | Program::Blastx => &["reported subjects"],
            _ => &["shown subjects"],
        });
        // The run's record of a batch's loads, for a later batch or round. TBLASTN makes none:
        // it holds its batches. The others have no loads to record (`walks_loads`).
        if program == Program::Psiblast {
            paths.push("recorded subjects");
        }
    }
    paths
}

/// The walk of the loads of a call whose formats end apart where a load throws, which the programs
/// that answer such formats in one walk take (`HitLoads::unordered`).
const UNORDERED: &[&str] = &["unordered subjects"];

/// Each program, `-db` and `-subject`, at 1 and 4 threads. In a child with a taxonomy database on the
/// search path: without one BLASTP's prefetch posts nothing, and LOSAT does not follow it.
#[test]
fn a_stop_after_the_search_ends_each_step_of_the_reports() {
    let test = "a_stop_after_the_search_ends_each_step_of_the_reports";
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/good");
    let taxdb = taxdb.display().to_string();
    if !lib_child_support::in_child(module_path!(), test, &[("BLASTDB", &taxdb)]) {
        return;
    }
    watched("a_stop_after_the_search_ends_each_step", || {
        let folder = temp_path("stop_report_db");
        let mut wrong = Vec::new();
        for (program, options) in PROGRAMS {
            for database in [false, true] {
                let mut case = case(program);
                if database {
                    case = case.of_parsed_database(&folder.join(program.name()));
                    case.formats = &["0"];
                } else if program == Program::Psiblast {
                    // (NCBI has no archive of a PSSM's search of `-subject`)
                    case.formats = &["0", "5", "6"];
                }
                for threads in [1, 4] {
                    let search = search(program, options, threads);
                    let name = format!("{} -db {database}", program.name());
                    ends_at(
                        &mut wrong,
                        &name,
                        threads,
                        &paths(program, database),
                        &|signal| {
                            run_collect(&search, case.inputs().stop(signal), case.formats).map(drop)
                        },
                    );
                    // (The results of a round take the walk of one answer.)
                    let rounds = matches!(program, Program::Psiblast | Program::Deltablast);
                    if database && walks_loads(program) && !rounds {
                        let name = format!("{name}, two formats");
                        ends_at(&mut wrong, &name, threads, UNORDERED, &|signal| {
                            run_collect(&search, case.inputs().stop(signal), &["0", "6"]).map(drop)
                        });
                    }
                }
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
        assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    });
}

/// BLASTP's rows with the lower case of `-lcase_masking`: outfmt 0's and those of the library's
/// records, each made in one pass of the call.
#[test]
fn a_stop_ends_the_masking_of_the_rows() {
    watched("a_stop_ends_the_masking_of_the_rows", || {
        let letters = fixture_letters("tests/fasta/PemoMJNVA.faa");
        let mut protein = part(&letters, 0, 300).to_ascii_uppercase();
        protein[100..130].make_ascii_lowercase();
        let subjects: Vec<&[u8]> = (0..14).map(|at| part(&protein, at * 5, 220)).collect();
        let case = Case::new(Program::Blastp, &[&protein, &protein[10..]], &subjects);
        let search = search(Program::Blastp, &["-lcase_masking"], 1);
        let mut wrong = Vec::new();
        // With format 0 the report's rows are masked too.
        for formats in [&["0"][..], &["6"]] {
            let name = format!("blastp -outfmt {formats:?}");
            ends_at(&mut wrong, &name, 1, &["masked rows"], &|signal| {
                run_collect(&search, case.inputs().stop(signal), formats).map(drop)
            });
        }
        assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    });
}

/// The `-out` file of `run_to_file`, whose writes go to its stream and not through the sink's
/// writer: the file keeps what was written before the stop.
#[test]
fn a_stopped_file_ends_at_its_next_write() {
    watched("a_stopped_file_ends_at_its_next_write", || {
        let path = temp_path("stop_report.out");
        let mut wrong = Vec::new();
        for (program, options) in PROGRAMS {
            let case = case(program);
            let search = search(program, options, 1);
            for outfmt in ["0", "5", "6", "7", "11", "15"] {
                // (NCBI has no archive of a PSSM's search of `-subject`)
                if program == Program::Psiblast && outfmt == "11" {
                    continue;
                }
                let name = &format!("{} -outfmt {outfmt}", program.name());
                let write = |signal: &StopSignal| {
                    let inputs = case.inputs().stop(signal);
                    let result = run_to_file(&search, inputs, outfmt, &path, &mut Vec::new());
                    step();
                    result
                };
                let counting = StopSignal::at_look(0);
                assert_eq!(write(&counting), Ok(()), "{name}");
                let whole = std::fs::read(&path).expect("the -out file");
                let signal = StopSignal::at_path("writes");
                let result = write(&signal);
                let cut = std::fs::read(&path).expect("the -out file");
                let writes = [counting.times("writes"), signal.times("writes")];
                if writes[0] < 2 || writes[1] != 1 || result != Err(Error::Stopped) {
                    wrong.push(format!("{name}: {writes:?} writes, {result:?}"));
                } else if cut.len() == whole.len() || !whole.starts_with(&cut) {
                    let (cut, whole) = (cut.len(), whole.len());
                    wrong.push(format!("{name}: {cut} of {whole} bytes"));
                }
            }
        }
        let _ = std::fs::remove_file(&path);
        assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    });
}

/// Outfmt 14 and 13 write a file for each query: a stop at the first leaves the others unmade.
#[test]
fn a_stopped_call_makes_no_later_side_file() {
    watched("a_stopped_call_makes_no_later_side_file", || {
        for (program, options) in PROGRAMS {
            // (one query's rounds are one document)
            if program == Program::Psiblast {
                continue;
            }
            for outfmt in ["13", "14"] {
                let folder = temp_path("stop_report_side");
                std::fs::create_dir_all(&folder).expect("folder");
                let case = case(program);
                let search = search(program, options, 1);
                let made = |signal: &StopSignal, name: &str| {
                    let path = folder.join(name);
                    let inputs = case.inputs().stop(signal);
                    let result = run_to_file(&search, inputs, outfmt, &path, &mut Vec::new());
                    step();
                    let files = std::fs::read_dir(&folder).expect("folder").filter(|file| {
                        let file = file.as_ref().expect("file").file_name();
                        file.to_string_lossy().starts_with(&format!("{name}_"))
                    });
                    (result, files.count())
                };
                let name = format!("{} -outfmt {outfmt}", program.name());
                assert_eq!(
                    made(&StopSignal::at_look(0), "whole"),
                    (Ok(()), 2),
                    "{name}"
                );
                let signal = StopSignal::at_path("side files");
                let stopped = made(&signal, "stopped");
                assert_eq!(stopped, (Err(Error::Stopped), 1), "{name}");
                let _ = std::fs::remove_dir_all(&folder);
            }
        }
    });
}

/// The batches of `run_batches`, which write no report: psiblast's are its queries.
#[test]
fn a_stop_after_the_search_of_a_batch_ends_its_records() {
    watched("a_stop_after_the_search_of_a_batch", || {
        let folder = temp_path("stop_report_batches");
        let mut wrong = Vec::new();
        for (program, options) in PROGRAMS {
            let case = case(program).of_database(&folder.join(program.name()));
            for threads in [1, 4] {
                let search = search(program, options, threads);
                let name = format!("run_batches of {}", program.name());
                let paths = ["rows", "library subjects", "records"];
                ends_at(&mut wrong, &name, threads, &paths, &|signal| {
                    let mut batches =
                        run_batches(&search, case.inputs().stop(signal)).expect("start");
                    let ended = batches.try_for_each(|batch| batch.map(drop));
                    assert!(batches.next().is_none(), "{name}: a batch after the end");
                    ended
                });
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
        assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    });
}

/// A stop while the library makes the records of a search that has ended: no record is given, and
/// the failure holds what the whole call wrote, with the messages of its queries.
#[test]
fn a_stop_in_the_records_keeps_what_the_call_wrote() {
    watched("a_stop_in_the_records", || {
        for (program, options) in PROGRAMS {
            let case = case(program).after_query_with_warning();
            let search = search(program, options, 1);
            let name = program.name();
            let whole = run_collect(&search, case.inputs(), &["6"]).expect("search");
            assert!(!whole.query_messages.is_empty(), "{name}: a warning");
            let signal = StopSignal::at_path("records");
            let failed = run_collect_written(&search, case.inputs().stop(&signal), &["6"])
                .expect_err("a stop");
            assert_eq!(failed.error, Error::Stopped, "{name}");
            assert!(
                failed.reports[0].bytes == whole.reports[0].bytes,
                "{name}: the report"
            );
            assert_eq!(failed.diagnostics, whole.diagnostics, "{name}");
            assert_eq!(failed.query_messages, whole.query_messages, "{name}");

            let whole = run_batches(&search, case.inputs())
                .expect("start")
                .map(|batch| batch.expect("a batch"))
                .find(|batch| !batch.hsps.is_empty())
                .expect("a batch with hits");
            let signal = StopSignal::at_path("records");
            let mut batches = run_batches(&search, case.inputs().stop(&signal)).expect("start");
            let error = batches.find_map(Result::err);
            assert_eq!(error, Some(Error::Stopped), "{name}: run_batches");
            assert_eq!(batches.failed_diagnostics(), whole.diagnostics, "{name}");
            assert_eq!(
                batches.failed_query_messages(),
                whole.query_messages,
                "{name}"
            );
            assert!(batches.next().is_none(), "{name}: a batch after the end");
            step();
        }
    });
}

/// A writer that asks to stop at its first write, where it has a signal.
struct StopsAt<'a>(Option<&'a StopSignal>, Vec<u8>);

impl std::io::Write for StopsAt<'_> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        if let Some(signal) = self.0 {
            signal.stop();
        }
        self.1.extend_from_slice(bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// A call of two formats, one of them the archive, stopped by the writer of one: the report before
/// it is whole, the one after it has nothing.
#[test]
fn a_stop_in_one_report_leaves_the_next_unwritten() {
    watched("a_stop_in_one_report_leaves_the_next_unwritten", || {
        for (program, options) in PROGRAMS {
            // (NCBI has no archive of a PSSM's search of `-subject`)
            if program == Program::Psiblast {
                continue;
            }
            let case = case(program);
            let search = search(program, options, 1);
            for formats in [["6", "11"], ["11", "6"]] {
                let write = |stopping: Option<usize>| {
                    let signal = StopSignal::new();
                    let mut writers = [0, 1]
                        .map(|at| StopsAt((stopping == Some(at)).then_some(&signal), Vec::new()));
                    let [first, second] = &mut writers;
                    let result = run(
                        &search,
                        case.inputs().stop(&signal),
                        &mut [(formats[0], first), (formats[1], second)],
                        &mut Vec::new(),
                    );
                    step();
                    (result, writers.map(|writer| writer.1))
                };
                let (result, whole) = write(None);
                assert_eq!(result, Ok(()));
                for stopping in [0, 1] {
                    let name = format!("{} {formats:?}, {stopping} stops", program.name());
                    let (result, cut) = write(Some(stopping));
                    assert_eq!(result, Err(Error::Stopped), "{name}");
                    assert!(!cut[stopping].is_empty(), "{name}");
                    assert!(cut[stopping].len() < whole[stopping].len(), "{name}");
                    assert!(whole[stopping].starts_with(&cut[stopping]), "{name}");
                    let other = 1 - stopping;
                    let expected: &[u8] = if other < stopping { &whole[other] } else { b"" };
                    assert!(cut[other] == expected, "{name}: the other report");
                }
            }
        }
    });
}

/// The diagnostics of a call that is stopped after a query that the search warns of, which finds
/// nothing and is a batch of its own (but psiblast's, which has hits): a program that holds the
/// first batch's warnings writes them before an error of the second, as NCBI did, but nothing once
/// the caller asked. A call of several formats gives its diagnostics at its end
/// (`ReportOutputs::search_formats_alone`): what the search posted before the stop alone.
#[test]
fn a_stopped_call_writes_no_diagnostics_after_the_stop() {
    struct Late<'a>(&'a StopSignal, Vec<u8>, usize);
    impl std::io::Write for Late<'_> {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            self.2 += usize::from(self.0.is_stopped());
            self.1.extend_from_slice(bytes);
            Ok(bytes.len())
        }

        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let test = "a_stopped_call_writes_no_diagnostics_after_the_stop";
    // One query a batch.
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    watched(test, || {
        let folder = temp_path("stop_report_diagnostics");
        let mut wrong = Vec::new();
        for (program, options) in PROGRAMS {
            let case = case(program)
                .after_query_with_warning()
                .of_parsed_database(&folder.join(program.name()));
            let search = search(program, options, 1);
            // The stops of calls with a warning, for each path.
            let mut stops = [("titles", 0), ("prefetched subjects", 0), ("writes", 0)];
            // One format, whose batches some programs write one by one, and two.
            for outfmts in [
                &["0"][..],
                &["5"],
                &["6"],
                &["7"],
                &["11"],
                &["15"],
                &["6", "7"],
            ] {
                let write = |signal: &StopSignal| {
                    let mut diagnostics = Late(signal, Vec::new(), 0);
                    let mut reports = vec![Vec::new(); outfmts.len()];
                    let mut formats: Vec<(&str, &mut (dyn std::io::Write + Send))> = Vec::new();
                    for (outfmt, report) in outfmts.iter().zip(&mut reports) {
                        formats.push((outfmt, report));
                    }
                    let result = run(
                        &search,
                        case.inputs().stop(signal),
                        &mut formats,
                        &mut diagnostics,
                    );
                    step();
                    (result, diagnostics.1, diagnostics.2)
                };
                let name = format!("{} -outfmt {outfmts:?}", program.name());
                let counting = StopSignal::at_look(0);
                let (result, whole, _) = write(&counting);
                assert_eq!(result, Ok(()), "{name}");
                for (path, stops) in &mut stops {
                    // (the archive's batches have no prefetch)
                    if counting.times(path) == 0 {
                        continue;
                    }
                    *stops += usize::from(!whole.is_empty());
                    let (result, cut, late) = write(&StopSignal::at_path(path));
                    assert_eq!(result, Err(Error::Stopped), "{name} at {path}");
                    // What a call of two formats posted before the stop, and gives after it:
                    // BLASTX the first batch's warning with that batch, DELTA-BLAST that of its
                    // domain search, the others none before the first report (BLASTN holds it
                    // then, and would write it at the stop).
                    let early = matches!(program, Program::Blastx | Program::Deltablast);
                    let before = outfmts.len() > 1 && (*path == "writes" || early);
                    if (late > 0 && !before) || !whole.starts_with(&cut) {
                        let cut = String::from_utf8_lossy(&cut);
                        wrong.push(format!("{name} at {path}: {late} late writes, {cut:?}"));
                    }
                }
            }
            for (path, stops) in stops {
                if stops == 0 && (walks_loads(program) || path != "prefetched subjects") {
                    wrong.push(format!("{}: no warning and {path}", program.name()));
                }
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
        assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    });
}

/// The end of an archive's run with an error of NCBI's writes the error archive into the `-out`
/// file, which it makes; that of a stopped call writes none and makes no file.
#[test]
fn a_stopped_run_makes_no_file_for_an_error_archive() {
    use crate::api::local_blast::{OutFile, OutputSink, ReportOutputs};
    use crate::report::archive::{ArchiveEncoding, ArchiveHandle, ArchiveRequest, OptionsHandle};
    use crate::utils::stop::{enter, Stopped};
    let handle = ArchiveHandle::new(
        ArchiveEncoding::Text,
        ArchiveRequest {
            program: "tblastx",
            application: "tblastx",
            service: "plain",
            algorithm: Vec::new(),
            database: None,
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    for stopped in [false, true] {
        let path = temp_path("stop_report_error_archive.out");
        let signal = StopSignal::new();
        let _signal = enter(Some(signal.clone()));
        if stopped {
            signal.stop();
        }
        let mut file = OutFile::new(&path, "tblastx", "11");
        let mut diagnostics = Vec::new();
        let mut outputs = ReportOutputs::single("11", OutputSink::Out(&mut file), &mut diagnostics);
        let error = crate::cli::NativeError {
            exit: 255,
            message: b"Error: an error before the output is made\n".to_vec(),
        };
        let ended = outputs.finish_archive(&handle, false, Err(error.into()));
        assert_eq!(ended.unwrap_err().is::<Stopped>(), stopped);
        drop(outputs);
        drop(file);
        assert_eq!(path.exists(), !stopped);
        let _ = std::fs::remove_file(&path);
    }
}
