//! A search strategy file in a run of LOSAT Web (line RG item F2-4): the file of
//! `-import_search_strategy NAME` registered as a kind 3 named input file, and a run of the argv
//! that has no `-query` and no `-subject` takes the strategy's own, against the bytes that NCBI
//! BLAST+ 2.17.0 writes for the same strategy on the command line
//! (`LOSAT/tests/fixtures/strategy/import/`: NCBI's own exports `ss/`, and `bytes/` through
//! `import_cases.tsv`).

use super::*;
use crate::columns::captured;
use crate::emit::STREAM_DIAGNOSTICS;
use crate::files::{self, KIND_SEARCH_STRATEGY};
use std::collections::BTreeMap;
use std::sync::Mutex;
use std::thread::ThreadId;

fn fixtures() -> String {
    concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../LOSAT/tests/fixtures/strategy/import"
    )
    .to_string()
}

/// NCBI's bytes of the file `name` of `bytes/` (`-`: none) in LOSAT's words.
fn frozen(name: &str) -> Vec<u8> {
    if name == "-" {
        return Vec::new();
    }
    let bytes = std::fs::read(format!("{}/bytes/{name}", fixtures())).unwrap();
    losat::web_adapter::losat_bytes(&bytes).into_owned()
}

/// The rows of `import_cases.tsv` named `I.<program>.sub.alone`, and `I.<program>.sub_ids.alone`,
/// whose subjects have ids of their own: the program, the strategy file,
/// and the files of NCBI's standard output and standard error.
fn rows() -> Vec<(String, String, String, String)> {
    let table = std::fs::read_to_string(format!("{}/import_cases.tsv", fixtures())).unwrap();
    table
        .lines()
        .filter_map(|line| {
            let cells: Vec<&str> = line.split('\t').collect();
            let name = cells.first()?;
            let kinds = [".sub.alone", ".sub_ids.alone"];
            kinds
                .iter()
                .any(|kind| name.ends_with(kind))
                .then_some(())?;
            let file = cells[2].strip_prefix("-import_search_strategy {ss}/")?;
            Some((
                cells[1].to_string(),
                file.to_string(),
                cells[4].to_string(),
                cells[5].to_string(),
            ))
        })
        .collect()
}

/// Registers `bytes` as the strategy file `name` (chunks of 1,000 bytes) and returns its handle.
/// The registry is the process's, the tests run side by side, and it refuses a name that is
/// registered: a name is one test's (its thread's), which this checks whether or not the two run
/// at the same time.
fn register_strategy(name: &str, bytes: &[u8]) -> u32 {
    static OWNERS: Mutex<BTreeMap<String, ThreadId>> = Mutex::new(BTreeMap::new());
    let test = std::thread::current().id();
    let owner = *OWNERS
        .lock()
        .unwrap()
        .entry(name.to_string())
        .or_insert(test);
    assert_eq!(owner, test, "{name} is the strategy file of another test");
    let handle = files::begin(KIND_SEARCH_STRATEGY, name, bytes.len()).unwrap();
    for part in bytes.chunks(1000) {
        files::chunk(handle, part).unwrap();
    }
    let response = files::end(handle).unwrap();
    assert!(
        response.contains("\"kind\":\"search_strategy\""),
        "{response}"
    );
    handle
}

/// The streams that `run` emitted for `words` with the inputs of `register_inputs` (empty bytes:
/// the strategy's own).
fn run_imported(
    words: &[&str],
    query: &[u8],
    subject: &[u8],
) -> Result<BTreeMap<u32, Vec<u8>>, String> {
    let program = Program::parse(words[0]).unwrap();
    let (query_handle, subject_handle, _) = crate::store::register_inputs(words, query, subject)?;
    crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
    let result = crate::store::with_inputs(
        program,
        query_handle,
        subject_handle,
        words,
        crate::run::data_loaders(words).ok(),
        |queries, query_end, subjects, ids| run_with_ids(words, queries, query_end, subjects, ids),
    );
    crate::store::release(query_handle).unwrap();
    // A run of `-db` has the subject handle 0, which names no input.
    if subject_handle != 0 {
        crate::store::release(subject_handle).unwrap();
    }
    result??;
    let mut streams = BTreeMap::new();
    crate::emit::EMITTED.with(|emitted| {
        for (stream, bytes) in emitted.borrow().iter() {
            streams
                .entry(*stream)
                .or_insert_with(Vec::new)
                .extend_from_slice(bytes);
        }
    });
    Ok(streams)
}

/// Stream `stream` of the last run (`run_imported`, `run`), which a run that failed has too.
fn emitted_of(stream: u32) -> Vec<u8> {
    crate::emit::EMITTED.with(|emitted| {
        let emitted = emitted.borrow();
        let own = emitted.iter().filter(|(of, _)| *of == stream);
        own.flat_map(|(_, bytes)| bytes.iter().copied()).collect()
    })
}

/// The rows `O.*` whose names `keep` takes, the name, the argv, NCBI's standard error and NCBI's
/// standard output.
#[allow(clippy::type_complexity)]
fn order_rows(keep: impl Fn(&str) -> bool) -> Vec<(String, Vec<String>, String, Vec<u8>)> {
    let table = std::fs::read_to_string(format!("{}/import_cases.tsv", fixtures())).unwrap();
    let rows = table
        .lines()
        .map(|line| line.split('\t').collect::<Vec<&str>>());
    rows.filter(|cells| cells[0].starts_with("O.") && keep(cells[0]))
        .map(|cells| {
            let words = cells[2].split(' ').map(str::to_string);
            (
                cells[0].to_string(),
                std::iter::once(cells[1].to_string()).chain(words).collect(),
                String::from_utf8(frozen(cells[5])).unwrap(),
                frozen(cells[4]),
            )
        })
        .collect()
}

/// An error of the arguments of a run that imports a strategy comes in the order of
/// `SetOptionsForSavedStrategy` and after what NCBI's program has written by then (the import's
/// warnings, the formatting handler's, those of the options that the strategy replaces), against
/// NCBI BLAST+ 2.17.0's standard error of the same argv: `validate` has all of it in its error, and
/// a run has the warnings on stream 3 and the error alone, and NCBI's standard output on stream 4:
/// the error archive of `-outfmt 11` after an error of `-query_loc`, which the run's search writes.
#[test]
fn an_error_of_the_arguments_comes_in_the_command_lines_order() {
    let rows = order_rows(|name| {
        !name.contains("out")
            && [
                ".sub.fmt99",
                ".only.fmt99",
                ".queryloc.fmt99",
                ".queryloc.noquery.f11",
            ]
            .iter()
            .any(|end| name.ends_with(end))
            || name.starts_with("O.blastn.db.only.useidx.")
    });
    assert_eq!(
        rows.len(),
        22,
        "four rows of each program, two of -use_index"
    );
    let mut failed = Vec::new();
    for (name, words, expected, output) in rows {
        let file = words[2].replace("{ss}", &format!("{}/ss", fixtures()));
        let handle = register_strategy("order.ss", &std::fs::read(file).unwrap());
        let words: Vec<&str> = words
            .iter()
            .enumerate()
            .map(|(at, word)| if at == 2 { "order.ss" } else { word.as_str() })
            .collect();
        let validated = crate::run::validate(&words).err();
        if validated.as_deref() != Some(expected.as_str()) {
            failed.push(format!("{name}: validate: {validated:?}, not {expected:?}"));
        }
        // The rows of the arguments before the inputs; a database is not read here.
        if !name.contains(".db.") {
            crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
            let run = crate::run::run(&words, &[], &losat::api::QueryEnd::Input, &[]).err();
            let written = String::from_utf8(emitted_of(STREAM_DIAGNOSTICS)).unwrap();
            let whole = format!("{written}{}", run.as_deref().unwrap_or("no error"));
            if whole != expected || run.is_some_and(|error| error.starts_with("Warning")) {
                failed.push(format!("{name}: run: {whole:?}, not {expected:?}"));
            }
            let archive = emitted_of(crate::emit::STREAM_CUSTOM);
            if archive != output {
                failed.push(format!(
                    "{name}: run's output: {:?}, not {:?}",
                    String::from_utf8_lossy(&archive),
                    String::from_utf8_lossy(&output)
                ));
            }
        }
        files::release(handle).unwrap();
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// TBLASTX writes its messages to the file of `-logfile`: after an import, an error of `-query_loc`
/// that its search meets is in the file after the import's warnings, with nothing on the standard
/// error, and the error archive of `-outfmt 11` is its output. NCBI BLAST+ 2.17.0 with the row
/// `O.tblastx.sub.queryloc.noquery.f11` and `-logfile run.log`: exit status 3, the row's standard
/// error in the file, the row's standard output; without `-outfmt 11` no output; with `-outfmt 99`
/// (out of range) or `-outfmt 19` (AIRR, which TBLASTX does not write), which the run refuses
/// before its search, the same file and no output (LOSAT's command line too; review 4 of line
/// WPUB's strategy errors, S-a: the file was empty).
#[test]
fn tblastxs_logfile_holds_an_error_of_the_query_range_after_an_import() {
    let rows = order_rows(|name| name == "O.tblastx.sub.queryloc.noquery.f11");
    let [(name, words, expected, output)] = &rows[..] else {
        panic!("one row: {rows:?}");
    };
    let file = words[2].replace("{ss}", &format!("{}/ss", fixtures()));
    let handle = register_strategy("logged.ss", &std::fs::read(file).unwrap());
    let mut logged: Vec<&str> = words.iter().map(String::as_str).collect();
    logged[2] = "logged.ss";
    logged.extend(["-logfile", "run.log"]);
    let at = logged.iter().position(|word| *word == "-outfmt").unwrap();
    let plain = [&logged[..at], &logged[at + 2..]].concat();
    let refused = |outfmt| {
        let mut words = logged.clone();
        words[at + 1] = outfmt;
        words
    };
    for (words, output) in [
        (logged.clone(), output.clone()),
        (plain, Vec::new()),
        (refused("99"), Vec::new()),
        (refused("19"), Vec::new()),
    ] {
        crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
        let run = crate::run::run(&words, &[], &losat::api::QueryEnd::Input, &[]);
        assert!(run.is_err(), "{name} {words:?}");
        assert_eq!(emitted_of(STREAM_DIAGNOSTICS), b"", "{name} {words:?}");
        let written = crate::zip::read(&emitted_of(STREAM_RUN_FILES));
        let file = vec![(b"run.log".to_vec(), expected.as_bytes().to_vec())];
        assert_eq!(written, file, "{name} {words:?}");
        assert_eq!(
            emitted_of(crate::emit::STREAM_CUSTOM),
            output,
            "{name} {words:?}"
        );
    }
    files::release(handle).unwrap();
}

/// The thread count, which the command line checks before `-query_loc` (`threads_refused` in
/// `started_command`): a build without the engine's parallel search, as this crate's tests and the
/// serial module, refuses 4 threads in LOSAT's own words, which end the run before its search, with
/// nothing in the file of `-logfile`; with 1 thread the search meets the error of `-query_loc` and
/// writes it to the file. NCBI BLAST+ 2.17.0 searches with 1 or 4 threads: the file holds that
/// error (95 bytes), exit status 3.
#[cfg(not(feature = "threads"))]
#[test]
fn a_refused_thread_count_ends_a_run_of_an_import_before_its_query_range() {
    let file = format!("{}/ss/tblastx.sub.ss", fixtures());
    let handle = register_strategy("threads.ss", &std::fs::read(file).unwrap());
    let range = losat::web_adapter::losat_text(
        "BLAST engine error: Invalid specification of query location (start cannot be larger than stop)\n",
    )
    .into_owned();
    let refused = "unsupported num_threads=4: this build does not support parallel search";
    for (threads, error, log) in [("1", range.as_str(), range.as_str()), ("4", refused, "")] {
        let words = [
            "tblastx",
            "-import_search_strategy",
            "threads.ss",
            "-query_loc",
            "9-1",
            "-num_threads",
            threads,
            "-logfile",
            "run.log",
        ];
        crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
        let run = crate::run::run(&words, &[], &losat::api::QueryEnd::Input, &[]);
        assert_eq!(
            run.unwrap_err(),
            error,
            "{threads} threads (an engine with `parallel` here?)"
        );
        assert_eq!(emitted_of(STREAM_DIAGNOSTICS), b"", "{threads}");
        let written = crate::zip::read(&emitted_of(STREAM_RUN_FILES));
        let file = vec![(b"run.log".to_vec(), log.as_bytes().to_vec())];
        assert_eq!(written, file, "{threads}");
    }
    files::release(handle).unwrap();
}

/// The error of a subject input without records comes after the warnings that NCBI's program writes
/// before it reads the subjects: those of the rows whose `-subject` is a missing file.
#[test]
fn an_error_of_the_subjects_comes_after_the_warnings_before_it() {
    let rows = order_rows(|name| name.ends_with(".sub.descriptions.nosubject"));
    assert_eq!(rows.len(), 5, "a row of each program");
    let empty = losat::web_adapter::losat_bytes(b"BLAST engine error: Empty CBlastQueryVector");
    let empty = String::from_utf8(empty.into_owned()).unwrap();
    for (name, words, expected, _) in rows {
        let file = words[2].replace("{ss}", &format!("{}/ss", fixtures()));
        let handle = register_strategy("subjects.ss", &std::fs::read(file).unwrap());
        let mut words: Vec<&str> = words.iter().map(String::as_str).collect();
        words[2] = "subjects.ss";
        let warnings: String = expected
            .split_inclusive('\n')
            .take_while(|line| line.starts_with("Warning: ["))
            .collect();
        assert!(warnings.contains("num_descriptions"), "{name}: {warnings}");
        let error = crate::store::register_inputs(&words, b">q\nACGT\n", b"").unwrap_err();
        assert_eq!(error, format!("{warnings}{empty}"), "{name}");
        files::release(handle).unwrap();
    }
}

/// LOSAT's own refusal of an input (a first line that is an accession) comes after the warnings that
/// NCBI's program writes before it reads that input, with the command line's `Error: ` before it:
/// the subjects', and the queries' after those of the options that the strategy replaces. The same
/// argv without the strategy gives the refusal alone.
#[test]
fn a_refusal_of_the_inputs_comes_after_the_warnings_as_the_command_line_writes_it() {
    let rows = order_rows(|name| name.ends_with(".sub.descriptions.nosubject"));
    assert_eq!(rows.len(), 5, "a row of each program");
    let imports = self::rows();
    let (accession, record): (&[u8], &[u8]) = (b"NP_000001\n", b">r\nACGT\n");
    for (name, words, expected, _) in rows {
        let file = words[2].replace("{ss}", &format!("{}/ss", fixtures()));
        let handle = register_strategy("refused.ss", &std::fs::read(file).unwrap());
        let mut words: Vec<&str> = words.iter().map(String::as_str).collect();
        words[2] = "refused.ss";
        let plain = [&words[..1], &words[3..]].concat();
        let error_of = |words: &[&str], query: &[u8], subject: &[u8]| {
            crate::store::register_inputs(words, query, subject).unwrap_err()
        };
        let before_subjects: String = expected
            .split_inclusive('\n')
            .take_while(|line| line.starts_with("Warning: ["))
            .collect();
        let (_, _, _, replaced) = imports
            .iter()
            .find(|(program, ..)| program == words[0])
            .expect("the import of the program's strategy");
        let replaced = String::from_utf8(frozen(replaced)).unwrap();
        for (query, subject, warnings) in [
            (record, accession, before_subjects.clone()),
            (accession, record, format!("{before_subjects}{replaced}")),
        ] {
            let alone = error_of(&plain, query, subject);
            assert!(alone.contains("is not a defline"), "{name}: {alone}");
            assert!(!alone.contains("Error: "), "{name}: {alone}");
            assert_eq!(
                error_of(&words, query, subject),
                format!("{warnings}Error: {alone}"),
                "{name}"
            );
        }
        files::release(handle).unwrap();
    }
}

#[test]
fn a_registered_strategy_is_the_command_lines_import() {
    let rows = rows();
    assert_eq!(
        rows.len(),
        10,
        "two strategies of subject sequences per program"
    );
    for (program, file, out, err) in rows {
        let name = format!("ss/{file}");
        let bytes = std::fs::read(format!("{}/ss/{file}", fixtures())).unwrap();
        let handle = register_strategy(&name, &bytes);
        let words = [program.as_str(), "-import_search_strategy", name.as_str()];
        assert!(crate::run::inputs_together(&words), "{program}");
        let streams =
            run_imported(&words, b"", b"").unwrap_or_else(|error| panic!("{program}: {error}"));
        // Stream 0 is outfmt 0, the CLI's default format; stream 3 the CLI's standard error.
        assert_eq!(
            streams.get(&0).cloned().unwrap_or_default(),
            frozen(&out),
            "{program}: the report"
        );
        assert_eq!(
            streams
                .get(&STREAM_DIAGNOSTICS)
                .cloned()
                .unwrap_or_default(),
            frozen(&err),
            "{program}: the diagnostics"
        );
        files::release(handle).unwrap();
    }
}

/// Under `-parse_deflines`, the archive of a run of a strategy's subject Bioseqs (stream 13, every
/// run's) holds each Bioseq as the strategy does, its `DefLine` the line that NCBI's reader made
/// it from, as NCBI BLAST+ 2.17.0's `-parse_deflines -outfmt 11` (the rows
/// `I.<program>.sub.pd.f11`, `I.blastn.sub_odd.pd.f11` and, for subjects that NCBI's reader read
/// with `-parse_deflines` from a first word with a range, with their Seq-hist alignment,
/// `I.<program>.sub_range.pd.f11`, and where the strategy's Bioseq holds one,
/// `I.blastn.sub_tab*.pd.f11`; line RG-XT unit U11): the archive writes the strategy's Bioseqs
/// themselves (`ArchiveRequest::subjects`, line WPUB #2155), not the records that the search reads
/// from the `lcl|Subject_N` lines of the import's text.
#[test]
fn the_archive_of_a_strategys_subjects_under_parse_deflines_holds_their_own_lines() {
    let table = std::fs::read_to_string(format!("{}/import_cases.tsv", fixtures())).unwrap();
    let rows: Vec<Vec<&str>> = table
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|cells| {
            cells[0].starts_with("I.")
                && (cells[0].ends_with(".sub.pd.f11")
                    || cells[0].ends_with(".sub_range.pd.f11")
                    || cells[0] == "I.blastn.sub_odd.pd.f11"
                    || (cells[0].starts_with("I.blastn.sub_tab") && cells[0].ends_with(".pd.f11")))
        })
        .collect();
    assert_eq!(
        rows.len(),
        10,
        "a row of each program, the odd deflines and the ranged subjects"
    );
    for cells in rows {
        let (program, out) = (cells[1], cells[4]);
        let file = cells[2]
            .strip_prefix("-import_search_strategy {ss}/")
            .and_then(|rest| rest.strip_suffix(" -parse_deflines -outfmt 11"))
            .unwrap_or_else(|| panic!("{}: {}", cells[0], cells[2]));
        // A name of its own: the named files are the process's, which the tests share, and
        // `a_registered_strategy_is_the_command_lines_import` registers `ss/<program>.sub.ss`.
        let name = format!("pd/{file}");
        let bytes = std::fs::read(format!("{}/ss/{file}", fixtures())).unwrap();
        let handle = register_strategy(&name, &bytes);
        let words = [
            program,
            "-import_search_strategy",
            name.as_str(),
            "-parse_deflines",
        ];
        let streams =
            run_imported(&words, b"", b"").unwrap_or_else(|error| panic!("{words:?}: {error}"));
        assert!(
            streams.get(&STREAM_ARCHIVE) == Some(&frozen(out)),
            "{}: stream 13 is NCBI's -parse_deflines -outfmt 11",
            cells[0]
        );
        files::release(handle).unwrap();
    }
}

#[test]
fn a_strategy_that_is_not_registered_is_a_file_that_is_not_accessible() {
    let words = ["blastp", "-import_search_strategy", "missing.ss"];
    let error = crate::run::parse_imported(&words).err().unwrap();
    assert_eq!(
        error,
        "Command line argument error: Argument \"import_search_strategy\". File is not accessible:  `missing.ss'\n"
    );
}

/// The standard input of a run is the null device: the strategy `-` reads no bytes and ends with
/// NCBI's error for a file that is not a strategy, as the command line's with `</dev/null` (rows
/// `E.*.stdin.*`).
#[test]
fn the_standard_input_of_a_run_is_empty() {
    let error = crate::run::parse_imported(&["blastp", "-import_search_strategy", "-"])
        .err()
        .unwrap();
    assert_eq!(
        error,
        String::from_utf8(frozen("4b99724f194e543c")).unwrap(),
        "{error}"
    );
}

/// `register_inputs` without `validate` gives the argv's first error, as `parse` gives it (the
/// command line's): an unknown program's is the parser's message, before the program of the
/// handles is read.
#[test]
fn register_inputs_gives_the_argvs_error_first() {
    for words in [
        &["nosuch"][..],
        &[
            "nosuch",
            "-import_search_strategy",
            "missing.ss",
            "-outfmt",
            "11",
        ],
        &["tblastx", "-query"],
    ] {
        let error = crate::run::parse(words).map(|_| ()).unwrap_err();
        assert!(!error.contains("unknown program"), "{words:?}: {error}");
        assert_eq!(
            crate::store::register_inputs(words, b"", b"").err(),
            Some(error),
            "{words:?}"
        );
    }
}

/// The rows `E.<program>.<case>.f11` and `.f11spec` of `import_cases.tsv` whose import fails (an exit
/// status other than 0), without `-out`: the row's name, the program, the words after it (the
/// strategy files of `ss/` registered under `failed/`; `-`, the standard input, is empty in a run),
/// and the files of NCBI's standard output and standard error.
fn failed_import_rows() -> Vec<(String, String, Vec<String>, String, String)> {
    let table = std::fs::read_to_string(format!("{}/import_cases.tsv", fixtures())).unwrap();
    table
        .lines()
        .filter_map(|line| {
            let cells: Vec<&str> = line.split('\t').collect();
            let name = cells.first()?;
            (name.starts_with("E.")
                && (name.ends_with(".f11") || name.ends_with(".f11spec"))
                && cells[3] != "0")
                .then_some(())?;
            let words = cells[2]
                .split(' ')
                .map(|word| word.replace("{ss}/", "failed/").replace("%20", " "))
                .collect();
            Some((
                name.to_string(),
                cells[1].to_string(),
                words,
                cells[4].to_string(),
                cells[5].to_string(),
            ))
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:327-332
/// An import that fails ends the run at its start, as NCBI's `Run` ends: with `-outfmt 11` the
/// output of the argv's own format (stream 4) is the command line's error archive, beside the
/// error, which is the command line's standard error (the warnings before the error first, in the
/// archive too: BLASTN's `-use_index true`); with `-outfmt "11 qseqid"` there is no archive, and
/// `validate` and `register_inputs` give the error, which the start does not read inputs for. The
/// run reads no input (the handles of `register_inputs` hold no records), a name that holds no
/// file is the command line's file that is not accessible, and a dry run ends before the import,
/// as the command line's (status 0, no output).
#[test]
fn an_import_that_fails_writes_the_command_lines_error_archive() {
    let rows = failed_import_rows();
    assert_eq!(
        rows.len(),
        34,
        "a cut strategy, an unknown service, a missing file, a cut strategy with \
         `-outfmt \"11 qseqid\"` and the empty standard input for each program, both taxid lists, \
         BLASTN's cut strategy with `-use_index true` and either `-outfmt`, and BLASTN's standard \
         input with `-outfmt \"11 qseqid\"`"
    );
    let mut registered = BTreeMap::new();
    for (name, program, words, out, err) in rows {
        for word in &words {
            if let Some(file) = word.strip_prefix("failed/") {
                registered.entry(word.clone()).or_insert_with(|| {
                    let bytes = std::fs::read(format!("{}/ss/{file}", fixtures())).unwrap();
                    register_strategy(word, &bytes)
                });
            }
        }
        let argv: Vec<&str> = std::iter::once(program.as_str())
            .chain(words.iter().map(String::as_str))
            .collect();
        let archive = frozen(&out);
        let error = String::from_utf8(frozen(&err)).unwrap();
        assert!(crate::run::import_failure(&argv).is_some(), "{name}");
        match crate::run::validate(&argv) {
            Ok(_) => assert!(
                !archive.is_empty(),
                "{name}: validate passes the archive's run"
            ),
            Err(message) => {
                assert!(archive.is_empty(), "{name}: validate refuses {message}");
                assert_eq!(message, error, "{name}: validate");
                assert!(!crate::run::inputs_together(&argv), "{name}");
                assert_eq!(
                    crate::store::register_inputs(&argv, b"", b"").err(),
                    Some(error),
                    "{name}: register_inputs"
                );
                continue;
            }
        }
        assert!(crate::run::inputs_together(&argv), "{name}");
        let (query, subject, response) = captured::register_inputs(&argv, b"", b"")
            .unwrap_or_else(|message| panic!("{name}: {message}"));
        crate::store::release(query).unwrap();
        crate::store::release(subject).unwrap();
        assert!(
            response.matches("\"records\":[]").count() == 2,
            "{name}: no input is read: {response}"
        );
        // The warnings before the error go to stream 3, and the run's error is the error alone.
        let ended = run_imported(&argv, b"", b"").expect_err(&name);
        let written = text(&emitted_of(STREAM_DIAGNOSTICS));
        assert_eq!(
            format!("{written}{ended}"),
            error,
            "{name}: the run's messages"
        );
        assert!(!ended.starts_with("Warning"), "{name}: {ended}");
        assert_eq!(
            text(&emitted_of(STREAM_CUSTOM)),
            text(&archive),
            "{name}: the error archive"
        );
        crate::emit::EMITTED.with(|emitted| {
            for (stream, bytes) in emitted.borrow().iter() {
                assert!(
                    [
                        STREAM_CUSTOM,
                        STREAM_DIAGNOSTICS,
                        crate::emit::STREAM_MESSAGES
                    ]
                    .contains(stream)
                        || bytes.is_empty(),
                    "{name}: stream {stream}"
                );
            }
        });
        // A dry run ends before the import.
        let dry: Vec<&str> = argv.iter().copied().chain(["-dryrun"]).collect();
        assert!(crate::run::validate(&dry).is_ok(), "{name}: dry run");
        assert!(!crate::run::inputs_together(&dry), "{name}: dry run");
        crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
        assert_eq!(
            run(&dry, &[], &QueryEnd::Input, &[]),
            Ok(()),
            "{name}: dry run"
        );
        crate::emit::EMITTED.with(|emitted| {
            assert!(
                emitted
                    .borrow()
                    .iter()
                    .all(|(stream, bytes)| *stream == crate::emit::STREAM_MESSAGES
                        || bytes.is_empty()),
                "{name}: a dry run writes nothing"
            )
        });
    }
    for handle in registered.into_values() {
        files::release(handle).unwrap();
    }
}

/// The text of `bytes`, for a comparison whose failure shows it.
fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

/// TBLASTX writes the run's messages and its error to the file of `-logfile`
/// (`tblastx_writes_its_run_and_its_error_to_the_logfile`): the run of an import that fails writes
/// the import's error there too, and nothing to the standard error (stream 3), beside the error
/// archive of `-outfmt 11` (stream 4), as the command line does (row `E.tblastx.trunc_half.f11.log`:
/// NCBI's file of `-logfile`, its standard output).
#[test]
fn a_failed_import_writes_its_error_to_the_logfile_of_tblastx() {
    let table = std::fs::read_to_string(format!("{}/import_cases.tsv", fixtures())).unwrap();
    let cells: Vec<&str> = table
        .lines()
        .find(|line| line.starts_with("E.tblastx.trunc_half.f11.log\t"))
        .expect("the row")
        .split('\t')
        .collect();
    let bytes = std::fs::read(format!("{}/ss/craft/blastn.trunc_half", fixtures())).unwrap();
    let handle = register_strategy("logged/craft/blastn.trunc_half", &bytes);
    let words: Vec<String> = cells[2]
        .split(' ')
        .map(|word| word.replace("{ss}/", "logged/").replace("{log}", "run.log"))
        .collect();
    let argv: Vec<&str> = std::iter::once(cells[1])
        .chain(words.iter().map(String::as_str))
        .collect();
    let logged = frozen(cells[5]);
    crate::run::validate(&argv).unwrap();
    assert_eq!(
        run_imported(&argv, b"", b"").err(),
        Some(String::from_utf8(logged.clone()).unwrap())
    );
    assert_eq!(
        text(&emitted_of(STREAM_CUSTOM)),
        text(&frozen(cells[4])),
        "the error archive"
    );
    assert_eq!(
        text(&emitted_of(STREAM_DIAGNOSTICS)),
        "",
        "the standard error"
    );
    let files = crate::zip::read(&emitted_of(STREAM_RUN_FILES));
    assert_eq!(
        files
            .iter()
            .map(|(name, bytes)| (text(name), text(bytes)))
            .collect::<Vec<_>>(),
        vec![("run.log".to_string(), text(&logged))],
        "the file of -logfile"
    );
    files::release(handle).unwrap();
}

#[test]
fn a_file_that_is_not_a_strategy_is_the_command_lines_error() {
    let handle = register_strategy("junk.ss", b"not a strategy");
    let error = crate::run::parse_imported(&["blastp", "-import_search_strategy", "junk.ss"])
        .err()
        .unwrap();
    assert!(error.contains("Failed to read search strategy"), "{error}");
    files::release(handle).unwrap();
}

/// NCBI's refusal of a strategy is the command line's standard error with its line end: row
/// `C.blastp.from.psiblast.pssm` (blastp refuses psiblast's strategy of a PSSM, exit status 3).
#[test]
fn ncbis_refusal_of_a_strategy_keeps_its_line_end() {
    let table = std::fs::read_to_string(format!("{}/import_cases.tsv", fixtures())).unwrap();
    let cells: Vec<&str> = table
        .lines()
        .find(|line| line.starts_with("C.blastp.from.psiblast.pssm\t"))
        .expect("the row")
        .split('\t')
        .collect();
    let bytes = std::fs::read(format!("{}/ss/psiblast.pssm.ss", fixtures())).unwrap();
    let handle = register_strategy("pssm.ss", &bytes);
    let error = crate::run::parse_imported(&["blastp", "-import_search_strategy", "pssm.ss"])
        .err()
        .unwrap();
    let expected = String::from_utf8(frozen(cells[5])).unwrap();
    assert!(expected.ends_with('\n'), "{expected}");
    assert_eq!(error, expected);
    files::release(handle).unwrap();
}

/// LOSAT's own refusal of a strategy (blastn refuses blastp's) after the import's warning of
/// `-use_index true` is the command line's standard error: the warning, `Error: ` and the refusal,
/// and a line end. Without the warning it is the refusal alone, as other errors of LOSAT's own.
#[test]
fn losats_refusal_of_a_strategy_after_the_imports_warning_ends_its_line() {
    const INDEX_WARNING: &str =
        "Warning: [blastn] Overriding megablast BLAST DB indexed options in saved strategy\n";
    let bytes = std::fs::read(format!("{}/ss/blastp.sub.ss", fixtures())).unwrap();
    let handle = register_strategy("other_program.ss", &bytes);
    let words = [
        "blastn",
        "-import_search_strategy",
        "other_program.ss",
        "-parse_deflines",
    ];
    let alone = crate::run::parse_imported(&words).err().unwrap();
    assert!(alone.contains("a search strategy of blastp"), "{alone}");
    assert!(!alone.contains("Error: "), "{alone}");
    assert!(!alone.ends_with('\n'), "{alone}");
    let warned = crate::run::parse_imported(&[&words[..], &["-use_index", "true"]].concat())
        .err()
        .unwrap();
    assert_eq!(warned, format!("{INDEX_WARNING}Error: {alone}\n"));
    files::release(handle).unwrap();
}

/// blastn runs a TBLASTX strategy as the command line does (row `C.blastn.from.tblastx.sub`:
/// NCBI's output is tblastx's import with blastn's warnings), on the subjects the strategy holds
/// (the browser has no database files).
#[test]
fn a_strategy_of_another_program_runs_as_on_the_command_line() {
    let table = std::fs::read_to_string(format!("{}/import_cases.tsv", fixtures())).unwrap();
    let cells: Vec<&str> = table
        .lines()
        .find(|line| line.starts_with("C.blastn.from.tblastx.sub\t"))
        .expect("the row")
        .split('\t')
        .collect();
    let bytes = std::fs::read(format!("{}/ss/tblastx.sub.ss", fixtures())).unwrap();
    let handle = register_strategy("another.ss", &bytes);
    let words = ["blastn", "-import_search_strategy", "another.ss"];
    let (program, _, _) = crate::run::parse_imported(&words).unwrap();
    assert_eq!(program.name(), "tblastx", "the strategy's program runs");
    let streams = run_imported(&words, b"", b"").unwrap();
    assert_eq!(
        streams.get(&0).cloned().unwrap_or_default(),
        frozen(cells[4])
    );
    assert_eq!(
        streams
            .get(&STREAM_DIAGNOSTICS)
            .cloned()
            .unwrap_or_default(),
        frozen(cells[5])
    );
    files::release(handle).unwrap();
}

#[test]
fn the_files_name_is_a_path_of_the_working_directory() {
    let bytes = std::fs::read(format!("{}/ss/blastp.sub.ss", fixtures())).unwrap();
    let handle = register_strategy("dotted.ss", &bytes);
    for name in ["dotted.ss", "./dotted.ss"] {
        let words = ["blastp", "-import_search_strategy", name];
        let (program, _, supplied) = crate::run::parse_imported(&words).unwrap();
        assert_eq!(program.name(), "blastp");
        let texts = supplied.expect("a strategy").take().unwrap();
        assert!(!texts.queries.is_empty() && !texts.subjects.is_empty());
    }
    files::release(handle).unwrap();
}

#[test]
fn the_argvs_own_inputs_override_the_strategys() {
    let bytes = std::fs::read(format!("{}/ss/blastp.sub.ss", fixtures())).unwrap();
    let handle = register_strategy("override.ss", &bytes);
    let words = [
        "blastp",
        "-import_search_strategy",
        "override.ss",
        "-query",
        "q.faa",
    ];
    let (_, _, supplied) = crate::run::parse_imported(&words).unwrap();
    let texts = supplied.unwrap().take().unwrap();
    assert!(texts.queries.is_empty(), "the argv's -query overrides");
    assert!(!texts.subjects.is_empty());
    files::release(handle).unwrap();
}

#[test]
fn validate_reads_the_strategy_where_the_command_line_does() {
    let bytes = std::fs::read(format!("{}/ss/blastp.sub.ss", fixtures())).unwrap();
    let handle = register_strategy("validated.ss", &bytes);
    crate::run::validate(&["blastp", "-import_search_strategy", "validated.ss"]).unwrap();
    files::release(handle).unwrap();
    // The file released, the name is a file that is not accessible, as for any later run.
    let error =
        crate::run::validate(&["blastp", "-import_search_strategy", "validated.ss"]).unwrap_err();
    assert!(error.contains("File is not accessible"), "{error}");
}

/// `validate` counts the hit list from an imported strategy's `HitlistSize` as the run does
/// (WUX-3 W1 review round 2, Low-B): a size below 1 is the command line's options error after its
/// few-matches warning (LOSAT's CLI on these strategies: that error, exit status 1, no output),
/// not an argv that `validate` accepts and whose run then fails. BLASTN's check took 500 for it.
#[test]
fn validate_takes_the_hit_list_size_of_an_imported_strategy() {
    let given = "name \"HitlistSize\",\n        value integer 500";
    let error =
        "LOSAT query/options error: No hits are being saved\nPlease refer to the LOSAT user manual.\n";
    let mut failed = Vec::new();
    for program in ["blastn", "blastp", "blastx", "tblastn", "tblastx"] {
        let text = std::fs::read_to_string(format!("{}/ss/{program}.sub.ss", fixtures())).unwrap();
        assert_eq!(text.matches(given).count(), 1, "{program}");
        for size in ["0", "-1"] {
            let strategy = text.replace(given, &given.replace("500", size));
            let handle = register_strategy("hitlist.ss", strategy.as_bytes());
            for own in [&[][..], &["-outfmt", "6"]] {
                let words = [&[program, "-import_search_strategy", "hitlist.ss"][..], own].concat();
                let validated = crate::run::validate(&words).err();
                // The run's messages come before its error; `validate` has them in its error.
                let run = run_imported(&words, b"", b"").err();
                let before = String::from_utf8(emitted_of(STREAM_DIAGNOSTICS)).unwrap();
                if run.as_deref() != Some(error) || validated != Some(format!("{before}{error}")) {
                    failed.push(format!(
                        "{words:?} (HitlistSize {size}): {validated:?}, {before:?} {run:?}"
                    ));
                }
            }
            files::release(handle).unwrap();
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A strategy whose subject is a database is the browser's run of `-db` (line WQA D12a): the
/// *start* field `database` is true, the host gives no subject bytes and the run no subject
/// handle, and the engine opens the database by the strategy's name in the run's working
/// directory, as the command line does (row `I.blastn.db.alone`; the name made absolute here, as
/// the test's working directory is not `LOSAT/`: the report names the database by its title).
#[test]
fn a_strategy_of_a_database_is_a_run_of_db() {
    let table = std::fs::read_to_string(format!("{}/import_cases.tsv", fixtures())).unwrap();
    let cells: Vec<&str> = table
        .lines()
        .find(|line| line.starts_with("I.blastn.db.alone\t"))
        .expect("the row")
        .split('\t')
        .collect();
    let text = std::fs::read_to_string(format!("{}/ss/blastn.db.ss", fixtures())).unwrap();
    let database = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../LOSAT/tests/db_search/arch_snucl"
    );
    assert!(text.contains("\"tests/db_search/arch_snucl\""));
    let text = text.replace("\"tests/db_search/arch_snucl\"", &format!("\"{database}\""));
    let handle = register_strategy("database.ss", text.as_bytes());
    let words = ["blastn", "-import_search_strategy", "database.ss"];
    assert!(crate::run::searches_database(&words));
    assert!(crate::run::start_json(&words)
        .unwrap()
        .contains(",\"database\":true,"));
    let streams = run_imported(&words, b"", b"").unwrap();
    assert_eq!(
        streams.get(&0).cloned().unwrap_or_default(),
        frozen(cells[4])
    );
    assert_eq!(
        streams
            .get(&STREAM_DIAGNOSTICS)
            .cloned()
            .unwrap_or_default(),
        frozen(cells[5])
    );
    files::release(handle).unwrap();
}

/// The database that a strategy names is read by the run (line WQA D26 review r2, M4; line RG-F
/// item F2f `StrategyReads`): with `-logfile` naming a file, its files (index, sequence) are the
/// run's read files, which `-logfile` may not name, as the command line's check counts them, and
/// not the GI index, whose two files the volume does not have (line WQA D41); the argv's `-db`
/// overrides it.
#[test]
fn a_strategys_database_files_are_read_by_the_run() {
    let text = std::fs::read_to_string(format!("{}/ss/blastn.db.ss", fixtures())).unwrap();
    let database = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../LOSAT/tests/db_search/arch_snucl"
    );
    let text = text.replace("\"tests/db_search/arch_snucl\"", &format!("\"{database}\""));
    let handle = register_strategy("blastn.db.read.ss", text.as_bytes());
    let registry = crate::files::registry_files();
    let reads = |words: &[&str], name: &str| {
        search_run_files(words, &registry)
            .read
            .iter()
            .any(|file| file.ends_with(name.as_bytes()))
    };
    let words = [
        "blastn",
        "-import_search_strategy",
        "blastn.db.read.ss",
        "-logfile",
        "run.log",
    ];
    for name in ["/arch_snucl.nin", "/arch_snucl.nsq"] {
        assert!(reads(&words, name), "{name}");
    }
    assert!(!reads(&words, "/arch_snucl.nni"));
    let overridden = [
        "blastn",
        "-import_search_strategy",
        "blastn.db.read.ss",
        "-db",
        "other",
        "-logfile",
        "run.log",
    ];
    assert!(reads(&overridden, "other.nin"));
    assert!(!reads(&overridden, "/arch_snucl.nsq"));
    files::release(handle).unwrap();
}

/// A run imports its strategy once (R2-N3 of review 2): the host's calls for it (`start`,
/// `validate`, `register_inputs`, `run`) and the readings of the argv in each of them (the
/// start's `inputs_together`, `searches_database` and `prints`, the checks of the handles, the
/// second search of a run) take copies of the arguments of the one import, and its warnings come
/// once, as the command line writes them. The next run of the argv is another run: it imports
/// again.
#[test]
fn a_run_imports_its_strategy_once() {
    let (_, file, out, err) = rows()
        .into_iter()
        .find(|(program, ..)| program == "blastp")
        .expect("the row of blastp");
    let bytes = std::fs::read(format!("{}/ss/{file}", fixtures())).unwrap();
    let handle = register_strategy("once.ss", &bytes);
    let words = ["blastp", "-import_search_strategy", "once.ss"];
    let imports = || crate::imported::IMPORTS.with(std::cell::Cell::get);
    let before = imports();
    assert!(crate::run::start_json(&words)
        .unwrap()
        .contains("\"register_inputs\":true"));
    crate::run::validate(&words).unwrap();
    assert_eq!(imports() - before, 1, "the start and the validation");
    for run in 1..=2 {
        let streams = run_imported(&words, b"", b"").unwrap();
        assert_eq!(
            imports() - before,
            run,
            "the inputs and the run of run {run}: one import per run"
        );
        assert_eq!(
            streams.get(&0).cloned().unwrap_or_default(),
            frozen(&out),
            "run {run}: the report"
        );
        assert_eq!(
            streams
                .get(&STREAM_DIAGNOSTICS)
                .cloned()
                .unwrap_or_default(),
            frozen(&err),
            "run {run}: the warnings are the command line's, once"
        );
    }
    files::release(handle).unwrap();
}

/// A `-logfile` that names a file which the imported strategy makes the run read is refused at
/// both `validate` and `run`, as the command line refuses it before it opens the file (line RG-F
/// item F2f: D23's inputs through the search's file receiver, D19b): the lookup files of the
/// strategy's database, typed by the strategy's program (BLASTX running a TBLASTX strategy reads a
/// nucleotide database, so its `.pin` is no file of the run), the taxonomy lookup of `-outfmt 15`
/// against that database, and those of the repeat filter's database of a BLASTN strategy (as of
/// BLASTN's `-filtering_db`). The argv's
/// `-subject` replaces the strategy's database, and `-logfile run.log` runs.
#[test]
fn a_logfile_naming_what_the_strategy_reads_is_refused() {
    let refusal = |program: &str, name: &str| {
        format!(
            "a -logfile file '{name}' that is a file of the run's directory (LOSAT Web reads the \
             run's files and writes none of them) is not supported by LOSAT's {}",
            program.to_ascii_uppercase()
        )
    };
    // The databases of the strategies, relative to the test's working directory (`web/adapter`).
    let root = "../../LOSAT/tests/db_search/";
    let register = |name: &str, file: &str| {
        let text = std::fs::read_to_string(format!("{}/ss/{file}", fixtures())).unwrap();
        assert!(text.contains("\"tests/db_search/"), "{file}");
        let text = text.replace("\"tests/db_search/", &format!("\"{root}"));
        register_strategy(name, text.as_bytes())
    };
    let handles = [
        register("f2f_tbx.ss", "tblastx.db.ss"),
        register("f2f_bp.ss", "blastp.db.ss"),
        register("f2f_rpt.ss", "bn_rpt.ss"),
    ];
    fn words<'a>(program: &'a str, strategy: &'a str, more: &[&'a str]) -> Vec<&'a str> {
        let mut words = vec![program, "-import_search_strategy", strategy];
        words.extend_from_slice(more);
        words
    }
    let nin = format!("{root}arch_tbx_snucl.nin");
    let pin = format!("{root}arch_sprot.pin");
    let rpt = format!("{root}rpt_d4.nin");
    for (program, strategy, more, named) in [
        ("blastx", "f2f_tbx.ss", vec![], nin.as_str()),
        ("blastp", "f2f_bp.ss", vec![], pin.as_str()),
        ("blastp", "f2f_bp.ss", vec!["-outfmt", "15"], "taxdb.bti"),
        ("blastn", "f2f_rpt.ss", vec![], rpt.as_str()),
    ] {
        let mut argv = words(program, strategy, &more);
        argv.extend(["-logfile", named]);
        let want = Some(refusal(program, named));
        assert_eq!(
            crate::run::validate(&argv).err(),
            want,
            "{strategy} {more:?}: validate"
        );
        assert_eq!(
            run_imported(&argv, b"", b"").err(),
            want,
            "{strategy} {more:?}: run"
        );
    }
    // Not files of the run: the protein files of BLASTX's nucleotide database, the strategy's
    // database where `-subject` replaces it, and a log of its own.
    let tbx_pin = format!("{root}arch_tbx_snucl.pin");
    crate::run::validate(&words("blastx", "f2f_tbx.ss", &["-logfile", &tbx_pin])).unwrap();
    crate::run::validate(&words(
        "blastp",
        "f2f_bp.ss",
        &["-subject", "s.fa", "-logfile", &pin],
    ))
    .unwrap();
    let control = words("blastp", "f2f_bp.ss", &["-logfile", "run.log"]);
    crate::run::validate(&control).unwrap();
    run_imported(&control, b"", b"").unwrap();
    for handle in handles {
        files::release(handle).unwrap();
    }
}

/// A run that imports a strategy reads of its argv only what the import keeps (line RG-F item
/// F2f, fix round 1: `losat::web_adapter::strategy_run_reads`, as on the command line): a
/// `-logfile` naming a lookup file of BLASTN's `-filtering_db` is no file of the run there. psiblast, whose command line does not import strategies (its
/// parser refuses the option), reads no strategy: a `-logfile` naming a file of the strategy's
/// database gets psiblast's own refusal of the option, not the refusal of a file of the run.
#[test]
fn a_logfile_naming_what_a_strategy_run_ignores_is_not_refused() {
    let root = "../../LOSAT/tests/db_search/";
    let register = |name: &str, file: &str| {
        let text = std::fs::read_to_string(format!("{}/ss/{file}", fixtures())).unwrap();
        let text = text.replace("\"tests/db_search/", &format!("\"{root}"));
        register_strategy(name, text.as_bytes())
    };
    let handles = [
        register("f2f_ign_rpt.ss", "bn_rpt.ss"),
        register("f2f_ign_bp.ss", "blastp.db.ss"),
    ];
    let filtering_db = format!("{root}arch_snucl");
    let nin = format!("{root}arch_snucl.nin");
    let argv = [
        "blastn",
        "-import_search_strategy",
        "f2f_ign_rpt.ss",
        "-filtering_db",
        &filtering_db,
        "-logfile",
        &nin,
    ];
    crate::run::validate(&argv).unwrap();
    // The same `-filtering_db` without a strategy is read: its lookup file is refused.
    let error = crate::run::validate(&[
        "blastn",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-filtering_db",
        &filtering_db,
        "-logfile",
        &nin,
    ])
    .unwrap_err();
    assert!(
        error.contains("that is a file of the run's directory"),
        "{error}"
    );
    let pin = format!("{root}arch_sprot.pin");
    let psiblast = [
        "psiblast",
        "-import_search_strategy",
        "f2f_ign_bp.ss",
        "-logfile",
        &pin,
    ];
    let error = crate::run::validate(&psiblast).unwrap_err();
    assert!(
        !error.contains("that is a file of the run's directory"),
        "psiblast: {error}"
    );
    for handle in handles {
        files::release(handle).unwrap();
    }
}

/// Review 2 N2 (line RG-F item F2f): a strategy's window masker database (a `FilterString`'s
/// `W -d`), which the run reads in the place of its taxid's counts, counts on LOSAT Web as on the
/// command line (`report::log_inputs`): a counts file that the host registered under its name is a
/// file of the run (`search_run_files`' `registered`), whose `-logfile` is refused at `validate`.
/// LOSAT's import later refuses the `FilterString` itself; the names are read before.
#[test]
fn a_strategys_window_masker_database_is_a_file_of_the_run() {
    let name = "f2f_wm/u9.obinary";
    let counts = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../LOSAT/tests/winmask/counts/mg1655_u9.obinary"
    ))
    .unwrap();
    let counts_handle = files::begin(files::KIND_WINDOW_MASKER_COUNTS, name, counts.len()).unwrap();
    files::chunk(counts_handle, &counts).unwrap();
    files::end(counts_handle).unwrap();
    let text = std::fs::read_to_string(format!("{}/ss/bn_rpt.ss", fixtures())).unwrap();
    let at = "{\n        name \"UngappedMode\",";
    assert!(text.contains(at));
    let param = format!(
        "{{\n        name \"FilterString\",\n        value string \"L;W -d {name};\"\n      }},\n      {at}"
    );
    let handle = register_strategy("f2f_wm.ss", text.replacen(at, &param, 1).as_bytes());
    let registry = files::registry_files();
    let words = |log: &'static str| {
        [
            "blastn",
            "-import_search_strategy",
            "f2f_wm.ss",
            "-logfile",
            log,
        ]
    };
    assert!(
        registered_run_files(&words("run.log"), &registry).contains(&name.as_bytes().to_vec()),
        "registered"
    );
    let error = crate::run::validate(&words(name)).unwrap_err();
    assert!(
        error.contains(&format!(
            "a -logfile file '{name}' that is a file of the run's directory"
        )),
        "{error}"
    );
    files::release(handle).unwrap();
    files::release(counts_handle).unwrap();
}

/// The strategy file that the run of `words` (with `-export_search_strategy NAME`) writes, on the
/// inputs `query` and `subject`.
fn exported(words: &[&str], query: &[u8], subject: &[u8]) -> Vec<u8> {
    let streams = run_imported(words, query, subject).unwrap();
    let name = words[words.len() - 1];
    crate::zip::read(&streams[&STREAM_RUN_FILES])
        .into_iter()
        .find(|(entry, _)| entry.as_slice() == name.as_bytes())
        .map(|(_, bytes)| bytes)
        .expect("the strategy file")
}

/// What the command line writes for `program` with the options `options`, importing `strategy`,
/// for the one `-outfmt` value `outfmt`: the library's call of that format alone (no grouping),
/// its report and its diagnostics.
fn alone(program: &str, options: &[&str], strategy: &[u8], outfmt: &str) -> (Vec<u8>, Vec<u8>) {
    let program = losat::api::Program::parse(program).unwrap();
    let search = losat::api::validate(program, options).unwrap();
    let strategy = search.read_strategy(strategy).unwrap();
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    losat::api::run(
        &search,
        losat::api::Inputs::strategy(&strategy),
        &mut [(outfmt, &mut report)],
        &mut diagnostics,
    )
    .unwrap();
    (report, diagnostics)
}

/// Stream 3 of a run whose argv's own format writes the diagnostics `own` and another format
/// `other`: `own`, then the lines that `other` adds.
fn with_new_lines(own: &[u8], other: &[u8]) -> Vec<u8> {
    let mut expected = own.to_vec();
    for line in other.split_inclusive(|&byte| byte == b'\n') {
        if !own.windows(line.len()).any(|held| held == line) {
            expected.extend_from_slice(line);
        }
    }
    expected
}

/// The searches of a run group its formats by the hit list size that each takes from the imported
/// strategy, as the library counts each format (`report_counts_from` of the strategy's
/// `HitlistSize`; WUX-3 W1 review A Low-3): a strategy of `-max_target_seqs 1000` with
/// `-max_target_seqs 10` keeps 1000 for outfmt 0 (NCBI's handler keeps a size above 500 for the
/// formats up to 4 without `-num_descriptions` and `-num_alignments`) and takes 10 for 6, 7 and
/// the archive; one of `-max_target_seqs 100` with `-num_descriptions 500` gives outfmt 0 500 and
/// the others 100. Each was one search, which the library refused ("the requested output formats
/// need different hit list sizes"); each stream is now the command line's of its format alone
/// (stream 13: `-outfmt 11`), and stream 3 that of the argv's own format, outfmt 0, then the lines
/// that the other formats add.
#[test]
fn a_strategys_hit_list_size_groups_the_formats_as_the_library_counts_them() {
    let root = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../LOSAT/tests/fasta/outfmt11"
    );
    let query = std::fs::read(format!("{root}/arch_bp_q.faa")).unwrap();
    let subject = std::fs::read(format!("{root}/arch_bp_s.faa")).unwrap();
    for (size, name, options) in [
        ("1000", "mts1000.asn", &["-max_target_seqs", "10"][..]),
        ("100", "mts100.asn", &["-num_descriptions", "500"][..]),
    ] {
        let export = [
            "blastp",
            "-query",
            "q.faa",
            "-subject",
            "s.faa",
            "-max_target_seqs",
            size,
            "-export_search_strategy",
            name,
        ];
        let strategy = exported(&export, &query, &subject);
        let handle = register_strategy(name, &strategy);
        let words = [&["blastp", "-import_search_strategy", name][..], options].concat();
        let streams =
            run_imported(&words, b"", b"").unwrap_or_else(|error| panic!("{words:?}: {error}"));
        let (program, command, requested) = crate::run::parse_run(&words).unwrap();
        let searches = search_groups(&outputs(program, &requested), &command);
        let numbers: Vec<Vec<u32>> = searches
            .iter()
            .map(|group| group.iter().map(|format| format.number).collect())
            .collect();
        assert_eq!(numbers, [vec![6, 7, 11], vec![0]], "{words:?}");
        for (stream, outfmt) in [(0, "0"), (6, "6"), (7, "7"), (STREAM_ARCHIVE, "11")] {
            let (report, _) = alone("blastp", options, &strategy, outfmt);
            assert!(!report.is_empty(), "{words:?} -outfmt {outfmt}");
            assert!(
                streams.get(&stream) == Some(&report),
                "{words:?}: stream {stream} is the command line's -outfmt {outfmt}"
            );
        }
        let (_, own) = alone("blastp", options, &strategy, "0");
        let (_, tabular) = alone("blastp", options, &strategy, "6");
        let expected = with_new_lines(&own, &tabular);
        assert_eq!(
            String::from_utf8_lossy(
                streams
                    .get(&STREAM_DIAGNOSTICS)
                    .map_or(&[][..], Vec::as_slice)
            ),
            String::from_utf8_lossy(&expected),
            "{words:?}: stream 3"
        );
        files::release(handle).unwrap();
    }
}

/// The formatting handler's early return for a hit list size that it keeps (the strategies'
/// `HitlistSize` 600, formats up to 4 without `-num_descriptions` and `-num_alignments`) is the
/// rule of each output format, not of the argv's: whichever format the argv names, stream 0 is
/// NCBI's `-outfmt 0` with the option (which the handler did not read), stream 6 its `-outfmt 6`,
/// and stream 3 the argv's own format's diagnostics, then the lines that the others add, the
/// warning of the option that the formats above 4 do not take among them; stream 13 is the command
/// line's `-outfmt 11`, which saves that warning (rows `Y.<program>.imp.*`).
#[test]
fn a_kept_hit_list_size_leaves_the_formatting_options_of_each_format() {
    let table = std::fs::read_to_string(format!("{}/import_cases.tsv", fixtures())).unwrap();
    let ncbi = |row: &str| -> (Vec<u8>, Vec<u8>) {
        let line = table
            .lines()
            .find(|line| line.split('\t').next() == Some(row))
            .unwrap_or_else(|| panic!("the row {row}"));
        let cells: Vec<&str> = line.split('\t').collect();
        (frozen(cells[4]), frozen(cells[5]))
    };
    let mut failed = Vec::new();
    for (program, file, database) in [
        ("blastp", "bp_hl600.ss", "arch_sprot"),
        ("blastn", "blastn.mts600.ss", "arch_snucl"),
    ] {
        // The test's working directory is not `LOSAT/`: the database's name made absolute.
        let text = std::fs::read_to_string(format!("{}/ss/{file}", fixtures())).unwrap();
        let named = format!("\"tests/db_search/{database}\"");
        assert!(text.contains(&named), "{file}");
        let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../LOSAT");
        let strategy = text.replace(&named, &format!("\"{root}/tests/db_search/{database}\""));
        let handle = register_strategy(file, strategy.as_bytes());
        for (option, value, row, warning) in [
            (
                "-line_length",
                "30",
                "ll",
                "The parameter -line_length is not applicable for output formats > 4 .",
            ),
            (
                "-sorthsps",
                "1",
                "sorthsps1",
                "The parameter -sorthsps is ignored for output formats != 0.",
            ),
        ] {
            let (pairwise, pairwise_err) = ncbi(&format!("Y.{program}.imp.f0.{row}"));
            let (tabular, tabular_err) = ncbi(&format!("Y.{program}.imp.f6.{row}"));
            let options = [option, value];
            let (archive, _) = alone(program, &options, strategy.as_bytes(), "11");
            for (own, diagnostics) in [
                (&["-outfmt", "6"][..], tabular_err.clone()),
                (&[][..], with_new_lines(&pairwise_err, &tabular_err)),
            ] {
                let words = [
                    &[program, "-import_search_strategy", file][..],
                    own,
                    &options,
                ]
                .concat();
                let streams = run_imported(&words, b"", b"")
                    .unwrap_or_else(|error| panic!("{words:?}: {error}"));
                let stream = |id: u32| streams.get(&id).map_or(&[][..], Vec::as_slice);
                // The archive's text wraps its strings.
                let saved = String::from_utf8_lossy(stream(STREAM_ARCHIVE)).replace('\n', "");
                for (holds, what) in [
                    (stream(0) == pairwise, "stream 0 is NCBI's -outfmt 0"),
                    (stream(6) == tabular, "stream 6 is NCBI's -outfmt 6"),
                    (
                        stream(STREAM_DIAGNOSTICS) == diagnostics,
                        "stream 3 is the formats' diagnostics",
                    ),
                    (
                        stream(STREAM_ARCHIVE) == archive,
                        "stream 13 is the command line's -outfmt 11",
                    ),
                    (saved.contains(warning), "stream 13 saves the warning"),
                ] {
                    if !holds {
                        failed.push(format!("{words:?}: {what}"));
                    }
                }
            }
        }
        files::release(handle).unwrap();
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A run whose argv gives its own inputs over the strategy's posts the import's warnings first
/// (`Overriding database/subject in saved strategy`, `Overriding query in saved strategy`), and
/// its archive holds them, as NCBI's does: stream 4 of an argv of `-outfmt 11` and stream 13 of
/// one without it are NCBI's `-outfmt 11`, and stream 3 NCBI's standard error (rows
/// `I.<program>.sub.own.f11`, the strategy of subject sequences, and `I.<program>.db.own.f11`,
/// that of a database).
#[test]
fn the_archive_holds_the_warnings_of_the_strategys_overridden_inputs() {
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../LOSAT");
    let table = std::fs::read_to_string(format!("{}/import_cases.tsv", fixtures())).unwrap();
    // The test's working directory is not `LOSAT/`: a database's name is absolute in the run.
    let relative = "\"tests/db_search/";
    let absolute = format!("\"{root}/tests/db_search/");
    let (mut rows, mut failed) = (0, Vec::new());
    for line in table.lines() {
        let cells: Vec<&str> = line.split('\t').collect();
        if !cells[0].ends_with(".own.f11") {
            continue;
        }
        rows += 1;
        let args: Vec<&str> = cells[2].split(' ').collect();
        assert!(args.ends_with(&["-outfmt", "11"]), "{line}");
        let input = |option: &str| {
            let at = args.iter().position(|&arg| arg == option);
            at.map_or_else(Vec::new, |at| {
                std::fs::read(format!("{root}/{}", args[at + 1])).unwrap()
            })
        };
        let file = args[1].strip_prefix("{ss}/").unwrap();
        let text = std::fs::read_to_string(format!("{}/ss/{file}", fixtures())).unwrap();
        let database = cells[0].contains(".db.");
        assert_eq!(text.contains(relative), database, "{file}");
        let name = format!("overridden/{file}");
        let handle = register_strategy(&name, text.replace(relative, &absolute).as_bytes());
        let (archive, diagnostics) = (frozen(cells[4]), frozen(cells[5]));
        // The archive's text wraps its strings, the longer name at another place.
        let unwrapped = |bytes: &[u8]| {
            let text = String::from_utf8_lossy(bytes).replace('\n', "");
            text.replace(&absolute, relative)
        };
        for (own, place) in [
            (&args[2..], STREAM_CUSTOM),
            (&args[2..args.len() - 2], STREAM_ARCHIVE),
        ] {
            let words = [&[cells[1], args[0], &name][..], own].concat();
            let streams = run_imported(&words, &input("-query"), &input("-subject"))
                .unwrap_or_else(|error| panic!("{words:?}: {error}"));
            let stream = |id: u32| streams.get(&id).map_or(&[][..], Vec::as_slice);
            let saved = stream(place);
            if saved != archive && !(database && unwrapped(saved) == unwrapped(&archive)) {
                failed.push(format!("{words:?}: stream {place} is NCBI's -outfmt 11"));
            }
            if stream(STREAM_DIAGNOSTICS) != diagnostics {
                let stderr = String::from_utf8_lossy(stream(STREAM_DIAGNOSTICS));
                failed.push(format!("{words:?}: stream 3 is NCBI's: {stderr}"));
            }
        }
        files::release(handle).unwrap();
    }
    assert_eq!(rows, 10, "the rows I.<program>.<sub or db>.own.f11");
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The archive of a run that searches the strategy's own subjects lists them as the file has them
/// (their ids, descriptors and letter coding), with `-parse_deflines` too, as NCBI's does: stream
/// 4 of an argv of `-outfmt 11` and stream 13 of one without it are NCBI's `-outfmt 11`, and
/// stream 3 NCBI's standard error (the rows `D.*` that name no `-query`).
#[test]
fn the_archive_holds_the_strategys_own_subjects() {
    let table = std::fs::read_to_string(format!("{}/import_cases.tsv", fixtures())).unwrap();
    let (mut rows, mut failed) = (0, Vec::new());
    for line in table.lines() {
        let cells: Vec<&str> = line.split('\t').collect();
        let args: Vec<&str> = cells
            .get(2)
            .map_or_else(Vec::new, |args| args.split(' ').collect());
        if !cells[0].starts_with("D.") || args.contains(&"-query") {
            continue;
        }
        rows += 1;
        assert_eq!(args[2..4], ["-outfmt", "11"], "{line}");
        let file = args[1].strip_prefix("{ss}/").unwrap();
        let bytes = std::fs::read(format!("{}/ss/{file}", fixtures())).unwrap();
        let name = format!("subjects/{file}");
        let handle = register_strategy(&name, &bytes);
        let (archive, diagnostics) = (frozen(cells[4]), frozen(cells[5]));
        for (own, place) in [(&args[2..], STREAM_CUSTOM), (&args[4..], STREAM_ARCHIVE)] {
            let words = [&[cells[1], args[0], &name][..], own].concat();
            let streams =
                run_imported(&words, b"", b"").unwrap_or_else(|error| panic!("{words:?}: {error}"));
            let stream = |id: u32| streams.get(&id).map_or(&[][..], Vec::as_slice);
            if stream(place) != archive {
                failed.push(format!("{words:?}: stream {place} is NCBI's -outfmt 11"));
            }
            if stream(STREAM_DIAGNOSTICS) != diagnostics {
                let stderr = String::from_utf8_lossy(stream(STREAM_DIAGNOSTICS));
                failed.push(format!("{words:?}: stream 3 is NCBI's: {stderr}"));
            }
        }
        files::release(handle).unwrap();
    }
    assert_eq!(
        rows, 15,
        "the rows D.<program>.<sub.pd, subown or subown.pd>"
    );
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The import's warnings are the first lines of stream 3, and come there once, also where the
/// run's formats are searched in two groups (a strategy of `-max_target_seqs 1000`, whose size
/// outfmt 0 alone keeps): each group's search posts them, and the archive of the one that writes
/// it holds them.
#[test]
fn the_warnings_of_a_strategys_overridden_inputs_come_once_in_a_run_of_two_searches() {
    let root = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../LOSAT/tests/fasta/outfmt11"
    );
    let query = std::fs::read(format!("{root}/arch_bp_q.faa")).unwrap();
    let subject = std::fs::read(format!("{root}/arch_bp_s.faa")).unwrap();
    let inputs = ["-query", "q.faa", "-subject", "s.faa"];
    let export = ["-max_target_seqs", "1000", "-export_search_strategy"];
    let export = [&["blastp"][..], &inputs, &export, &["twice.asn"]].concat();
    let handle = register_strategy("twice.asn", &exported(&export, &query, &subject));
    let words = [
        &["blastp", "-import_search_strategy", "twice.asn"][..],
        &inputs,
        &["-max_target_seqs", "10"],
    ]
    .concat();
    let (program, command, requested) = crate::run::parse_run(&words).unwrap();
    let searches = search_groups(&outputs(program, &requested), &command);
    assert_eq!(searches.len(), 2, "outfmt 0 is searched apart");
    let streams = run_imported(&words, &query, &subject).unwrap();
    let warnings = [
        "Warning: [blastp] Overriding database/subject in saved strategy",
        "Warning: [blastp] Overriding query in saved strategy",
    ];
    let diagnostics = String::from_utf8_lossy(&streams[&STREAM_DIAGNOSTICS]);
    let first: Vec<&str> = diagnostics.lines().take(2).collect();
    assert_eq!(first, warnings, "{diagnostics}");
    // The archive's text wraps its strings.
    let archive = String::from_utf8_lossy(&streams[&STREAM_ARCHIVE]).replace('\n', "");
    for warning in warnings {
        assert_eq!(diagnostics.matches(warning).count(), 1, "{diagnostics}");
        assert_eq!(archive.matches(warning).count(), 1, "{warning}");
    }
    files::release(handle).unwrap();
}

/// `losat_web2_strategy` of `words` (`imported::emit_inputs`): its *strategy* JSON, and the texts
/// of the query and the subject joined from the frames of stream 17, whose rules it checks.
fn given_inputs(words: &[&str]) -> Result<(String, Vec<u8>, Vec<u8>), String> {
    crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
    let given = crate::imported::emit_inputs(words);
    let emitted = crate::emit::EMITTED.with(|emitted| std::mem::take(&mut *emitted.borrow_mut()));
    if let Err(error) = given {
        assert!(
            emitted.is_empty(),
            "{words:?}: a call that fails sends nothing"
        );
        return Err(error);
    }
    let (answer, frames) = emitted.split_first().expect("the strategy JSON");
    assert_eq!(answer.0, crate::emit::STREAM_RESPONSE);
    let mut texts = [Vec::new(), Vec::new()];
    let mut last = 0;
    for (stream, frame) in frames {
        assert_eq!(*stream, crate::emit::STREAM_STRATEGY_INPUTS);
        assert!(frame.len() > 4 && frame.len() <= crate::emit::CHUNK);
        let role = u32::from_le_bytes(frame[..4].try_into().unwrap()) as usize;
        assert!(role >= last, "the query comes before the subject");
        last = role;
        texts[role].extend_from_slice(&frame[4..]);
    }
    let [query, subject] = texts;
    Ok((text(&answer.1), query, subject))
}

/// The sequences that `losat_web2_strategy` gives are those that the run of the same argv reads:
/// given as the inputs of `-query` and `-subject`, with the query range as `-query_loc`, they are the
/// same records under the same ids and the search has the same HSPs and reports. NCBI's own
/// strategies of each program, of ids, odd definition lines, lower case, ranges and strands, with
/// `-parse_deflines` and without. The reports of a strategy lack the name of the subject input, as
/// NCBI's do (`unnamed_input`).
#[test]
fn the_sequences_of_a_strategy_are_those_its_run_reads() {
    let mut files: Vec<String> = [
        "sub_range",
        "sub_odd",
        "sub_tab",
        "sub_tab_pd",
        "sub_lcase",
        "sub_strand",
        "sub_qloc",
    ]
    .map(|kind| format!("blastn.{kind}"))
    .to_vec();
    files.push("blastp.sub_range".to_string());
    for program in ["blastn", "blastp", "blastx", "tblastn", "tblastx"] {
        files.push(format!("{program}.sub"));
        files.push(format!("{program}.subown"));
        files.push(format!("{program}.sub_ids"));
        files.push(format!("{program}.sub_names"));
    }
    let mut failed = Vec::new();
    for file in &files {
        let bytes = std::fs::read(format!("{}/ss/{file}.ss", fixtures())).unwrap();
        let name = format!("given/{file}.ss");
        let handle = register_strategy(&name, &bytes);
        let program = file.split('.').next().unwrap();
        // The text alone gives subjects the ids of their own that it shows with `-parse_deflines`.
        let own_ids = file.ends_with(".sub_ids") || file.ends_with(".sub_names");
        for more in [&[][..], &["-parse_deflines"]] {
            if own_ids && more.is_empty() {
                continue;
            }
            let own = [&[program, "-import_search_strategy", &name][..], more].concat();
            let (answer, query, subject) = given_inputs(&own).unwrap();
            // Saved from a run of `-query_loc 10-100`.
            let (range, location) = match *file == "blastn.sub_qloc" {
                true => ("[10,100]", &["-query_loc", "10-100"][..]),
                false => ("null", &[][..]),
            };
            assert_eq!(
                answer,
                format!(
                    "{{\"program\":\"{program}\",\"query\":true,\"query_range\":{range},\"subject\":\"sequences\",\"database\":null}}"
                ),
                "{own:?}"
            );
            let inputs = [&own[..], &["-query", "q", "-subject", "s"], location].concat();
            let columns = |words: &[&str], query: &[u8], subject: &[u8]| {
                captured::take_frames();
                let (one, two, _) = crate::store::register_inputs(words, query, subject)
                    .unwrap_or_else(|error| panic!("{words:?}: {error}"));
                crate::store::release(one).unwrap();
                crate::store::release(two).unwrap();
                captured::take_frames()
            };
            if columns(&own, b"", b"") != columns(&inputs, &query, &subject) {
                failed.push(format!("{own:?}: the records"));
            }
            let run = |words: &[&str], query: &[u8], subject: &[u8]| {
                run_imported(words, query, subject)
                    .unwrap_or_else(|error| panic!("{words:?}: {error}"))
            };
            let (alone, given) = (run(&own, b"", b""), run(&inputs, &query, &subject));
            for stream in [0, crate::emit::STREAM_HITS, 6] {
                assert!(!alone[&stream].is_empty(), "{own:?}: stream {stream}");
                if unnamed_input(&alone[&stream]) != unnamed_input(&given[&stream]) {
                    failed.push(format!("{own:?}: stream {stream}"));
                }
            }
        }
        files::release(handle).unwrap();
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The output of a run without the name of the input of `-subject s` in its report, and so without
/// the offsets of the HSP records in that report (their last fields).
fn unnamed_input(output: &[u8]) -> String {
    text(output)
        .replace(" (Input: s).", ".")
        .lines()
        .map(|line| line.split(",\"out0\":").next().unwrap())
        .collect::<Vec<_>>()
        .join("\n")
}

/// The queries of FASTA `text` (`raised`) under the ids that a strategy's queries have, NCBI's
/// `lcl|Query_N`, which the reports show.
fn queries_of(text: &[u8]) -> Vec<(String, String)> {
    raised(text)
        .into_iter()
        .enumerate()
        .map(|(at, (title, letters))| (format!("lcl|Query_{} {title}", at + 1), letters))
        .collect()
}

/// The records of FASTA `text` (`unwrapped`) with their letters in upper case, as a strategy that
/// LOSAT writes stores them: for the text of the saved run, never for the strategy's own.
fn raised(text: &[u8]) -> Vec<(String, String)> {
    unwrapped(text)
        .into_iter()
        .map(|(title, letters)| (title, letters.to_ascii_uppercase()))
        .collect()
}

/// The definition lines and the letters of FASTA `text` as they are, one line a record.
fn unwrapped(text: &[u8]) -> Vec<(String, String)> {
    let text = String::from_utf8(text.to_vec()).unwrap();
    text.split('>')
        .skip(1)
        .map(|record| {
            let (title, letters) = record.split_once('\n').unwrap();
            (title.to_string(), letters.replace('\n', ""))
        })
        .collect()
}

/// A strategy that LOSAT writes gives back the whole records of its run, whatever part of them the
/// run searched, in upper case: ambiguity codes (`ncbi4na`), lower case, `-query_loc`,
/// `-subject_loc` and the minus strand; a protein input with its rare letters.
#[test]
fn a_strategys_sequences_are_the_whole_records_of_its_run() {
    let bases = "ATGACCGCTGGTCGTGTTGAACTGGTTACCGGTCCGATGTTTGCTGGTAAATCTACCTACCTGAAAAACATCTACCAG";
    let query = format!(
        ">fq1 first query\n{bases}\nRYKMSWBDHVN{}\n>fq2\n{bases}\n",
        bases.to_ascii_lowercase()
    );
    let subject = format!(">fs1 a subject\n{bases}NNNNRYSW{bases}\n>fs2 another\nGG{bases}\n");
    let protein = "MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPKEM";
    let proteins = format!(
        ">fp1 one\n{protein}\nXBZUOJ*{}\n",
        protein.to_ascii_lowercase()
    );
    let cases: [(&str, &str, &str, &[&str]); 6] = [
        ("blastn", &query, &subject, &[]),
        ("blastn", &query, &subject, &["-lcase_masking"]),
        ("blastn", &query, &subject, &["-query_loc", "11-70"]),
        ("blastn", &query, &subject, &["-subject_loc", "11-70"]),
        ("blastn", &query, &subject, &["-strand", "minus"]),
        (
            "blastp",
            &proteins,
            &proteins,
            &["-query_loc", "5-60", "-lcase_masking"],
        ),
    ];
    for (at, (program, query, subject, options)) in cases.into_iter().enumerate() {
        let name = format!("whole{at}.asn");
        let words = [
            &[program, "-query", "q", "-subject", "s"][..],
            options,
            &["-export_search_strategy", &name],
        ]
        .concat();
        let bytes = exported(&words, query.as_bytes(), subject.as_bytes());
        let handle = register_strategy(&name, &bytes);
        let words = [program, "-import_search_strategy", &name];
        let (_, own_query, own_subject) = given_inputs(&words).unwrap();
        let expected = (queries_of(query.as_bytes()), raised(subject.as_bytes()));
        assert_eq!(
            (unwrapped(&own_query), unwrapped(&own_subject)),
            expected,
            "{program} {options:?}"
        );
        files::release(handle).unwrap();
    }
}

/// What the argv gives itself is not the strategy's: each of `-query`, `-subject` and `-db` on its
/// own. A strategy of a database gives its name and no subject text; the program is the one that
/// searches.
#[test]
fn a_strategy_gives_what_the_argv_does_not_override() {
    let read = |file: &str| std::fs::read(format!("{}/ss/{file}.ss", fixtures())).unwrap();
    let crafted = std::fs::read(format!(
        "{}/ss/craft/blastn.required_start_only",
        fixtures()
    ))
    .unwrap();
    let handles = [
        ("blastn.sub", read("blastn.sub")),
        ("blastn.db", read("blastn.db")),
        ("tblastx.sub", read("tblastx.sub")),
        ("blastn.sub_qloc", read("blastn.sub_qloc")),
        ("start_only", crafted),
    ]
    .map(|(file, bytes)| register_strategy(&format!("part/{file}"), &bytes));
    let database = "\"database\",\"database\":\"tests/db_search/arch_snucl\"";
    let (sequences, none) = ("\"sequences\",\"database\":null", "null,\"database\":null");
    let cases: [(&str, &[&str], bool, &str, &str); 14] = [
        ("blastn.sub", &[], true, "null", sequences),
        ("blastn.sub", &["-query", "q"], false, "null", sequences),
        ("blastn.sub", &["-subject", "s"], true, "null", none),
        ("blastn.sub", &["-db", "d"], true, "null", none),
        ("blastn.db", &[], true, "null", database),
        ("blastn.db", &["-query", "q"], false, "null", database),
        ("blastn.db", &["-subject", "s"], true, "null", none),
        ("blastn.db", &["-db", "d"], true, "null", none),
        ("tblastx.sub", &[], true, "null", sequences),
        // The strategy's range is of its own queries, and `-query_loc` takes its place.
        (
            "blastn.sub_qloc",
            &["-subject", "s"],
            true,
            "[10,100]",
            none,
        ),
        (
            "blastn.sub_qloc",
            &["-query", "q"],
            false,
            "null",
            sequences,
        ),
        (
            "blastn.sub_qloc",
            &["-query_loc", "5-50"],
            true,
            "null",
            sequences,
        ),
        ("start_only", &[], true, "[11,null]", database),
        ("start_only", &["-query", "q"], false, "null", database),
    ];
    for (file, more, query, range, subject) in cases {
        let program = if file == "tblastx.sub" {
            "tblastx"
        } else {
            "blastn"
        };
        let name = format!("part/{file}");
        let words = [&["blastn", "-import_search_strategy", &name][..], more].concat();
        let (answer, own_query, own_subject) = given_inputs(&words).unwrap();
        assert_eq!(
            answer,
            format!(
                "{{\"program\":\"{program}\",\"query\":{query},\"query_range\":{range},\"subject\":{subject}}}"
            ),
            "{words:?}"
        );
        assert_eq!(!own_query.is_empty(), query, "{words:?}");
        assert_eq!(!own_subject.is_empty(), subject == sequences, "{words:?}");
    }
    for handle in handles {
        files::release(handle).unwrap();
    }
    let error = given_inputs(&["blastn", "-query", "q", "-subject", "s"]).unwrap_err();
    assert_eq!(error, "the argv has no -import_search_strategy");
}

/// A file that the import refuses gives its error, that of `validate`, and no text: not a strategy,
/// binary, XML, cut short, empty, of a PSSM, of another program, not registered.
#[test]
fn a_strategy_file_that_is_refused_gives_the_imports_error() {
    let read = |file: &str| std::fs::read(format!("{}/ss/{file}.ss", fixtures())).unwrap();
    let whole = read("blastp.sub");
    let cases: [(&str, Vec<u8>, &str); 7] = [
        (
            "junk",
            b"not a strategy".to_vec(),
            "Failed to read search strategy",
        ),
        ("binary", vec![0x30, 0x80, 0xa0, 0x80, 0x01, 0xff, 0x00], ""),
        (
            "xml",
            b"<?xml version=\"1.0\"?>\n<Blast4-request></Blast4-request>\n".to_vec(),
            "",
        ),
        (
            "cut",
            whole[..whole.len() / 2].to_vec(),
            "Failed to read search strategy",
        ),
        ("empty", Vec::new(), "Failed to read search strategy"),
        (
            "pssm",
            read("psiblast.pssm"),
            "PSSM found in saved strategy",
        ),
        ("other", read("blastn.sub"), "a search strategy of "),
    ];
    for (name, bytes, message) in cases {
        let name = format!("refused/{name}");
        let handle = register_strategy(&name, &bytes);
        let words = ["blastp", "-import_search_strategy", &name];
        let error = given_inputs(&words).unwrap_err();
        assert!(!crate::imported::holds(), "{name}: the import is dropped");
        assert!(
            !error.is_empty() && error.contains(message),
            "{name}: {error}"
        );
        assert_eq!(crate::run::validate(&words), Err(error), "{name}");
        files::release(handle).unwrap();
    }
    let words = ["blastp", "-import_search_strategy", "refused/none"];
    let error = given_inputs(&words).unwrap_err();
    assert!(error.contains("File is not accessible"), "{error}");
}

/// An argv that reaches no import says so, in words that are not those of a file's error, whether the
/// file is a strategy or not: one that prints its help or its version (which `validate` passes), and
/// one that the reader or the rule of `-out` refuses, with that refusal (`validate`'s) after it.
#[test]
fn an_argv_that_reads_no_strategy_file_is_not_an_error_of_the_file() {
    let whole = std::fs::read(format!("{}/ss/blastn.sub.ss", fixtures())).unwrap();
    for (name, bytes) in [
        ("unread/whole", &whole[..]),
        ("unread/junk", b"not a strategy"),
    ] {
        let handle = register_strategy(name, bytes);
        let given = |more: &[&str]| {
            let words = [&["blastn", "-import_search_strategy", name][..], more].concat();
            let error = given_inputs(&words).unwrap_err();
            assert!(!crate::imported::holds(), "{words:?}");
            (error, crate::run::validate(&words))
        };
        for (word, text) in [
            ("-h", "help"),
            ("-help", "help"),
            ("-xmlhelp", "help"),
            ("-version", "version"),
            ("-version-full", "version"),
        ] {
            let (error, valid) = given(&[word]);
            assert_eq!(
                error,
                format!(
                    "the command line prints its {text} in place of a search: no search strategy file is read"
                ),
                "{word}"
            );
            assert!(valid.is_ok(), "{word}: {valid:?}");
        }
        for more in [
            &["-no_such_option"][..],
            &["-evalue", "low"],
            &["-export_search_strategy", "other.asn"],
            &["-out", "o.txt"],
        ] {
            let (error, valid) = given(more);
            let refusal = valid.unwrap_err();
            assert!(!refusal.is_empty(), "{more:?}");
            assert_eq!(
                error,
                format!("the command line is refused before its search strategy file is read:\n{refusal}"),
                "{more:?}"
            );
        }
        // A name that is no program of a search is refused, also beside a word that prints.
        for program in ["foo", "rpsblast"] {
            let words = [program, "-import_search_strategy", name, "-version"];
            let refusal = crate::run::validate(&words).unwrap_err();
            assert_eq!(
                given_inputs(&words).unwrap_err(),
                format!("the command line is refused before its search strategy file is read:\n{refusal}"),
                "{program}"
            );
        }
        files::release(handle).unwrap();
    }
}

/// Texts longer than a frame come in frames of at most 1 MiB (`given_inputs` checks them), from one
/// import, of which the adapter holds nothing afterwards.
#[test]
fn the_sequences_of_a_strategy_come_once_in_frames() {
    let mut seed = 7u32;
    let letters: String = (0..2_500_000)
        .map(|_| {
            seed = seed.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            b"ACGT"[(seed >> 16) as usize & 3] as char
        })
        .collect();
    let long = format!(">long one\n{letters}\n");
    let short = format!(">short\n{}\n", &letters[1000..1400]);
    let words = [
        &["blastn", "-query", "q", "-subject", "s"][..],
        &["-export_search_strategy", "long.asn"],
    ]
    .concat();
    let bytes = exported(&words, short.as_bytes(), long.as_bytes());
    let handle = register_strategy("long.asn", &bytes);
    let imports = || crate::imported::IMPORTS.with(std::cell::Cell::get);
    let words = ["blastn", "-import_search_strategy", "long.asn"];
    let before = imports();
    let (_, query, subject) = given_inputs(&words).unwrap();
    assert_eq!(imports() - before, 1, "one import");
    assert!(!crate::imported::holds(), "the import is dropped");
    assert_eq!(unwrapped(&query), queries_of(short.as_bytes()));
    assert!(unwrapped(&subject) == unwrapped(long.as_bytes()));
    files::release(handle).unwrap();
}
