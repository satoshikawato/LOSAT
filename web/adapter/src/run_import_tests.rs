//! A search strategy file in a run of LOSAT Web (line RG item F2-4): the file of
//! `-import_search_strategy NAME` registered as a kind 3 named input file, and a run of the argv
//! that has no `-query` and no `-subject` takes the strategy's own, against the bytes that NCBI
//! BLAST+ 2.17.0 writes for the same strategy on the command line
//! (`LOSAT/tests/fixtures/strategy/import/`: NCBI's own exports `ss/`, and `bytes/` through
//! `import_cases.tsv`).

use super::*;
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

/// The rows of `import_cases.tsv` named `I.<program>.sub.alone`: the program, the strategy file,
/// and the files of NCBI's standard output and standard error.
fn rows() -> Vec<(String, String, String, String)> {
    let table = std::fs::read_to_string(format!("{}/import_cases.tsv", fixtures())).unwrap();
    table
        .lines()
        .filter_map(|line| {
            let cells: Vec<&str> = line.split('\t').collect();
            let name = cells.first()?;
            name.ends_with(".sub.alone").then_some(())?;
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
    let Ran { result, streams } = run_imported_streams(words, query, subject)?;
    result.map(|()| streams)
}

/// What a run did: its outcome, and the streams that it emitted whether it failed or not.
struct Ran {
    result: Result<(), String>,
    streams: BTreeMap<u32, Vec<u8>>,
}

/// `run_imported` with the streams that the run emitted whether it failed or not, beside its
/// outcome; `Err` where `register_inputs` fails.
fn run_imported_streams(words: &[&str], query: &[u8], subject: &[u8]) -> Result<Ran, String> {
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
    )
    .and_then(|run| run);
    crate::store::release(query_handle).unwrap();
    // A run of `-db` has the subject handle 0, which names no input.
    if subject_handle != 0 {
        crate::store::release(subject_handle).unwrap();
    }
    let mut streams = BTreeMap::new();
    crate::emit::EMITTED.with(|emitted| {
        for (stream, bytes) in emitted.borrow().iter() {
            streams
                .entry(*stream)
                .or_insert_with(Vec::new)
                .extend_from_slice(bytes);
        }
    });
    Ok(Ran { result, streams })
}

#[test]
fn a_registered_strategy_is_the_command_lines_import() {
    let rows = rows();
    assert_eq!(
        rows.len(),
        5,
        "one strategy of subject sequences per program"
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

#[test]
fn a_strategy_that_is_not_registered_is_a_file_that_is_not_accessible() {
    let words = ["blastp", "-import_search_strategy", "missing.ss"];
    let error = crate::run::parse_imported(&words).err().unwrap();
    assert_eq!(
        error,
        "Command line argument error: Argument \"import_search_strategy\". File is not accessible:  `missing.ss'\n"
    );
    // The standard input is no registered file either.
    let error = crate::run::parse_imported(&["blastp", "-import_search_strategy", "-"])
        .err()
        .unwrap();
    assert!(error.contains("File is not accessible"), "{error}");
}

/// The rows `E.<program>.<case>.f11` and `.f11spec` of `import_cases.tsv` whose import fails (an exit
/// status other than 0), without `-out`: the row's name, the program, the words after it (the
/// strategy files of `ss/` registered under `failed/`), and the files of NCBI's standard output and
/// standard error.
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
        28,
        "a cut strategy, an unknown service, a missing file and a cut strategy with \
         `-outfmt \"11 qseqid\"` for each program, both taxid lists, and BLASTN's cut strategy \
         with `-use_index true` and either `-outfmt`"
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
        let (query, subject, response) = crate::store::register_inputs(&argv, b"", b"")
            .unwrap_or_else(|message| panic!("{name}: {message}"));
        crate::store::release(query).unwrap();
        crate::store::release(subject).unwrap();
        assert!(
            response.matches("\"records\":[]").count() == 2,
            "{name}: no input is read: {response}"
        );
        let Ran { result, streams } = run_imported_streams(&argv, b"", b"").unwrap();
        assert_eq!(result, Err(error), "{name}: the run's error");
        assert_eq!(
            text(streams.get(&STREAM_CUSTOM).map_or(&[][..], Vec::as_slice)),
            text(&archive),
            "{name}: the error archive"
        );
        for (stream, bytes) in &streams {
            assert!(
                [STREAM_CUSTOM, crate::emit::STREAM_MESSAGES].contains(stream) || bytes.is_empty(),
                "{name}: stream {stream}"
            );
        }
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
    let Ran { result, streams } = run_imported_streams(&argv, b"", b"").unwrap();
    assert_eq!(result, Err(String::from_utf8(logged.clone()).unwrap()));
    assert_eq!(
        text(streams.get(&STREAM_CUSTOM).map_or(&[][..], Vec::as_slice)),
        text(&frozen(cells[4])),
        "the error archive"
    );
    assert_eq!(
        text(
            streams
                .get(&STREAM_DIAGNOSTICS)
                .map_or(&[][..], Vec::as_slice)
        ),
        "",
        "the standard error"
    );
    let files = crate::zip::read(streams.get(&STREAM_RUN_FILES).expect("the run's files"));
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
                if validated.as_deref() != Some(error) {
                    failed.push(format!("{words:?} (HitlistSize {size}): {validated:?}"));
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
