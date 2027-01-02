//! A search strategy file as bytes (`Search::read_strategy`, `Inputs::strategy`; line RG item
//! F2-4) against the bytes that NCBI BLAST+ 2.17.0 writes for `-import_search_strategy FILE`
//! (`tests/fixtures/strategy/import/import_cases.tsv`, the rows named `.alone`: the strategy
//! files are NCBI's own exports, `ss/`, and each output is stored once, `bytes/`; for a strategy
//! with a query range, NCBI's run with that range as `-query_loc` too): the report of
//! outfmt 0 and the diagnostics of a library call are the command line's standard output and
//! standard error. The rows `C.<program>.from.<program>` run another program's strategy as the
//! command line does, and a strategy's subjects are searched once at any `-num_threads` (Owner
//! 2026-11-20 F2-Q1 "Q1=C").

use std::path::PathBuf;

use losat::api::{run, run_collect, run_to_file, validate, Error, Inputs, Program};

/// The rows `C.<program>.from.<program>` of `import_cases.tsv` that exit 0 (alone and with the
/// command line's options).
const C_ROWS: usize = 52;

/// The rows `Y.<program>.imp.*`: strategies whose `HitlistSize` (600) the formatting handler keeps.
const Y_ROWS: usize = 33;

/// The rows `I.*.f11` and `B.*.f11` whose options give no input.
const F11_ROWS: usize = 38;

/// The rows `D.*` whose options give no input: three of each program.
const D_ROWS: usize = 15;

/// The rows `O.*.only.*`: errors of the arguments of a command line that gives the strategy file
/// and no input.
const ERROR_ROWS: usize = 27;

fn fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/strategy/import")
}

/// A row of `import_cases.tsv` that imports one strategy file, with the command line's options
/// `options` (none in the rows named `.alone`).
struct Row {
    name: String,
    program: Program,
    file: String,
    options: Vec<String>,
    /// The command line's exit status.
    rc: String,
    out: String,
    err: String,
}

/// The rows of `import_cases.tsv` named as `named` says that import one strategy file (its name
/// without spaces) and exit 0.
fn rows_named(named: impl Fn(&str) -> bool) -> Vec<Row> {
    let mut rows = all_rows_named(named);
    rows.retain(|row| row.rc == "0");
    rows
}

/// [`rows_named`] of any exit status.
fn all_rows_named(named: impl Fn(&str) -> bool) -> Vec<Row> {
    let table = std::fs::read_to_string(fixtures().join("import_cases.tsv")).expect("the table");
    table
        .lines()
        .filter(|line| !(line.starts_with('#') || line.starts_with("name\t") || line.is_empty()))
        .filter_map(|line| {
            let cells: Vec<&str> = line.split('\t').collect();
            let program = Program::parse(cells[1]).ok()?;
            let mut words = cells[2]
                .strip_prefix("-import_search_strategy {ss}/")?
                .split(' ');
            let file = words.next()?;
            let options: Vec<String> = words.map(|word| word.replace("%20", " ")).collect();
            (named(cells[0]) && !file.contains("%20")).then(|| Row {
                name: cells[0].to_string(),
                program,
                file: file.to_string(),
                options,
                rc: cells[3].to_string(),
                out: cells[4].to_string(),
                err: cells[5].to_string(),
            })
        })
        .collect()
}

fn rows() -> Vec<Row> {
    rows_named(|name| name.ends_with(".alone"))
        .into_iter()
        .filter(|row| row.options.is_empty())
        .collect()
}

/// NCBI's bytes of the file `name` of `bytes/` (`-`: none) in LOSAT's words.
fn frozen(name: &str) -> Vec<u8> {
    if name == "-" {
        return Vec::new();
    }
    let bytes = std::fs::read(fixtures().join("bytes").join(name)).expect("frozen bytes");
    losat::wording::losat_output_bytes(&bytes).into_owned()
}

fn strategy_bytes(file: &str) -> Vec<u8> {
    std::fs::read(fixtures().join("ss").join(file)).expect("a strategy file")
}

/// Runs each row through the library (a search of the row's options and `argv` that reads the
/// row's strategy file as bytes) and lists the rows whose report or diagnostics differ from
/// NCBI's.
fn differing(rows: &[Row], argv: &[&str]) -> Vec<String> {
    let mut failed = Vec::new();
    for row in rows {
        // The report's format is the output's name in the library API, not an option of the argv.
        let mut format = "0";
        let mut words: Vec<&str> = Vec::new();
        let mut given = row
            .options
            .iter()
            .map(String::as_str)
            .chain(argv.iter().copied());
        while let Some(word) = given.next() {
            if word == "-outfmt" {
                format = given.next().expect("the value of -outfmt");
            } else {
                words.push(word);
            }
        }
        let argv = words.as_slice();
        let search = validate(row.program, argv).unwrap();
        let outcome = (|| -> Result<(Vec<u8>, Vec<u8>), Error> {
            let strategy = search.read_strategy(&strategy_bytes(&row.file))?;
            let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
            run(
                &search,
                Inputs::strategy(&strategy),
                &mut [(format, &mut report)],
                &mut diagnostics,
            )?;
            Ok((report, diagnostics))
        })();
        match outcome {
            Ok((report, diagnostics)) => {
                if report != frozen(&row.out) {
                    failed.push(format!(
                        "{} {argv:?}: report differs: {}",
                        row.name,
                        crate::outfmt11_blastx::first_difference(&report, &frozen(&row.out))
                    ));
                } else if diagnostics != frozen(&row.err) {
                    failed.push(format!(
                        "{} {argv:?}: diagnostics {:?}",
                        row.name,
                        String::from_utf8_lossy(&diagnostics)
                    ));
                }
            }
            Err(error) => failed.push(format!("{} {argv:?}: {error}", row.name)),
        }
    }
    failed
}

#[test]
fn a_strategy_as_bytes_is_the_command_lines_import() {
    let rows = rows();
    assert!(rows.len() >= 100, "{} rows", rows.len());
    let failed = differing(&rows, &[]);
    assert!(
        failed.is_empty(),
        "{} of {}: {failed:#?}",
        failed.len(),
        rows.len()
    );
}

/// blastn and blastx run a TBLASTX strategy, tblastx a BLASTX or a BLASTN one, as the command
/// line does (NCBI's output is the strategy's program's import with the running program's
/// warnings, those of the options the command line gives among them).
#[test]
fn a_strategy_of_another_program_runs_as_on_the_command_line() {
    let rows = rows_named(|name| name.starts_with("C.") && name.contains(".from."));
    assert_eq!(rows.len(), C_ROWS, "the rows C.*.from.*");
    assert!(rows.iter().any(|row| !row.options.is_empty()));
    let failed = differing(&rows, &[]);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The formatting handler's early return for a hit list size that it keeps
/// (`report_counts::kept_hitlist_counts`) is the rule of each output format: the library's call of
/// one format takes it for that format, though the options are read without `-outfmt` (probes
/// `Y.*.imp.*`). Formats up to 4 leave `-line_length`, `-sorthits` and `-sorthsps` unread and post
/// no warning; format 6 posts that of the option it does not take.
#[test]
fn a_kept_hit_list_size_leaves_the_formatting_options_of_each_format() {
    let rows = rows_named(|name| name.starts_with("Y."));
    assert_eq!(rows.len(), Y_ROWS, "the rows Y.*");
    for name in ["Y.blastn.imp.f6.ll", "Y.blastp.imp.f6.sorthsps1"] {
        assert!(rows.iter().any(|row| row.name == name), "{name}");
    }
    let failed = differing(&rows, &[]);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The archive (outfmt 11) of an imported run holds the run's messages, the import's own among
/// them: `-use_index` over a strategy posts `Overriding megablast BLAST DB indexed options in
/// saved strategy`, the one such warning of a library call (its queries and subjects are its
/// [`Inputs`], not options of the argv). A strategy's query whose id has a range under
/// `-parse_deflines` (`I.blastn.query_range_id.pd.f11`) is written with NCBI's Seq-hist alignment
/// to the defline's id, and a strategy's subject Bioseqs as the strategy holds them, their
/// `DefLine` the line that NCBI's reader read, also under `-parse_deflines`
/// (`I.<program>.sub.pd.f11`, `I.blastn.sub_odd.*`), and those that NCBI's reader read with
/// `-parse_deflines` from a first word with a range with their Seq-hist alignment, with and without
/// `-parse_deflines` (`I.<program>.sub_range.*`; line RG-XT unit U11, review RVU11 F1), where the
/// strategy's Bioseq holds one: NCBI's exports of one line without and with `-parse_deflines` give
/// the same `DefLine` and title (`I.blastn.sub_tab*.*`, review RVU11C F3). A strategy's empty taxid
/// list stays in the archive's program options (`I.blastn.seqidlist.f11`).
#[test]
fn the_archive_of_an_imported_run_holds_its_warnings() {
    let rows: Vec<Row> = rows_named(|name| name.starts_with("I.") || name.starts_with("B."))
        .into_iter()
        .filter(|row| {
            let has = |option: &str| row.options.iter().any(|word| word == option);
            row.name.ends_with(".f11") && !has("-query") && !has("-subject") && !has("-db")
        })
        .collect();
    assert_eq!(rows.len(), F11_ROWS, "the rows I.*.f11 and B.*.f11");
    for name in [
        "I.blastp.sub.f11",
        "B.blastn.db.useidx_name.f11",
        "I.blastn.query_range_id.pd.f11",
        "I.tblastx.sub.pd.f11",
        "I.blastn.sub_odd.f11",
        "I.blastn.sub_odd.pd.f11",
        "I.blastn.sub_range.f11",
        "I.blastn.sub_range.pd.f11",
        "I.blastp.sub_range.pd.f11",
        "I.blastn.sub_tab.f11",
        "I.blastn.sub_tab.pd.f11",
        "I.blastn.sub_tab_pd.f11",
        "I.blastn.sub_tab_pd.pd.f11",
        "I.blastn.seqidlist.f11",
    ] {
        assert!(rows.iter().any(|row| row.name == name), "{name}");
    }
    let failed = differing(&rows, &[]);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The archive (outfmt 11) of an imported run lists the strategy's subject Bioseqs as the file has
/// them (their ids, descriptors and letter coding), with `-parse_deflines` too (the rows `D.*`
/// that name no `-query`, an input of the library's call).
#[test]
fn the_archive_of_an_imported_run_holds_the_strategys_subjects() {
    let rows: Vec<Row> = rows_named(|name| name.starts_with("D."))
        .into_iter()
        .filter(|row| !row.options.iter().any(|word| word == "-query"))
        .collect();
    assert_eq!(rows.len(), D_ROWS, "the rows D.*");
    let failed = differing(&rows, &[]);
    assert!(failed.is_empty(), "{failed:#?}");
}

/// A strategy's subjects are searched once at `-num_threads 4` (Owner 2026-11-20 F2-Q1 "Q1=C"),
/// as on the command line: NCBI's `-num_threads 1` bytes.
#[test]
fn a_strategys_subjects_are_searched_once_with_threads() {
    let rows = rows_named(|name| name.starts_with("I.") && name.ends_with(".sub.alone"));
    assert_eq!(rows.len(), 5, "the rows I.<program>.sub.alone");
    let failed = differing(&rows, &["-num_threads", "4"]);
    assert!(failed.is_empty(), "{failed:#?}");
}

#[test]
fn the_argv_cannot_import_a_file() {
    for program in [Program::Blastn, Program::Blastp, Program::Tblastx] {
        let error = validate(program, &["-import_search_strategy", "s.asn"]).unwrap_err();
        assert_eq!(
            error,
            Error::Argv(
                "-import_search_strategy is not accepted by the library API: a search strategy is given as bytes (Search::read_strategy, Inputs::strategy)"
                    .into()
            )
        );
    }
}

#[test]
fn a_file_that_is_not_a_strategy_is_the_command_lines_error() {
    let search = validate(Program::Blastp, &[]).unwrap();
    let error = search.read_strategy(b"not a strategy").unwrap_err();
    assert!(
        matches!(&error, Error::Input(message) if String::from_utf8_lossy(message).contains("Failed to read search strategy")),
        "{error:?}"
    );
    assert_eq!(error.exit_status(), 1, "NCBI's options error");
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:242-247
// A strategy that ends after its header ends the command line's run well and without a word
// (`CATCH_ALL`'s end of a `CEofException`). The library has no strategy to give: its own refusal,
// with a text and the exit status 1, never an error that reads as a success.
#[test]
fn a_strategy_that_ends_after_its_header_is_the_librarys_refusal() {
    let header = b"Blast4-request ::= ";
    let file = std::env::temp_dir().join(format!("losat_header_only_{}", std::process::id()));
    std::fs::write(&file, header).unwrap();
    let command = std::process::Command::new(env!("CARGO_BIN_EXE_losat"))
        .args(["blastp", "-import_search_strategy"])
        .arg(&file)
        .output()
        .unwrap();
    let _ = std::fs::remove_file(&file);
    assert_eq!(command.status.code(), Some(0), "{command:?}");
    assert!(command.stderr.is_empty(), "{command:?}");
    let search = validate(Program::Blastp, &[]).unwrap();
    let error = search.read_strategy(header).unwrap_err();
    let refusal = "the search strategy ends before its first value";
    assert_eq!(error, Error::Input(refusal.into()));
    assert_eq!(error.exit_status(), 1);
}

#[test]
fn a_strategy_belongs_to_the_search_that_read_it() {
    let bytes = strategy_bytes("blastp.sub.ss");
    let search = validate(Program::Blastp, &[]).unwrap();
    let strategy = search.read_strategy(&bytes).unwrap();
    let other = validate(Program::Blastp, &["-line_length", "40"]).unwrap();
    let error = run_collect(&other, Inputs::strategy(&strategy), &["6"]).unwrap_err();
    assert!(
        error.to_string_lossy().contains("read for another search"),
        "{error}"
    );
    assert_eq!(
        error.exit_status(),
        1,
        "a refusal that only the library makes"
    );
}

/// The errors of the arguments that a run of an import reads before its database arguments come in
/// the command line's order, after the import's warnings: `-query_loc`'s, the `-out` file's
/// (`run_to_file`; the run makes the file before the formats are read, so an error of `-query_loc`
/// leaves none), the value of `-outfmt`, and the index arguments' after the formatting handler's
/// warnings. The call's diagnostics and its error are the command line's standard error, and the
/// error has the command line's exit status. Only a
/// value of `-outfmt` that does not parse is an error of the argv.
#[test]
fn an_error_of_the_arguments_comes_in_the_command_lines_order() {
    let rows = all_rows_named(|name| name.contains(".only."));
    assert_eq!(rows.len(), ERROR_ROWS, "the rows O.*.only.*");
    let made = std::env::temp_dir().join(format!("losat_library_strategy_{}", std::process::id()));
    let mut failed = Vec::new();
    for row in &rows {
        let _ = std::fs::remove_file(&made);
        let (mut format, mut out, mut argv) = ("0", None, Vec::new());
        let mut given = row.options.iter().map(String::as_str);
        while let Some(word) = given.next() {
            match word {
                "-outfmt" => format = given.next().expect("the value of -outfmt"),
                "-out" => out = given.next(),
                word => argv.push(word),
            }
        }
        let search = validate(row.program, &argv).unwrap();
        let strategy = search.read_strategy(&strategy_bytes(&row.file)).unwrap();
        let inputs = Inputs::strategy(&strategy);
        let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
        let ended = match out {
            None => run(
                &search,
                inputs,
                &mut [(format, &mut report)],
                &mut diagnostics,
            ),
            Some("{out}") => run_to_file(&search, inputs, format, &made, &mut diagnostics),
            Some(path) => run_to_file(&search, inputs, format, path.as_ref(), &mut diagnostics),
        };
        let Err(error) = ended else {
            failed.push(format!("{}: no error", row.name));
            continue;
        };
        diagnostics.extend_from_slice(error.message());
        let file = std::fs::read(&made).ok();
        let expected = match (out, row.out.as_str()) {
            (Some("{out}"), "absent") => None,
            (Some("{out}"), name) => Some(frozen(name)),
            _ => None,
        };
        let same_report = file == expected && (out.is_some() || report == frozen(&row.out));
        let argv_error = matches!(error, Error::Argv(_)) == (row.rc == "255");
        let same_status = error.exit_status().to_string() == row.rc;
        if diagnostics != frozen(&row.err) || !same_report || !argv_error || !same_status {
            failed.push(format!(
                "{} {error:?}: status {} for {}, file {file:?}, report {} bytes, {:?}",
                row.name,
                error.exit_status(),
                row.rc,
                report.len(),
                String::from_utf8_lossy(&diagnostics)
            ));
        }
    }
    let _ = std::fs::remove_file(&made);
    assert!(failed.is_empty(), "{failed:#?}");
}
