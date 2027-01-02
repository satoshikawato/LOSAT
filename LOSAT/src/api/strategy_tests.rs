use super::{after_database, before_inputs, Commands};
use crate::api::{run, run_collect, run_to_file, validate, Error, Inputs, Program};
use std::cell::Cell;

thread_local! {
    /// The calls of [`apply`] (the engine's import of a strategy file) made on this thread.
    pub(super) static APPLIED: Cell<usize> = const { Cell::new(0) };
}

fn strategy_bytes() -> Vec<u8> {
    strategy_file("blastp.sub.ss")
}

fn strategy_file(name: &str) -> Vec<u8> {
    let files = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/strategy/import/ss/"
    );
    std::fs::read(format!("{files}{name}")).expect("a strategy file")
}

/// `RecoverSearchStrategy`'s warning of BLASTN's `-use_index true`.
const INDEX_WARNING: &str =
    "Warning: [blastn] Overriding megablast BLAST DB indexed options in saved strategy\n";

/// The arguments of the import of `blastn.sub.ss` by blastn with the options `argv`.
fn imported(argv: &[&str]) -> Commands {
    let search = validate(Program::Blastn, argv).unwrap();
    let strategy = search
        .read_strategy(&strategy_file("blastn.sub.ss"))
        .unwrap();
    strategy.command(&search).unwrap()
}

/// `blastn.sub.ss` with the first `from` of its text replaced by `to`.
fn edited_strategy(from: &str, to: &str) -> Vec<u8> {
    let text = String::from_utf8(strategy_file("blastn.sub.ss")).unwrap();
    assert!(text.contains(from), "{from}");
    text.replacen(from, to, 1).into_bytes()
}

/// A strategy is imported once, when its search reads it (`Search::read_strategy`): every call
/// of that search (`run`, `run_collect`, `run_to_file`) takes a copy of the arguments of that
/// import, and each call writes the import's warnings as the command line writes them, once per
/// call (R2-N3 of review 2 of line RG item F2).
#[test]
fn a_strategy_is_imported_once_for_all_the_calls_of_its_search() {
    APPLIED.with(|count| count.set(0));
    let search = validate(Program::Blastp, &[]).unwrap();
    let strategy = search.read_strategy(&strategy_bytes()).unwrap();
    assert_eq!(APPLIED.with(Cell::get), 1, "the reading imports once");
    let mut reports = Vec::new();
    let mut warned = Vec::new();
    for _ in 0..3 {
        let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
        run(
            &search,
            Inputs::strategy(&strategy),
            &mut [("0", &mut report)],
            &mut diagnostics,
        )
        .unwrap();
        reports.push(report);
        warned.push(diagnostics);
    }
    assert!(!reports[0].is_empty());
    assert!(
        !warned[0].is_empty(),
        "the strategy's own warning is written by each call"
    );
    assert!(
        reports.iter().all(|report| *report == reports[0])
            && warned.iter().all(|diagnostics| *diagnostics == warned[0]),
        "each call has the report and the warnings of the first"
    );
    let collected = run_collect(&search, Inputs::strategy(&strategy), &["0"]).unwrap();
    assert!(!collected.reports[0].bytes.is_empty());
    // `run_to_file`'s `-out` is the only word of the call that its arguments take.
    let path = crate::utils::test_dir::temp_dir().join(format!(
        "losat-n3-{}.txt",
        crate::utils::test_dir::process_id()
    ));
    let mut diagnostics = Vec::new();
    run_to_file(
        &search,
        Inputs::strategy(&strategy),
        "0",
        &path,
        &mut diagnostics,
    )
    .unwrap();
    let written = std::fs::read(&path).unwrap();
    std::fs::remove_file(&path).unwrap();
    assert!(!written.is_empty());
    assert!(
        !diagnostics.is_empty(),
        "the warning is written to the call's diagnostics"
    );
    assert_eq!(
        APPLIED.with(Cell::get),
        1,
        "no call of the search imports the strategy again"
    );
}

/// What [`before_inputs`] writes for `command` and the formats `outfmts`, how often it makes the
/// `-out` file (`open`, which ends as `made`), and its error.
fn lines_before_inputs(
    command: &Commands,
    outfmts: &[&[u8]],
    made: Result<(), &'static str>,
) -> (String, usize, Option<String>) {
    let (mut written, mut opened) = (Vec::new(), 0);
    let ended = before_inputs(command, outfmts, &mut written, || {
        opened += 1;
        made.map_err(anyhow::Error::msg)
    });
    let written = String::from_utf8(written).unwrap();
    (written, opened, ended.err().map(|error| error.to_string()))
}

/// The run of an import writes the import's warnings first, then reads `-query_loc`, makes `-out`
/// and reads the formats, whose handler writes its warnings last: the first of these errors ends
/// it, and what comes after it is neither written nor made.
#[test]
fn a_run_of_an_import_meets_its_errors_in_the_command_lines_order() {
    let index = ["-use_index", "true"];
    let handler = [&index[..], &["-num_descriptions", "3"]].concat();
    let command = imported(&handler);
    let (written, opened, error) = lines_before_inputs(&command, &[b"6"], Ok(()));
    let handler_lines = written.strip_prefix(INDEX_WARNING).expect(&written);
    assert!(handler_lines.contains("num_descriptions"), "{written}");
    assert_eq!((opened, error), (1, None));

    let index_warning = INDEX_WARNING.to_string();
    let no_file = Err("no file");
    let (written, opened, error) = lines_before_inputs(&command, &[b"6", b"99"], no_file);
    assert_eq!((&written, opened), (&index_warning, 1));
    assert_eq!(error.as_deref(), Some("no file"), "-out before the formats");
    let (written, opened, error) = lines_before_inputs(&command, &[b"6", b"99"], Ok(()));
    assert_eq!((&written, opened), (&index_warning, 1));
    let error = error.expect("the error of -outfmt 99");
    assert!(error.contains("out of range"), "{error}");

    let range = [&handler[..], &["-query_loc", "9-1"]].concat();
    let (written, opened, error) = lines_before_inputs(&imported(&range), &[b"99"], no_file);
    assert_eq!((written, opened), (index_warning, 0), "no -out is made");
    let error = error.expect("the error of -query_loc");
    assert!(error.contains("query location"), "{error}");

    let plain = validate(Program::Blastn, &range).unwrap();
    let plain = plain.strategy_command().unwrap();
    assert_eq!(
        lines_before_inputs(&plain, &[b"99"], no_file),
        (String::new(), 0, None),
        "arguments without an import"
    );
}

/// After the database arguments the run of an import ends with the index arguments' error, or
/// writes the warnings of the options that the strategy replaces.
#[test]
fn a_run_of_an_import_writes_its_option_warnings_after_the_database() {
    let after = |command: &Commands| {
        let mut written = Vec::new();
        let ended = after_database(command, &mut written);
        (
            String::from_utf8(written).unwrap(),
            ended.err().map(|error| error.to_string()),
        )
    };
    let warning = "Warning: [blastn] mt_mode cannot be overridden when using a search strategy\n";
    assert_eq!(after(&imported(&[])), (warning.to_string(), None));
    let (written, error) = after(&imported(&["-use_index", "true"]));
    assert_eq!(written, "");
    let error = error.expect("the error of -use_index without a name");
    assert!(
        error.contains("Can not deduce database index name"),
        "{error}"
    );
    let plain = validate(Program::Blastn, &["-use_index", "true"]).unwrap();
    let plain = plain.strategy_command().unwrap();
    assert_eq!(after(&plain), (String::new(), None));
}

/// The errors of the lines that the run of an import writes before its inputs come as the command
/// line meets them for a strategy whose query id has a range under `-parse_deflines`
/// (`Query_1:1-5`), after the import's warnings and with the error archive that the command line
/// writes for them; without them the run writes the archive, whose query Bioseq holds NCBI's
/// Seq-hist alignment to the defline's id, after the warning of the option that the strategy
/// replaces. NCBI BLAST+ 2.17.0 and LOSAT's command line with the strategy and `-parse_deflines
/// -outfmt 11`: `-use_index true` gives exit status 1, the index error and a 445-byte archive
/// (LOSAT's words); with `-query_loc 9-1` exit status 3, the error of the range and a 397-byte
/// archive; without `-use_index` exit status 0, the warning of `mt_mode` and the archive of the row
/// `I.blastn.query_range_id.pd.f11` of `tests/fixtures/strategy/import/import_cases.tsv` (line
/// RG-XT unit U11: LOSAT refused the strategy's records there before, after the same warning).
#[test]
fn a_strategy_with_a_ranged_query_meets_the_lines_before_the_inputs_first() {
    let strategy = edited_strategy("local str \"Query_1\"", "local str \"Query_1:1-5\"");
    assert_eq!(strategy, strategy_file("craft/blastn.query_range_id"));
    let call = |argv: &[&str]| {
        let argv = [&["-parse_deflines"], argv].concat();
        let search = validate(Program::Blastn, &argv).unwrap();
        let strategy = search.read_strategy(&strategy).unwrap();
        let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
        let ended = run(
            &search,
            Inputs::strategy(&strategy),
            &mut [("11", &mut report)],
            &mut diagnostics,
        );
        (
            String::from_utf8(diagnostics).unwrap(),
            ended.err().map(|error| error.to_string()),
            String::from_utf8(report).unwrap(),
        )
    };
    let archive = |report: &str, error: &str, len: usize| {
        assert!(report.starts_with("Blast4-archive ::= {"), "{report}");
        // The archive's text wraps its strings.
        assert!(report.replace('\n', "").contains(error), "{report}");
        assert_eq!(report.len(), len, "{report}");
    };
    let (written, error, report) = call(&["-use_index", "true"]);
    assert_eq!(written, INDEX_WARNING);
    let error = error.expect("the error of -use_index without a name");
    let index = "Can not deduce database index name";
    assert!(error.contains(index), "{error}");
    archive(&report, index, 445);
    let (written, error, report) = call(&["-use_index", "true", "-query_loc", "9-1"]);
    assert_eq!(written, INDEX_WARNING);
    let error = error.expect("the error of -query_loc");
    let range = "Invalid specification of query location (start cannot be larger than stop)";
    assert!(error.contains(range), "{error}");
    archive(&report, range, 397);
    let (written, error, report) = call(&[]);
    assert_eq!(
        (written.as_str(), error),
        (
            "Warning: [blastn] mt_mode cannot be overridden when using a search strategy\n",
            None
        )
    );
    let ncbi = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/strategy/import/bytes/f36bc4e739dffa7f"
    ))
    .expect("NCBI's archive of the row");
    let ncbi = String::from_utf8(crate::wording::losat_output_bytes(&ncbi).into_owned()).unwrap();
    assert!(report.contains("hist {"), "{report}");
    assert_eq!(report, ncbi, "NCBI's archive");
}

/// A `-out` that cannot be made ends `run_to_file` with the command line's error of `-out`, which
/// comes after the import's warnings and before the reader meets the query, also for a strategy
/// whose query id has a range (which LOSAT refused before line RG-XT unit U11). NCBI BLAST+ 2.17.0 and LOSAT's command line with the strategy
/// of the query `Query_1:1-5` and `-parse_deflines -outfmt 11 -out /nosuch/dir/o`: exit status 1,
/// `Command line argument error: Argument "out". File is not accessible:  `/nosuch/dir/o'`, after
/// the warning of `-use_index true` with it (review 4 of line WPUB's strategy errors, X1: the
/// refused records gave "the -out file could not be made").
#[test]
fn an_out_file_that_cannot_be_made_is_the_command_lines_error_before_the_records_are_read() {
    let missing = crate::utils::test_dir::temp_dir()
        .join(format!(
            "losat-x1-{}-missing",
            crate::utils::test_dir::process_id()
        ))
        .join("o");
    let call = |argv: &[&str], strategy: &[u8]| {
        let argv = [&["-parse_deflines"], argv].concat();
        let search = validate(Program::Blastn, &argv).unwrap();
        let strategy = search.read_strategy(strategy).unwrap();
        let mut diagnostics = Vec::new();
        let error = run_to_file(
            &search,
            Inputs::strategy(&strategy),
            "11",
            &missing,
            &mut diagnostics,
        )
        .unwrap_err();
        (String::from_utf8(diagnostics).unwrap(), error)
    };
    let expected = Error::Search(
        format!(
            "Command line argument error: Argument \"out\". File is not accessible:  `{}'\n",
            missing.display()
        )
        .into(),
    );
    let ranged = edited_strategy("local str \"Query_1\"", "local str \"Query_1:1-5\"");
    for strategy in [strategy_file("blastn.sub.ss"), ranged] {
        for (argv, warned) in [(&[][..], ""), (&["-use_index", "true"][..], INDEX_WARNING)] {
            let (written, error) = call(argv, &strategy);
            assert_eq!((written.as_str(), &error), (warned, &expected), "{argv:?}");
        }
    }
    assert!(!missing.parent().unwrap().exists());
}

/// The strategy `blastn.sub.ss` with the 60 letters `seq_data` as its first subject's.
fn strategy_with_subject(seq_data: &str) -> Vec<u8> {
    let text = String::from_utf8(strategy_file("blastn.sub.ss")).unwrap();
    let subjects = text.find("subject sequences").expect("the subjects");
    let start = subjects + text[subjects..].find("length ").expect("a length");
    let end = start + text[start..].find("'H").expect("a sequence") + "'H".len();
    format!(
        "{}length 60, seq-data {seq_data}{}",
        &text[..start],
        &text[end..]
    )
    .into_bytes()
}

/// An error of the reading of a strategy's sequences (a first subject of protein letters, NCBI's
/// error) has the import's warnings before it, as the command line writes them.
#[test]
fn an_error_of_a_strategys_sequences_comes_after_the_imports_warnings() {
    let strategy = strategy_with_subject(&format!("ncbieaa \"{}\"", "MKTAY".repeat(12)));
    let error_of = |argv: &[&str]| {
        let search = validate(Program::Blastn, argv).unwrap();
        match search.read_strategy(&strategy) {
            Err(Error::Input(message)) => {
                // The command line's status; NCBI BLAST+ 2.17.0 ends with 3 on this strategy
                // (docs/manual/src/refusals.md, "Incompatible sequence codings").
                assert_eq!(message.exit_status(), 255, "{message:?}");
                String::from_utf8(message.into()).unwrap()
            }
            Err(error) => panic!("{error:?}"),
            Ok(_) => panic!("the strategy was read"),
        }
    };
    let alone = error_of(&[]);
    assert!(alone.contains("Incompatible sequence codings"), "{alone}");
    assert_eq!(
        error_of(&["-use_index", "true"]),
        format!("{INDEX_WARNING}{alone}")
    );
}

/// LOSAT's own refusal of a strategy after the import's warnings has the command line's `Error: `
/// before it: of a strategy of a program that blastn does not run, and of a strategy whose subject
/// has a `giim` Seq-id or a digit as a letter, which LOSAT refuses where it writes the stored
/// sequences as FASTA text.
/// Without a warning it is the refusal alone.
#[test]
fn a_refusal_of_a_strategy_comes_after_the_imports_warnings_as_the_command_line_writes_it() {
    let error_of = |argv: &[&str], strategy: &[u8]| {
        let search = validate(Program::Blastn, argv).unwrap();
        match search.read_strategy(strategy) {
            Err(Error::Input(message)) => {
                assert_eq!(message.exit_status(), 1, "{message:?}");
                String::from_utf8(message.into()).unwrap()
            }
            Err(error) => panic!("{error:?}"),
            Ok(_) => panic!("the strategy was read"),
        }
    };
    let imported_id = edited_strategy("local str \"Subject_1\"", "giim { id 5 }");
    for (strategy, says) in [
        (strategy_bytes(), "a search strategy of blastp"),
        (imported_id, "a giim Seq-id"),
        (
            strategy_with_subject(&format!("iupacna \"{}\"", "1234567890".repeat(6))),
            "a subject with the letter `1`",
        ),
    ] {
        let alone = error_of(&["-parse_deflines"], &strategy);
        assert!(alone.contains(says), "{alone}");
        assert!(!alone.contains("Error: "), "{alone}");
        let warned = error_of(&["-parse_deflines", "-use_index", "true"], &strategy);
        assert_eq!(warned, format!("{INDEX_WARNING}Error: {alone}"));
    }
}
