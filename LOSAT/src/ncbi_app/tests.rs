use super::*;

// A run of dustmasker's arguments (`include_str!` of its help) whose body writes one line into its
// `-out`: the status, the standard output and the standard error.
#[cfg(unix)]
fn run_dustmasker_words(words: Vec<OsString>) -> (i32, Vec<u8>, Vec<u8>) {
    static TOOL: Tool = Tool {
        program: "dustmasker",
        refusal_name: "DUSTMASKER",
        help: include_str!("../dustmasker/help.txt"),
        post_prefix: None,
        ncbi_version: "1.0.0",
        components: &[],
        help_full: None,
        short_description: None,
        dry_run: None,
        closed_pipe_ends_run: true,
    };
    fn body(
        args: &Args,
        _: &ApplicationSettings,
        _: &mut files::Cin<'_>,
        out: &mut dyn Write,
        _: &mut Diag,
    ) -> i32 {
        let mut output = args.output_file("out", out).unwrap();
        output.write_all(b"ran\n").unwrap();
        0
    }
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let status = run_with(
        &TOOL,
        &words,
        &mut std::io::empty(),
        &mut out,
        &mut err,
        body,
    );
    (status, out, err)
}

// NCBI prints the versions before it reads the arguments, whatever their bytes (review 1 F4 of
// line RG item E3: NCBI BLAST+ 2.17.0 `blastdbcmd -out $'\xff' -version-full`, rc 0), and its
// reader takes a word's bytes as they are: its errors and its help words come first, and quote
// the bytes (line RG item K4i-2a, probe `K/k4i2/nonutf8`). The body then reads each value by
// its bytes (`Args::bytes`), as NCBI's strings hold them (line RG item K10a, probe `K/kd`).
#[cfg(unix)]
#[test]
fn a_word_that_is_not_utf8_is_read_by_its_bytes() {
    use std::os::unix::ffi::OsStringExt;
    let run = run_dustmasker_words;
    let bytes = || OsString::from_vec(vec![0xff]);
    for (word, request) in [
        ("-version", crate::ncbi_version::VersionRequest::Version),
        (
            "-version-full-json",
            crate::ncbi_version::VersionRequest::FullJson,
        ),
    ] {
        let printed = crate::ncbi_version::print(request, &crate::dustmasker::TOOL);
        assert_eq!(
            run(vec!["-infmt".into(), bytes(), word.into()]),
            (0, printed.into_bytes(), Vec::new())
        );
    }
    // The body runs with such values.
    for words in [
        vec!["-infmt".into(), bytes()],
        vec!["-in".into(), bytes(), "-infmt".into(), bytes()],
    ] {
        assert_eq!(run(words), (0, b"ran\n".to_vec(), Vec::new()));
    }
    // `-dryrun` runs no body: status 0 (NCBI BLAST+ 2.17.0 dustmasker `-infmt $'\xff' -dryrun`).
    assert_eq!(
        run(vec!["-infmt".into(), bytes(), "-dryrun".into()]),
        (0, Vec::new(), Vec::new())
    );
    // A help word stops the reader: the help, status 0.
    let (status, out, err) = run(vec!["-infmt".into(), bytes(), "-h".into()]);
    assert_eq!((status, err), (0, Vec::new()));
    assert!(out.starts_with(b"USAGE\n  dustmasker"), "{out:?}");
    // The reader's errors come first, also after the word: an unknown argument.
    let (status, out, err) = run(vec!["-infmt".into(), bytes(), "-bogus".into()]);
    let err = String::from_utf8(err).unwrap();
    assert_eq!((status, out), (1, Vec::new()));
    assert!(err.contains("Unknown argument: \"bogus\""), "{err}");
    // A refused value is quoted with its bytes.
    let (status, _, err) = run(vec!["-outfmt".into(), bytes()]);
    assert_eq!(status, 1);
    let quoted = b"Illegal value, expected `acclist', ";
    assert!(err.windows(quoted.len()).any(|at| at == quoted), "{err:?}");
    assert!(err.windows(3).any(|at| at == b"`\xff'"), "{err:?}");
    // A name that is not UTF-8 is NCBI's invalid name, with its bytes.
    let (status, _, err) = run(vec![OsString::from_vec(b"-o\xff".to_vec())]);
    assert_eq!(status, 1);
    let quoted = b"Invalid argument name: o\xff";
    assert!(err.windows(quoted.len()).any(|at| at == quoted), "{err:?}");
}

// `-out` is opened by its bytes, as NCBI's `AsOutputFile` opens it. Not on macOS, whose APFS
// refuses a file name that is not UTF-8 (as `tests/non_utf8_names.rs`).
#[cfg(all(unix, not(target_os = "macos")))]
#[test]
fn an_out_name_that_is_not_utf8_is_opened_by_its_bytes() {
    use std::os::unix::ffi::OsStringExt;
    let run = run_dustmasker_words;
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-ncbi-app-out-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let mut path = dir.clone().into_os_string().into_vec();
    path.extend_from_slice(b"/o\xff");
    let path = OsString::from_vec(path);
    assert_eq!(
        run(vec!["-out".into(), path.clone()]),
        (0, Vec::new(), Vec::new())
    );
    assert_eq!(std::fs::read(&path).unwrap(), b"ran\n");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_run_s_arg_exception_is_reported_after_the_usage_with_its_backlog() {
    static TOOL: Tool = Tool {
        program: "p",
        refusal_name: "P",
        help: "USAGE\n  p [-h]\n\nOPTIONAL ARGUMENTS\n -h\n",
        post_prefix: None,
        ncbi_version: "1.0.0",
        components: &[],
        help_full: None,
        short_description: None,
        dry_run: None,
        closed_pipe_ends_run: true,
    };
    let mut stderr = Vec::new();
    let mut diag = Diag::new(&DiagTarget::Stderr, &mut stderr, &TOOL);
    let error = ArgException::new("eNoFile", "Argument \"in\". X".to_string());
    assert_eq!(diag.run_arg_exception(error), 1);
    assert_eq!(
        String::from_utf8(stderr).unwrap(),
        // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
        crate::wording::losat_text(&format!(
            "USAGE\n  p [-h]\n\nUse '-help' to print detailed descriptions of command line \
                 arguments\n{}\n\nError: Argument \"in\". X\nError: Application's execution \
                 failed\nError:  (CArgException::eNoFile) Argument \"in\". X\n",
            "=".repeat(72)
        ))
    );
    // `eNoValue` prints no usage.
    let mut stderr = Vec::new();
    let mut diag = Diag::new(&DiagTarget::Stderr, &mut stderr, &TOOL);
    diag.run_arg_exception(ArgException::new("eNoValue", "m".to_string()));
    assert_eq!(
        String::from_utf8(stderr).unwrap(),
        crate::wording::losat_text(
            "Error: m\nError: Application's execution failed\nError:  (CArgException::eNoValue) \
                 m\n"
        )
    );
}

/// `Diag::taxdb_post`: NCBI's texts of the taxonomy database are posts of severity `Error`, LOSAT's
/// warning of a short taxdb.btd is one of severity `Warning`, each with the application's prefix.
#[test]
fn the_warning_of_a_short_btd_is_no_error_of_a_tool() {
    use crate::seqdb::taxdb::{tests, MSG_WRONG_MAGIC};
    static TOOL: Tool = Tool {
        program: "blastdbcmd",
        refusal_name: "BLASTDBCMD",
        help: "",
        post_prefix: Some("blastdbcmd"),
        ncbi_version: "1.0.0",
        components: &[],
        help_full: None,
        short_description: None,
        dry_run: None,
        closed_pipe_ends_run: true,
    };
    let taxdb = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/seqdb/taxdb/offset_last_past_end");
    let mut stderr = Vec::new();
    let mut diag = Diag::new(&DiagTarget::Stderr, &mut stderr, &TOOL);
    diag.taxdb_post(MSG_WRONG_MAGIC);
    diag.taxdb_post(&tests::short_btd_message(&taxdb, 99990));
    let warning = tests::short_btd_line(&taxdb, 99990, Some("blastdbcmd"));
    assert!(warning.starts_with("Warning: [blastdbcmd] The taxonomy database is damaged"));
    assert_eq!(
        String::from_utf8(stderr).unwrap(),
        format!("Error: [blastdbcmd] Error: Tax database file has wrong magic number.\n{warning}")
    );
}

/// A run of blastdb_aliastool and blastdbcheck in the process (`run_with`, `run_app_target`) is no
/// process that SIGPIPE ends (line RG item T8c, review 3's N1): a diagnostics writer that returns
/// `BrokenPipe` gives the exit status and the output that a `Vec` writer gives. In both runs the
/// command line's process with a closed standard error ends with exit status 0 at the first post
/// (`Diag::closed`): blastdb_aliastool's database error (2 in the process), and blastdbcheck's
/// first post of the reader (`Error: (803.7)`, a title with bytes that are not text: case
/// d_p4_badchar of `tests/fixtures/blastdbcheck`), after which the run in the process goes on to
/// write the rest of its report (review 4's N2). blastdbcheck's status is its MetaData test's: 0
/// when the search path (the current directory, `BLASTDB`, the configuration) holds a taxonomy
/// database with taxid 9606, as the case's `tax good` does, else 1; the test process's search path
/// is not the case's, so its row pins only that the closed pipe keeps the status of the open run.
#[test]
fn a_closed_pipe_at_the_diagnostics_keeps_the_status_of_a_run_in_the_process() {
    /// A diagnostics writer whose reader has closed.
    struct Closed;
    impl Write for Closed {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(std::io::ErrorKind::BrokenPipe.into())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Err(std::io::ErrorKind::BrokenPipe.into())
        }
    }
    type Run = fn(&[OsString], &mut dyn Read, &mut dyn Write, &mut dyn Write) -> i32;
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-ncbi-app-closed-diag-{}",
        crate::utils::test_dir::process_id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let missing = dir.join("none").join("x");
    let alias = dir.join("alias");
    // The database of case d_p4_badchar (`setup.tsv`: `db p4`, `poke p4.phr 9 0180`).
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/blastdb_aliastool/in");
    for entry in std::fs::read_dir(&base).unwrap() {
        let name = entry.unwrap().file_name();
        if name.to_string_lossy().starts_with("p4.") {
            std::fs::copy(base.join(&name), dir.join(&name)).unwrap();
        }
    }
    let mut header = std::fs::read(dir.join("p4.phr")).unwrap();
    header[9..11].copy_from_slice(&[0x01, 0x80]);
    std::fs::write(dir.join("p4.phr"), header).unwrap();
    let badchar = dir.join("p4");
    let words = |words: &[&std::ffi::OsStr]| -> Vec<OsString> {
        words.iter().map(|word| word.to_os_string()).collect()
    };
    let runs: [(&str, Run, Vec<OsString>, Option<i32>); 2] = [
        (
            "blastdb_aliastool",
            crate::blastdb_aliastool::run_with,
            words(&[
                "-dblist".as_ref(),
                missing.as_os_str(),
                "-dbtype".as_ref(),
                "prot".as_ref(),
                "-out".as_ref(),
                alias.as_os_str(),
                "-title".as_ref(),
                "t".as_ref(),
            ]),
            Some(2),
        ),
        (
            "blastdbcheck",
            crate::blastdbcheck::run_with,
            words(&[
                "-db".as_ref(),
                badchar.as_os_str(),
                "-full".as_ref(),
                "-verbosity".as_ref(),
                "4".as_ref(),
            ]),
            None,
        ),
    ];
    for (name, run, words, status) in runs {
        let (mut out, mut diagnostics) = (Vec::new(), Vec::new());
        let open = run(&words, &mut std::io::empty(), &mut out, &mut diagnostics);
        if let Some(status) = status {
            assert_eq!(open, status, "{name}");
        }
        assert!(!diagnostics.is_empty(), "{name}");
        let mut closed_out = Vec::new();
        let closed = run(&words, &mut std::io::empty(), &mut closed_out, &mut Closed);
        assert_eq!(closed, open, "{name}: a closed pipe");
        assert_eq!(
            String::from_utf8_lossy(&closed_out),
            String::from_utf8_lossy(&out),
            "{name}: a closed pipe"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

// NCBI's `cerr` keeps its bad bit after a failed write (`ncbidiag.cpp:6695-6696`, cited at
// `report::ostream::Cerr`): on the command line no later text of NCBI's reaches a standard error
// that failed once and then takes bytes, whether the program's run ends at a closed pipe
// (dustmasker) or not (blast_formatter), also after NCBI's process ignores SIGPIPE
// (`ignore_sigpipe`). LOSAT's refusal is written, and a caller's writer gets each text.
#[test]
fn a_standard_error_that_failed_once_takes_no_later_text_of_the_command_line() {
    /// A stream whose first write fails.
    #[derive(Default)]
    struct FailsOnce {
        failed: bool,
        taken: Vec<u8>,
    }
    impl Write for FailsOnce {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            if !std::mem::replace(&mut self.failed, true) {
                return Err(std::io::ErrorKind::Other.into());
            }
            self.taken.extend_from_slice(bytes);
            Ok(bytes.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let refusal = "Error: refused\n";
    let runs: [(&str, fn(&mut Diag), String); 3] = [
        ("the command line", |_| {}, refusal.to_string()),
        (
            "SIGPIPE ignored",
            |diag| diag.ignore_sigpipe(),
            refusal.to_string(),
        ),
        (
            "a caller's",
            |diag| diag.in_a_callers_process(),
            format!("second\nthird\n{refusal}"),
        ),
    ];
    for program in ["dustmasker", "blast_formatter"] {
        for (run, set, expected) in &runs {
            let mut stderr = FailsOnce::default();
            let mut diag = Diag::new(&DiagTarget::Stderr, &mut stderr, tool(program).unwrap());
            set(&mut diag);
            diag.post("first");
            diag.post("second");
            diag.cerr(b"third\n");
            assert_eq!(diag.refuse("refused"), 1);
            assert!(diag.cerr_failed() && !diag.closed());
            assert_eq!(
                &String::from_utf8(stderr.taken).unwrap(),
                expected,
                "{program}: {run}"
            );
        }
    }
}

// What LOSAT Web's start of a tool's argv says the run prints (`web_adapter::tool_prints`, line WQA
// WSR-B2, 2026-12-01): where the run stops, as `run_app_target` and makeblastdb's start read the
// words.
#[test]
fn a_tool_s_prints_are_where_its_run_stops() {
    use crate::web_adapter::tool_prints;
    // The version words are read before the arguments, wherever they stand.
    assert_eq!(
        tool_prints("windowmasker", &["-out", "-version"]),
        Some("version")
    );
    assert_eq!(
        tool_prints("windowmasker", &["-help", "-version"]),
        Some("version")
    );
    assert_eq!(
        tool_prints("convert2blastmask", &["-version-full-json"]),
        Some("version")
    );
    // The reader reads the words before a help word as the run reads them: `-out -help` names
    // the file `-help`.
    assert_eq!(tool_prints("windowmasker", &["-out", "-help"]), None);
    assert_eq!(
        tool_prints("windowmasker", &["-in", "x", "-help"]),
        Some("help")
    );
    assert_eq!(tool_prints("windowmasker", &["-xmlhelp"]), Some("help"));
    assert_eq!(tool_prints("dustmasker", &["-h"]), Some("help"));
    assert_eq!(
        tool_prints("dustmasker", &["-dryrun", "-help"]),
        Some("help")
    );
    assert_eq!(tool_prints("segmasker", &["-help-full"]), Some("help"));
    assert_eq!(
        tool_prints("blast_formatter", &["-archive", "x", "-help"]),
        Some("help")
    );
    assert_eq!(
        tool_prints("makeblastdb", &["-dbtype", "nucl", "-help"]),
        Some("help")
    );
    // Words that run, or that the reader refuses; no words at all print nothing either (LOSAT Web
    // asks the tool's name alone for a form without Additional options).
    assert_eq!(tool_prints("windowmasker", &[]), None);
    assert_eq!(tool_prints("makeblastdb", &[]), None);
    assert_eq!(
        tool_prints("makeblastdb", &["-in", "x.fa", "-dbtype", "nucl"]),
        None
    );
    assert_eq!(
        tool_prints("segmasker", &["-no_such_option", "-help"]),
        None
    );
    // A search is no tool of the start's model (`run::prints` answers it).
    assert_eq!(tool_prints("blastn", &["-help"]), None);
}

// Each program of the command line's entry (`cli::ENTRY_NAMES`) but NCBI's
// `cleanup-blastdb-volumes.py` is on one reader, `cli::reader` or this one (`tool`), so
// `ncbi_environment::dry_run_reads_inputs` reads the `Tool::dry_run` of every program on this
// reader: the programs whose `-dryrun` reads inputs are makeprofiledb and rpsbproc.
#[test]
fn every_program_is_on_one_reader() {
    for program in crate::cli::ENTRY_NAMES {
        let on = [
            crate::cli::reader::tool(program).is_some(),
            tool(program).is_some(),
        ];
        let readers = on.iter().filter(|&&on| on).count();
        let expected = usize::from(program != "cleanup-blastdb-volumes.py");
        assert_eq!(readers, expected, "{program}");
    }
    for tool in TOOLS {
        assert!(
            crate::cli::ENTRY_NAMES.contains(&tool.program),
            "{}",
            tool.program
        );
    }
    let reading: Vec<&str> = crate::cli::ENTRY_NAMES
        .into_iter()
        .filter(|program| crate::blastinput::ncbi_environment::dry_run_reads_inputs(program))
        .collect();
    assert_eq!(reading, ["makeprofiledb", "rpsbproc"]);
}
