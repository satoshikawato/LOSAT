//! The NCBI application start of a run (line RG item E1w-3a): `-logfile`, `-conffile` and
//! `-dryrun` as the command line takes them (`LOSAT/tests/ncbi_toolkit_file_options.rs`, whose
//! command line arms match NCBI BLAST+ 2.17.0: probes `log_warn`, `conf_ok`, `conf_bad`,
//! `conf_missing` of line RG `E/SURVEY_E1.md`).

use super::psiblast_xml2_tests::{database_run, losat_dir, read};
use super::*;
use crate::emit::{PLACE_NOWHERE, STREAM_ARCHIVE, STREAM_DISCARD, STREAM_MESSAGES};
use std::collections::BTreeMap;

/// The inputs of each program (`LOSAT/tests/fasta/outfmt11`, as the command line's tests).
const SEARCHES: [(&str, &str, &str); 5] = [
    ("blastp", "arch_bp_q.faa", "arch_bp_s.faa"),
    ("blastx", "arch_bx_q.fna", "arch_bx_s.faa"),
    ("tblastn", "arch_tbn_q.faa", "arch_tbn_s.fna"),
    ("tblastx", "arch_tbx_q.fna", "arch_tbx_s.fna"),
    ("blastn", "arch_tbx_q.fna", "arch_tbx_s.fna"),
];

/// NCBI's report of a registry file with the line `[x`, which ends the program (exit status 2).
const SECTION_REPORT: &str = "Error: (CRegistryException::eSection) Invalid registry section (']' is missing): `[x' (m_Pos = 1)\nError: (106.15) Application's initialization failed (CRegistryException::eSection) Invalid registry section (']' is missing): `[x' (m_Pos = 1)\n";

/// Two of [`SECTION_REPORT`] (NCBI's text), in LOSAT's words (`losat::web_adapter::losat_text`, AGENTS.md rule 8),
/// without the last line feed.
fn section_reports() -> String {
    losat::web_adapter::losat_text(&SECTION_REPORT.repeat(2))
        .trim_end()
        .to_string()
}

fn input(name: &str) -> Vec<u8> {
    let root = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../LOSAT/tests/fasta/outfmt11"
    );
    std::fs::read(format!("{root}/{name}")).unwrap()
}

/// The result of `run` of `words` on the inputs of `program` (`SEARCHES`), and the bytes of each
/// stream that it emitted, joined.
fn run_of(words: &[&str]) -> (Result<(), String>, BTreeMap<u32, Vec<u8>>) {
    let (_, query, subject) = SEARCHES
        .iter()
        .find(|(program, _, _)| *program == words[0])
        .unwrap();
    run_on(words, &input(query), &input(subject))
}

/// `run_of` on the FASTA records `query` and `subject`.
fn run_on(
    words: &[&str],
    query: &[u8],
    subject: &[u8],
) -> (Result<(), String>, BTreeMap<u32, Vec<u8>>) {
    let program = Program::parse(words[0]).unwrap();
    let (query, _) = crate::store::register(words[0], 0, true, false, query).unwrap();
    let (subject, _) = crate::store::register(words[0], 1, true, false, subject).unwrap();
    crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
    let result = crate::store::with_inputs(
        program,
        query,
        subject,
        words,
        Some(true),
        |queries, end, subjects, ids| run_with_ids(words, queries, end, subjects, ids),
    );
    crate::store::release(query).unwrap();
    crate::store::release(subject).unwrap();
    let mut streams = BTreeMap::new();
    crate::emit::EMITTED.with(|emitted| {
        for (stream, bytes) in emitted.borrow().iter() {
            streams
                .entry(*stream)
                .or_insert_with(Vec::new)
                .extend_from_slice(bytes);
        }
    });
    super::subject_scores_tests::assert_the_scores_follow_the_records(&streams);
    (result.unwrap(), streams)
}

/// The result of `run` of a `-db` search `words` on the program's query fixture (`SEARCHES`, PSIBLAST
/// on BLASTP's, subject handle 0), and the bytes emitted on each stream.
fn run_db_of(words: &[&str]) -> (Result<(), String>, BTreeMap<u32, Vec<u8>>) {
    let of = match words[0] {
        "psiblast" => "blastp",
        program => program,
    };
    let (_, query, _) = SEARCHES
        .iter()
        .find(|(program, _, _)| *program == of)
        .unwrap();
    let program = Program::parse(words[0]).unwrap();
    let (query, _) = crate::store::register(words[0], 0, true, false, &input(query)).unwrap();
    crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
    let result = crate::store::with_inputs(
        program,
        query,
        0,
        words,
        Some(true),
        |queries, end, subjects, ids| run_with_ids(words, queries, end, subjects, ids),
    );
    crate::store::release(query).unwrap();
    let mut streams = BTreeMap::new();
    crate::emit::EMITTED.with(|emitted| {
        for (stream, bytes) in emitted.borrow().iter() {
            streams
                .entry(*stream)
                .or_insert_with(Vec::new)
                .extend_from_slice(bytes);
        }
    });
    super::subject_scores_tests::assert_the_scores_follow_the_records(&streams);
    (result.unwrap(), streams)
}

/// The argv of `program` on its inputs (`SEARCHES`), then `words`.
fn argv<'a>(program: &'a str, words: &[&'a str]) -> Vec<&'a str> {
    let (_, query, subject) = SEARCHES
        .iter()
        .find(|(name, _, _)| *name == program)
        .unwrap();
    let mut argv = vec![program, "-query", query, "-subject", subject];
    argv.extend_from_slice(words);
    argv
}

/// The text of `stream` (empty when it was not emitted).
fn stream_text(streams: &BTreeMap<u32, Vec<u8>>, stream: u32) -> String {
    String::from_utf8(streams.get(&stream).cloned().unwrap_or_default()).unwrap()
}

/// Bytes as text, so that a failed comparison prints readable text.
fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

/// The files of the run (`STREAM_RUN_FILES`), by name, or `None` when the run gave none.
fn run_files(streams: &BTreeMap<u32, Vec<u8>>) -> Option<Vec<(String, String)>> {
    streams.get(&STREAM_RUN_FILES).map(|archive| {
        crate::zip::read(archive)
            .into_iter()
            .map(|(name, bytes)| {
                (
                    String::from_utf8(name).unwrap(),
                    String::from_utf8(bytes).unwrap(),
                )
            })
            .collect()
    })
}

/// The place of the run's messages that its signal of stream 10 gives (`emit::messages`), or `None`
/// where the run sent none (a start that ended the run). One signal per run (line WQA's sweep, D7,
/// 2026-11-20).
fn messages_place(streams: &BTreeMap<u32, Vec<u8>>) -> Option<u32> {
    streams.get(&STREAM_MESSAGES).map(|bytes| {
        assert_eq!(bytes.len(), 4, "one signal of stream 10");
        u32::from_le_bytes(bytes[..].try_into().unwrap())
    })
}

/// Where `text` is in the run's `streams`: on stream 3, in the file of `-logfile` (stream 8), or
/// nowhere (`PLACE_NOWHERE`); never in both.
fn place_of(streams: &BTreeMap<u32, Vec<u8>>, text: &str) -> u32 {
    let holds = |bytes: &[u8]| {
        bytes
            .windows(text.len())
            .any(|piece| piece == text.as_bytes())
    };
    // Stream 3 as bytes: it may hold the bytes of a title that are not UTF-8 (NCBI's post of the
    // archive's `Bad char`).
    let on_3 = streams
        .get(&STREAM_DIAGNOSTICS)
        .is_some_and(|bytes| holds(bytes));
    let in_file =
        run_files(streams).is_some_and(|files| files.iter().any(|(_, bytes)| bytes.contains(text)));
    match (on_3, in_file) {
        (true, false) => STREAM_DIAGNOSTICS,
        (false, true) => STREAM_RUN_FILES,
        (false, false) => PLACE_NOWHERE,
        (true, true) => panic!("{text:?} is on stream 3 and in the file of -logfile"),
    }
}

/// The signals of stream 9: each failed stream and the place of its error (`emit::discard`).
fn signals(streams: &BTreeMap<u32, Vec<u8>>) -> Vec<(u32, u32)> {
    let bytes = streams
        .get(&crate::emit::STREAM_DISCARD)
        .cloned()
        .unwrap_or_default();
    assert_eq!(bytes.len() % 8, 0);
    bytes
        .chunks(8)
        .map(|signal| {
            (
                u32::from_le_bytes(signal[..4].try_into().unwrap()),
                u32::from_le_bytes(signal[4..].try_into().unwrap()),
            )
        })
        .collect()
}

/// Registers the registry file `name` (kind 2) with `bytes`, for one test: names are unique per
/// test, since the registrations are the process's and the tests run at once.
pub(super) struct Registered(u32);

impl Registered {
    pub(super) fn new(name: &str, bytes: &[u8]) -> Self {
        let file = crate::files::begin(crate::files::KIND_REGISTRY, name, bytes.len()).unwrap();
        crate::files::chunk(file, bytes).unwrap();
        let response = crate::files::end(file).unwrap();
        assert!(response.contains("\"kind\":\"registry\""), "{response}");
        Registered(file)
    }
}

impl Drop for Registered {
    fn drop(&mut self) {
        let _ = crate::files::release(self.0);
    }
}

// NCBI BLAST+ 2.17.0 (probes `log_warn`, `log_empty`): the warning of `-max_target_seqs 1` goes to
// the `-logfile` file in TBLASTX and to the standard error in the other programs; the file is made
// in every program and the outputs are the same as without it. In LOSAT Web the file comes in the
// archive of the run's files (stream 8), `""` and `/dev/null` make none, `-` is the standard error
// (stream 3). A name with a directory is a file of the run under its whole name, as the command line
// makes it where the directory exists; so is `/dev/stdout`, whose bytes the command line writes into
// its standard output, and so are `logs/` and ` run.log`, which NCBI reads as `logs` and `run.log`.
// The names of the standard error, of a directory and of what the system does not open (a file
// descriptor that the run has not opened, `/proc/self/status`, a terminal's `/dev/pts/0` in a run
// without one, a name in a device) send the messages to stream 3, as NCBI sends a log it cannot open
// to `cerr`; another spelling of `/dev/null` and `/dev/stdin` (the null device in a run without a
// standard input) send them nowhere, as a file in a file system that reports no free space does
// (`/dev/fd/2`, `/proc/self/fd/2`, `/proc/self/comm`: NCBI writes nothing to a log file with less
// than 20 KiB free). NCBI BLAST+ 2.17.0 and LOSAT's command line: `fix-logfile-dir/native` and
// `fix-logfile-dir/r2` of line WQA, D11, 2026-11-20; a name with a directory was refused before,
// and round 2 read the last ones as NCBI does. Round 3 (`fix-logfile-dir/r3`): `//run.log` has no
// directory (stream 3), a user's command line makes no file in a directory of root's (`/run.log`,
// `/etc/run.log`, `/var/log/run.log`, `/dev/run.log`) and opens none of its devices
// (`/dev/kmsg`), but a new terminal's master (`/dev/ptmx`), whose messages are lost. Round 4
// (`fix-logfile-dir/r4`): a user makes files only in the working directory, a home and the
// directories where every user does (`/var/lock` is `/run/lock`), every other directory is root's
// (`/data/run.log`), and the system refuses a component of more than 255 bytes.
/// A name of 256 bytes, one more than a component may have.
const LONG_NAME: &str = concat!(
    "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
    "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
    "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
    "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa"
);
const _: () = assert!(LONG_NAME.len() == 256);

#[test]
fn the_logfile_is_a_file_of_the_run() {
    for (program, _, _) in SEARCHES {
        let to_log = program == "tblastx";
        let warning = format!("Warning: [{program}] Examining 5 or more matches is recommended\n");
        let plain_words = argv(program, &["-outfmt", "6", "-max_target_seqs", "1"]);
        let (result, plain) = run_of(&plain_words);
        result.unwrap();
        assert_eq!(
            stream_text(&plain, STREAM_DIAGNOSTICS),
            warning,
            "{program}"
        );
        assert_eq!(run_files(&plain), None, "{program}");
        // The host is told where the run's messages go: stream 3 without -logfile, the file of
        // -logfile (stream 8) in TBLASTX with one (line WQA's sweep, D7, 2026-11-20).
        assert_eq!(
            messages_place(&plain),
            Some(STREAM_DIAGNOSTICS),
            "{program}"
        );
        let mut words = plain_words.clone();
        words.extend(["-logfile", "run.log"]);
        validate(&words).unwrap();
        let (result, logged) = run_of(&words);
        result.unwrap();
        for stream in [0, 6, 7, 1] {
            assert_eq!(
                logged.get(&stream),
                plain.get(&stream),
                "{program} {stream}"
            );
        }
        let (stderr, file) = match to_log {
            true => (String::new(), warning.clone()),
            false => (warning.clone(), String::new()),
        };
        assert_eq!(
            (stream_text(&logged, STREAM_DIAGNOSTICS), run_files(&logged)),
            (
                stderr.clone(),
                Some(vec![("run.log".to_string(), file.clone())])
            ),
            "{program}"
        );
        let place = match to_log {
            true => STREAM_RUN_FILES,
            false => STREAM_DIAGNOSTICS,
        };
        assert_eq!(messages_place(&logged), Some(place), "{program}");
        // `-logfile=NAME` is the same word.
        let mut joined = plain_words.clone();
        joined.push("-logfile=run.log");
        assert_eq!(run_of(&joined).1, logged, "{program}");
        for (name, expected_name) in [
            ("./run.log", "run.log"),
            ("/tmp/run.log", "/tmp/run.log"),
            ("/dev/stdout", "/dev/stdout"),
            ("logs/", "logs"),
            ("run.log/", "run.log"),
            ("/tmp/abs/run.log/", "/tmp/abs/run.log"),
            (" run.log", "run.log"),
            ("run.log ", "run.log"),
            ("/var/lock/run.log", "/var/lock/run.log"),
            ("/var/crash/run.log", "/var/crash/run.log"),
            ("/home/me/run.log", "/home/me/run.log"),
            ("/etc/default/../../tmp/run.log", "/tmp/run.log"),
            ("/run/user/1000/run.log", "/run/user/1000/run.log"),
            ("/proc/self/cwd/run.log", "run.log"),
        ] {
            let mut words = plain_words.clone();
            words.extend(["-logfile", name]);
            validate(&words).unwrap();
            let (result, streams) = run_of(&words);
            result.unwrap();
            for stream in [0, 6, 7, 1] {
                assert_eq!(
                    streams.get(&stream),
                    plain.get(&stream),
                    "{program} {name} {stream}"
                );
            }
            assert_eq!(
                (
                    stream_text(&streams, STREAM_DIAGNOSTICS),
                    run_files(&streams)
                ),
                (
                    stderr.clone(),
                    Some(vec![(expected_name.to_string(), file.clone())])
                ),
                "{program} {name}"
            );
            assert_eq!(messages_place(&streams), Some(place), "{program} {name}");
        }
        // A relative name whose folder is absent in the run's directory (or is a directory of it)
        // stays on stream 3 with no file (line WQA D19, cases 0 and 1).
        for (value, quiet) in [
            ("logs/run.log", false),
            ("a/b/run.log", false),
            ("a/b/", false),
            ("a/../run.log", false),
            ("src", false),
            ("src/", false),
            ("", to_log),
            ("/dev/null", to_log),
            ("//dev/null", to_log),
            ("/dev/fd/2", to_log),
            ("/dev/fd/1", to_log),
            ("/proc/self/fd/2", to_log),
            ("/proc/thread-self/fd/2", to_log),
            ("/dev/fd/../stderr", to_log),
            ("/dev/stdin", to_log),
            ("/proc/self/comm", to_log),
            ("-", false),
            ("/dev/stderr", false),
            ("//dev/stderr", false),
            (".", false),
            ("..", false),
            ("logs/.", false),
            ("/tmp/", false),
            ("  ", false),
            ("/dev/fd/3", false),
            ("/proc/self/status", false),
            ("/dev/pts/0", false),
            ("/dev/null/x", false),
            ("/dev/ptmx", to_log),
            ("//run.log", false),
            ("/run.log", false),
            ("/etc/run.log", false),
            ("/var/log/run.log", false),
            ("/dev/run.log", false),
            ("/dev/kmsg", false),
            ("/data/run.log", false),
            ("/proc/thread-self/../../../tmp/run.log", false),
            ("/bin/../tmp/run.log", false),
            ("/etc/default/../tmp/run.log", false),
            ("/root/../tmp/run.log", false),
            (LONG_NAME, false),
        ] {
            let mut words = plain_words.clone();
            words.extend(["-logfile", value]);
            let (result, streams) = run_of(&words);
            result.unwrap();
            let expected = if quiet { "" } else { warning.as_str() };
            assert_eq!(
                (
                    stream_text(&streams, STREAM_DIAGNOSTICS),
                    run_files(&streams)
                ),
                (expected.to_string(), None),
                "{program} {value:?}"
            );
            let place = if quiet {
                PLACE_NOWHERE
            } else {
                STREAM_DIAGNOSTICS
            };
            assert_eq!(messages_place(&streams), Some(place), "{program} {value:?}");
            assert_eq!(streams.get(&6), plain.get(&6), "{program} {value:?}");
        }
        // `/dev/full`, `/dev/fuse` and `/dev/net/tun`: the command line's file of each fails its
        // writes (`run_files::LogName::Failing`). TBLASTX's warning goes there and fails: the run
        // ends with LOSAT's error of a failed write, once, as the command line's run ends with
        // exit status 6 and the outputs it wrote (RGCUT-1, Owner 2026-12-04 Q-RGCUT=A; line RG-T
        // item W2i); a run that posts nothing there (the other programs, whose warning is on
        // stream 3, and TBLASTX without it) completes as before. No file of the run, and the
        // messages' place is the file of `-logfile`, as the library's on disk.
        for device in ["/dev/full", "/dev/fuse", "/dev/net/tun"] {
            let mut words = plain_words.clone();
            words.extend(["-logfile", device]);
            validate(&words).unwrap();
            let (result, streams) = run_of(&words);
            assert_eq!(run_files(&streams), None, "{program} {device}");
            assert_eq!(streams.get(&6), plain.get(&6), "{program} {device}");
            assert_eq!(messages_place(&streams), Some(place), "{program} {device}");
            if to_log {
                let failure = losat::web_adapter::losat_text("BLAST failed to write output\n");
                assert_eq!(
                    result.unwrap_err().trim_end(),
                    failure.trim_end(),
                    "{program} {device}"
                );
                assert_eq!(
                    stream_text(&streams, STREAM_DIAGNOSTICS),
                    "",
                    "{program} {device}"
                );
                let quiet = argv(program, &["-outfmt", "6", "-logfile", device]);
                let (result, streams) = run_of(&quiet);
                result.unwrap();
                assert_eq!(
                    stream_text(&streams, STREAM_DIAGNOSTICS),
                    "",
                    "{program} {device} no post"
                );
            } else {
                result.unwrap();
                assert_eq!(
                    stream_text(&streams, STREAM_DIAGNOSTICS),
                    warning,
                    "{program} {device}"
                );
            }
        }
        // The command line opens the file of `-logfile` before it prints its help and its
        // version: a name in a folder present in the run's directory (`-query d/q.fa`) makes that
        // file empty, while one in a missing folder makes none (line WQA's D14 and D19).
        for (word, kind) in [("-h", "help"), ("-version", "version")] {
            let mut with_folder = vec![
                program,
                "-query",
                "d/q.fa",
                "-subject",
                "s.fa",
                "-num_threads",
                "1",
                "-logfile",
                "d/run.log",
                word,
            ];
            assert_eq!(prints(&with_folder), Some(kind), "{program} {word}");
            validate(&with_folder).unwrap();
            let (result, streams) = run_of(&with_folder);
            result.unwrap();
            assert!(
                streams.contains_key(&crate::emit::STREAM_PRINTED),
                "{program} {word}"
            );
            assert_eq!(
                run_files(&streams),
                Some(vec![("d/run.log".to_string(), String::new())]),
                "{program} {word}"
            );
            with_folder[2] = "q.fa";
            validate(&with_folder).unwrap();
            let (result, streams) = run_of(&with_folder);
            result.unwrap();
            assert_eq!(run_files(&streams), None, "{program} {word} missing folder");
        }
    }
}

/// NCBI's frozen file `<program>.<extension>` of `LOSAT/tests/fixtures/syntax_logfile` (the
/// standard error, `err`, and the file of `-logfile`, `log`, of NCBI BLAST+ 2.17.0's
/// `<program> <inputs> -logfile log -bogus 1`), in LOSAT's words.
fn frozen_logfile_case(program: &str, extension: &str) -> String {
    let path = format!(
        "{}/../../LOSAT/tests/fixtures/syntax_logfile/{program}.{extension}",
        env!("CARGO_MANIFEST_DIR")
    );
    losat::web_adapter::losat_text(&std::fs::read_to_string(path).unwrap()).into_owned()
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:1086-1112 (cited at
// `ncbi_app::Diag::report_arg_exception`)
// An argument error with `-logfile` (line RG item K4i-2b round 2, R-H1): NCBI writes the usage, its
// line that points to the error logs and the rule to the standard error, and its two posts to the
// file (NCBI's case `<program>.log.unk`). A run's error is that standard error, and the file of
// `-logfile` (stream 8) holds the posts; nothing goes to stream 3. `validate`, whose start keeps no
// file, gives the report as the command line writes it without `-logfile`, its posts included.
#[test]
fn an_argument_error_posts_to_the_runs_logfile() {
    for (program, _, _) in SEARCHES {
        let words = argv(program, &["-logfile", "run.log", "-bogus", "1"]);
        let (result, streams) = run_of(&words);
        assert_eq!(
            result.unwrap_err(),
            frozen_logfile_case(program, "err"),
            "{program}"
        );
        assert_eq!(
            run_files(&streams),
            Some(vec![(
                "run.log".to_string(),
                frozen_logfile_case(program, "log")
            )]),
            "{program}"
        );
        assert_eq!(stream_text(&streams, STREAM_DIAGNOSTICS), "", "{program}");
        let rule = format!("{}\n\n", "=".repeat(72));
        let usage = frozen_logfile_case(program, "err")
            .replace(
                "Error in command-line arguments. See error logs for more details.\n",
                "",
            )
            .replace(&rule, "");
        assert_eq!(
            validate(&words).unwrap_err(),
            format!("{usage}{rule}{}", frozen_logfile_case(program, "log")),
            "{program}: validate"
        );
    }
}

/// Registers the WindowMasker counts fixture `mg1655_u9.obinary` as kind 1 under `name`.
fn register_counts(name: &str) -> u32 {
    let counts_bytes = std::fs::read(format!(
        "{}/../../LOSAT/tests/winmask/counts/mg1655_u9.obinary",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let handle = crate::files::begin(
        crate::files::KIND_WINDOW_MASKER_COUNTS,
        name,
        counts_bytes.len(),
    )
    .unwrap();
    crate::files::chunk(handle, &counts_bytes).unwrap();
    crate::files::end(handle).unwrap();
    handle
}

/// The search's file receiver sees `-query`, `-subject` (unless `-`), registered kind-2 registry
/// files read by the run's start (`.ncbirc`, `-conffile`, `<program>.ini`), and registered kind-1
/// `-window_masker_db` counts files (line WQA D19): their parent folders allow `-logfile`, the
/// folders themselves stay on stream 3, and the files themselves are refused at both `validate`
/// and `run`.
#[test]
fn the_search_receiver_reads_logfile_against_registered_files() {
    let refusal = |program: &str, name: &str| {
        format!(
            "a -logfile file '{name}' that is a file of the run's directory (LOSAT Web reads the \
             run's files and writes none of them) is not supported by LOSAT's {}",
            program.to_ascii_uppercase()
        )
    };
    // `-query in/q.fa` creates folder `in` and file `in/q.fa`; `-subject s.fa` creates `s.fa`.
    let base = [
        "tblastx",
        "-query",
        "in/q.fa",
        "-subject",
        "s.fa",
        "-max_target_seqs",
        "1",
        "-num_threads",
        "1",
    ];
    let warning = "Warning: [tblastx] Examining 5 or more matches is recommended\n";
    let with_log = |name: &'static str| {
        let mut w = base.to_vec();
        w.extend(["-logfile", name]);
        w
    };
    // Case 0 (folder present via `-query in/q.fa`): makes `in/run.log`.
    validate(&with_log("in/run.log")).unwrap();
    let (res, streams) = run_of(&with_log("in/run.log"));
    res.unwrap();
    assert_eq!(stream_text(&streams, STREAM_DIAGNOSTICS), "");
    assert_eq!(
        run_files(&streams),
        Some(vec![("in/run.log".to_string(), warning.to_string())])
    );
    // Case 1 (folder `in` itself): stays on stream 3, no file.
    validate(&with_log("in")).unwrap();
    let (res, streams) = run_of(&with_log("in"));
    res.unwrap();
    assert_eq!(stream_text(&streams, STREAM_DIAGNOSTICS), warning, "in");
    assert_eq!(run_files(&streams), None);
    // Case 2 (`in/q.fa`, `s.fa`, `./s.fa`, `in/../s.fa`): refused at validate and run.
    for existing in ["in/q.fa", "s.fa", "./s.fa", "in/../s.fa"] {
        let words = with_log(existing);
        assert_eq!(validate(&words).unwrap_err(), refusal("tblastx", existing));
        assert_eq!(run_of(&words).0.unwrap_err(), refusal("tblastx", existing));
    }
    // `-query -` is stdin, not a file of the run's folder.
    validate(&[
        "tblastx",
        "-query",
        "-",
        "-subject",
        "s.fa",
        "-logfile",
        "-",
        "-num_threads",
        "1",
    ])
    .unwrap();
    // `-conffile sub/d19_conf.ini` (kind 2): creates folder `sub` and file `sub/d19_conf.ini`.
    let _conf = Registered::new("sub/d19_conf.ini", b"[BLAST]\n");
    let conf_base = [
        "tblastx",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-conffile",
        "sub/d19_conf.ini",
        "-max_target_seqs",
        "1",
        "-num_threads",
        "1",
    ];
    let with_conf_log = |name: &'static str| {
        let mut w = conf_base.to_vec();
        w.extend(["-logfile", name]);
        w
    };
    validate(&with_conf_log("sub/run.log")).unwrap();
    let (res, streams) = run_of(&with_conf_log("sub/run.log"));
    res.unwrap();
    assert_eq!(
        run_files(&streams),
        Some(vec![("sub/run.log".to_string(), warning.to_string())])
    );
    let (res, streams) = run_of(&with_conf_log("sub"));
    res.unwrap();
    assert_eq!(stream_text(&streams, STREAM_DIAGNOSTICS), warning);
    assert_eq!(run_files(&streams), None);
    assert_eq!(
        validate(&with_conf_log("sub/d19_conf.ini")).unwrap_err(),
        refusal("tblastx", "sub/d19_conf.ini")
    );
    // BLASTN `-window_masker_db wm/d19.obinary` (kind 1): creates folder `wm` and file `wm/d19.obinary`.
    let wm_handle = register_counts("wm/d19.obinary");
    let wm_base = [
        "blastn",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-window_masker_db",
        "wm/d19.obinary",
        "-num_threads",
        "1",
    ];
    let with_wm_log = |name: &'static str| {
        let mut w = wm_base.to_vec();
        w.extend(["-logfile", name]);
        w
    };
    validate(&with_wm_log("wm/run.log")).unwrap();
    let (res, streams) = run_of(&with_wm_log("wm/run.log"));
    res.unwrap();
    assert_eq!(
        run_files(&streams),
        Some(vec![("wm/run.log".to_string(), String::new())])
    );
    let (res, streams) = run_of(&with_wm_log("wm"));
    res.unwrap();
    assert_eq!(run_files(&streams), None);
    assert_eq!(
        validate(&with_wm_log("wm/d19.obinary")).unwrap_err(),
        refusal("blastn", "wm/d19.obinary")
    );
    crate::files::release(wm_handle).unwrap();

    // Outside-cwd registered files (line WQA D19 round R1): every registered input whose resolved
    // path `-logfile` opens is refused at both `validate` and `run`.
    let outside_base = |q: &'static str, s: &'static str, log: &'static str| {
        vec![
            "tblastx",
            "-query",
            q,
            "-subject",
            s,
            "-max_target_seqs",
            "1",
            "-num_threads",
            "1",
            "-logfile",
            log,
        ]
    };
    let assert_refused = |label: &str, program: &str, words: &[&str], named: &str| {
        let want = refusal(program, named);
        assert_eq!(validate(words).unwrap_err(), want, "{label}: validate");
        assert_eq!(run_of(words).0.unwrap_err(), want, "{label}: run");
    };
    for (label, words, named) in [
        (
            "abs query",
            outside_base("/tmp/q.fa", "s.fa", "/tmp/q.fa"),
            "/tmp/q.fa",
        ),
        (
            "up query",
            outside_base("../q.fa", "s.fa", "../q.fa"),
            "../q.fa",
        ),
        (
            "up query normalized",
            outside_base("../q.fa", "s.fa", "./../q.fa"),
            "./../q.fa",
        ),
        (
            "proc cwd up query",
            outside_base("/proc/self/cwd/../q.fa", "s.fa", "../q.fa"),
            "../q.fa",
        ),
        (
            "abs subject",
            outside_base("q.fa", "/tmp/s.fa", "/tmp/s.fa"),
            "/tmp/s.fa",
        ),
        (
            "home query",
            outside_base("/home/me/q.fa", "s.fa", "/home/me/q.fa"),
            "/home/me/q.fa",
        ),
        (
            "tmp dotdot query",
            outside_base("/tmp/q.fa", "s.fa", "/tmp/x/../q.fa"),
            "/tmp/x/../q.fa",
        ),
        (
            "data query",
            outside_base("/data/q.fa", "s.fa", "/data/q.fa"),
            "/data/q.fa",
        ),
    ] {
        assert_refused(label, "tblastx", &words, named);
    }
    // Absolute registered `-conffile` (kind 2).
    let _abs_conf = Registered::new("/tmp/d19_r1_abs.ini", b"[BLAST]\n");
    let abs_conf_words = [
        "tblastx",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-max_target_seqs",
        "1",
        "-num_threads",
        "1",
        "-conffile",
        "/tmp/d19_r1_abs.ini",
        "-logfile",
        "/tmp/d19_r1_abs.ini",
    ];
    assert_refused(
        "abs conffile",
        "tblastx",
        &abs_conf_words,
        "/tmp/d19_r1_abs.ini",
    );
    // Absolute registered `-window_masker_db` (kind 1).
    let abs_wm_handle = register_counts("/tmp/d19_r1_abs.obinary");
    let abs_wm_words = [
        "blastn",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-window_masker_db",
        "/tmp/d19_r1_abs.obinary",
        "-num_threads",
        "1",
        "-logfile",
        "/tmp/d19_r1_abs.obinary",
    ];
    assert_refused(
        "abs wmdb",
        "blastn",
        &abs_wm_words,
        "/tmp/d19_r1_abs.obinary",
    );
    crate::files::release(abs_wm_handle).unwrap();
    // Controls that must keep their present result:
    // - `/tmp/run.log` with `-query /tmp/q.fa` and `../run.log` with `-query ../q.fa` make files;
    // - `/data/run.log` with `-query /data/q.fa` stays on stream 3 (`/data` is outside
    //   `user_makes`);
    // - `/proc/self/cwd/../q.fa` with `-query ../q.fa` stays on stream 3 because NCBI's
    //   `CDirEntry::ConvertToOSPath` lexically normalizes it to `/proc/self/q.fa` without
    //   following symlinks, which fails to open in procfs.
    for (q, log, want_file, want_diag) in [
        ("/tmp/q.fa", "/tmp/run.log", Some("/tmp/run.log"), ""),
        ("../q.fa", "../run.log", Some("../run.log"), ""),
        ("/data/q.fa", "/data/run.log", None, warning),
        ("../q.fa", "/proc/self/cwd/../q.fa", None, warning),
    ] {
        let ctrl = outside_base(q, "s.fa", log);
        validate(&ctrl).unwrap();
        let (res, streams) = run_of(&ctrl);
        res.unwrap();
        assert_eq!(
            stream_text(&streams, STREAM_DIAGNOSTICS),
            want_diag,
            "{log}"
        );
        assert_eq!(
            run_files(&streams),
            want_file.map(|name| vec![(name.to_string(), warning.to_string())]),
            "{log}"
        );
    }

    // Round R2 finding 1: an option that takes a value (`-export_search_strategy`) whose value
    // starts with `-` (`-query`, `-subject`) must not hide the real `-query`/`-subject` input.
    let strat_query_log = [
        "tblastx",
        "-export_search_strategy",
        "-query",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-max_target_seqs",
        "1",
        "-num_threads",
        "1",
        "-logfile",
        "q.fa",
    ];
    assert_refused(
        "strategy=-query -logfile q.fa",
        "tblastx",
        &strat_query_log,
        "q.fa",
    );
    let strat_subject_log = [
        "tblastx",
        "-query",
        "q.fa",
        "-export_search_strategy",
        "-subject",
        "-subject",
        "s.fa",
        "-max_target_seqs",
        "1",
        "-num_threads",
        "1",
        "-logfile",
        "s.fa",
    ];
    assert_refused(
        "strategy=-subject -logfile s.fa",
        "tblastx",
        &strat_subject_log,
        "s.fa",
    );
    // Control (no `-logfile`): `-export_search_strategy -query` still runs and writes `-query`.
    let strat_query_ctrl = [
        "tblastx",
        "-export_search_strategy",
        "-query",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-max_target_seqs",
        "1",
        "-num_threads",
        "1",
    ];
    validate(&strat_query_ctrl).unwrap();
    let (res, streams) = run_of(&strat_query_ctrl);
    res.unwrap();
    let strat_files = run_files(&streams).expect("strategy file on stream 8");
    assert_eq!(strat_files.len(), 1);
    assert_eq!(strat_files[0].0, "-query");
    assert!(strat_files[0].1.contains("Blast4-request"));

    // Round R2 finding 2: `-db` list files accepted by LOSAT Web (`-gilist`, `-ipglist`,
    // `-seqidlist`, `-taxidlist` and their negatives) are created and read back by the CLI when
    // named by `-logfile` while missing, so LOSAT Web refuses them at `validate` and `run`,
    // without making missing parent folders present.
    let db_path = format!(
        "{}/../../LOSAT/tests/windowmasker/db/wm",
        env!("CARGO_MANIFEST_DIR")
    );
    for (opt, missing) in [
        ("-seqidlist", "d19-r2-miss-sl.txt"),
        ("-negative_seqidlist", "d19-r2-miss-nsl.txt"),
        ("-taxidlist", "d19-r2-miss-tl.txt"),
        ("-negative_taxidlist", "d19-r2-miss-ntl.txt"),
        ("-gilist", "d19-r2-miss-gl.txt"),
        ("-negative_gilist", "d19-r2-miss-ngl.txt"),
    ] {
        let words = [
            "blastn",
            "-query",
            "q.fa",
            "-db",
            &db_path,
            opt,
            missing,
            "-num_threads",
            "1",
            "-logfile",
            missing,
        ];
        let want = refusal("blastn", missing);
        assert_eq!(validate(&words).unwrap_err(), want, "{opt}: validate");
        assert_eq!(run_db_of(&words).0.unwrap_err(), want, "{opt}: run");
    }
    // `-ipglist` and `-negative_ipglist` are options of the protein searches.
    let protein_db = format!(
        "{}/../../LOSAT/tests/db_search/acbs",
        env!("CARGO_MANIFEST_DIR")
    );
    for (opt, missing) in [
        ("-ipglist", "d19-r2-miss-il.txt"),
        ("-negative_ipglist", "d19-r2-miss-nil.txt"),
    ] {
        let words = [
            "blastp",
            "-query",
            "q.fa",
            "-db",
            &protein_db,
            opt,
            missing,
            "-num_threads",
            "1",
            "-logfile",
            missing,
        ];
        let want = refusal("blastp", missing);
        assert_eq!(validate(&words).unwrap_err(), want, "{opt}: validate");
        assert_eq!(run_db_of(&words).0.unwrap_err(), want, "{opt}: run");
    }
    // Missing parent folder of a missing list file must NOT become present.
    let missing_list_dir = [
        "blastn",
        "-query",
        "q.fa",
        "-db",
        &db_path,
        "-seqidlist",
        "d19-r2-nosub/miss.txt",
        "-num_threads",
        "1",
        "-logfile",
        "d19-r2-nosub/run.log",
    ];
    validate(&missing_list_dir).unwrap();
    let (res, streams) = run_db_of(&missing_list_dir);
    assert!(res.is_err(), "missing seqidlist fails search");
    assert_eq!(run_files(&streams), None, "no log file in missing folder");

    // D19b (item 2): database lookup files (`.nal`/`.nin`, `.pal`/`.pin`, `index.alx`,
    // `-filtering_db`, multi-name `-db`, `taxdb.bti`) are refused at both `validate` and `run`
    // without making missing parent folders present; control `-logfile run.log` returns hits.
    let nucl_db = "../../LOSAT/tests/db_search/arch_tbx_snucl";
    let nucl_nal = format!("{nucl_db}.nal");
    let prot_db = "../../LOSAT/tests/db_search/arch_sprot";
    let prot_pal = format!("{prot_db}.pal");
    let multi_db = format!("{nucl_db} d19b-second-db");
    for (label, program, words, named, is_db) in [
        (
            "nucl db -logfile .nal",
            "blastn",
            vec![
                "blastn",
                "-task",
                "blastn",
                "-query",
                "q.fa",
                "-db",
                nucl_db,
                "-outfmt",
                "6",
                "-num_threads",
                "1",
                "-logfile",
                &nucl_nal,
            ],
            nucl_nal.as_str(),
            true,
        ),
        (
            "prot db -logfile .pal",
            "blastp",
            vec![
                "blastp",
                "-query",
                "q.fa",
                "-db",
                prot_db,
                "-outfmt",
                "6",
                "-num_threads",
                "1",
                "-logfile",
                &prot_pal,
            ],
            prot_pal.as_str(),
            true,
        ),
        (
            "missing prot db -logfile .pin",
            "blastp",
            vec![
                "blastp",
                "-query",
                "q.fa",
                "-db",
                "d19b-miss-prot",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
                "-logfile",
                "d19b-miss-prot.pin",
            ],
            "d19b-miss-prot.pin",
            true,
        ),
        (
            "filtering_db -logfile .nal",
            "blastn",
            vec![
                "blastn",
                "-query",
                "q.fa",
                "-subject",
                "s.fa",
                "-filtering_db",
                nucl_db,
                "-outfmt",
                "6",
                "-num_threads",
                "1",
                "-logfile",
                &nucl_nal,
            ],
            nucl_nal.as_str(),
            false,
        ),
        (
            "multi -db second -logfile .nal",
            "blastn",
            vec![
                "blastn",
                "-query",
                "q.fa",
                "-db",
                &multi_db,
                "-outfmt",
                "6",
                "-num_threads",
                "1",
                "-logfile",
                "d19b-second-db.nal",
            ],
            "d19b-second-db.nal",
            true,
        ),
        (
            "db -logfile index.alx",
            "blastn",
            vec![
                "blastn",
                "-query",
                "q.fa",
                "-db",
                "d19b-miss-nucl",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
                "-logfile",
                "index.alx",
            ],
            "index.alx",
            true,
        ),
        (
            "db -outfmt sscinames -logfile taxdb.bti",
            "blastp",
            vec![
                "blastp",
                "-query",
                "q.fa",
                "-db",
                prot_db,
                "-outfmt",
                "6 qseqid sseqid sscinames",
                "-num_threads",
                "1",
                "-logfile",
                "taxdb.bti",
            ],
            "taxdb.bti",
            true,
        ),
        (
            "db -outfmt 15 -logfile taxdb.bti",
            "blastp",
            vec![
                "blastp",
                "-query",
                "q.fa",
                "-db",
                prot_db,
                "-outfmt",
                "15",
                "-num_threads",
                "1",
                "-logfile",
                "taxdb.bti",
            ],
            "taxdb.bti",
            true,
        ),
        (
            "db -outfmt 16 -logfile taxdb.bti",
            "blastp",
            vec![
                "blastp",
                "-query",
                "q.fa",
                "-db",
                prot_db,
                "-outfmt",
                "16",
                "-num_threads",
                "1",
                "-logfile",
                "taxdb.bti",
            ],
            "taxdb.bti",
            true,
        ),
        // The Web writes outfmt 13 and 14 as the files of `-out results`, which its shown
        // command carries: that command reads the taxonomy name database and is refused, as on the
        // command line (`blastp -outfmt 13 -out results -logfile taxdb.bti`), where one without a
        // file `-out` ends at NCBI's XInclude error first (line WQA D35, WQA DECISIONS 187).
        (
            "db -outfmt 13 -logfile taxdb.bti",
            "blastp",
            vec![
                "blastp",
                "-query",
                "q.fa",
                "-db",
                prot_db,
                "-outfmt",
                "13",
                "-num_threads",
                "1",
                "-logfile",
                "taxdb.bti",
            ],
            "taxdb.bti",
            true,
        ),
        (
            "db -outfmt 14 -logfile taxdb.bti",
            "blastp",
            vec![
                "blastp",
                "-query",
                "q.fa",
                "-db",
                prot_db,
                "-outfmt",
                "14",
                "-num_threads",
                "1",
                "-logfile",
                "taxdb.bti",
            ],
            "taxdb.bti",
            true,
        ),
        (
            "subject -outfmt sscinames -logfile taxdb.bti",
            "blastp",
            vec![
                "blastp",
                "-query",
                "q.fa",
                "-subject",
                "s.fa",
                "-outfmt",
                "6 qseqid sseqid sscinames",
                "-num_threads",
                "1",
                "-logfile",
                "taxdb.bti",
            ],
            "taxdb.bti",
            false,
        ),
    ] {
        let want = refusal(program, named);
        assert_eq!(validate(&words).unwrap_err(), want, "{label}: validate");
        let run_err = if is_db {
            run_db_of(&words).0.unwrap_err()
        } else {
            run_of(&words).0.unwrap_err()
        };
        assert_eq!(run_err, want, "{label}: run");
    }
    // Line WQA D35 (WQA DECISIONS 62): a search that loads the subjects of its database looks for
    // `taxdb.bti` along its search path (the native open trace), so `-logfile taxdb.bti` is refused
    // with its formats, as on the command line; one at 8, 9, 11 or 12 loads none (item E2), and a
    // `-subject` search looks for the file only where its report looks every taxid up (the plural
    // names above, the organism report), so these run with `-logfile taxdb.bti` and give the hits
    // of `-logfile run.log`.
    for fmt in [
        "6",
        "0",
        "5",
        "6 qseqid sseqid staxids",
        "6 qseqid sseqid ssciname",
        "6 qseqid pident",
        "18",
    ] {
        let words = [
            "blastp",
            "-query",
            "q.fa",
            "-db",
            prot_db,
            "-outfmt",
            fmt,
            "-num_threads",
            "1",
            "-logfile",
            "taxdb.bti",
        ];
        let want = refusal("blastp", "taxdb.bti");
        assert_eq!(
            validate(&words).unwrap_err(),
            want,
            "db outfmt {fmt}: validate"
        );
        assert_eq!(
            run_db_of(&words).0.unwrap_err(),
            want,
            "db outfmt {fmt}: run"
        );
    }
    for fmt in ["8", "9", "11", "12"] {
        let words = |log| {
            [
                "blastp",
                "-query",
                "q.fa",
                "-db",
                prot_db,
                "-outfmt",
                fmt,
                "-num_threads",
                "1",
                "-logfile",
                log,
            ]
        };
        let (ctrl, ctrl_streams) = run_db_of(&words("run.log"));
        ctrl.unwrap_or_else(|e| panic!("db outfmt {fmt} control: {e}"));
        let named = words("taxdb.bti");
        validate(&named).unwrap_or_else(|e| panic!("db outfmt {fmt} validate: {e}"));
        let (res, streams) = run_db_of(&named);
        res.unwrap_or_else(|e| panic!("db outfmt {fmt} run: {e}"));
        // The hits, and the output of the argv's own format (bytes: 9 is binary ASN.1).
        for stream in [6, STREAM_CUSTOM] {
            assert!(
                ctrl_streams
                    .get(&stream)
                    .is_some_and(|bytes| !bytes.is_empty()),
                "db outfmt {fmt} control: stream {stream}"
            );
            assert!(
                streams.get(&stream) == ctrl_streams.get(&stream),
                "db outfmt {fmt} with -logfile taxdb.bti returns stream {stream} of -logfile run.log"
            );
        }
    }
    let subject_18 = [
        "blastp",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-outfmt",
        "18",
        "-num_threads",
        "1",
        "-logfile",
        "taxdb.bti",
    ];
    let want = refusal("blastp", "taxdb.bti");
    assert_eq!(
        validate(&subject_18).unwrap_err(),
        want,
        "subject 18: validate"
    );
    assert_eq!(run_of(&subject_18).0.unwrap_err(), want, "subject 18: run");
    let subject_with = |fmt: &'static str, log: &'static str| {
        vec![
            "blastp",
            "-query",
            "q.fa",
            "-subject",
            "s.fa",
            "-outfmt",
            fmt,
            "-num_threads",
            "1",
            "-logfile",
            log,
        ]
    };
    for fmt in [
        "6",
        "0",
        "5",
        "6 qseqid sseqid staxids",
        "6 qseqid sseqid ssciname",
    ] {
        let (ctrl, ctrl_streams) = run_of(&subject_with(fmt, "run.log"));
        ctrl.unwrap();
        let words = subject_with(fmt, "taxdb.bti");
        validate(&words).unwrap_or_else(|e| panic!("subject outfmt {fmt} validate: {e}"));
        let (res, streams) = run_of(&words);
        res.unwrap_or_else(|e| panic!("subject outfmt {fmt} run: {e}"));
        assert_eq!(
            stream_text(&streams, 6),
            stream_text(&ctrl_streams, 6),
            "subject outfmt {fmt} with -logfile taxdb.bti returns the hits of -logfile run.log"
        );
    }
    // Control: `-db` with `-logfile run.log` succeeds and returns hits.
    let db_ctrl = [
        "blastn",
        "-task",
        "blastn",
        "-query",
        "q.fa",
        "-db",
        nucl_db,
        "-outfmt",
        "6",
        "-num_threads",
        "1",
        "-logfile",
        "run.log",
    ];
    validate(&db_ctrl).unwrap();
    let (res, streams) = run_db_of(&db_ctrl);
    res.unwrap();
    assert!(
        !stream_text(&streams, 6).is_empty(),
        "db control returns hits on outfmt 6"
    );
    assert_eq!(
        run_files(&streams),
        Some(vec![("run.log".to_string(), String::new())])
    );
    // Controls that the command line does not read: `-logfile taxdb.btd` without a `taxdb.bti`
    // on the search path (the data file is looked for only beside the index found), and
    // `-logfile taxonomy4blast.sqlite3` of a search that does not widen a taxonomy filter
    // (`-no_taxid_expansion`; line WQA D35: with the widening the run looks for the file along
    // its search path even when there is none, and finds its own log there).
    let sqlite_absent = [
        "blastp",
        "-query",
        "q.fa",
        "-db",
        prot_db,
        "-taxids",
        "9606",
        "-outfmt",
        "6",
        "-num_threads",
        "1",
        "-logfile",
        "taxonomy4blast.sqlite3",
    ];
    let want = refusal("blastp", "taxonomy4blast.sqlite3");
    assert_eq!(
        validate(&sqlite_absent).unwrap_err(),
        want,
        "sqlite absent: validate"
    );
    assert_eq!(
        run_db_of(&sqlite_absent).0.unwrap_err(),
        want,
        "sqlite absent: run"
    );
    // A version 5 database with taxids: a version 4 one refuses `-taxids` itself.
    let taxid_db = format!(
        "{}/../../LOSAT/tests/db_search/taxfilter/tfp",
        env!("CARGO_MANIFEST_DIR")
    );
    for (label, words) in [
        (
            "taxdb.btd without taxdb.bti",
            vec![
                "blastp",
                "-query",
                "q.fa",
                "-db",
                prot_db,
                "-outfmt",
                "6 qseqid sseqid sscinames",
                "-num_threads",
                "1",
                "-logfile",
                "taxdb.btd",
            ],
        ),
        (
            "taxonomy4blast.sqlite3 with -no_taxid_expansion",
            vec![
                "blastp",
                "-query",
                "q.fa",
                "-db",
                taxid_db.as_str(),
                "-taxids",
                "9606",
                "-no_taxid_expansion",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
                "-logfile",
                "taxonomy4blast.sqlite3",
            ],
        ),
    ] {
        validate(&words).unwrap();
        let (res, _) = run_db_of(&words);
        res.unwrap_or_else(|e| panic!("{label}: {e}"));
    }
    // Missing parent folder of a missing `-db` must NOT become present.
    let missing_db_dir = [
        "blastn",
        "-query",
        "q.fa",
        "-db",
        "d19b-nosub/x",
        "-num_threads",
        "1",
        "-logfile",
        "d19b-nosub/run.log",
    ];
    validate(&missing_db_dir).unwrap();
    let (res, streams) = run_db_of(&missing_db_dir);
    assert!(res.is_err(), "missing db fails search");
    assert_eq!(run_files(&streams), None, "no log file in missing folder");

    // Existing alias file (`DBLIST v1`) refuses `-logfile v1.nal`; existing `taxdb.bti` in a
    // registry `BLASTDB` folder refuses its paired `taxdb.btd`; existing `taxonomy4blast.sqlite3`
    // in a registry `BLASTDB` folder refuses `-logfile taxonomy4blast.sqlite3` when `-taxids`
    // expands descendants.
    struct CleanDir(std::path::PathBuf);
    impl Drop for CleanDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
    let tmp_dir = std::env::temp_dir().join(format!("losat-d19b-search-{}", std::process::id()));
    let _clean = CleanDir(tmp_dir.clone());
    if tmp_dir.exists() {
        std::fs::remove_dir_all(&tmp_dir).unwrap();
    }
    std::fs::create_dir_all(&tmp_dir).unwrap();
    std::fs::write(tmp_dir.join("x.nal"), b"TITLE t\nDBLIST v1\n").unwrap();
    std::fs::write(tmp_dir.join("taxdb.bti"), [0u8; 32]).unwrap();
    let sqlite_fixture = format!(
        "{}/../../LOSAT/tests/db_search/taxfilter/taxonomy4blast.sqlite3",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::copy(&sqlite_fixture, tmp_dir.join("taxonomy4blast.sqlite3")).unwrap();
    let alias_db = tmp_dir.join("x");
    let v1_nal = tmp_dir.join("v1.nal");
    let alias_db_str = alias_db.to_str().unwrap();
    let v1_nal_str = v1_nal.to_str().unwrap();
    let alias_words = [
        "blastn",
        "-query",
        "q.fa",
        "-db",
        alias_db_str,
        "-outfmt",
        "6",
        "-num_threads",
        "1",
        "-logfile",
        v1_nal_str,
    ];
    assert_eq!(
        validate(&alias_words).unwrap_err(),
        refusal("blastn", v1_nal_str),
        "alias sub-entry v1.nal: validate"
    );
    let blastdb_ini = format!("[BLAST]\nBLASTDB={}\n", tmp_dir.display());
    let _tax_conf = Registered::new("d19b_tax_conf.ini", blastdb_ini.as_bytes());
    let btd_path = tmp_dir.join("taxdb.btd");
    let btd_str = btd_path.to_str().unwrap();
    let btd_words = [
        "blastp",
        "-conffile",
        "d19b_tax_conf.ini",
        "-query",
        "q.fa",
        "-db",
        prot_db,
        "-outfmt",
        "6 qseqid sseqid sscinames",
        "-num_threads",
        "1",
        "-logfile",
        btd_str,
    ];
    assert_eq!(
        validate(&btd_words).unwrap_err(),
        refusal("blastp", btd_str),
        "paired taxdb.btd when taxdb.bti exists: validate"
    );
    let sqlite_shadow_words = [
        "blastp",
        "-conffile",
        "d19b_tax_conf.ini",
        "-query",
        "q.fa",
        "-db",
        prot_db,
        "-taxids",
        "9605",
        "-outfmt",
        "6",
        "-num_threads",
        "1",
        "-logfile",
        "taxonomy4blast.sqlite3",
    ];
    assert_eq!(
        validate(&sqlite_shadow_words).unwrap_err(),
        refusal("blastp", "taxonomy4blast.sqlite3"),
        "taxonomy4blast.sqlite3 shadowing BLASTDB: validate"
    );
    // One that is not in NCBI's form ends the run with the command line's error.
    let sqlite = tmp_dir.join("taxonomy4blast.sqlite3");
    std::fs::write(&sqlite, b"no database").unwrap();
    let mut other_form = sqlite_shadow_words[..sqlite_shadow_words.len() - 2].to_vec();
    other_form[6] = "../../LOSAT/tests/db_search/taxfilter/tfp";
    assert_eq!(
        run_db_of(&other_form).0.unwrap_err(),
        format!(
            "{}: this file is damaged, or it is not taxonomy4blast.sqlite3 as NCBI distributes it; \
             replace it with the one in https://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz",
            sqlite.display()
        ),
        "taxonomy4blast.sqlite3 in another form: run"
    );
    std::fs::copy(&sqlite_fixture, &sqlite).unwrap();
    // When `taxdb.bti` exists in BLASTDB, every format of a search of a database refuses
    // `-logfile taxdb.bti`, which the run would find first, in place of BLASTDB's file (line WQA
    // D35).
    for fmt in ["18", "6 qseqid sseqid ssciname", "6", "6 qseqid pident"] {
        let shadow_bti = [
            "blastp",
            "-conffile",
            "d19b_tax_conf.ini",
            "-query",
            "q.fa",
            "-db",
            prot_db,
            "-outfmt",
            fmt,
            "-num_threads",
            "1",
            "-logfile",
            "taxdb.bti",
        ];
        assert_eq!(
            validate(&shadow_bti).unwrap_err(),
            refusal("blastp", "taxdb.bti"),
            "shadow taxdb.bti under BLASTDB for outfmt {fmt}: validate"
        );
        assert_eq!(
            run_db_of(&shadow_bti).0.unwrap_err(),
            refusal("blastp", "taxdb.bti"),
            "shadow taxdb.bti under BLASTDB for outfmt {fmt}: run"
        );
    }
    // A `-logfile` named like BLASTDB's own data file is that file: refused; one named like a
    // data file beside no index found is not read (above).
    let blastdb_btd = [
        "blastp",
        "-conffile",
        "d19b_tax_conf.ini",
        "-query",
        "q.fa",
        "-db",
        prot_db,
        "-outfmt",
        "6 qseqid pident",
        "-num_threads",
        "1",
        "-logfile",
        btd_str,
    ];
    assert_eq!(
        validate(&blastdb_btd).unwrap_err(),
        refusal("blastp", btd_str),
        "BLASTDB's taxdb.btd with outfmt 6 qseqid pident: validate"
    );

    // Finding 2 (GXR R1 cases B and C):
    // - Case B: alias in BLASTDB (`B/dbs/a.pal` with `DBLIST v1`, volume `B/dbs/v1.pin`),
    //   `-db a -logfile v1.pin` is refused because `Resolver::expand` checks local copy `./v1.pin`
    //   in cwd whenever `!skip_local`, regardless of whether the DBLIST entry has a directory.
    // - Case C: alias `C/a.pal` with `DBLIST v1`, volume `C/dbs/v1.pin` found via BLASTDB,
    //   `-db C/a -logfile C/dbs/v1.pal` is refused because `Resolver::expand` re-searches `v1`
    //   through `SearchPath::find` (`.pal` before `.pin`).
    std::fs::create_dir_all(tmp_dir.join("B/dbs")).unwrap();
    std::fs::create_dir_all(tmp_dir.join("C/dbs")).unwrap();
    std::fs::write(tmp_dir.join("B/dbs/a.pal"), b"TITLE a\nDBLIST v1\n").unwrap();
    std::fs::write(tmp_dir.join("B/dbs/v1.pin"), b"x").unwrap();
    std::fs::write(tmp_dir.join("C/a.pal"), b"TITLE a\nDBLIST v1\n").unwrap();
    std::fs::write(tmp_dir.join("C/dbs/v1.pin"), b"x").unwrap();
    let ini_b = format!("[BLAST]\nBLASTDB={}\n", tmp_dir.join("B/dbs").display());
    let ini_c = format!("[BLAST]\nBLASTDB={}\n", tmp_dir.join("C/dbs").display());
    let _rb = Registered::new("d19b_case_b.ini", ini_b.as_bytes());
    let _rc = Registered::new("d19b_case_c.ini", ini_c.as_bytes());
    let case_b_words = [
        "blastp",
        "-conffile",
        "d19b_case_b.ini",
        "-query",
        "q.fa",
        "-db",
        "a",
        "-outfmt",
        "6",
        "-num_threads",
        "1",
        "-logfile",
        "v1.pin",
    ];
    assert_eq!(
        validate(&case_b_words).unwrap_err(),
        refusal("blastp", "v1.pin"),
        "case B local copy v1.pin: validate"
    );
    assert_eq!(
        run_db_of(&case_b_words).0.unwrap_err(),
        refusal("blastp", "v1.pin"),
        "case B local copy v1.pin: run"
    );
    let c_db = tmp_dir.join("C/a");
    let c_log = tmp_dir.join("C/dbs/v1.pal");
    let c_db_str = c_db.to_str().unwrap();
    let c_log_str = c_log.to_str().unwrap();
    let case_c_words = [
        "blastp",
        "-conffile",
        "d19b_case_c.ini",
        "-query",
        "q.fa",
        "-db",
        c_db_str,
        "-outfmt",
        "6",
        "-num_threads",
        "1",
        "-logfile",
        c_log_str,
    ];
    assert_eq!(
        validate(&case_c_words).unwrap_err(),
        refusal("blastp", c_log_str),
        "case C search-path re-lookup C/dbs/v1.pal: validate"
    );
    assert_eq!(
        run_db_of(&case_c_words).0.unwrap_err(),
        refusal("blastp", c_log_str),
        "case C search-path re-lookup C/dbs/v1.pal: run"
    );
}

// Line WQA D26 item 2: LOSAT Web refuses the files of a `-db` that the command line refuses (one
// producer, `SeqDb::read_paths`): besides the lookup candidates, a missing component file of a
// volume and the GI-mask files of the alias file's `MASKLIST`.
#[test]
fn the_search_receiver_refuses_the_databases_files_as_the_command_line() {
    struct CleanDir(std::path::PathBuf);
    impl Drop for CleanDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
    let tmp_dir = std::env::temp_dir().join(format!("losat-d26-search-{}", std::process::id()));
    let _clean = CleanDir(tmp_dir.clone());
    if tmp_dir.exists() {
        std::fs::remove_dir_all(&tmp_dir).unwrap();
    }
    std::fs::create_dir_all(&tmp_dir).unwrap();
    let fixture = format!(
        "{}/../../LOSAT/tests/db_search/arch_tbx_snucl",
        env!("CARGO_MANIFEST_DIR")
    );
    for ext in ["nhr", "nin", "nsq"] {
        std::fs::copy(format!("{fixture}.{ext}"), tmp_dir.join(format!("v.{ext}"))).unwrap();
    }
    std::fs::write(
        tmp_dir.join("m.nal"),
        format!(
            "TITLE m\nDBLIST v\nMASKLIST {}\n",
            tmp_dir.join("mk").display()
        ),
    )
    .unwrap();
    let db = tmp_dir.join("m");
    let db = db.to_str().unwrap();
    let words = |log: &str| -> Vec<String> {
        [
            "blastn",
            "-task",
            "blastn",
            "-query",
            "q.fa",
            "-db",
            db,
            "-outfmt",
            "6",
            "-num_threads",
            "1",
            "-logfile",
            log,
        ]
        .map(str::to_string)
        .to_vec()
    };
    // The same words for TBLASTN, without BLASTN's `-task blastn`.
    let for_tblastn = |mut words: Vec<String>| -> Vec<String> {
        words.splice(..3, ["tblastn".to_string()]);
        words
    };
    let want = |path: &str| {
        format!(
            "a -logfile file '{path}' that is a file of the run's directory (LOSAT Web reads the \
             run's files and writes none of them) is not supported by LOSAT's BLASTN"
        )
    };
    // PSIBLAST and DELTABLAST open the id indexes whose two files the volume has, for the lookups of
    // the ids that the database holds (line WQA D26 part 2, with line WQA D41's rule: an id index is
    // opened only where the other file of its pair is there, and for a `-logfile` that names a file
    // of a pair only where the volume's headers hold an id of its kind; a version 4 volume has no
    // LMDB file); the other searches write a hit from its own record. v has none of them, so these
    // names are the run's log.
    let id_indexes = ["v.nsd", "v.nsi", "v.nnd", "v.nni", "v.ntd", "v.nti"];
    for name in id_indexes {
        let path = tmp_dir.join(name);
        let path = path.to_str().unwrap();
        for owned in [words(path), for_tblastn(words(path))] {
            let words: Vec<&str> = owned.iter().map(String::as_str).collect();
            let what = format!("{} {name} without the index", words[0]);
            validate(&words).unwrap_or_else(|error| panic!("{what}: {error}"));
            run_db_of(&words)
                .0
                .unwrap_or_else(|error| panic!("{what}: run: {error}"));
        }
    }
    // With a string and a GI index beside v (both pairs complete), these names stay allowed as
    // the run's log: v's headers hold only `gnl|BL_ORD_ID|n` ids (makeblastdb without
    // -parse_seqids), which NCBI takes as the OID itself and looks up in no id index (NCBI
    // reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:2294-2297,
    // seqdbvol.cpp:2712-2715), so the run opens no file of either pair, and a `-logfile` that
    // names a file of a complete pair is an input only where the volume's headers hold an id of
    // its kind (line WQA D41, DECISIONS 163). The absent trace-id pair (neither .nti nor .ntd
    // exists) is opened by no run (DECISIONS 78).
    let placeholders = ["v.nsi", "v.nsd", "v.nni", "v.nnd"];
    for name in placeholders {
        std::fs::write(tmp_dir.join(name), b"x").unwrap();
    }
    for name in placeholders.into_iter().chain(["v.ntd", "v.nti"]) {
        let path = tmp_dir.join(name);
        let path = path.to_str().unwrap();
        for owned in [words(path), for_tblastn(words(path))] {
            let words: Vec<&str> = owned.iter().map(String::as_str).collect();
            let what = format!("{} {name} beside BL_ORD_ID ids", words[0]);
            validate(&words).unwrap_or_else(|error| panic!("{what}: {error}"));
            run_db_of(&words)
                .0
                .unwrap_or_else(|error| panic!("{what}: run: {error}"));
        }
    }
    for name in placeholders {
        std::fs::remove_file(tmp_dir.join(name)).unwrap();
    }
    // The same pairs beside a volume whose headers hold string ids and GIs (the database n4 of
    // LOSAT/tests/fixtures/logfile_id_isam: makeblastdb -parse_seqids, GIs 1001..) are opened by
    // BLASTN and TBLASTN no more than these. Those of the protein database p4 beside it are opened
    // for the lookups of its ids by PSIBLAST, so their names are refused there as on the command
    // line. The absent trace-id pairs stay allowed.
    let parts = ["hr", "in", "sq", "si", "sd", "ni", "nd"];
    for (db, kind) in [("n4", 'n'), ("p4", 'p')] {
        let held = format!(
            "{}/../../LOSAT/tests/fixtures/logfile_id_isam/db/{db}/db",
            env!("CARGO_MANIFEST_DIR")
        );
        for part in parts {
            let to = tmp_dir.join(format!("g.{kind}{part}"));
            std::fs::copy(format!("{held}.{kind}{part}"), to).unwrap();
        }
    }
    let g = tmp_dir.join("g");
    let g = g.to_str().unwrap();
    let words_g = |log: &str| -> Vec<String> {
        words(log)
            .into_iter()
            .map(|word| if word == db { g.to_string() } else { word })
            .collect()
    };
    let for_psiblast = |mut words: Vec<String>| -> Vec<String> {
        words.splice(..3, ["psiblast".to_string()]);
        words
    };
    for part in ["si", "sd", "ni", "nd", "td", "ti"] {
        let path = tmp_dir.join(format!("g.n{part}"));
        let path = path.to_str().unwrap();
        for owned in [words_g(path), for_tblastn(words_g(path))] {
            let words: Vec<&str> = owned.iter().map(String::as_str).collect();
            validate(&words).unwrap_or_else(|error| panic!("{} g.n{part}: {error}", words[0]));
        }
    }
    for part in ["si", "sd", "ni", "nd"] {
        let path = tmp_dir.join(format!("g.p{part}"));
        let path = path.to_str().unwrap();
        let owned = for_psiblast(words_g(path));
        let words: Vec<&str> = owned.iter().map(String::as_str).collect();
        let want = want(path).replace("LOSAT's BLASTN", "LOSAT's PSIBLAST");
        assert_eq!(validate(&words).unwrap_err(), want, "g.p{part}: validate");
        assert_eq!(run_db_of(&words).0.unwrap_err(), want, "g.p{part}: run");
    }
    for part in ["td", "ti"] {
        let path = tmp_dir.join(format!("g.p{part}"));
        let owned = for_psiblast(words_g(path.to_str().unwrap()));
        let words: Vec<&str> = owned.iter().map(String::as_str).collect();
        validate(&words).unwrap_or_else(|error| panic!("g.p{part} without the pair: {error}"));
    }
    for part in parts {
        for kind in ['n', 'p'] {
            std::fs::remove_file(tmp_dir.join(format!("g.{kind}{part}"))).unwrap();
        }
    }
    let plain_validate = |path: &str, name: &str| {
        let owned = words(path);
        let argv: Vec<&str> = owned.iter().map(String::as_str).collect();
        validate(&argv).unwrap_or_else(|error| panic!("{name}: {error}"));
        owned
    };
    // The GI index and the GI-mask files are opened with a mask option only.
    for name in ["v.nog", "mk.gni", "mk.gno"] {
        let path = tmp_dir.join(name);
        let path = path.to_str().unwrap();
        let mut owned = words(path);
        owned.extend(["-db_soft_mask".to_string(), "0".to_string()]);
        let masked: Vec<&str> = owned.iter().map(String::as_str).collect();
        assert_eq!(
            validate(&masked).unwrap_err(),
            want(path),
            "{name}: validate"
        );
        assert_eq!(run_db_of(&masked).0.unwrap_err(), want(path), "{name}: run");
        let owned = plain_validate(path, &format!("{name} without a mask option"));
        let plain: Vec<&str> = owned.iter().map(String::as_str).collect();
        run_db_of(&plain)
            .0
            .unwrap_or_else(|error| panic!("{name} without a mask option: {error}"));
    }
    // Files not opened by this run: LMDB on a version 4 volume, header-hash, IPG index without
    // `-ipglist`, seqid LMDB without `-seqidlist`, and metadata.
    for name in ["v.ndb", "v.nhd", "v.npd", "v.nos", "v.njs"] {
        let path = tmp_dir.join(name);
        plain_validate(path.to_str().unwrap(), name);
    }
    // Control: a name that the run does not read is the run's log, with the search's hits.
    let owned = words("run.log");
    let control: Vec<&str> = owned.iter().map(String::as_str).collect();
    validate(&control).unwrap();
    let (res, streams) = run_db_of(&control);
    res.unwrap();
    assert!(!stream_text(&streams, 6).is_empty(), "control returns hits");
}

/// `registered_run_files` uses one reader regardless of whether the argv parses (line WQA D19
/// round R1): the same argv with and without an unknown option and with `-h` yields the same
/// registered names for blastn (with `-window_masker_taxid`), tblastx, and psiblast.
#[test]
fn registered_run_files_uses_one_reader_regardless_of_parse() {
    let taxid_path = format!("{}/9606/wmasker.obinary", crate::files::WINDOW_MASKER_PATH);
    let handle = register_counts(&taxid_path);
    let registry = crate::files::registry_files();

    let blastn_base = [
        "blastn",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-window_masker_taxid",
        "9606",
    ];
    let blastn_bad = [
        "blastn",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-window_masker_taxid",
        "9606",
        "-no_such_option",
    ];
    let blastn_help = [
        "blastn",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-window_masker_taxid",
        "9606",
        "-h",
    ];
    let want_blastn = vec![
        b"q.fa".to_vec(),
        b"s.fa".to_vec(),
        taxid_path.as_bytes().to_vec(),
    ];
    assert_eq!(registered_run_files(&blastn_base, &registry), want_blastn);
    assert_eq!(registered_run_files(&blastn_bad, &registry), want_blastn);
    assert_eq!(registered_run_files(&blastn_help, &registry), want_blastn);

    let tblastx_base = ["tblastx", "-query", "q.fa", "-subject", "s.fa"];
    let tblastx_bad = [
        "tblastx",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-no_such_option",
    ];
    let tblastx_help = ["tblastx", "-query", "q.fa", "-subject", "s.fa", "-h"];
    let want_tblastx = vec![b"q.fa".to_vec(), b"s.fa".to_vec()];
    assert_eq!(registered_run_files(&tblastx_base, &registry), want_tblastx);
    assert_eq!(registered_run_files(&tblastx_bad, &registry), want_tblastx);
    assert_eq!(registered_run_files(&tblastx_help, &registry), want_tblastx);

    // Round R2 finding 1: value of `-export_search_strategy` named `-query` is skipped as its
    // value, yielding `q.fa` and `s.fa` with and without an unknown option and with `-h`.
    let strat_base = [
        "tblastx",
        "-export_search_strategy",
        "-query",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
    ];
    let strat_bad = [
        "tblastx",
        "-export_search_strategy",
        "-query",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-no_such_option",
    ];
    let strat_help = [
        "tblastx",
        "-export_search_strategy",
        "-query",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-h",
    ];
    assert_eq!(registered_run_files(&strat_base, &registry), want_tblastx);
    assert_eq!(registered_run_files(&strat_bad, &registry), want_tblastx);
    assert_eq!(registered_run_files(&strat_help, &registry), want_tblastx);

    let psiblast_base = ["psiblast", "-query", "q.fa", "-subject", "s.fa"];
    let psiblast_bad = [
        "psiblast",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-no_such_option",
    ];
    let psiblast_help = ["psiblast", "-query", "q.fa", "-subject", "s.fa", "-h"];
    let want_psiblast: Vec<Vec<u8>> = vec![b"q.fa".to_vec(), b"s.fa".to_vec()];
    assert_eq!(
        registered_run_files(&psiblast_base, &registry),
        want_psiblast
    );
    assert_eq!(
        registered_run_files(&psiblast_bad, &registry),
        want_psiblast
    );
    assert_eq!(
        registered_run_files(&psiblast_help, &registry),
        want_psiblast
    );
    let rps_base = ["rpsblast", "-query", "q.fa", "-db", "cdd"];
    assert_eq!(
        registered_run_files(&rps_base, &registry),
        Vec::<Vec<u8>>::new()
    );

    crate::files::release(handle).unwrap();
}

/// `-logfile out/x.asn -export_search_strategy out/x.asn` without folder `out` (line WQA D19 round
/// R1, line RG item F1w-r2): the command line opens neither, so `-logfile` stays on stderr
/// (`Unopened`) and `-export_search_strategy out/x.asn` is NCBI's error, at once, with no file; with
/// folder `out` present, `-logfile` opens `out/x.asn` and the strategy file is that file too (line
/// WQA D37): one file of the run, the strategy file, which writes over the warning that the log
/// took before the strategy's first write, as on the command line (NCBI 2.17.0 tblastx
/// `-max_target_seqs 1 -logfile L -export_search_strategy L`: `L` is the strategy file).
#[test]
fn strategy_target_sees_runs_files_for_logfile() {
    let words = [
        "tblastx",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-max_target_seqs",
        "1",
        "-num_threads",
        "1",
        "-logfile",
        "out/x.asn",
        "-export_search_strategy",
        "out/x.asn",
    ];
    let message = validate(&words).unwrap_err();
    assert_eq!(
        message,
        "Command line argument error: Argument \"export_search_strategy\". File is not \
         accessible:  `out/x.asn'\n"
    );
    let (res, streams) = run_of(&words);
    assert_eq!(res.unwrap_err(), message);
    assert!(run_files(&streams).is_none_or(|files| files.is_empty()));

    // With folder `out` present via a registered `-conffile out/d19_r1_strat.ini`, `-logfile
    // out/x.asn` opens a file, which `-export_search_strategy out/x.asn` empties and writes.
    let _conf = Registered::new("out/d19_r1_strat.ini", b"[BLAST]\n");
    let with_folder = [
        "tblastx",
        "-query",
        "q.fa",
        "-subject",
        "s.fa",
        "-max_target_seqs",
        "1",
        "-num_threads",
        "1",
        "-conffile",
        "out/d19_r1_strat.ini",
        "-logfile",
        "out/x.asn",
        "-export_search_strategy",
        "out/x.asn",
    ];
    validate(&with_folder).unwrap();
    let (res, shared) = run_of(&with_folder);
    res.unwrap();
    // The registered `-conffile` is a file of the run, which the command line's strategy file
    // empties after the start read it: LOSAT Web's refusal, as of `-logfile` (line RG item
    // F1w-r2); a new name in its folder is the strategy file.
    let mut conf_strategy = with_folder;
    conf_strategy[14] = "out/d19_r1_strat.ini";
    validate(&conf_strategy).unwrap();
    let (res, streams) = run_of(&conf_strategy);
    assert_eq!(
        res.unwrap_err(),
        "-export_search_strategy out/d19_r1_strat.ini (a file of the run's directory: LOSAT Web \
         reads the run's files and writes none of them) is not supported in the browser; give a \
         file name of the run's own"
    );
    assert!(run_files(&streams)
        .is_none_or(|files| files.iter().all(|(name, _)| name != "out/d19_r1_strat.ini")));
    let mut beside = with_folder;
    beside[12] = "run.log";
    validate(&beside).unwrap();
    let (res, streams) = run_of(&beside);
    res.unwrap();
    let beside = run_files(&streams).unwrap();
    let names: Vec<&str> = beside.iter().map(|(name, _)| name.as_str()).collect();
    assert_eq!(names, ["out/x.asn", "run.log"]);
    assert!(beside[0].1.starts_with("Blast4-request ::= {"));
    assert!(!beside[1].1.is_empty(), "the warning in the log");
    assert_eq!(run_files(&shared).unwrap(), beside[..1].to_vec());
}

/// NCBI's error for an argv without `-subject` and `-db`, which the command line raises after
/// `-outfmt`'s number and before its other checks (the ranges, the options, the formats that the
/// program does not write); a dry run ends before it. `blastp -query -h` is such an argv: `-h` is
/// the query's name (line WQA's D14, 2026-11-21).
#[test]
fn an_argv_without_subjects_fails_as_on_the_command_line() {
    let error = losat::web_adapter::losat_text(
        "BLAST query/options error: Either a BLAST database or subject sequence(s) must be specified\nPlease refer to the LOSAT user manual.\n",
    );
    for (program, query, _) in SEARCHES {
        for words in [
            vec![program, "-query", "-h"],
            vec![program, "-query", query, "-evalue", "0"],
            vec![program, "-query", query, "-subject_loc", "x"],
            vec![program, "-query", query, "-outfmt", "17"],
        ] {
            assert_eq!(prints(&words), None, "{words:?}");
            assert_eq!(validate(&words).unwrap_err(), *error, "{words:?}");
            assert_eq!(run_of(&words).0.unwrap_err(), *error, "{words:?}");
        }
        assert_eq!(
            validate(&[program, "-query", query, "-outfmt", "x"]).unwrap_err(),
            losat::web_adapter::losat_text(
                "BLAST query/options error: 'x' is not a valid output format\nPlease refer to the LOSAT user manual.\n"
            )
        );
        validate(&[program, "-query", query, "-dryrun"]).unwrap();
    }
}

// NCBI BLAST+ 2.17.0 (probes `conf_ok`, `conf_eq`, `conf_bad`, `conf_missing`): the file of
// `-conffile` is read in place of `<program>.ini`; a malformed one ends the program (exit status
// 2) with NCBI's report, written to the standard error, and where the diagnostics go; a name that
// is not a file is NCBI's critical post and abort (exit status 255). In LOSAT Web the file is a
// registered registry file (kind 2), found by its name, also after `./`; the error is the text
// that the command line writes without `-logfile`, and the file of `-logfile` has its part.
#[test]
fn the_conffile_is_a_registered_registry_file() {
    let good = Registered::new("e1w3a_good.ini", b"[BLAST]\n");
    let bad = Registered::new("e1w3a_bad.ini", b"[x\n");
    for (program, _, _) in SEARCHES {
        let plain_words = argv(program, &["-outfmt", "6"]);
        let (result, plain) = run_of(&plain_words);
        result.unwrap();
        for conffile in [
            &["-conffile", "e1w3a_good.ini"][..],
            &["-conffile=e1w3a_good.ini"],
            &["-conffile", "./e1w3a_good.ini"],
        ] {
            let mut words = plain_words.clone();
            words.extend_from_slice(conffile);
            validate(&words).unwrap();
            let (result, streams) = run_of(&words);
            result.unwrap();
            assert_eq!(streams, plain, "{program} {conffile:?}");
        }
        let mut words = plain_words.clone();
        words.extend(["-conffile", "e1w3a_bad.ini"]);
        let report = section_reports();
        assert_eq!(validate(&words).unwrap_err(), report, "{program}");
        let (result, streams) = run_of(&words);
        assert_eq!(result.unwrap_err(), report, "{program}");
        assert_eq!(run_files(&streams), None, "{program}");
        // The report is the error: nothing came before it on the standard error (stream 3).
        assert_eq!(stream_text(&streams, STREAM_DIAGNOSTICS), "", "{program}");
        // With `-logfile`: the programs whose application holds its diagnostic handler as a member
        // replay the collected messages to the standard error, the others into the file
        // (`ncbi_environment::replays_to_stderr`).
        words.extend(["-logfile", "run.log"]);
        let (result, streams) = run_of(&words);
        assert_eq!(result.unwrap_err(), report, "{program}");
        assert_eq!(stream_text(&streams, STREAM_DIAGNOSTICS), "", "{program}");
        // NCBI's text in LOSAT's words (`losat::web_adapter::losat_text`, AGENTS.md rule 8).
        let file = losat::web_adapter::losat_text(&match program {
            "tblastx" => SECTION_REPORT.repeat(2),
            _ => SECTION_REPORT.to_string(),
        })
        .into_owned();
        assert_eq!(
            run_files(&streams),
            Some(vec![("run.log".to_string(), file)]),
            "{program}"
        );
        let mut words = plain_words.clone();
        words.extend(["-conffile", "e1w3a_missing.ini"]);
        let critical =
            "Critical: (106.23) Registry file \"e1w3a_missing.ini\" not found, aborting.";
        assert_eq!(validate(&words).unwrap_err(), critical, "{program}");
        assert_eq!(run_of(&words).0.unwrap_err(), critical, "{program}");
    }
    drop((good, bad));
}

// NCBI BLAST+ 2.17.0 (rows `db.of18.{bp.s.d1,tn.s.d1,tx.s.d1,bx.s,bn.s.d1pd}.of18` of
// LOSAT/tests/db_search_manifest, frozen with `BLASTDB=tests/seqdb/taxdb/of18`; NCBI's run of
// `db.of18.bp.s.d1.of18` with that folder as the `[BLAST] BLASTDB` of a `-conffile` registry and
// no `BLASTDB` writes the same bytes, line RG-XT U6 probe of 2026-12-23): the organism report
// (outfmt 18) of a `-subject` search looks each subject's taxid, 0, up in the taxonomy database of
// the search path, and writes the block of taxid 0 (`Zero taxid sp. (zero common) [zeroblast]`)
// where the database names it. The run gives its search the settings of its start for that
// (`give_run_resources`; line RG-XT X7-2h K9: the run gave none, so its report looked no taxid up
// and left the block and its rows out).
#[test]
fn a_subject_search_looks_its_taxids_up_along_the_search_path_of_its_start() {
    let folder = losat_dir().join("tests/seqdb/taxdb/of18");
    let registry = format!("[BLAST]\nBLASTDB={}\n", folder.display());
    let conf = Registered::new("u6_of18_taxdb.ini", registry.as_bytes());
    let of18 = |name: &str| read(&format!("tests/db_search/of18/{name}"));
    for (row, program, query, subject, options) in [
        (
            "db.of18.bp.s.d1.of18",
            "blastp",
            "pq.faa",
            "d1_p.faa",
            &[][..],
        ),
        ("db.of18.tn.s.d1.of18", "tblastn", "pq.faa", "d1_n.fna", &[]),
        ("db.of18.tx.s.d1.of18", "tblastx", "nq.fna", "d1_n.fna", &[]),
        ("db.of18.bx.s.of18", "blastx", "nq.fna", "ps_plain.faa", &[]),
        (
            "db.of18.bn.s.d1pd.of18",
            "blastn",
            "nq.fna",
            "d1pd_n.fna",
            &["-task", "blastn", "-parse_deflines"],
        ),
    ] {
        let mut words = vec![program, "-query", "q", "-subject", "s"];
        words.extend_from_slice(options);
        words.extend(["-conffile", "u6_of18_taxdb.ini", "-outfmt", "18"]);
        validate(&words).unwrap_or_else(|error| panic!("{row}: {error}"));
        let streams = super::tests::registered_streams(&words, &of18(query), &of18(subject));
        let ncbi = read(&format!("tests/fixtures/db_search/{row}.out"));
        assert_eq!(
            text(streams.get(&STREAM_CUSTOM).map_or(&[][..], Vec::as_slice)),
            text(&losat::web_adapter::losat_output_bytes(&ncbi)),
            "{row}"
        );
    }
    drop(conf);
}

// NCBI BLAST+ 2.17.0 (`LOSAT/tests/fixtures/subject_taxdb/<program>.{plur,csv20}.taxdb`, frozen with
// `BLASTDB=tests/seqdb/taxdb/good`; NCBI's runs of the six programs with that folder as the
// `[BLAST] BLASTDB` of a `-conffile` registry and no `BLASTDB` write the same bytes, line RG-XT U6
// probe of 2026-12-23, review round 1): the plural names of the taxonomy database (`x_CheckTaxDB`)
// of a `-subject` search warn that the database is missing once per formatter (outfmt 20 once more,
// for its line of field names) unless `taxdb.bti` is on the search path, and name no subject (`N/A`:
// the records have no taxid). The run gives its search the settings of its start for that
// (`give_run_resources`; psiblast's search as BLASTP's arguments), as for the organism report above
// (line RG-XT X7-2h K9: the run gave none, so stream 3 held the warnings with the database on the
// path). Without the database the warnings are NCBI's: rows `tab.bn.tax.7` and
// `tab.bx.delim_comma.6` of `a_custom_outfmt_is_written_as_the_cli_writes_it`.
#[test]
fn the_plural_names_of_a_subject_search_find_the_taxonomy_database_on_its_start_s_path() {
    let folder = losat_dir().join("tests/seqdb/taxdb/good");
    let registry = format!("[BLAST]\nBLASTDB={}\n", folder.display());
    let conf = Registered::new("u6_plur_taxdb.ini", registry.as_bytes());
    let psiblast = ("psiblast", "arch_bp_q.faa", "arch_bp_s.faa");
    for (program, query, subject) in SEARCHES.into_iter().chain([psiblast]) {
        for (format, outfmt) in [
            ("plur", "6 qseqid sseqid sscinames"),
            ("csv20", "20 qseqid sscinames"),
        ] {
            let row = format!("{program}.{format}.taxdb");
            let words = [
                program,
                "-query",
                query,
                "-subject",
                subject,
                "-conffile",
                "u6_plur_taxdb.ini",
                "-outfmt",
                outfmt,
            ];
            validate(&words).unwrap_or_else(|error| panic!("{row}: {error}"));
            let streams = super::tests::registered_streams(&words, &input(query), &input(subject));
            for (stream, extension) in [(STREAM_CUSTOM, "out"), (STREAM_DIAGNOSTICS, "err")] {
                let ncbi = read(&format!("tests/fixtures/subject_taxdb/{row}.{extension}"));
                assert_eq!(
                    text(streams.get(&stream).map_or(&[][..], Vec::as_slice)),
                    text(&losat::web_adapter::losat_output_bytes(&ncbi)),
                    "{row}: stream {stream}"
                );
            }
        }
    }
    drop(conf);
}

// NCBI BLAST+ 2.17.0 (line RG `E/SURVEY_E1b.md`): `-dryrun` ends the program after its start, its
// arguments and the settings, with exit status 0 and no output; the arguments' errors are still
// errors.
#[test]
fn a_dry_run_ends_after_the_start_and_the_arguments() {
    for (program, _, _) in SEARCHES {
        let words = argv(program, &["-outfmt", "6", "-dryrun"]);
        validate(&words).unwrap();
        let (result, streams) = run_of(&words);
        result.unwrap();
        // No output; the host is told where the run's messages go (stream 10).
        assert_eq!(
            streams.keys().copied().collect::<Vec<u32>>(),
            [STREAM_MESSAGES],
            "{program}"
        );
        assert_eq!(
            messages_place(&streams),
            Some(STREAM_DIAGNOSTICS),
            "{program}"
        );
        let (result, streams) = run_of(&argv(program, &["-dryrun", "-logfile", "run.log"]));
        result.unwrap();
        assert_eq!(
            run_files(&streams),
            Some(vec![("run.log".to_string(), String::new())]),
            "{program}"
        );
        let place = match program {
            "tblastx" => STREAM_RUN_FILES,
            _ => STREAM_DIAGNOSTICS,
        };
        assert_eq!(messages_place(&streams), Some(place), "{program}");
        assert!(validate(&argv(program, &["-dryrun", "-evalue", "x"])).is_err());
    }
}

// A run that searches nothing writes no archive (stream 13, line WUX's WUX-3 W1): its help, its
// version and its dry run print or end before any search, while a search of the same argv writes
// one.
#[test]
fn a_run_that_searches_nothing_writes_no_archive() {
    for (program, _, _) in SEARCHES {
        let (result, streams) = run_of(&argv(program, &[]));
        result.unwrap();
        assert!(streams.contains_key(&STREAM_ARCHIVE), "{program}: a search");
        for word in ["-h", "-help", "-version", "-dryrun"] {
            let (result, streams) = run_of(&argv(program, &[word]));
            result.unwrap();
            assert!(!streams.contains_key(&STREAM_ARCHIVE), "{program} {word}");
        }
    }
}

// The *start* JSON (docs/web/abi_v2.md §9): what NCBI's application reads before the arguments.
#[test]
fn the_start_json_tells_the_files_and_the_dry_run() {
    assert_eq!(
        start_json(&["blastn", "-outfmt", "6"]).unwrap(),
        r#"{"conffile":null,"log_file":null,"log_file_name":null,"strategy_file":null,"dry_run":false,"register_inputs":false,"prints":null,"database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    assert_eq!(
        start_json(&[
            "tblastx",
            "-conffile",
            "a.ini",
            "-conffile=c.ini",
            "-logfile",
            "x.log",
            "-dryrun"
        ])
        .unwrap(),
        r#"{"conffile":"c.ini","log_file":"x.log","log_file_name":"x.log","strategy_file":null,"dry_run":true,"register_inputs":false,"prints":null,"database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    // `log_file` keeps NCBI's scan of the argv; `log_file_name` is the normalized host file name
    // under which a run gives the file on stream 8 (line WQA D19, case 4).
    assert_eq!(
        start_json(&["tblastx", "-logfile", "logs/"]).unwrap(),
        r#"{"conffile":null,"log_file":"logs/","log_file_name":"logs","strategy_file":null,"dry_run":false,"register_inputs":false,"prints":null,"database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    assert_eq!(
        start_json(&["tblastx", "-logfile", "./run.log"]).unwrap(),
        r#"{"conffile":null,"log_file":"./run.log","log_file_name":"run.log","strategy_file":null,"dry_run":false,"register_inputs":false,"prints":null,"database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    assert_eq!(
        start_json(&["tblastx", "-logfile", "-"]).unwrap(),
        r#"{"conffile":null,"log_file":"-","log_file_name":null,"strategy_file":null,"dry_run":false,"register_inputs":false,"prints":null,"database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    assert_eq!(
        start_json(&["tblastx", "-logfile", "/dev/stdout"]).unwrap(),
        r#"{"conffile":null,"log_file":"/dev/stdout","log_file_name":"/dev/stdout","strategy_file":null,"dry_run":false,"register_inputs":false,"prints":null,"database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    // The name of the search strategy file, under which a run gives it (line RG item F1w).
    assert_eq!(
        start_json(&[
            "blastp",
            "-export_search_strategy",
            "out/s.asn",
            "-logfile",
            "run.log"
        ])
        .unwrap(),
        r#"{"conffile":null,"log_file":"run.log","log_file_name":"run.log","strategy_file":"out/s.asn","dry_run":false,"register_inputs":false,"prints":null,"database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    // The strategy file's name is the command line's file, as a run names it on stream 8 (line
    // RG item F1w-r2), and none for a name that makes no file.
    for (typed, file) in [
        ("./out/../s.asn", "\"s.asn\""),
        ("/proc/self/cwd/s.asn", "\"s.asn\""),
        ("/tmp/./s.asn", "\"/tmp/s.asn\""),
        ("/dev/null", "null"),
        ("/etc/s.asn", "null"),
    ] {
        assert!(
            start_json(&["blastp", "-export_search_strategy", typed])
                .unwrap()
                .contains(&format!(",\"strategy_file\":{file},")),
            "{typed}"
        );
    }
    // One name with a `..` after a link (`/var/run` is `/run`) is two files: the log as NCBI reads
    // `-logfile` (lexically), and the strategy file that the system opens (line RG item F1w-r2's
    // second fix round; NCBI 2.17.0 blastp makes `/var/tmp/X` and `/tmp/X`). A log file past the
    // folder of a registered file is named too (`/data` of `/data/q.fa`).
    assert!(start_json(&[
        "blastp",
        "-logfile",
        "/var/run/../tmp/X",
        "-export_search_strategy",
        "/var/run/../tmp/X"
    ])
    .unwrap()
    .contains(r#""log_file_name":"/var/tmp/X","strategy_file":"/tmp/X","#));
    assert!(start_json(&["blastp", "-logfile", "/data/../tmp/run.log"])
        .unwrap()
        .contains(r#""log_file_name":"/tmp/run.log","#));
    // After `--` nothing is the start's.
    assert_eq!(
        start_json(&["blastp", "--", "-dryrun"]).unwrap(),
        r#"{"conffile":null,"log_file":null,"log_file_name":null,"strategy_file":null,"dry_run":false,"register_inputs":false,"prints":null,"database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    // A run that prints the command line's text (line WQA's D14, 2026-11-20): a version word, read
    // before the arguments and the configuration (no `-conffile` to register, not a dry run), or a
    // help word that stops the arguments' reader.
    assert_eq!(
        start_json(&[
            "blastn",
            "-dryrun",
            "-conffile",
            "c.ini",
            "-version",
            "-logfile",
            "v.log"
        ])
        .unwrap(),
        r#"{"conffile":null,"log_file":"v.log","log_file_name":"v.log","strategy_file":null,"dry_run":false,"register_inputs":false,"prints":"version","database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    assert_eq!(
        start_json(&["tblastn", "-conffile", "c.ini", "-dryrun", "-h"]).unwrap(),
        r#"{"conffile":"c.ini","log_file":null,"log_file_name":null,"strategy_file":null,"dry_run":false,"register_inputs":false,"prints":"help","database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    assert_eq!(
        start_json(&["blastx", "-parse_deflines", "-xmlhelp"]).unwrap(),
        r#"{"conffile":null,"log_file":null,"log_file_name":null,"strategy_file":null,"dry_run":false,"register_inputs":false,"prints":"help","database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    // The words before a help word are read first: an error there is the run's.
    assert_eq!(
        start_json(&["blastp", "-evalue", "x", "-help"]).unwrap(),
        r#"{"conffile":null,"log_file":null,"log_file_name":null,"strategy_file":null,"dry_run":false,"register_inputs":false,"prints":null,"database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    // PSW1: psiblast PSSM/MSA query and PSSM output files, and tblastn -in_pssm.
    assert_eq!(
        start_json(&[
            "psiblast",
            "-in_pssm",
            "seed.pssm",
            "-subject",
            "s.fa",
            "-out_pssm",
            "./out.asn",
            "-out_ascii_pssm",
            "out.ascii",
            "-save_each_pssm",
        ])
        .unwrap(),
        r#"{"conffile":null,"log_file":null,"log_file_name":null,"strategy_file":null,"dry_run":false,"register_inputs":false,"prints":null,"database":false,"query_file":"seed.pssm","out_pssm":"out.asn","out_ascii_pssm":"out.ascii","save_each_pssm":true}"#
    );
    // A PSSM file that is a standard stream is the run's
    // stream 8 file of that stream, as `-logfile /dev/stdout` is.
    assert_eq!(
        start_json(&[
            "psiblast",
            "-query",
            "q.fa",
            "-subject",
            "s.fa",
            "-out_pssm",
            "/dev/fd/1",
            "-out_ascii_pssm",
            "/dev/stderr",
        ])
        .unwrap(),
        r#"{"conffile":null,"log_file":null,"log_file_name":null,"strategy_file":null,"dry_run":false,"register_inputs":false,"prints":null,"database":false,"query_file":null,"out_pssm":"/dev/stdout","out_ascii_pssm":"/dev/stderr","save_each_pssm":false}"#
    );
    assert_eq!(
        start_json(&["tblastn", "-in_pssm", "seed.pssm", "-db", "nt"]).unwrap(),
        r#"{"conffile":null,"log_file":null,"log_file_name":null,"strategy_file":null,"dry_run":false,"register_inputs":false,"prints":null,"database":true,"query_file":"seed.pssm","out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}"#
    );
    assert_eq!(
        start_json(&["rpsblast"]).unwrap_err(),
        "rpsblast is not available in the browser (ABI v2)"
    );
}

// A tool's *start* (ABI 18, line WQA WSR-B2, 2026-12-01): what the run prints in place of its run,
// its `-conffile` and its dry run; no file of a search's.
#[test]
fn the_start_json_of_a_tool_tells_what_it_prints() {
    let tool_start = |conffile: &str, dry_run: bool, prints: &str| {
        format!(
            r#"{{"conffile":{conffile},"log_file":null,"log_file_name":null,"strategy_file":null,"dry_run":{dry_run},"register_inputs":false,"prints":{prints},"database":false,"query_file":null,"out_pssm":null,"out_ascii_pssm":null,"save_each_pssm":false}}"#
        )
    };
    assert_eq!(
        start_json(&["windowmasker", "-in", "g.fa", "-mk_counts", "-out", "c"]).unwrap(),
        tool_start("null", false, "null")
    );
    assert_eq!(
        start_json(&["windowmasker", "-in", "g.fa", "-help"]).unwrap(),
        tool_start("null", false, r#""help""#)
    );
    // `-out -help` names the file `-help`; a version word is read wherever it stands.
    assert_eq!(
        start_json(&["windowmasker", "-out", "-help"]).unwrap(),
        tool_start("null", false, "null")
    );
    assert_eq!(
        start_json(&["segmasker", "-conffile", "c.ini", "-out", "-version"]).unwrap(),
        tool_start("null", false, r#""version""#)
    );
    assert_eq!(
        start_json(&["dustmasker", "-conffile", "c.ini", "-dryrun", "-h"]).unwrap(),
        tool_start(r#""c.ini""#, false, r#""help""#)
    );
    assert_eq!(
        start_json(&["dustmasker", "-conffile", "c.ini", "-dryrun"]).unwrap(),
        tool_start(r#""c.ini""#, true, "null")
    );
    for tool in crate::tool::TOOLS {
        assert_eq!(
            start_json(&[tool, "-xmlhelp"]).unwrap(),
            tool_start("null", false, r#""help""#),
            "{tool}"
        );
    }
    for (word, prints) in [("-help", r#""help""#), ("-version", r#""version""#)] {
        assert_eq!(
            start_json(&["blastdbcmd", "-db", "x", word]).unwrap(),
            tool_start("null", false, prints)
        );
    }
    assert_eq!(
        start_json(&["blastdbcmd", "-db", "x", "-entry", "all"]).unwrap(),
        tool_start("null", false, "null")
    );
    assert_eq!(
        start_json(&["makeblastdb", "-dbtype", "nucl", "-help-full"]).unwrap(),
        tool_start("null", false, r#""help""#)
    );
    assert!(start_json(&["no_such_tool", "-help"]).is_err());
}

// NCBI BLAST+ 2.17.0 (probes `log_warn`, `log_engine_err` of line RG `E/SURVEY_E1.md`): TBLASTX
// writes the messages of its run, and the error that ends it, to the `-logfile` file. In LOSAT Web
// the file of a run that failed comes on stream 8 too. The file holds what the CLI's file holds for
// the argv: in a run of two searches what the other search adds goes to stream 3, as without
// `-logfile` (`the_error_of_an_output_that_fails_alone_is_where_its_signal_says`; line WQA's sweep,
// D3 review r2, 2026-11-19: the file had the other search's warning and error). The command line's
// file of the failed run (a Linux host, the gate's build of this branch, NCBI's text):
// `BLAST query/options error: expect value ...`.
#[test]
fn tblastx_writes_its_run_and_its_error_to_the_logfile() {
    let failed = argv("tblastx", &["-evalue", "0", "-logfile", "run.log"]);
    let (result, streams) = run_of(&failed);
    assert!(result.is_err());
    // The file has the error, and the standard error (stream 3) nothing.
    assert_eq!(stream_text(&streams, STREAM_DIAGNOSTICS), "");
    assert_eq!(
        run_files(&streams),
        Some(vec![(
            "run.log".to_string(),
            losat::web_adapter::losat_text(
                "BLAST query/options error: expect value or cutoff score must be greater than zero\nPlease refer to the BLAST+ user manual.\n"
            )
            .into_owned()
        )])
    );
}

// NCBI BLAST+ 2.17.0 and LOSAT's command line (review 4 of line WPUB's strategy errors, S-a; review
// 5, nit d): an error that ends TBLASTX's run before its search is in the file of `-logfile` too,
// with nothing on the standard error: `-outfmt 99` (exit status 255), and with exit status 1 a file
// of `-export_search_strategy` that cannot be made, an argv without `-subject` and `-db`
// (`missing_subject_error`, which `read_outfmt` gives) and a format that the formatting handler
// refuses without an import (`-outfmt 19`; after an import, an error of `-query_loc` comes first:
// `tblastxs_logfile_holds_an_error_of_the_query_range_after_an_import`). The last two are NCBI's
// files, in LOSAT's words. In LOSAT Web the file was empty.
#[test]
fn tblastx_writes_an_error_before_its_search_to_the_logfile() {
    let missing = "Command line argument error: Argument \"export_search_strategy\". File is not accessible:  `/nosuch/dir/x'\n";
    let no_subjects = losat::web_adapter::losat_text(
        "BLAST query/options error: Either a BLAST database or subject sequence(s) must be specified\nPlease refer to the BLAST+ user manual.\n",
    )
    .into_owned();
    let airr = losat::web_adapter::losat_text(
        "BLAST query/options error: AIRR rearrangement format is only applicable to igblastn\nPlease refer to the BLAST+ user manual.\n",
    )
    .into_owned();
    for (words, error) in [
        (
            argv("tblastx", &["-outfmt", "99"]),
            "Error: Formatting choice is out of range\n",
        ),
        (
            argv("tblastx", &["-export_search_strategy", "/nosuch/dir/x"]),
            missing,
        ),
        (
            vec!["tblastx", "-query", "arch_tbx_q.fna"],
            no_subjects.as_str(),
        ),
        (argv("tblastx", &["-outfmt", "19"]), airr.as_str()),
    ] {
        let failed = [&words[..], &["-logfile", "run.log"][..]].concat();
        let (result, streams) = run_of(&failed);
        assert_eq!(result.unwrap_err(), error, "{words:?}");
        assert_eq!(stream_text(&streams, STREAM_DIAGNOSTICS), "", "{words:?}");
        assert_eq!(
            run_files(&streams),
            Some(vec![("run.log".to_string(), error.to_string())]),
            "{words:?}"
        );
    }
}

// Line WQA's sweep, D7 (2026-11-20): each output that a run could not write is signalled with the
// place where its error is (stream 9), which is where the sink wrote it (`CallerSink::error`), for
// each `-logfile`. The tabular formats' hit list size of 0 fails them alone with NCBI's message.
// The run of the argv's `-outfmt 0` (here) writes the run's messages where the CLI's run of the
// argv writes them: in TBLASTX the file of `-logfile run.log`, which then holds what the CLI's file
// holds, nothing (the CLI's `tblastx -num_alignments 0 -logfile run.log`); what the tabular formats
// add, their error among it, goes to stream 3, as without `-logfile` (line WQA's sweep, D3 review
// r2, 2026-11-19), and nowhere for `""` and `/dev/null`, where the CLI's `tblastx -outfmt 6
// -num_alignments 0` writes it nowhere (LOSAT's command line and NCBI BLAST+ 2.17.0; D3 review r3);
// BLASTN's go to the standard error. A subject title that NCBI cannot decode fails them alone with
// LOSAT's own refusal, which the CLI's `tblastx -outfmt 6` writes to the standard error whatever
// `-logfile` is (`cli::main_entry`, its file empty).
#[test]
fn the_error_of_an_output_that_fails_alone_is_where_its_signal_says() {
    const CODING: &str = "ATGAAAACCGCGTATATTGCGAAACAGCGTCAGATTAGCTTTGTGAAAAGCCATTTTAGCCGTCAGCTGGAAGAACGTCTGGGCCTGATTGAAGTGCAGGCGCCGATTCTGAGCCGTGTGGGCGATGGCACCCAGGATAACCTGAGCGGCGCGGAAAAAGCGGTGCAGGTGAAAGTGAAAGCGCTGCCGGATGCGCAG";
    let query = format!(">q\n{CODING}\n").into_bytes();
    let bad = [
        &b">Subject_9 bad x\x81y title\n"[..],
        CODING.as_bytes(),
        b"\n",
    ]
    .concat();
    let saved = "No hits are being saved";
    let refusal = "subject record 1 (Subject_9) has a title";
    for program in ["tblastx", "blastn"] {
        let (result, plain) = run_of(&argv(program, &["-num_alignments", "0"]));
        result.unwrap();
        let stderr = stream_text(&plain, STREAM_DIAGNOSTICS);
        assert!(stderr.contains(saved), "{program}: {stderr}");
        // NCBI's archive posts its `Bad char` of the title: the first part of the standard error
        // of the CLI's `-outfmt 11` of the argv without `-logfile`, before the tabular formats'
        // refusal (LOSAT's own, below).
        let (result, own_11) = run_on(
            &[program, "-query", "q", "-subject", "s", "-outfmt", "11"],
            &query,
            &bad,
        );
        result.unwrap();
        let own_11 = own_11.get(&STREAM_DIAGNOSTICS).cloned().unwrap_or_default();
        let cut = own_11
            .windows(refusal.len())
            .position(|piece| piece == refusal.as_bytes())
            .unwrap();
        let post = &own_11[..cut - "Error: ".len()];
        assert!(
            post.starts_with(b"Error: (803.7) ["),
            "{program}: {}",
            text(post)
        );
        for logfile in [
            None,
            Some("-"),
            Some("run.log"),
            Some(""),
            Some("/dev/null"),
        ] {
            let extra: Vec<&str> = logfile.map_or(Vec::new(), |name| vec!["-logfile", name]);
            let label = format!("{program} {logfile:?}");
            // NCBI's message.
            let words = argv(program, &[&["-num_alignments", "0"][..], &extra].concat());
            let (result, streams) = run_of(&words);
            result.unwrap();
            assert_eq!(streams.get(&0), plain.get(&0), "{label}");
            assert_eq!(
                run_files(&streams).is_some(),
                logfile == Some("run.log"),
                "{label}"
            );
            let messages = match (program, logfile) {
                ("tblastx", Some("run.log")) => STREAM_RUN_FILES,
                ("tblastx", Some("" | "/dev/null")) => PLACE_NOWHERE,
                _ => STREAM_DIAGNOSTICS,
            };
            assert_eq!(messages_place(&streams), Some(messages), "{label}");
            // The error is where what the tabular formats add goes: stream 3, as without -logfile,
            // also where the run's messages go to the file, which holds the CLI's file of the argv
            // (empty), and nowhere where they go nowhere (line WQA's sweep, D3 review r2 and r3).
            // The archive of their search (stream 13) fails with them (line WUX's WUX-3 W1).
            let place = place_of(&streams, saved);
            assert_eq!(
                signals(&streams),
                [(6, place), (7, place), (STREAM_ARCHIVE, place)],
                "{label}"
            );
            let nowhere = messages == PLACE_NOWHERE;
            assert_eq!(
                place,
                if nowhere {
                    PLACE_NOWHERE
                } else {
                    STREAM_DIAGNOSTICS
                },
                "{label}"
            );
            assert_eq!(
                stream_text(&streams, STREAM_DIAGNOSTICS),
                if nowhere {
                    String::new()
                } else {
                    stderr.clone()
                },
                "{label}"
            );
            if logfile == Some("run.log") {
                assert_eq!(
                    run_files(&streams),
                    Some(vec![("run.log".to_string(), String::new())]),
                    "{label}"
                );
            }
            // LOSAT's own refusal.
            let words = [program, "-query", "q", "-subject", "s"];
            let words = [&words[..], &extra].concat();
            let (result, streams) = run_on(&words, &query, &bad);
            result.unwrap();
            assert_eq!(place_of(&streams, refusal), STREAM_DIAGNOSTICS, "{label}");
            assert_eq!(
                signals(&streams),
                [(6, STREAM_DIAGNOSTICS), (7, STREAM_DIAGNOSTICS)],
                "{label}"
            );
            // The archive (stream 13) of the title: NCBI's archive writes it and posts its
            // `Bad char` (`post`), which is what the archive adds to the standard error of the
            // run: after the rest of stream 3, as what 6 and 7 add, also where the run's messages
            // go to the file of `-logfile`, and nowhere where they go nowhere (line WUX's WUX-3
            // W1a, D-42-1 and D-42-2, 2026-12-15).
            // The CLI's `-outfmt 11` of the argv writes the post where its messages go: first on
            // its standard error, in TBLASTX's file of `-logfile run.log` (LOSAT Web's file stays
            // the CLI's file of the argv, empty, below), nowhere for `""` and `/dev/null`.
            let (result, own_11) = run_on(&[&words[..], &["-outfmt", "11"]].concat(), &query, &bad);
            result.unwrap();
            let posted = |bytes: &[u8]| bytes.windows(post.len()).any(|piece| piece == post);
            let own_3 = own_11.get(&STREAM_DIAGNOSTICS).cloned().unwrap_or_default();
            match messages {
                STREAM_RUN_FILES => {
                    let files = crate::zip::read(&own_11[&STREAM_RUN_FILES]);
                    assert!(
                        files
                            .iter()
                            .any(|(name, bytes)| name == b"run.log" && posted(bytes)),
                        "{label}"
                    );
                    assert!(!posted(&own_3), "{label}");
                }
                PLACE_NOWHERE => assert!(!posted(&own_3), "{label}"),
                _ => assert!(own_3.starts_with(post), "{label}: {}", text(&own_3)),
            }
            assert!(streams
                .get(&STREAM_ARCHIVE)
                .is_some_and(|archive| !archive.is_empty()));
            let mut on_3 = streams
                .get(&STREAM_DIAGNOSTICS)
                .cloned()
                .unwrap_or_default();
            match messages {
                PLACE_NOWHERE => assert!(!on_3.ends_with(post), "{label}"),
                _ => {
                    assert!(on_3.ends_with(post), "{label}: {}", text(&on_3));
                    on_3.truncate(on_3.len() - post.len());
                }
            }
            let on_3 = String::from_utf8(on_3).unwrap();
            assert_eq!(on_3.matches(refusal).count(), 1, "{label}");
            // Where the run's messages go elsewhere, stream 3 holds the refusal alone.
            if messages_place(&streams) != Some(STREAM_DIAGNOSTICS) {
                assert!(
                    on_3.starts_with("Error: subject record 1 (Subject_9)")
                        && on_3.matches('\n').count() == 1,
                    "{label}: {on_3}"
                );
            }
            if logfile == Some("run.log") {
                assert_eq!(
                    run_files(&streams),
                    Some(vec![("run.log".to_string(), String::new())]),
                    "{label}"
                );
            }
        }
    }
}

// NCBI reads `-outfmt` in `Run`, after a dry run ends (line RG `E/SURVEY_E1b.md`): a value that a run
// rejects passes a dry run, as on the command line.
#[test]
fn a_dry_run_does_not_read_the_outfmt() {
    for outfmt in ["x", "99", "17"] {
        let words = argv("tblastx", &["-outfmt", outfmt, "-dryrun"]);
        validate(&words).unwrap();
        let (result, streams) = run_of(&words);
        result.unwrap();
        assert_eq!(
            streams.keys().copied().collect::<Vec<u32>>(),
            [STREAM_MESSAGES],
            "{outfmt}"
        );
        let words = argv("tblastx", &["-outfmt", outfmt]);
        assert!(validate(&words).is_err(), "{outfmt}");
    }
}

// A registered registry file is the file of its name in the working directory: `./NAME` and `NAME`
// are one file, whichever the host registered or the argv wrote.
#[test]
fn a_leading_dot_slash_names_the_same_registry_file() {
    let _registered = Registered::new("./e1w3a_dot.ini", b"[x\n");
    let report = section_reports();
    for name in ["e1w3a_dot.ini", "./e1w3a_dot.ini", "././e1w3a_dot.ini"] {
        let words = argv("blastp", &["-conffile", name]);
        assert_eq!(validate(&words).unwrap_err(), report, "{name}");
    }
}

// The engine's list of the programs whose ABI v2 runs take the toolkit's words names the programs
// that the adapter runs (`Program::parse`).
#[test]
fn the_engines_list_of_web_programs_is_the_adapters() {
    for name in [
        "blastn",
        "blastp",
        "blastx",
        "tblastn",
        "tblastx",
        "psiblast",
        "rpsblast",
        "rpstblastn",
        "makeblastdb",
        "rpsbproc",
    ] {
        assert_eq!(
            Program::parse(name).is_ok(),
            losat::web_adapter::WEB_V2_PROGRAMS.contains(&name),
            "{name}"
        );
    }
}

/// The bytes that `run` of `words` emitted on each stream, with no input: a run that prints reads
/// none (`losat_web2_run` passes it none).
fn printing_run(words: &[&str]) -> (Result<(), String>, BTreeMap<u32, Vec<u8>>) {
    crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
    let result = run(words, &[], &losat::api::QueryEnd::Input, &[]);
    let mut streams = BTreeMap::new();
    crate::emit::EMITTED.with(|emitted| {
        for (stream, bytes) in emitted.borrow().iter() {
            streams
                .entry(*stream)
                .or_insert_with(Vec::new)
                .extend_from_slice(bytes);
        }
    });
    (result, streams)
}

// Line WQA's D14 (2026-11-20): the help and version words print what the command line prints to
// its standard output (NCBI's help, the XML of `-xmlhelp`, NCBI's version texts with LOSAT's
// values: `ncbi_app::read` and `ncbi_version_request`, the command line's own producers), on stream
// 11, with no input and no search; `validate` accepts them. `web/adapter/tests/v_abi.js` compares
// the bytes with the native command line.
#[test]
fn help_and_version_words_print_the_command_lines_text() {
    for (program, _, _) in SEARCHES {
        for word in [
            "-h",
            "-help",
            "-help-full",
            "-xmlhelp",
            "-version",
            "-version-full",
            "-version-full-xml",
            "-version-full-json",
        ] {
            let words = argv(program, &["-evalue", "1", word, "-bogus"]);
            validate(&words).unwrap();
            let (result, streams) = printing_run(&words);
            result.unwrap();
            assert_eq!(
                streams.keys().copied().collect::<Vec<u32>>(),
                [STREAM_MESSAGES, crate::emit::STREAM_PRINTED],
                "{program} {word}"
            );
            let text = stream_text(&streams, crate::emit::STREAM_PRINTED);
            let expected = match word {
                // NCBI's forms with LOSAT's values (`ncbi_version::print`; v_abi.js compares the
                // bytes with the command line's): NCBI's first line, then LOSAT's name and
                // version (the Owner 2026-12-10 「Q-VERLINE=A」).
                "-version" | "-version-full" => {
                    let suffix = losat::web_adapter::VERSION_LINE_SUFFIX;
                    assert!(
                        text.starts_with(&format!("{program}: 2.17.0+{suffix}\n Package: LOSAT ")),
                        "{text}"
                    );
                    text.clone()
                }
                "-version-full-xml" => assert_xml(&text),
                "-version-full-json" => {
                    assert!(
                        text.contains(&format!("\"appname\": \"{program}\"")),
                        "{text}"
                    );
                    text.clone()
                }
                "-xmlhelp" => assert_xml(&text),
                _ => {
                    let error = losat::web_adapter::try_parse_cli(
                        std::iter::once("losat").chain(words.iter().copied()),
                        None,
                    )
                    .unwrap_err();
                    match error {
                        losat::web_adapter::ArgvError::Printed(text) => text,
                        error => panic!("{program} {word}: {error:?}"),
                    }
                }
            };
            assert_eq!(text, expected, "{program} {word}");
        }
        // `--help` is no word of NCBI's reader (`Unknown argument: "-help"`, line RG DECISIONS
        // K4i-2 D3), and the words before a help word are read first, as the command line reads
        // them.
        let unknown = argv(program, &["--help"]);
        assert!(validate(&unknown).is_err(), "{program}");
        let refused = argv(program, &["-evalue", "x", "-h"]);
        assert!(validate(&refused).is_err(), "{program}");
        assert!(printing_run(&refused).0.is_err(), "{program}");
    }
}

/// `text` as an XML document (its first line), returned as it is.
fn assert_xml(text: &str) -> String {
    assert!(text.starts_with("<?xml version=\"1.0\"?>\n"), "{text}");
    text.to_string()
}

// NCBI BLAST+ 2.17.0 and the command line (line WQA's D14 probes, 2026-11-20): a version is printed
// after the `-logfile` file is opened and before the configuration is loaded, so a `-conffile` of
// no file does not stop it; the help comes after the load, which the missing file ends (exit
// status 255 on the command line).
#[test]
fn a_version_comes_before_the_configuration_and_the_help_after_it() {
    let version = argv("blastn", &["-version", "-conffile", "d14_missing.ini"]);
    validate(&version).unwrap();
    let (result, streams) = printing_run(&version);
    result.unwrap();
    let suffix = losat::web_adapter::VERSION_LINE_SUFFIX;
    assert!(stream_text(&streams, crate::emit::STREAM_PRINTED)
        .starts_with(&format!("blastn: 2.17.0+{suffix}\n")));
    let help = argv("blastn", &["-h", "-conffile", "d14_missing.ini"]);
    let critical = "Critical: (106.23) Registry file \"d14_missing.ini\" not found, aborting.";
    assert_eq!(validate(&help).unwrap_err(), critical);
    let (result, streams) = printing_run(&help);
    assert_eq!(result.unwrap_err(), critical);
    assert!(!streams.contains_key(&crate::emit::STREAM_PRINTED));
    // The file of `-logfile` is made, empty, as the command line makes it.
    let (result, streams) = printing_run(&argv("tblastx", &["-version", "-logfile", "v.log"]));
    result.unwrap();
    assert_eq!(
        run_files(&streams),
        Some(vec![("v.log".to_string(), String::new())])
    );
}

#[test]
fn range_recorder_faults_when_hit_list_count_mismatches_parts() {
    let mut recorder = RangeRecorder::new(vec![6], vec![Arc::new(AtomicU64::new(0))]);
    recorder.round_begin(0, 1, 0);
    recorder.round_begin(0, 2, 0);
    assert_eq!(recorder.parts.len(), 2);

    // Zero hit lists (e.g. search that handed over no hit list) or exact match is valid.
    recorder.check_hit_lists(0);
    assert!(recorder.fault.is_none());
    recorder.check_hit_lists(2);
    assert!(recorder.fault.is_none());

    // Fewer hit lists than parts faults instead of silently truncating later rounds.
    recorder.check_hit_lists(1);
    assert_eq!(
        recorder.fault.as_deref(),
        Some("1 hit lists for 2 parts of the search")
    );

    // More hit lists than parts also faults.
    let mut extra = RangeRecorder::new(vec![6], vec![Arc::new(AtomicU64::new(0))]);
    extra.round_begin(0, 1, 0);
    extra.check_hit_lists(3);
    assert_eq!(
        extra.fault.as_deref(),
        Some("3 hit lists for 1 parts of the search")
    );
}

/// The streams of `words` on `query` and `subject`, and those of the same argv with its own
/// `-outfmt 11` (the CLI's `losat <argv> -outfmt 11`, whose archive is stream 4).
type Pair = (BTreeMap<u32, Vec<u8>>, BTreeMap<u32, Vec<u8>>);
fn with_own_11(words: &[&str], query: &[u8], subject: &[u8]) -> (Pair, Result<(), String>) {
    let (result, streams) = run_on(words, query, subject);
    result.unwrap();
    let own_11 = [words, &["-outfmt", "11"][..]].concat();
    let (result, cli) = run_on(&own_11, query, subject);
    assert!(
        !cli.contains_key(&STREAM_ARCHIVE),
        "{own_11:?}: its archive is stream 4"
    );
    ((streams, cli), result)
}

/// Asserts that the archive of `words` (stream 13) is the CLI's `-outfmt 11` of the argv, byte
/// for byte, and returns both runs' streams.
fn archive_is_the_cli_s(words: &[&str], query: &[u8], subject: &[u8]) -> Pair {
    let ((streams, cli), result) = with_own_11(words, query, subject);
    result.unwrap();
    let archive = streams.get(&STREAM_ARCHIVE).cloned().unwrap_or_default();
    assert!(archive.starts_with(b"Blast4-archive ::= {"), "{words:?}");
    assert!(
        cli.get(&4) == Some(&archive),
        "{words:?}\n{}",
        text(&archive)
    );
    (streams, cli)
}

// Line WUX's WUX-3 W1a (DESIGN §7 Adapter): every run that searches writes one archive (stream 13),
// the CLI's `losat <argv> -outfmt 11`: the same argv's stream 4 with its own `-outfmt 11`, byte for
// byte, for each program, with `-num_alignments 3` (blastp: the archive in the search of 6 and 7,
// no search of its own), with the options of format 0 whose warnings the archive saves among its
// messages (`-line_length`, `-sorthits`, `-sorthsps`), and for psiblast's rounds.
#[test]
fn the_archive_of_a_run_is_the_cli_s_outfmt_11_of_its_argv() {
    for (program, query, subject) in SEARCHES {
        archive_is_the_cli_s(&argv(program, &[]), &input(query), &input(subject));
    }
    let (query, subject) = (input("arch_bp_q.faa"), input("arch_bp_s.faa"));
    let searches = |words: &[&str]| {
        let (program, command, requested) = parse_run(words).unwrap();
        search_groups(&outputs(program, &requested), &command).len()
    };
    let three = argv("blastp", &["-num_alignments", "3"]);
    assert_eq!(
        searches(&three),
        2,
        "{three:?}: 0, then 6, 7 and the archive"
    );
    archive_is_the_cli_s(&three, &query, &subject);
    for option in [
        ["-line_length", "80"],
        ["-sorthits", "1"],
        ["-sorthsps", "1"],
    ] {
        let words = argv("blastp", &option);
        let (_, cli) = archive_is_the_cli_s(&words, &query, &subject);
        // The archive's messages hold the run's warnings of the option (NCBI's saved posts).
        let archive = text(&cli[&4]);
        assert!(archive.contains("messages {"), "{words:?}: {archive}");
    }
    let one_round = [
        "psiblast",
        "-query",
        "q",
        "-subject",
        "s",
        "-num_iterations",
        "1",
    ];
    archive_is_the_cli_s(&one_round, &query, &subject);
}

// Line DBID item s7v: a run of LOSAT Web's outputs (0, 6, 7 and the archive, stream 13) reads the
// subject records of one weak id family (`x7s7/s_v3.fa`: gb|LOCUSV.1|, gb|LOCUSV.2| and
// gb|LOCUSV|) as the argv's own `-outfmt 11` reads them, where dev refused them before any search:
// every output is written, and the archive is the CLI's `-outfmt 11` of the argv, NCBI BLAST+
// 2.17.0's bytes in row db.x7.s7.bp.v3.f11. The inputs are registered as a host registers them
// for an argv of `-parse_deflines` (`store::register_inputs`, `registered_streams`); each run
// registers them: the store's `a_weak_id_family_is_read_by_every_run`.
#[test]
fn a_weak_id_family_is_in_every_output_of_a_run() {
    use super::tests::registered_streams;
    let (query, subject) = (
        read("tests/db_search/x7s7/q.fa"),
        read("tests/db_search/x7s7/s_v3.fa"),
    );
    let words = ["blastp", "-query", "q", "-subject", "s", "-parse_deflines"];
    let streams = registered_streams(&words, &query, &subject);
    let own_11 = [&words[..], &["-outfmt", "11"]].concat();
    let cli = registered_streams(&own_11, &query, &subject);
    let archive = streams.get(&STREAM_ARCHIVE).cloned().unwrap_or_default();
    assert!(cli.get(&4) == Some(&archive), "{}", text(&archive));
    let ncbi = losat::web_adapter::losat_output_bytes(&read(
        "tests/fixtures/db_search/db.x7.s7.bp.v3.f11.out",
    ))
    .into_owned();
    assert!(archive == ncbi, "{}", text(&archive));
    for stream in [0, 6, 7] {
        assert!(
            streams.get(&stream).is_some_and(|bytes| !bytes.is_empty()),
            "{words:?}: stream {stream}"
        );
    }
}

// Such a pair of which one record has no title: the registration takes it, and the run refuses it
// in each output that makes titles (outfmt 0), as the CLI's run of that format does. Where the
// argv asks for another format, stream 0 fails alone (abi_v2.md §5, stream 9) and the others hold
// what they hold without it, the archive among them; the argv's own outfmt 0 fails the run. BLASTN
// (#2700), BLASTP (#2709), BLASTX (#2707), TBLASTN (#2736) and TBLASTX write them all: each hit is
// the record that was hit.
#[test]
fn an_untitled_weak_pair_fails_the_outputs_that_make_titles() {
    use super::tests::{registered_streams, try_registered_streams};
    const NUCLEOTIDES: &str =
        "ATGGCTAAACGTCTGGAAGATTTTGGTCATCCGAGCACCTGGTATCAAGCTGAATGTCGTAAACTGGGTATTCCGTAA";
    const PROTEIN: &str = "MAKRLEDFGHPSTWYQAECRKLGIPMAKRLEDFGHPSTWYQAECRKLGIP";
    // The lines of the pairwise report of BLASTN, BLASTX, TBLASTN and TBLASTX that name a subject:
    // those of NCBI BLAST+ 2.17.0 for the same search with ids that do not match (NP_000002.1, and
    // NP_000007.1, for NP_000001.1), that id put back. For the ids as they are, its report leaves
    // the titled record out.
    const BLASTN_NAMES: [&str; 4] = [
        "NP_000001.1                                                           145     2e-40",
        "NP_000001 x                                                           145     2e-40",
        ">NP_000001.1 ",
        ">NP_000001 x",
    ];
    const BLASTX_NAMES: [&str; 4] = [
        "NP_000001.1 unnamed protein product                                   57.4    5e-19",
        "NP_000001 x                                                           57.4    5e-19",
        ">NP_000001.1 unnamed protein product",
        ">NP_000001 x",
    ];
    const TBLASTN_NAMES: [&str; 4] = [
        "NP_000001.1                                                           57.4    5e-19",
        "NP_000001 x                                                           57.4    5e-19",
        ">NP_000001.1 ",
        ">NP_000001 x",
    ];
    const TBLASTX_NAMES: [&str; 4] = [
        "NP_000001.1                                                           68.4    4e-18  1",
        "NP_000001 x                                                           68.4    4e-18  1",
        ">NP_000001.1 ",
        ">NP_000001 x",
    ];
    // BLASTP's, from NCBI BLAST+ 2.17.0's `blastp -outfmt 0` of the same search with the ids
    // NP_000002.1 (for NP_000001 x) and NP_000007.1 (for NP_000001.1), those ids put back, on this
    // laptop on 2027-01-01 (NCBI gives the untitled record a title of its own).
    const BLASTP_NAMES: [&str; 4] = [
        "NP_000001.1 unnamed protein product                                   108     4e-39",
        "NP_000001 x                                                           108     4e-39",
        ">NP_000001.1 unnamed protein product",
        ">NP_000001 x",
    ];
    let names_of = |report: &[u8]| -> Vec<String> {
        let named = |line: &&str| line.trim_start_matches('>').starts_with("NP_");
        let report = text(report);
        report.lines().filter(named).map(str::to_string).collect()
    };
    for (program, query, letters) in [
        ("blastn", NUCLEOTIDES, NUCLEOTIDES),
        ("blastp", PROTEIN, PROTEIN),
        ("psiblast", PROTEIN, PROTEIN),
        ("blastx", NUCLEOTIDES, PROTEIN),
        ("tblastn", PROTEIN, NUCLEOTIDES),
        ("tblastx", NUCLEOTIDES, NUCLEOTIDES),
    ] {
        let query = format!(">q1 a\n{query}\n");
        let subject = format!(">NP_000001 x\n{letters}\n>NP_000001.1\n{letters}\n");
        let (query, subject) = (query.as_bytes(), subject.as_bytes());
        let refusal = untitled_pair_refusal(program);
        let words = [program, "-query", "q", "-subject", "s", "-parse_deflines"];
        let of = |outfmt: &str| {
            registered_streams(&[&words[..], &["-outfmt", outfmt]].concat(), query, subject)
        };
        let (table, own_11) = (of("6"), of("11"));
        let own_names = match program {
            "blastn" => Some(BLASTN_NAMES),
            "blastp" => Some(BLASTP_NAMES),
            "blastx" => Some(BLASTX_NAMES),
            "tblastn" => Some(TBLASTN_NAMES),
            "tblastx" => Some(TBLASTX_NAMES),
            _ => None,
        };
        for (streams, argv) in [(&table, "-outfmt 6"), (&own_11, "-outfmt 11")] {
            if let Some(names) = own_names {
                assert_eq!(names_of(&streams[&0]), names, "{program} {argv}");
                assert_eq!(streams.get(&STREAM_DISCARD), None, "{program} {argv}");
                continue;
            }
            assert!(
                streams.get(&0).is_none_or(Vec::is_empty),
                "{program} {argv}"
            );
            let signal = [0u32, STREAM_DIAGNOSTICS].map(u32::to_le_bytes).concat();
            assert_eq!(
                streams.get(&STREAM_DISCARD),
                Some(&signal),
                "{program} {argv}"
            );
            let messages = text(&streams[&STREAM_DIAGNOSTICS]);
            assert_eq!(
                messages.matches(&refusal).count(),
                1,
                "{program} {argv}: {messages}"
            );
        }
        for (streams, argv) in [(&table, "-outfmt 6"), (&own_11, "-outfmt 11")] {
            for stream in [6, 7] {
                let table = text(&streams[&stream]);
                assert!(
                    table.contains("\tNP_000001\t") && table.contains("\tNP_000001.1\t"),
                    "{program} {argv}: stream {stream}: {table}"
                );
            }
        }
        let archive = text(&own_11[&STREAM_CUSTOM]);
        assert!(archive.starts_with("Blast4-archive ::= {"), "{program}");
        assert_eq!(text(&table[&STREAM_ARCHIVE]), archive, "{program}");
        if let Some(names) = own_names {
            let own_0 = registered_streams(&words, query, subject);
            assert_eq!(names_of(&own_0[&0]), names, "{program} -outfmt 0");
            continue;
        }
        let error = try_registered_streams(&words, query, subject).unwrap_err();
        assert!(error.contains(&refusal), "{program}: {error}");
    }
}

// A query after psiblast's first (one query a batch) that is a copy of one of such a pair, in each
// output as the CLI's run of that format alone (line DBID item s7v, review 17). The query with the
// version, which the other record finds: the archive lists each record as itself, and the argv's own
// `-outfmt 11` is written while the outputs 0, 6 and 7 fail alone. The query without the version,
// for which NCBI's archive takes the other record (its psiblast crashes): the archive fails, alone
// beside the argv's `-outfmt 6`.
#[test]
fn a_later_query_of_a_weak_pair_fails_the_outputs_that_refuse_it() {
    use super::tests::try_registered_streams;
    const LETTERS: &str = "MAKRLEDFGHPSTWYQAECRKLGIPMAKRLEDFGHPSTWYQAECRKLGIP";
    let versioned = format!(">gb|AAA00001.1| v\n{LETTERS}\n");
    let unversioned = format!(">gb|AAA00001| u\n{LETTERS}MKVLA\n");
    let subject = format!("{versioned}{unversioned}");
    let run = |query: &str, outfmt: &str| {
        let words = [
            "psiblast",
            "-query",
            "q",
            "-subject",
            "s",
            "-parse_deflines",
        ];
        let words = [&words[..], &["-outfmt", outfmt]].concat();
        let query = format!(">q0 z\n{}\n{query}", "WCHMYPFNQDERWCHMYPFNQDER");
        try_registered_streams(&words, query.as_bytes(), subject.as_bytes())
    };
    let refusal = |id: &str| format!("a query and a subject record have the Seq-id {id} under");
    let refused = |streams: &std::collections::BTreeMap<u32, Vec<u8>>, id: &str| {
        let messages = text(&streams[&STREAM_DIAGNOSTICS]);
        assert!(messages.contains(&refusal(id)), "{messages}");
    };
    let own_11 = run(&versioned, "11").unwrap();
    let archive = text(&own_11[&STREAM_CUSTOM]);
    assert_eq!(
        archive.matches("Blast4-archive ::= {").count(),
        2,
        "{archive}"
    );
    for stream in [0, 6, 7] {
        assert!(own_11.get(&stream).is_none_or(Vec::is_empty), "{stream}");
    }
    refused(&own_11, "gb|AAA00001.1|");

    let table = run(&unversioned, "6").unwrap();
    for stream in [6, 7] {
        let table = text(&table[&stream]);
        for row in [
            "AAA00001\tAAA00001\t100.000\t55\t",
            "AAA00001\tAAA00001.1\t100.000\t50\t",
        ] {
            assert!(table.contains(row), "{stream}: {table}");
        }
    }
    assert!(table.get(&STREAM_ARCHIVE).is_none_or(Vec::is_empty));
    refused(&table, "gb|AAA00001|");
    let error = run(&unversioned, "11").unwrap_err();
    assert!(error.contains(&refusal("gb|AAA00001|")), "{error}");
}

/// LOSAT's refusal in `program` of the subjects `ref|NP_000001|` and `ref|NP_000001.1|`, one of
/// them without a title.
fn untitled_pair_refusal(program: &str) -> String {
    format!(
        "two subject records have the accession of ref|NP_000001.1| with and without a version \
         under -parse_deflines, one of them without a title (NCBI BLAST+'s reports make one and \
         may then show one record in the other's place); this is not supported by LOSAT's {}",
        program.to_uppercase()
    )
}

/// The same pair in a run of a file query, which has the subject handle alone: the untitled one is
/// refused in the run's outfmt 0 and in an own format that makes titles, and runs in a table; the
/// titled one runs. TBLASTN writes both, each hit as the record that was hit: the lines of its
/// pairwise report that name a subject are those of NCBI BLAST+ 2.17.0 (2027-01-01) for the same
/// search with ids that do not match (NP_000002.1, and NP_000007.1, for NP_000001.1), that id put
/// back (`tests/fixtures/tblastn_own_records/pssm.pair.subj`).
#[test]
fn an_untitled_weak_pair_of_a_file_query_fails_the_outputs_that_make_titles() {
    use super::tests::try_registered_streams;
    let file = |name: &str| {
        let path = losat_dir().join("tests/fixtures").join(name);
        path.to_string_lossy().into_owned()
    };
    let (pssm, msa) = (file("pssm/q1b_gi.asn"), file("msa/ps6_b_db_0.aln"));
    // The codons of the PSSM's query.
    let nucleotides =
        "ATGGTGCTGTCTCCTGCCGACAAGACCAACGTCAAGGCCGCCTGGGGTAAGGTCGGCGCGCACGCTGGCGAGTATGGTGCGGAGGCCCTG";
    let protein = "MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHG";
    for (program, option, query, letters) in [
        ("psiblast", "-in_pssm", &pssm, protein),
        ("psiblast", "-in_msa", &msa, protein),
        ("tblastn", "-in_pssm", &pssm, nucleotides),
    ] {
        let words = [program, option, query, "-subject", "s", "-parse_deflines"];
        let run = |outfmt: &str, title: &str| {
            let subject = format!(">NP_000001 x\n{letters}\n>NP_000001.1{title}\n{letters}\n");
            let own = ["-outfmt", outfmt];
            let own = if outfmt == "0" { &[][..] } else { &own };
            try_registered_streams(&[&words[..], own].concat(), b"", subject.as_bytes())
        };
        if program == "tblastn" {
            for (title, report) in [("", "untitled.out"), (" y", "titled.out")] {
                let names = |report: &[u8]| -> Vec<String> {
                    let named = |line: &&str| line.trim_start_matches('>').starts_with("NP_");
                    let report = text(report);
                    report.lines().filter(named).map(str::to_string).collect()
                };
                let ncbi = std::fs::read(file("tblastn_own_records/pssm.pair.subj/") + report);
                let expected = names(&ncbi.unwrap());
                assert_eq!(expected.len(), 4, "{report}: {expected:?}");
                for outfmt in ["0", "5", "6"] {
                    let context = format!("{program} {option} -outfmt {outfmt} {report}");
                    let streams =
                        run(outfmt, title).unwrap_or_else(|error| panic!("{context}: {error}"));
                    assert_eq!(names(&streams[&0]), expected, "{context}");
                    // The archive alone fails: LOSAT's TBLASTN has none of a PSSM query.
                    let signal = [STREAM_ARCHIVE, STREAM_DIAGNOSTICS].map(u32::to_le_bytes);
                    assert_eq!(
                        streams.get(&STREAM_DISCARD),
                        Some(&signal.concat()),
                        "{context}"
                    );
                    let messages = text(&streams[&STREAM_DIAGNOSTICS]);
                    assert!(
                        messages.contains("output format 11 with -in_pssm is not supported"),
                        "{context}: {messages}"
                    );
                }
            }
            continue;
        }
        let refusal = untitled_pair_refusal(program);
        for outfmt in ["0", "5"] {
            let context = format!("{program} {option} -outfmt {outfmt}");
            let error = run(outfmt, "").expect_err(&context);
            assert!(error.contains(&refusal), "{context}: {error}");
            let streams = run(outfmt, " y").unwrap_or_else(|error| panic!("{context}: {error}"));
            assert!(!streams[&0].is_empty(), "{context}");
        }
        let context = format!("{program} {option} -outfmt 6");
        let streams = run("6", "").unwrap_or_else(|error| panic!("{context}: {error}"));
        assert!(streams.get(&0).is_none_or(Vec::is_empty), "{context}");
        let messages = text(&streams[&STREAM_DIAGNOSTICS]);
        assert!(messages.contains(&refusal), "{context}: {messages}");
    }
}

/// The subjects of a psiblast run of the library (`library_pssm`): records, or the BLAST database
/// of `-db`.
enum Target<'a> {
    Subject(&'a [u8]),
    Database(&'a str),
}

/// The file of `-out_pssm` that the library's run of psiblast's `options` (outfmt 0, `-out_pssm`
/// added) writes for `query` against `target`: the CLI's PSSM file of the argv, of a run without
/// the archive (the adapter's runs before line WUX's WUX-3 W1a).
fn library_pssm(options: &[&str], query: &[u8], target: Target) -> String {
    use losat::api::{read_fasta, validate, Inputs, Program, Role};
    let folder = std::env::temp_dir().join(format!("wux3-library-pssm-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    let file = folder.join("r.pssm");
    let argv = [options, &["-out_pssm", file.to_str().unwrap()][..]].concat();
    let search = validate(Program::Psiblast, &argv).unwrap();
    let queries = read_fasta(Program::Psiblast, Role::Query, query).unwrap();
    let subjects = match target {
        Target::Subject(bytes) => read_fasta(Program::Psiblast, Role::Subject, bytes).unwrap(),
        Target::Database(_) => Vec::new(),
    };
    let inputs = match target {
        Target::Subject(_) => Inputs::new(&queries, &subjects),
        Target::Database(name) => Inputs::database(&queries, name),
    };
    let mut report = Vec::new();
    losat::api::run(
        &search,
        inputs,
        &mut [("0", &mut report)],
        &mut std::io::sink(),
    )
    .unwrap();
    let bytes = std::fs::read_to_string(&file).unwrap();
    std::fs::remove_dir_all(&folder).unwrap();
    assert!(bytes.starts_with("PssmWithParameters ::= {"), "{bytes}");
    bytes
}

// psiblast's rounds (line WUX's WUX-3 W1a, D-42-1): the run's own search writes the PSSM file of
// `-out_pssm`, the one the CLI's run of the argv writes, whatever the archive does (it shares that
// search, and its run alone writes no file of the run), as the adapter's runs without the archive did
// (`library_pssm`). On `-db` (the database and query of rows `db.ps15b4.f.tk.it3.*`), NCBI's
// archive of the rounds is written, the CLI's `-outfmt 11` of the argv (stream 13 == its stream 4),
// and that run's PSSM file is the same. With `-subject`, NCBI's archive of round 2, a PSSM search,
// ends with its error (`ARCHIVE_ROUND_2_ERR` of `run::tests`), so the archive is discarded and its
// error is the CLI's `-outfmt 11` error of the argv; the CLI's run of `-outfmt 11` ends there with
// the PSSM of the first round (NCBI's own end), so it is no reference of the run's PSSM file.
#[test]
fn psiblast_rounds_write_the_cli_s_pssm_and_the_archive_s_error() {
    let rounds = ["-num_iterations", "3"];
    let pssm = |streams: &BTreeMap<u32, Vec<u8>>| run_files(streams).unwrap_or_default();
    let query = "tests/fasta/psiblast/tk.faa";
    let database = "tests/db_search/paja";
    let words = [
        &["psiblast", "-db", database, "-query", "q"][..],
        &rounds,
        &["-out_pssm", "r.pssm"],
    ]
    .concat();
    let (result, streams) = database_run(&words, query);
    result.unwrap();
    let own_11 = [&words[..], &["-outfmt", "11"]].concat();
    let (result, cli) = database_run(&own_11, query);
    result.unwrap();
    assert_eq!(signals(&streams), []);
    let archive = streams.get(&STREAM_ARCHIVE).cloned().unwrap_or_default();
    assert!(archive.starts_with(b"Blast4-archive ::= {"));
    assert!(cli.get(&4) == Some(&archive), "{}", text(&archive));
    let absolute = losat_dir().join(database).to_string_lossy().into_owned();
    let file = library_pssm(&rounds, &read(query), Target::Database(&absolute));
    assert_eq!(pssm(&streams), [("r.pssm".to_string(), file)], "-db");
    assert_eq!(pssm(&streams), pssm(&cli), "the PSSM file of -outfmt 11");

    let (query, subject) = (input("arch_bp_q.faa"), input("arch_bp_s.faa"));
    let words = [
        &["psiblast", "-query", "q", "-subject", "s"][..],
        &rounds,
        &["-out_pssm", "r.pssm"],
    ]
    .concat();
    let ((streams, _), result) = with_own_11(&words, &query, &subject);
    let error = result.unwrap_err();
    assert_eq!(signals(&streams), [(STREAM_ARCHIVE, STREAM_DIAGNOSTICS)]);
    let on_3 = text(&streams[&STREAM_DIAGNOSTICS]);
    assert!(on_3.ends_with(&error), "{on_3}\n{error}");
    let file = library_pssm(&rounds, &query, Target::Subject(&subject));
    assert_eq!(pssm(&streams), [("r.pssm".to_string(), file)], "-subject");
}

/// `words` with its `-outfmt` value `number` (added where it has none).
fn with_outfmt<'w>(words: &[&'w str], number: &'w str) -> Vec<&'w str> {
    match words.iter().position(|word| *word == "-outfmt") {
        Some(at) => {
            let mut words = words.to_vec();
            words[at + 1] = number;
            words
        }
        None => [words, &["-outfmt", number][..]].concat(),
    }
}

/// Asserts that the `-db` run `words` (`database_run` of the query file `query`), whose archive
/// shares a psiblast search of rounds with the formats before it, writes the CLI's archive of the
/// argv (stream 13 == stream 4 of its own `-outfmt 11`), discards nothing, and writes 0, 6 and 7 as
/// that run does, whose archive, first in its search, shares none of theirs. Gives the standard
/// error (stream 3) of the run and of that one, which hold the same lines: the archive's run alone
/// adds only what the CLI's run of its `-outfmt 11` posts (D-M2097-3).
fn joined_archive_is_the_cli_s(words: &[&str], query: &str) -> [String; 2] {
    let (streams, cli) = joined_archive_and_reports_are_the_cli_s(words, query);
    let on_3 = [&streams, &cli].map(|run| {
        run.get(&STREAM_DIAGNOSTICS)
            .map(|bytes| text(bytes))
            .unwrap_or_default()
    });
    let [lines, cli_lines] = on_3.each_ref().map(|text| {
        let mut lines: Vec<&str> = text.split_inclusive('\n').collect();
        lines.sort_unstable();
        lines
    });
    assert_eq!(lines, cli_lines, "{words:?}: stream 3");
    on_3
}

/// `joined_archive_is_the_cli_s` without stream 3, which holds the posts of the argv's own format;
/// returns both runs' streams.
fn joined_archive_and_reports_are_the_cli_s(words: &[&str], query: &str) -> Pair {
    let (result, streams) = database_run(words, query);
    result.unwrap();
    let (result, cli) = database_run(&with_outfmt(words, "11"), query);
    result.unwrap();
    assert_eq!(signals(&streams), [], "{words:?}");
    let archive = streams.get(&STREAM_ARCHIVE).cloned().unwrap_or_default();
    assert!(archive.starts_with(b"Blast4-archive ::= {"), "{words:?}");
    assert!(
        cli.get(&4) == Some(&archive),
        "{words:?}\n{}",
        text(&archive)
    );
    for stream in [0, 6, 7] {
        assert!(streams.contains_key(&stream), "{words:?}: stream {stream}");
        assert!(
            streams.get(&stream) == cli.get(&stream),
            "{words:?}: stream {stream}\n{}",
            text(&streams[&stream])
        );
    }
    (streams, cli)
}

// Line WUX's merge of #2097 (line PSIR, D-M2097-2): the Web's archive (stream 13) that shares a
// psiblast search with 0, 6 and 7, or with the argv's organism report, ends as the
// library's joined archive does (`archive_end`): whole where its reads are those of its own run
// (the database and query of `psiblast_archive_join.rs`'s joined case N1a); where the round driver
// stops it (`ArchiveDiverged`: the PSSM of round 2 reads OID 6 through the first format's prefetch,
// `WEAK` there; after 0, 6 and 7, and after the organism report with `-out_pssm`), and where the
// rule refuses it the search (`ArchiveShare::Alone`: the organism report at one round that saves
// its PSSM, whose reads of `APART`'s databases there post what the archive's own do not; stopped
// before the search), its run alone writes the rest; each is the CLI's `-outfmt 11` of the argv, and
// 0, 6 and 7 are as without the archive in their search.
#[test]
fn psiblast_joined_archive_is_the_cli_s_where_it_stays_whole_or_runs_alone() {
    let whole = [
        "psiblast",
        "-db",
        "tests/db_search/paja",
        "-query",
        "q",
        "-num_iterations",
        "2",
        "-inclusion_ethresh",
        "5",
        "-max_target_seqs",
        "2",
    ];
    let [on_3, cli] = joined_archive_is_the_cli_s(&whole, "tests/fasta/psiblast/ps5_pk.faa");
    assert_eq!(on_3, cli);
    let weak = [
        "psiblast",
        "-db",
        "tests/db_search/ids/pweak_r_v5",
        "-query",
        "q",
        "-num_iterations",
        "2",
        "-max_target_seqs",
        "1",
    ];
    let query = "tests/db_search/ids/pweak_r_q3.faa";
    let [on_3, cli] = joined_archive_is_the_cli_s(&weak, query);
    assert_eq!(on_3, cli);
    let organisms = [&weak[..], &["-out_pssm", "r.pssm", "-outfmt", "18"]].concat();
    let [on_3, cli] = joined_archive_is_the_cli_s(&organisms, query);
    assert_eq!(on_3, cli);
    let databases = ["w0", "w1"].map(|name| {
        let path = losat_dir().join("tests/db_search/psiblast_line_apart");
        path.join(name).to_string_lossy().into_owned()
    });
    let alone = [
        "psiblast",
        "-db",
        &databases.join(" "),
        "-query",
        "q",
        "-num_iterations",
        "1",
        "-inclusion_ethresh",
        "1e-60",
        "-save_pssm_after_last_round",
        "-out_ascii_pssm",
        "r.pssm",
        "-outfmt",
        "18",
    ];
    let query = "tests/db_search/psiblast_line_apart/w_q.faa";
    joined_archive_and_reports_are_the_cli_s(&alone, query);
}

// Review of #2426, L2: what the run alone of a joined archive (`ArchiveShare::Alone`, as above)
// posts is on stream 3, as the CLI's `-outfmt 11` of the argv posts it: the query's title has the
// byte 0x81, which the archive's writer posts (803.7) with the archive's own path, so no other
// format of the search writes those lines. They come after the search's lines, where the CLI's run
// has them among them (`Diagnostics`: each format adds its own in the search's order).
#[test]
fn psiblast_joined_archives_own_run_posts_on_stream_3() {
    let words = [
        "psiblast",
        "-db",
        "tests/db_search/ids/pweak_r_v5",
        "-query",
        "q",
        "-num_iterations",
        "2",
        "-out_pssm",
        "r.pssm",
        "-outfmt",
        "18",
    ];
    let [posts, _] = joined_archive_is_the_cli_s(&words, "tests/db_search/apost/p3bad.faa");
    assert!(
        posts.contains("Error: (803.7) [psiblast] Blast4-archive."),
        "{posts}"
    );
    assert!(posts.contains("\nBad char [0x81] in string at "), "{posts}");
}

// Line WUX's merge of #2097 (D-M2097-2, D-42-1): the Web's archive that shares the psiblast search
// of `-subject` at rounds fails alone at round 2 (`ArchiveEnd::Failed`, row
// `db.ps15b.subj.tk.it2.11`): discarded, with the CLI's `-outfmt 11` error of the argv on stream 3,
// and 0, 6 and 7 as the library's run of each format alone.
#[test]
fn psiblast_joined_archive_of_a_subject_fails_alone_at_round_2() {
    let query = read("tests/fasta/psiblast/tk.faa");
    let subject = read("tests/fasta/psiblast/ps5_subj_two.faa");
    let words = [
        "psiblast",
        "-query",
        "q",
        "-subject",
        "s",
        "-num_iterations",
        "2",
    ];
    let ((streams, _), result) = with_own_11(&words, &query, &subject);
    let error = result.unwrap_err();
    assert_eq!(signals(&streams), [(STREAM_ARCHIVE, STREAM_DIAGNOSTICS)]);
    let on_3 = text(&streams[&STREAM_DIAGNOSTICS]);
    assert!(on_3.ends_with(&error), "{on_3}\n{error}");
    use losat::api::{read_fasta, validate, Inputs, Program, Role};
    let search = validate(Program::Psiblast, &["-num_iterations", "2"]).unwrap();
    let queries = read_fasta(Program::Psiblast, Role::Query, &query).unwrap();
    let subjects = read_fasta(Program::Psiblast, Role::Subject, &subject).unwrap();
    let inputs = Inputs::new(&queries, &subjects).named("q", "s");
    for format in ["0", "6", "7"] {
        let mut own = Vec::new();
        losat::api::run(
            &search,
            inputs,
            &mut [(format, &mut own)],
            &mut std::io::sink(),
        )
        .unwrap();
        assert!(!own.is_empty(), "outfmt {format}");
        let stream: u32 = format.parse().unwrap();
        assert!(
            streams.get(&stream) == Some(&own),
            "stream {stream}\n{}",
            text(streams.get(&stream).map_or(&[][..], Vec::as_slice))
        );
    }
}

/// The result of `run` of the `-in_pssm` search `words` (query handle 0), whose words starting with
/// `tests/` name files of `LOSAT/`, on the subject records of `subject` (`-subject`; subject handle
/// 0 for `-db`), and the bytes emitted on each stream.
fn pssm_run(
    words: &[&str],
    subject: Option<&[u8]>,
) -> (Result<(), String>, BTreeMap<u32, Vec<u8>>) {
    let dir = losat_dir();
    let words: Vec<String> = words
        .iter()
        .map(|word| match word.starts_with("tests/") {
            true => dir.join(word).to_string_lossy().into_owned(),
            false => word.to_string(),
        })
        .collect();
    let words: Vec<&str> = words.iter().map(String::as_str).collect();
    let program = Program::parse(words[0]).unwrap();
    let loaders = data_loaders(&words).unwrap();
    let subject = subject.map_or(0, |bytes| {
        crate::store::register(words[0], 1, loaders, false, bytes)
            .unwrap()
            .0
    });
    crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
    let result = crate::store::with_inputs(
        program,
        0,
        subject,
        &words,
        Some(loaders),
        |queries, end, subjects, ids| run_with_ids(&words, queries, end, subjects, ids),
    );
    if subject != 0 {
        crate::store::release(subject).unwrap();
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
    super::subject_scores_tests::assert_the_scores_follow_the_records(&streams);
    (result.unwrap(), streams)
}

/// The report and the standard error of the library's run (`losat::api::run`) of the `-in_pssm`
/// search of `program` with the PSSM file `pssm` (of `LOSAT/`) against `target`, in the format
/// `outfmt` alone: the CLI's run of the argv with that `-outfmt` (a `-subject` named `s`).
fn library_pssm_search(
    program: losat::api::Program,
    pssm: &std::path::Path,
    target: Target,
    outfmt: &str,
) -> (Vec<u8>, Vec<u8>) {
    use losat::api::{read_fasta, validate, Inputs, Role};
    let search = validate(program, &[] as &[&str]).unwrap();
    let subjects = match target {
        Target::Subject(bytes) => read_fasta(program, Role::Subject, bytes).unwrap(),
        Target::Database(_) => Vec::new(),
    };
    let inputs = match target {
        Target::Subject(_) => Inputs::pssm(pssm, &subjects).named("q", "s"),
        Target::Database(name) => Inputs::pssm_database(pssm, name),
    };
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    losat::api::run(
        &search,
        inputs,
        &mut [(outfmt, &mut report)],
        &mut diagnostics,
    )
    .unwrap();
    (report, diagnostics)
}

/// Asserts that the default run of the `-in_pssm` search `words` (`pssm_run`), whose archive LOSAT
/// refuses for the argv, is the CLI's run of the argv, with its archive discarded and the error of
/// the argv's own `-outfmt 11` on stream 3 (D-W1a-6), and returns that error. `library` gives the
/// CLI's report and standard error of the argv for a format number (`library_pssm_search`).
fn archive_refused_alone(
    words: &[&str],
    subject: Option<&[u8]>,
    library: impl Fn(&str) -> (Vec<u8>, Vec<u8>),
) -> String {
    let (result, streams) = pssm_run(words, subject);
    result.unwrap();
    let own_11 = [words, &["-outfmt", "11"][..]].concat();
    let (result, cli) = pssm_run(&own_11, subject);
    let error = result.unwrap_err();
    assert!(
        !cli.contains_key(&4) && !cli.contains_key(&STREAM_ARCHIVE),
        "{own_11:?}"
    );
    assert!(
        !streams.contains_key(&STREAM_ARCHIVE),
        "{words:?}: stream 13"
    );
    assert_eq!(
        signals(&streams),
        [(STREAM_ARCHIVE, STREAM_DIAGNOSTICS)],
        "{words:?}"
    );
    for format in ["0", "6", "7"] {
        let (report, _) = library(format);
        assert!(!report.is_empty(), "{words:?}: outfmt {format}");
        let stream: u32 = format.parse().unwrap();
        assert!(
            streams.get(&stream) == Some(&report),
            "{words:?}: stream {format}\n{}",
            text(streams.get(&stream).map_or(&[][..], Vec::as_slice))
        );
    }
    let (_, stderr) = library("0");
    assert_eq!(
        text(&streams[&STREAM_DIAGNOSTICS]),
        format!("{}Error: {error}\n", text(&stderr)),
        "{words:?}: stream 3"
    );
    error
}

// Line WUX's WUX-3 W1a-6 (D-W1a-6): an archive that LOSAT refuses for the argv before the search
// fails alone, as an archive whose report fails in its middle does (D-42-1): tblastn's `-in_pssm`
// (`check_limits`, item PS15b of line PS: NCBI's tblastn crashes), whose default run is the CLI's
// run of the argv (outfmt 0, 6 and 7; status 0), with the archive discarded and its error on
// stream 3; the argv's own `-outfmt 11` still fails with the refusal, as the CLI does (v-abi
// psiblast.test.ts, browser psiblast-ui.spec.ts: the run failed as a whole).
#[test]
fn tblastn_in_pssm_runs_without_its_refused_archive() {
    let pssm = "tests/fixtures/pssm/q1b_gi.asn";
    let subject = read("tests/fasta/psiblast/q1b_gi_nt.fna");
    let words = ["tblastn", "-in_pssm", pssm, "-subject", "s"];
    let path = losat_dir().join(pssm);
    let error = archive_refused_alone(&words, Some(&subject), |outfmt| {
        library_pssm_search(
            losat::api::Program::Tblastn,
            &path,
            Target::Subject(&subject),
            outfmt,
        )
    });
    assert!(
        error.contains("output format 11 with -in_pssm is not supported by LOSAT's TBLASTN"),
        "{error}"
    );
}

// psiblast's `-in_pssm` with `-db` and a PSSM of frequency ratios only without its rpsdbparams
// (`check_in_pssm_options`; rows `db.ps15b.rej.ratio.noparams.*`: NCBI's archive stops at the
// matrix name): the default run is the CLI's run of the argv, without its archive (D-W1a-6).
#[test]
fn psiblast_in_pssm_runs_without_its_refused_archive() {
    use std::io::Read as _;
    let folder = std::env::temp_dir().join(format!("wux3-w1a6-pssm-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    let pssm = folder.join("ratio_noparams.asn");
    let mut bytes = Vec::new();
    flate2::read::GzDecoder::new(&read("tests/fixtures/pssm/ps5_ratio30_noparams.asn.gz")[..])
        .read_to_end(&mut bytes)
        .unwrap();
    std::fs::write(&pssm, bytes).unwrap();
    let database = "tests/db_search/paja";
    let pssm_word = pssm.to_str().unwrap();
    let words = ["psiblast", "-in_pssm", pssm_word, "-db", database];
    let absolute = losat_dir().join(database).to_string_lossy().into_owned();
    let error = archive_refused_alone(&words, None, |outfmt| {
        library_pssm_search(
            losat::api::Program::Psiblast,
            &pssm,
            Target::Database(&absolute),
            outfmt,
        )
    });
    std::fs::remove_dir_all(&folder).unwrap();
    assert!(
        error.contains("rpsdbparams in the archive of -outfmt 11"),
        "{error}"
    );
}

/// The PHI-BLAST pattern file of the run tests (`LOSAT/tests/fixtures/phi`, the rows `db.phi.*`).
const PHI_PATTERN: &str = "tests/fixtures/phi/ploop.pat";

/// The library's run (`losat::api::run`) of psiblast's `options` with the PHI-BLAST pattern of
/// the file bytes `pattern` (`Inputs::phi_pattern`), the FASTA query `query` and the subjects
/// `target`, in the format `outfmt` alone: the report or the error, and the standard error. The
/// library reads the bytes as the command line reads the file of `-phi_pattern`, so this is the
/// CLI's run of the argv with that `-outfmt` (a `-subject` named `s`).
fn library_phi_search(
    options: &[&str],
    pattern: &[u8],
    query: &[u8],
    target: Target,
    outfmt: &str,
) -> (Result<Vec<u8>, String>, Vec<u8>) {
    use losat::api::{read_fasta, validate, Inputs, Program, Role};
    let search = validate(Program::Psiblast, options).unwrap();
    let queries = read_fasta(Program::Psiblast, Role::Query, query).unwrap();
    let subjects = match target {
        Target::Subject(bytes) => read_fasta(Program::Psiblast, Role::Subject, bytes).unwrap(),
        Target::Database(_) => Vec::new(),
    };
    let inputs = match target {
        Target::Subject(_) => Inputs::new(&queries, &subjects).named("q", "s"),
        Target::Database(name) => Inputs::database(&queries, name),
    }
    .phi_pattern(pattern);
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    let result = losat::api::run(
        &search,
        inputs,
        &mut [(outfmt, &mut report)],
        &mut diagnostics,
    );
    let result = match result {
        Ok(_) => Ok(report),
        Err(error) => Err(error.to_string_lossy().into_owned()),
    };
    (result, diagnostics)
}

/// Asserts that the default run's `streams` of the `-phi_pattern` search `words` are the CLI's
/// runs of the argv (`library`: the report or error and the standard error of a format number):
/// outfmt 0, 6 and 7, and the archive (stream 13) the CLI's `-outfmt 11` of the argv, with the
/// standard error of its outfmt 0 on stream 3 and nothing discarded.
fn phi_run_is_the_cli_s(
    words: &[&str],
    streams: &BTreeMap<u32, Vec<u8>>,
    library: impl Fn(&str) -> (Result<Vec<u8>, String>, Vec<u8>),
) {
    for format in ["0", "6", "7"] {
        let (report, _) = library(format);
        let report = report.unwrap_or_else(|error| panic!("{words:?}: outfmt {format}: {error}"));
        assert!(!report.is_empty(), "{words:?}: outfmt {format}");
        let stream: u32 = format.parse().unwrap();
        assert!(
            streams.get(&stream) == Some(&report),
            "{words:?}: stream {format}\n{}",
            text(streams.get(&stream).map_or(&[][..], Vec::as_slice))
        );
    }
    let (archive, _) = library("11");
    let archive = archive.unwrap_or_else(|error| panic!("{words:?}: outfmt 11: {error}"));
    assert!(!archive.is_empty(), "{words:?}: outfmt 11");
    assert!(
        streams.get(&STREAM_ARCHIVE) == Some(&archive),
        "{words:?}: stream 13\n{}",
        text(streams.get(&STREAM_ARCHIVE).map_or(&[][..], Vec::as_slice))
    );
    assert_eq!(signals(streams), [], "{words:?}");
    let (_, stderr) = library("0");
    assert_eq!(
        text(
            streams
                .get(&STREAM_DIAGNOSTICS)
                .map_or(&[][..], Vec::as_slice)
        ),
        text(&stderr),
        "{words:?}: stream 3"
    );
}

/// Asserts that the HSP records of the `-phi_pattern` search `words` (stream 1) name the pattern
/// occurrence of each HSP of its PHI-BLAST round as the library's records do
/// (`HspRecord::occurrence`, by `index`), and none in its other rounds: the Web's page shows a
/// description table per occurrence, as NCBI's outfmt 0 does (abi_v2.md §8).
fn phi_records_name_the_occurrences(
    words: &[&str],
    streams: &BTreeMap<u32, Vec<u8>>,
    options: &[&str],
    pattern: &[u8],
    query: &[u8],
    database: &str,
) {
    use losat::api::{read_fasta, validate, Inputs, Program, Role};
    let search = validate(Program::Psiblast, options).unwrap();
    let queries = read_fasta(Program::Psiblast, Role::Query, query).unwrap();
    let inputs = Inputs::database(&queries, database).phi_pattern(pattern);
    let outcome = losat::api::run_collect(&search, inputs, &["6"]).unwrap();
    let expected: Vec<String> = outcome
        .hsps
        .iter()
        .map(|hsp| match hsp.occurrence {
            Some(occurrence) => format!("{} {occurrence}", hsp.index),
            None => format!("{} -", hsp.index),
        })
        .collect();
    let records =
        String::from_utf8(streams.get(&STREAM_HITS).cloned().unwrap_or_default()).unwrap();
    let field = |record: &str, name: &str| {
        let key = format!("\"{name}\":");
        record.find(&key).map(|at| {
            let rest = &record[at + key.len()..];
            rest[..rest.find([',', '}']).unwrap()].to_owned()
        })
    };
    let given: Vec<String> = records
        .lines()
        .map(|record| {
            let index = field(record, "index").unwrap();
            format!(
                "{index} {}",
                field(record, "occurrence").unwrap_or_else(|| "-".into())
            )
        })
        .collect();
    assert_eq!(given, expected, "{words:?}: the records' occurrences");
    assert!(
        expected.iter().any(|line| line.ends_with(" 2")),
        "{words:?}: the query has two occurrences with HSPs"
    );
    // Each record of an occurrence gives the positions of all the query's occurrences, those that
    // outfmt 0 writes (`Significant alignments for pattern occurrence N at position P`).
    let text = String::from_utf8(streams.get(&0).cloned().unwrap_or_default()).unwrap();
    let written: Vec<&str> = text
        .lines()
        .filter_map(|line| line.strip_prefix("Significant alignments for pattern occurrence "))
        .map(|rest| rest.split_once(" at position ").unwrap().1)
        .collect();
    assert_eq!(
        written,
        ["20", "209"],
        "{words:?}: the occurrences of outfmt 0"
    );
    let positions = format!("\"occurrences\":[{}]", written.join(","));
    for record in records.lines() {
        assert_eq!(
            record.contains(&positions),
            field(record, "occurrence").is_some(),
            "{words:?}: {record}"
        );
    }
}

// Line WUX's WUX-WEB-PHI: psiblast's PHI-BLAST search (`-phi_pattern`, line PS's PS8a) on LOSAT
// Web. The run reads the pattern file from its working directory as it reads `-in_pssm` and
// `-in_msa` (the engine's reader of the command line, `BlastpArgs::check_options`), so the default
// run of a `-db` search (rows `db.phi.*`: `paja`, `tk.faa`, `ploop.pat`; one round and three) and
// of a `-subject` search (row `db.phi.subj.0`) is the CLI's run of the argv: outfmt 0, 6 and 7 and
// the archive (the CLI's `-outfmt 11`: PHI-BLAST's round as its pairwise report, then the archives
// of the later rounds). The argv's own `-outfmt 13` is the CLI's master file and side files of
// `-out results`, in the ZIP archive of stream 4.
#[test]
fn psiblast_phi_pattern_runs_as_the_cli_does() {
    let query = "tests/fasta/psiblast/tk.faa";
    let database = "tests/db_search/paja";
    let absolute = losat_dir().join(database).to_string_lossy().into_owned();
    let pattern = read(PHI_PATTERN);
    for rounds in ["1", "3"] {
        let options = ["-num_iterations", rounds];
        let words = [
            &["psiblast", "-db", database, "-query", "q"][..],
            &["-phi_pattern", PHI_PATTERN],
            &options,
        ]
        .concat();
        validate(&words).unwrap_or_else(|error| panic!("{words:?}: {error}"));
        let (result, streams) = database_run(&words, query);
        result.unwrap_or_else(|error| panic!("{words:?}: {error}"));
        phi_run_is_the_cli_s(&words, &streams, |outfmt| {
            library_phi_search(
                &options,
                &pattern,
                &read(query),
                Target::Database(&absolute),
                outfmt,
            )
        });
        phi_records_name_the_occurrences(
            &words,
            &streams,
            &options,
            &pattern,
            &read(query),
            &absolute,
        );
    }

    let (query_bytes, subject) = (read(query), read("tests/fasta/psiblast/ps5_subj_two.faa"));
    let pattern_path = losat_dir().join(PHI_PATTERN).to_string_lossy().into_owned();
    let options = ["-num_iterations", "1"];
    let words = [
        &["psiblast", "-query", "q", "-subject", "s"][..],
        &["-phi_pattern", &pattern_path],
        &options,
    ]
    .concat();
    validate(&words).unwrap_or_else(|error| panic!("{words:?}: {error}"));
    let (result, streams) = run_on(&words, &query_bytes, &subject);
    result.unwrap_or_else(|error| panic!("{words:?}: {error}"));
    phi_run_is_the_cli_s(&words, &streams, |outfmt| {
        library_phi_search(
            &options,
            &pattern,
            &query_bytes,
            Target::Subject(&subject),
            outfmt,
        )
    });

    // The argv's own `-outfmt 13` and `14`: the CLI's run of the argv with `-out results` (the
    // library's `run_to_file`), whose master file names its side files `results_<n>.json` (13) or
    // `results_<n>.xml` (14).
    for (format, extension) in [("13", "json"), ("14", "xml")] {
        let words = [
            &["psiblast", "-db", database, "-query", "q"][..],
            &["-phi_pattern", PHI_PATTERN, "-num_iterations", "1"],
            &["-outfmt", format],
        ]
        .concat();
        let (result, streams) = database_run(&words, query);
        result.unwrap_or_else(|error| panic!("{words:?}: {error}"));
        let folder =
            std::env::temp_dir().join(format!("wux-web-phi-{format}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&folder);
        std::fs::create_dir_all(&folder).unwrap();
        let out = folder.join("results");
        {
            use losat::api::{read_fasta, validate, Inputs, Program, Role};
            let search = validate(Program::Psiblast, &["-num_iterations", "1"]).unwrap();
            let queries = read_fasta(Program::Psiblast, Role::Query, &query_bytes).unwrap();
            let inputs = Inputs::database(&queries, &absolute).phi_pattern(&pattern);
            losat::api::run_to_file(&search, inputs, format, &out, &mut std::io::sink()).unwrap();
        }
        let prefix = format!("{}/", folder.to_string_lossy());
        let mut expected = Vec::new();
        for n in 1.. {
            let side = folder.join(format!("results_{n}.{extension}"));
            let Ok(bytes) = std::fs::read(&side) else {
                break;
            };
            expected.push((format!("results_{n}.{extension}"), text(&bytes)));
        }
        assert!(!expected.is_empty(), "{words:?}: side files");
        let master = text(&std::fs::read(&out).unwrap()).replace(&prefix, "");
        expected.push((master_name(SIDE_FILE_BASE, format.parse().unwrap()), master));
        std::fs::remove_dir_all(&folder).unwrap();
        let files: Vec<(String, String)> = crate::zip::read(&streams[&STREAM_CUSTOM])
            .into_iter()
            .map(|(name, bytes)| (text(&name), text(&bytes)))
            .collect();
        assert_eq!(files, expected, "{words:?}: stream 4");
    }
}

// Line WUX's WUX-PHI-QIDX (decisions D-78-Q1 and D-78-Q2): a record without letters before a
// query joins its PHI-BLAST batch, whose results NCBI's reports name by that record (rows
// `db.phi.e1.*`: `Query= e1 empty`, `Length=0`, outfmt 6's `qseqid` e1). The HSP records (stream
// 1) are under it as the library's records are (`HspRecord::q_idx`), with its length (0: null),
// and so are the values of their subjects (stream 15), whose Query Cover has no value there: null,
// with the text `N/A`, as NCBI's tabular writes `qcovs` of these subjects. At the default E value
// the batch has HSPs (`db.phi.e1.10f`: 27 rows of e1; with `-evalue 1e-3`, `db.phi.e1.0`, none).
#[test]
fn a_phi_batch_s_records_and_values_are_under_its_first_query() {
    use losat::api::{read_fasta, validate, Inputs, Program, Role};
    let query = "tests/fasta/psiblast/ps8_e1_q3.faa";
    let database = "tests/db_search/paja";
    let pattern = "tests/fixtures/phi/c2c.pat";
    let options = ["-num_iterations", "1"];
    let words = [
        &["psiblast", "-db", database, "-query", "q"][..],
        &["-phi_pattern", pattern],
        &options,
    ]
    .concat();
    let (result, streams) = database_run(&words, query);
    result.unwrap_or_else(|error| panic!("{words:?}: {error}"));
    let search = validate(Program::Psiblast, &options).unwrap();
    let queries = read_fasta(Program::Psiblast, Role::Query, &read(query)).unwrap();
    let absolute = losat_dir().join(database).to_string_lossy().into_owned();
    let pattern = read(pattern);
    let inputs = Inputs::database(&queries, &absolute).phi_pattern(&pattern);
    let outcome = losat::api::run_collect(&search, inputs, &["6"]).unwrap();
    let expected: Vec<String> = outcome
        .hsps
        .iter()
        .map(|hsp| {
            let length = (hsp.query_length > 0).then(|| hsp.query_length.to_string());
            format!(
                "{} {} {}",
                hsp.index,
                hsp.q_idx,
                length.as_deref().unwrap_or("null")
            )
        })
        .collect();
    assert!(
        outcome.hsps.iter().any(|hsp| hsp.q_idx == 0)
            && outcome.hsps.iter().all(|hsp| hsp.q_idx != 1),
        "the batch of the record without letters has HSPs, under it"
    );
    let field = |record: &str, name: &str| {
        let key = format!("\"{name}\":");
        let rest = &record[record
            .find(&key)
            .unwrap_or_else(|| panic!("{name}: {record}"))
            + key.len()..];
        rest[..rest.find([',', '}']).unwrap()].to_owned()
    };
    let records = text(&streams[&STREAM_HITS]);
    let given: Vec<String> = records
        .lines()
        .map(|record| {
            format!(
                "{} {} {}",
                field(record, "index"),
                field(record, "q_idx"),
                field(record, "query_length")
            )
        })
        .collect();
    assert_eq!(given, expected, "the records' queries and lengths");
    let pairs = |lines: &str| -> std::collections::BTreeSet<(String, String)> {
        lines
            .lines()
            .map(|line| (field(line, "q_idx"), field(line, "s_idx")))
            .collect()
    };
    let values = text(&streams[&STREAM_SUBJECT_SCORES]);
    assert_eq!(
        pairs(&values),
        pairs(&records),
        "stream 15 follows the records"
    );
    for line in values.lines() {
        let texts = &line[line.find("\"text\":").unwrap() + 7..];
        let (cover, cover_text) = (field(line, "query_cover"), field(texts, "query_cover"));
        if field(line, "q_idx") == "0" {
            assert_eq!((&*cover, &*cover_text), ("null", "\"N/A\""), "{line}");
        } else {
            assert_eq!(cover_text, format!("\"{cover}%\""), "{line}");
        }
    }
}

// `-num_alignments` alone makes outfmt 0 a second search, which cuts the alignments of each pattern
// occurrence on its own: a record has its section where outfmt 0 shows the subject under the record's
// occurrence, whatever it shows of the subject under another (`link_format0`; review 8 of #2242, M2:
// BDT63550.1, the best hit, had none). The rows are those of NCBI BLAST+ 2.17.0's outfmt 0 and 6.
#[test]
#[allow(clippy::type_complexity)]
fn psiblast_phi_pattern_links_outfmt_0_per_occurrence() {
    let expected: [(&str, &[(&str, &str, bool)]); 2] = [
        (
            "1",
            &[("BDT63550.1", "116", true), ("BDT63550.1", "3.9", false)],
        ),
        (
            "2",
            &[
                ("BDT63550.1", "116", true),
                ("BDT63556.1", "3.6", true),
                ("BDT63556.1", "1.3", true),
                ("BDT63556.1", "5.8", true),
                ("BDT63556.1", "4.5", true),
                ("BDT63550.1", "3.9", false),
            ],
        ),
    ];
    for (alignments, rows) in expected {
        let words = [
            &["psiblast", "-db", "tests/db_search/paja", "-query", "q"][..],
            &["-phi_pattern", PHI_PATTERN, "-num_iterations", "1"],
            &["-num_alignments", alignments],
        ]
        .concat();
        let (result, streams) = database_run(&words, "tests/fasta/psiblast/tk.faa");
        result.unwrap_or_else(|error| panic!("{words:?}: {error}"));
        let (records, out0) = (text(&streams[&STREAM_HITS]), text(&streams[&0]));
        let part = |record: &str, name: &str, output: &str| {
            let (_, rest) = record
                .split_once(&format!("\"{name}\":["))
                .unwrap_or(("", ""));
            let (start, end) = rest.split_once(']')?.0.split_once(',')?;
            let (start, end): (usize, usize) = (start.parse().unwrap(), end.parse().unwrap());
            Some(output[start..end].to_owned())
        };
        let out6 = text(&streams[&6]);
        let second = out0
            .find("Significant alignments for pattern occurrence 2 at")
            .unwrap();
        let mut given = Vec::new();
        for record in records.lines() {
            let row = part(record, "out6", &out6).unwrap();
            let columns: Vec<&str> = row.trim_end().split('\t').collect();
            let (subject, bits) = (columns[1].to_owned(), columns[11].trim().to_owned());
            let section = part(record, "out0", &out0);
            let heading = part(record, "out0_subject", &out0);
            assert_eq!(section.is_some(), heading.is_some(), "{words:?}: {record}");
            if let (Some(section), Some(heading)) = (&section, &heading) {
                assert!(heading.contains(&subject), "{words:?}: {heading}");
                let score = section.split_once("Score =").unwrap().1.trim_start();
                assert!(
                    score.starts_with(&format!("{bits} bits")),
                    "{words:?}: {section}"
                );
                assert_eq!(
                    out0.find(section.as_str()).unwrap() > second,
                    record.contains("\"occurrence\":2"),
                    "{words:?}: {record}"
                );
            }
            given.push((subject, bits, section.is_some()));
        }
        let given: Vec<(&str, &str, bool)> = given
            .iter()
            .map(|(subject, bits, shown)| (subject.as_str(), bits.as_str(), *shown))
            .collect();
        assert_eq!(given, rows, "{words:?}");
    }
}

// Line WUX's WUX-WEB-PHI: the argv's own `-outfmt` of a PHI-BLAST search of two rounds (PHI-BLAST's,
// then PSI-BLAST's), each format of psiblast that is neither one of the run's own 0, 6 and 7
// (`phi_run_is_the_cli_s`) nor a set of files of `-out` (13 and 14, above): stream 4 is the CLI's run
// of the argv (the library's run of that format alone). The CLI refuses four of these formats, and
// the run fails with the CLI's error, as the library's run does, with nothing on stream 4 or 3 (the
// CLI writes nothing to its standard output, and its standard error is the error alone; LOSAT
// 0.2.0's CLI, 2026-12-22, exit status in brackets): the Seq-align formats 8, 9 and 12 of a PHI-BLAST
// round with an alignment (NCBI's engine error `Program type 'phiblastp' not supported`, frozen in row
// `db.phi.8`, [3]), and SAM (17), which only blastn writes (NCBI's error of every other program, [1]).
#[test]
fn psiblast_phi_pattern_writes_each_format_as_the_cli_does() {
    let query = "tests/fasta/psiblast/tk.faa";
    let database = "tests/db_search/paja";
    let absolute = losat_dir().join(database).to_string_lossy().into_owned();
    let (pattern, query_bytes) = (read(PHI_PATTERN), read(query));
    let options = ["-num_iterations", "2"];
    let seqalign = text(&losat::web_adapter::losat_output_bytes(&read(
        "tests/fixtures/db_search/db.phi.8.err",
    )));
    let sam = "LOSAT query/options error: SAM format is only applicable to blastn\n\
               Please refer to the LOSAT user manual.\n";
    for format in [
        "1", "2", "3", "4", "5", "8", "9", "10", "11", "12", "15", "16", "17", "18",
    ] {
        let words = [
            &["psiblast", "-db", database, "-query", "q"][..],
            &["-phi_pattern", PHI_PATTERN],
            &options,
            &["-outfmt", format],
        ]
        .concat();
        let (library, stderr) = library_phi_search(
            &options,
            &pattern,
            &query_bytes,
            Target::Database(&absolute),
            format,
        );
        let (result, streams) = database_run(&words, query);
        let refusal = match format {
            "8" | "9" | "12" => Some(seqalign.as_str()),
            "17" => Some(sam),
            _ => None,
        };
        let Some(cli) = refusal else {
            let report = library.unwrap_or_else(|error| panic!("{words:?}: the library: {error}"));
            result.unwrap_or_else(|error| panic!("{words:?}: {error}"));
            assert!(!report.is_empty(), "{words:?}");
            assert!(
                streams.get(&STREAM_CUSTOM) == Some(&report),
                "{words:?}: stream 4\n{}",
                text(streams.get(&STREAM_CUSTOM).map_or(&[][..], Vec::as_slice))
            );
            continue;
        };
        assert_eq!(result.expect_err(format), cli, "{words:?}");
        assert!(
            streams.get(&STREAM_CUSTOM).is_none_or(Vec::is_empty),
            "{words:?}: stream 4"
        );
        assert_eq!(
            streams.get(&STREAM_DIAGNOSTICS).map(|bytes| text(bytes)),
            None,
            "{words:?}: stream 3"
        );
        assert_eq!(
            library.expect_err(format),
            cli,
            "{words:?}: the library's error"
        );
        assert_eq!(text(&stderr), "", "{words:?}: the library's standard error");
    }
}

// The errors of `-phi_pattern` on LOSAT Web are the CLI's: the error of the run is all that the CLI
// writes to its standard error for the same argv, and stream 3 holds nothing (an error that ends the
// run is the error of `run`, abi_v2.md §5; LOSAT 0.2.0's CLI, 2026-12-22, exit status in brackets;
// the ABI gives a failed run's message, not its status): a file that the run's directory
// does not hold (NCBI's `File is not accessible`, [1]); a file without a pattern (`PHI pattern not
// read`, [1]); an `ID` or `PA` line of two or three bytes (the standard exception of
// `basic_string::substr`, [255]); a pattern that the query does not hold (row `db.phi.notq.6`,
// NCBI's frozen standard error, [3]). `-phi_pattern` with `-in_msa` or `-in_pssm` is the parser's
// error ([1]).
// The library's run of the same pattern bytes (`library_phi_search`) fails with the same error and
// writes nothing to its diagnostics.
#[test]
fn psiblast_phi_pattern_errors_are_the_cli_s() {
    let query = "tests/fasta/psiblast/tk.faa";
    let database = "tests/db_search/paja";
    let absolute = losat_dir().join(database).to_string_lossy().into_owned();
    let folder = std::env::temp_dir().join(format!("wux-web-phi-errors-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&folder);
    std::fs::create_dir_all(&folder).unwrap();
    let run = |pattern: &str| {
        let words = [
            "psiblast",
            "-db",
            database,
            "-query",
            "q",
            "-num_iterations",
            "1",
            "-outfmt",
            "6",
            "-phi_pattern",
            pattern,
        ];
        let (result, streams) = database_run(&words, query);
        let error = result.expect_err(pattern);
        assert!(
            streams.get(&6).is_none_or(Vec::is_empty),
            "{pattern}: stream 6"
        );
        (
            error,
            streams.get(&STREAM_DIAGNOSTICS).map(|bytes| text(bytes)),
        )
    };
    let missing = folder.join("missing.pat").to_string_lossy().into_owned();
    let cli = format!(
        "Command line argument error: Argument \"phi_pattern\". File is not accessible:  `{missing}'\n"
    );
    let (error, on_3) = run(&missing);
    assert_eq!(error, cli, "missing file");
    assert_eq!(on_3, None, "missing file: stream 3");

    for (name, bytes, cli) in [
        (
            "not_read.pat",
            &b"ID  X\n"[..],
            "LOSAT query/options error: PHI pattern not read\nPlease refer to the LOSAT user manual.\n"
                .to_string(),
        ),
        (
            "substr.pat",
            &b"PA\n"[..],
            "Error: Substring: position (which is 4) > the string's length (which is 2)\n"
                .to_string(),
        ),
        (
            "notq.pat",
            &read("tests/fixtures/phi/notq.pat")[..],
            text(&losat::web_adapter::losat_output_bytes(&read(
                "tests/fixtures/db_search/db.phi.notq.6.err",
            ))),
        ),
    ] {
        let file = folder.join(name);
        std::fs::write(&file, bytes).unwrap();
        let (error, on_3) = run(file.to_str().unwrap());
        let (library, stderr) = library_phi_search(
            &["-num_iterations", "1"],
            bytes,
            &read(query),
            Target::Database(&absolute),
            "6",
        );
        assert_eq!(error, cli, "{name}");
        assert_eq!(on_3, None, "{name}: stream 3");
        assert_eq!(library.expect_err(name), error, "{name}: the library's error");
        assert_eq!(text(&stderr), "", "{name}: the library's standard error");
    }
    std::fs::remove_dir_all(&folder).unwrap();

    for (option, file) in [("-in_msa", "m.aln"), ("-in_pssm", "q.pssm")] {
        let words = [
            "psiblast",
            option,
            file,
            "-db",
            database,
            "-phi_pattern",
            PHI_PATTERN,
        ];
        let cli = losat::web_adapter::try_parse_cli(std::iter::once("losat").chain(words), None)
            .unwrap_err();
        let error = validate(&words).err().unwrap();
        assert_eq!(error, losat::web_adapter::argv_message(&cli), "{option}");
        let incompatible = format!(
            "Argument \"phi_pattern\". Incompatible with argument:  `{}'",
            &option[1..]
        );
        assert!(error.contains(&incompatible), "{error}");
    }
}

// A record with a range in its first word under `-parse_deflines` (`>rs:3-20`), as the subject, the
// query or both (line RG-XT unit U11): the CLI's `-outfmt 11` writes it with its generated id and the
// Seq-hist alignment to the defline's id, as NCBI BLAST+ 2.17.0 does, so the default run is the CLI's
// run of the argv (status 0, outfmt 6) and its archive (stream 13) is the argv's own `-outfmt 11`,
// with nothing on stream 3 and no signal; psiblast's archive too (one round, `-subject`). LOSAT
// refused such an archive before (D-W1a-6c).
#[test]
fn a_ranged_seq_id_writes_its_archive() {
    use super::tests::registered_streams;
    let nucleotides = "ACGTACGTACGTAAACCCGGGTTTACGTACGTACGTAAACCCGGGTTT";
    let protein = "MKVLAAGIVGLLLAAGCSSSKEETPAAEKTEAPAAEAPKAEAPKAEAPKA";
    for (program, letters) in [("blastn", nucleotides), ("psiblast", protein)] {
        let words = |outfmt: &'static str| {
            [
                program,
                "-query",
                "q",
                "-subject",
                "s",
                "-parse_deflines",
                "-outfmt",
                outfmt,
            ]
        };
        let good = format!(">s1 x\n{letters}\n");
        let ranged = format!(">rs:3-20 ranged\n{letters}\n");
        for (query, subject, role) in [
            (&good, &ranged, "subject"),
            (&ranged, &good, "query"),
            (&ranged, &ranged, "both"),
        ] {
            let own = registered_streams(&words("11"), query.as_bytes(), subject.as_bytes());
            let archive = text(&own[&STREAM_CUSTOM]);
            assert!(
                archive.contains("hist {") && archive.contains("local str \"rs\""),
                "{program} {role}: {archive}"
            );
            let streams = registered_streams(&words("6"), query.as_bytes(), subject.as_bytes());
            assert_eq!(
                streams.get(&STREAM_ARCHIVE),
                own.get(&STREAM_CUSTOM),
                "{program} {role}: stream 13"
            );
            assert!(signals(&streams).is_empty(), "{program} {role}");
            assert!(
                streams.get(&STREAM_DIAGNOSTICS).is_none_or(Vec::is_empty),
                "{program} {role}: stream 3"
            );
            assert!(
                streams.get(&6).is_some_and(|rows| !rows.is_empty()),
                "{program} {role}: stream 6"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1301-1381 (cited at
// `ncbi_environment::ApplicationSettings::matrix_file`)
// NCBI BLAST+ 2.17.0 (`LOSAT/tests/ncbi_lookup_paths.rs`, env parity S4; line RG-XT
// web-matrix-search-path probe of 2026-12-24 with the `[NCBI] Data` of a `-conffile`): the
// `-matrix` of an ungapped search (TBLASTX's always) that NCBI's tables do not have is looked for
// as a file, also in the folder of the registry's `[NCBI] Data`; NCBI reads a file that it finds.
// On a matrix it aborts (exit status 134), which LOSAT refuses, naming the file; on a file that is
// not a matrix the search fails with NCBI's "Unknown error code 2", and without a file with its
// "Unknown error code -1" (exit status 3 both). A run of LOSAT Web
// looks the file up with the settings of its start, its `-subject` search as its `-db` search and
// the command line (`give_run_resources`; line RG-XT web-matrix-search-path: the run gave the
// `-subject` search none, so it failed with NCBI's error of a name without a file).
#[test]
fn an_unknown_matrix_is_looked_for_as_a_file_as_on_the_command_line() {
    let folder = std::env::temp_dir().join(format!("losat-wms-matrix-{}", std::process::id()));
    std::fs::create_dir_all(folder.join("none")).unwrap();
    std::fs::create_dir_all(folder.join("text")).unwrap();
    std::fs::write(folder.join("text/MYMAT"), "# any text\n").unwrap();
    let matrix = losat_dir().join("tests/fixtures/unlisted_matrix/MYMAT");
    std::fs::copy(matrix, folder.join("MYMAT")).unwrap();
    let registry = |data: &std::path::Path| format!("[NCBI]\nData={}\n", data.display());
    let found = Registered::new("wms_matrix_found.ini", registry(&folder).as_bytes());
    let not_a_matrix = Registered::new(
        "wms_matrix_text.ini",
        registry(&folder.join("text")).as_bytes(),
    );
    let missing = Registered::new(
        "wms_matrix_missing.ini",
        registry(&folder.join("none")).as_bytes(),
    );
    let file = folder.join("MYMAT").display().to_string();
    let protein_db = format!("{}/tests/db_search/acbs", losat_dir().display());
    let nucleotide_db = format!("{}/tests/windowmasker/db/wm", losat_dir().display());
    let ungapped = ["-ungapped", "-comp_based_stats", "0"];
    for (program, options, db) in [
        ("blastp", &ungapped[..], &protein_db),
        ("blastx", &ungapped[..], &protein_db),
        ("tblastn", &ungapped[..], &nucleotide_db),
        ("tblastx", &[][..], &nucleotide_db),
    ] {
        let name = program.to_uppercase();
        for (conffile, ncbi_error) in [
            ("wms_matrix_found.ini", None),
            ("wms_matrix_text.ini", Some("Unknown error code 2")),
            ("wms_matrix_missing.ini", Some("Unknown error code -1")),
        ] {
            let mut words = argv(program, options);
            words.extend([
                "-matrix",
                "mymat",
                "-num_threads",
                "1",
                "-conffile",
                conffile,
            ]);
            // The same search of a database: `-db` in place of `-subject`.
            let mut db_words = words.clone();
            db_words[3] = "-db";
            db_words[4] = db.as_str();
            validate(&words).unwrap_or_else(|error| panic!("{program} {conffile}: {error}"));
            let subject = run_of(&words).0.unwrap_err();
            let database = run_db_of(&db_words).0.unwrap_err();
            for (search, error) in [("-subject", &subject), ("-db", &database)] {
                let case = format!("{program} {search} {conffile}: {error}");
                if let Some(ncbi_error) = ncbi_error {
                    assert!(error.contains(ncbi_error), "{case}");
                } else {
                    assert!(
                        error.contains("-matrix mymat is not a matrix of NCBI BLAST+'s tables")
                            && error.contains(&file)
                            && error.contains(&format!("not supported by LOSAT's {name}")),
                        "{case}"
                    );
                }
            }
        }
    }
    drop((found, not_a_matrix, missing));
    let _ = std::fs::remove_dir_all(&folder);
}
