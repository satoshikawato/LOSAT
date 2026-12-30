//! TBLASTX `-matrix` (series SCT, SC7): the runs that stop, which the frozen-fixture rows
//! (`score.tblastx.*` of `outfmt0_manifest.tsv`, exit status 0) cannot hold. The bytes of NCBI
//! BLAST+ 2.17.0 are in `tests/fixtures/tblastx_matrix` (`<case>.out`, `<case>.err`: `tblastx
//! ARGS -num_threads 1`, run from LOSAT/ with an empty pipe as standard input, or with the test's
//! bytes on it). LOSAT prints them at 1, 4, 8 and 16 threads.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_message.c:242-247 (a name without a table:
//! `Blast_ScoreBlkMatrixFill` returns -1, one message per query of the batch)
//! and c++/src/algo/blast/format/data4xmlformat.cpp:211-218 (the XML reports, when the first
//! report is made: a name that is not spelled as the table's)

use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Output, Stdio};

mod temp_support;
use temp_support::{Finished, TempFile};

const QUERY: &str = "tests/fasta/outfmt0/tblastx_multi_query.fasta";
const SUBJECT: &str = "tests/fasta/outfmt0/tblastx_multi_subject.fasta";
const DB_QUERY: &str = "tests/db_search/xslice_q.fna";
const DB: &str = "tests/db_search/xslice";
/// 180 bases of the first query of `QUERY` (the queries of `-query -` with a record without
/// letters).
const SEQUENCE: &str = "AGACTAAAGATTTAAGATTAGAAAAGAAAAAATGTCTAAATAATCAATTACCTTCATTCTATACATGTATGACGAATAATCCATCTTCTTGTATGAATACGACACTATTTGACGGTATATATAACAATGATTACATTTATAGTGATGAAAATGATGTTGACATGAGTGATGCTGACTCTG";

fn fixture(name: &str) -> Vec<u8> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/tblastx_matrix")
        .join(name);
    fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

fn run(args: &[&str], threads: &str) -> Finished<Output, TempFile> {
    run_with_stdin(args, threads, b"")
}

/// LOSAT with `stdin` on a pipe (written, then closed).
fn run_with_stdin(args: &[&str], threads: &str, stdin: &[u8]) -> Finished<Output, TempFile> {
    run_with_env(args, threads, stdin, &[])
}

/// `run_with_stdin` with the variables `envs` set for the run.
/// The `Output` stays with the run's worker log (removed when it is dropped, kept when the test
/// panics).
fn run_with_env(
    args: &[&str],
    threads: &str,
    stdin: &[u8],
    envs: &[(&str, &Path)],
) -> Finished<Output, TempFile> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    run_in(dir, args, threads, stdin, envs)
}

/// `run_with_env` in the directory `dir`.
fn run_in(
    dir: &Path,
    args: &[&str],
    threads: &str,
    stdin: &[u8],
    envs: &[(&str, &Path)],
) -> Finished<Output, TempFile> {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let name_text = name.to_string_lossy();
        if name_text.starts_with("LOSAT_") || name_text.starts_with("NCBI") {
            command.env_remove(&name);
        }
    }
    for name in ["BATCH_SIZE", "CHUNK_SIZE", "BLASTDB", "BLASTMAT"] {
        command.env_remove(name);
    }
    let log = TempFile::keep_on_failure("losat_tblastx_matrix_worker", "worker.log");
    command.env("LOSAT_BLASTX_WORKER_LOG", &log);
    for (name, value) in envs {
        command.env(name, value);
    }
    let mut child = command
        .current_dir(dir)
        .arg("tblastx")
        .args(args)
        .args(["-num_threads", threads])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run LOSAT");
    child
        .stdin
        .take()
        .expect("stdin")
        .write_all(stdin)
        .expect("write stdin");
    Finished::new(child.wait_with_output().expect("LOSAT output"), log)
}

/// LOSAT prints NCBI's bytes of `case` and exits with `status`, at 1, 4, 8 and 16 threads.
fn equals_ncbi(case: &str, args: &[&str], status: i32) {
    equals_ncbi_with_stdin(case, args, b"", status)
}

/// `equals_ncbi` with `stdin` on the pipe (the standard input of NCBI's run).
fn equals_ncbi_with_stdin(case: &str, args: &[&str], stdin: &[u8], status: i32) {
    let (out, err) = (
        temp_support::expected_losat_bytes(fixture(&format!("{case}.out"))),
        temp_support::expected_losat_bytes(fixture(&format!("{case}.err"))),
    );
    for threads in ["1", "4", "8", "16"] {
        let output = run_with_stdin(args, threads, stdin);
        assert_eq!(output.status.code(), Some(status), "{case} n{threads}");
        assert_eq!(
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&out),
            "{case} n{threads} stdout"
        );
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            String::from_utf8_lossy(&err),
            "{case} n{threads} stderr"
        );
    }
}

/// A name without a table (`FOO`) stops the first batch with exit status 3 and one message per
/// query of the batch (two of the four queries): after the prolog (outfmt 0: the header;
/// 16: the XML2 head; 15: `{\n"BlastOutput2": [\n`), with nothing on the other formats.
#[test]
fn an_unknown_matrix_stops_the_first_batch() {
    for format in ["0", "6", "7", "5", "16", "15"] {
        equals_ncbi(
            &format!("unknown_{format}"),
            &[
                "-query", QUERY, "-subject", SUBJECT, "-matrix", "FOO", "-outfmt", format,
            ],
            3,
        );
    }
    equals_ncbi(
        "unknown_db_0",
        &["-query", DB_QUERY, "-db", DB, "-matrix", "FOO"],
        3,
    );
}

/// A query without letters keeps its own message, after the error of its list (the error has
/// the id -1, the message the query's index; `RemoveDuplicates` sorts each list).
#[test]
fn an_unknown_matrix_lists_the_messages_of_queries_without_letters() {
    let first = format!(">empty\n>q1\n{SEQUENCE}\n");
    equals_ncbi_with_stdin(
        "norecord_unknown",
        &["-query", "-", "-subject", SUBJECT, "-matrix", "FOO"],
        first.as_bytes(),
        3,
    );
    let last = format!(">q1\n{SEQUENCE}\n>empty\n");
    equals_ncbi_with_stdin(
        "norecord_unknown_last",
        &[
            "-query", "-", "-subject", SUBJECT, "-matrix", "FOO", "-outfmt", "6",
        ],
        last.as_bytes(),
        3,
    );
}

/// The XML reports read the name as typed: `pam30` searches (outfmt 0 and the tabular formats
/// are `score.tblastx.lc_pam30.0`), and the first report stops the run with exit status 3.
#[test]
fn the_xml_reports_refuse_a_name_in_lower_case() {
    for format in ["5", "16", "15"] {
        equals_ncbi(
            &format!("lower_{format}"),
            &[
                "-query", QUERY, "-subject", SUBJECT, "-matrix", "pam30", "-outfmt", format,
            ],
            3,
        );
    }
    equals_ncbi(
        "lower_db_16",
        &[
            "-query", DB_QUERY, "-db", DB, "-matrix", "pam30", "-outfmt", "16",
        ],
        3,
    );
    // Without queries NCBI makes no report data: the document's header and end, exit status 0.
    for format in ["5", "16"] {
        equals_ncbi(
            &format!("empty_lower_{format}"),
            &[
                "-query", "-", "-subject", SUBJECT, "-matrix", "pam30", "-outfmt", format,
            ],
            0,
        );
    }
}

/// The options are checked before the matrix (exit status 1), and a run without a query reads no
/// matrix: `-query -` from an empty pipe prints the prolog and the epilog (`Matrix: FOO`) with
/// exit status 0. (From `/dev/null` NCBI warns `Query is Empty!` and prints nothing; LOSAT does
/// the same, probe `s_FOO_o0` of series SCT.)
#[test]
fn an_unknown_matrix_comes_after_the_options_and_the_queries() {
    equals_ncbi(
        "unknown_threshold0",
        &[
            "-query",
            QUERY,
            "-subject",
            SUBJECT,
            "-matrix",
            "FOO",
            "-threshold",
            "0",
        ],
        1,
    );
    equals_ncbi(
        "empty_unknown",
        &["-query", "-", "-subject", SUBJECT, "-matrix", "FOO"],
        0,
    );
    equals_ncbi(
        "empty_unknown_15",
        &[
            "-query", "-", "-subject", SUBJECT, "-matrix", "FOO", "-outfmt", "15",
        ],
        0,
    );
}

// No NCBI counterpart: NCBI 2.17.0 reads a name that starts with `identity` (any case) as
// IDENTITY's table without IDENTITY's statistics and crashes (`free(): invalid size`, exit status
// 134) when it sets up the first batch with a valid context, after its prolog; LOSAT refuses that
// batch there, after the prolog and before the batch's reports, as its other refusals of NCBI
// defects. Without queries NCBI reads no matrix (`empty_identityx`: the prolog and the
// epilog with `Matrix: IDENTITYX`, exit status 0); the refused run's output is that run's prolog.
#[test]
fn a_name_read_as_identity_without_its_statistics_is_refused() {
    for (name, subject) in [
        ("IDENTITYX", ["-subject", SUBJECT]),
        ("identityx", ["-subject", SUBJECT]),
        ("Identity1", ["-db", DB]),
    ] {
        let query = if subject[0] == "-db" { DB_QUERY } else { QUERY };
        let output = run(
            &["-query", query, subject[0], subject[1], "-matrix", name],
            "1",
        );
        assert_eq!(output.status.code(), Some(1), "{name}");
        let empty = run(
            &["-query", "-", subject[0], subject[1], "-matrix", name],
            "1",
        );
        assert_eq!(empty.status.code(), Some(0), "{name} without queries");
        assert!(
            !output.stdout.is_empty()
                && output.stdout.ends_with(b"\n\n")
                && empty.stdout.starts_with(&output.stdout),
            "{name}: the prolog of the run without queries"
        );
        // The whole prolog: what the run without queries writes after it is its epilog.
        let epilog = &empty.stdout[output.stdout.len()..];
        let epilog = &epilog[epilog.iter().take_while(|&&byte| byte == b'\n').count()..];
        assert!(
            epilog.starts_with(b"  Database: "),
            "{name}: the epilog follows the refused run's bytes: {}",
            String::from_utf8_lossy(epilog)
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            stderr.contains(&format!("-matrix {name} is read as IDENTITY"))
                && stderr.contains("not supported by LOSAT"),
            "{name}: {stderr}"
        );
    }
    equals_ncbi(
        "empty_identityx",
        &["-query", "-", "-subject", SUBJECT, "-matrix", "IDENTITYX"],
        0,
    );
}

/// `-matrix` names of NCBI's score block without a statistics table: one read as IDENTITY, and one of
/// a file with BLOSUM62's scores (`tests/fixtures/unlisted_matrix`), with the start of LOSAT's
/// refusal.
const UNLISTED: [(&str, &str); 2] = [
    ("IDENTITYX", "-matrix IDENTITYX is read as IDENTITY"),
    (
        "MYMAT",
        "-matrix MYMAT is not a matrix of NCBI BLAST+'s tables",
    ),
];

/// `-query - -subject ns.fa -matrix matrix -outfmt format` with `query` on the pipe, `BLASTMAT` the
/// directory of the matrix files and, with `split`, `BATCH_SIZE`: the run of the frozen NCBI output
/// of these tests, whose reports show no letter of the subjects.
fn run_unlisted(
    matrix: &str,
    query: &str,
    format: &str,
    threads: &str,
    split: Option<&str>,
) -> Finished<Output, TempFile> {
    let subjects = TempFile::new("losat_tblastx_unlisted_matrix", "ns.fa");
    let path: &Path = subjects.as_ref();
    let letters = "ACGTTGCAAG".repeat(1000);
    let records: String = (1..=4).map(|n| format!(">s{n}\n{letters}\n")).collect();
    fs::write(path, records).expect("write the subjects");
    let matrices = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/unlisted_matrix");
    let mut envs = vec![("BLASTMAT", matrices.as_path())];
    envs.extend(split.map(|size| ("BATCH_SIZE", Path::new(size))));
    run_in(
        path.parent().expect("the subjects' directory"),
        &[
            "-query", "-", "-subject", "ns.fa", "-matrix", matrix, "-outfmt", format,
        ],
        threads,
        query.as_bytes(),
        &envs,
    )
}

/// The status and the output of `run_unlisted` at 1 and 4 threads; `out` and `err` are frozen files.
fn unlisted_equals_ncbi(
    (matrix, query, format): (&str, &str, &str),
    (status, out, err): (i32, &[u8], &[u8]),
) {
    let (out, err) = (
        temp_support::expected_losat_bytes(out.to_vec()),
        temp_support::expected_losat_bytes(err.to_vec()),
    );
    for threads in ["1", "4"] {
        let output = run_unlisted(matrix, query, format, threads, None);
        let case = format!("{matrix} outfmt {format} n{threads}");
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            String::from_utf8_lossy(&err),
            "{case} stderr"
        );
        assert_eq!(
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&out),
            "{case} stdout"
        );
        assert_eq!(output.status.code(), Some(status), "{case}");
    }
}

/// A query without a valid context, and the same with a query without letters after it.
fn queries_without_context() -> [(&'static str, String); 2] {
    let x = format!(">x\n{}\n", "N".repeat(63));
    [("x", x.clone()), ("xe", format!("{x}>e\n\n"))]
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1351-1489, :3103-3105, :3136
/// A batch without a valid context never reaches the statistics table that its `-matrix` lacks: NCBI
/// BLAST+ 2.17.0 reports it without hits and with a warning (the XML and JSON reports do not know
/// the name), and so does LOSAT (line D35-E1-IDMX). The archive (`-outfmt 11`) has no warning.
#[test]
fn an_unlisted_matrix_reports_a_batch_without_a_valid_context() {
    for (matrix, _) in UNLISTED {
        for (name, query) in queries_without_context() {
            let warnings = fixture(&format!("unlisted_{name}.err"));
            let report = fixture(&format!("{}_{name}_0.out", matrix.to_lowercase()));
            unlisted_equals_ncbi((matrix, &query, "0"), (0, &report, &warnings));
            unlisted_equals_ncbi((matrix, &query, "6"), (0, b"", &warnings));
            unlisted_equals_ncbi(
                (matrix, &query, "15"),
                (
                    3,
                    &fixture("identityx_blank_15.out"),
                    b"BLAST engine error: unsupported score matrix\n",
                ),
            );
            let archive = run_unlisted(matrix, &query, "11", "1", None);
            assert_eq!(archive.status.code(), Some(0), "{matrix} {name} outfmt 11");
            assert_eq!(
                String::from_utf8_lossy(&archive.stderr),
                "",
                "{matrix} {name} outfmt 11"
            );
        }
    }
}

/// The first batch with a valid context, on which NCBI BLAST+ 2.17.0 crashes, is refused: in the
/// first batch before any report, in a later one after the reports and warnings of those before
/// (`BATCH_SIZE`). NCBI's output, cut by the crash, is the first bytes of that report (to `No hits
/// found`).
#[test]
fn an_unlisted_matrix_refuses_a_batch_with_a_valid_context() {
    let [(_, x), _] = queries_without_context();
    let query = format!("{x}>nq\n{SEQUENCE}\n");
    let expected = |name: &str| {
        let bytes = temp_support::expected_losat_bytes(fixture(name));
        String::from_utf8(bytes).expect("the frozen file is text")
    };
    let warning = expected("unlisted_x.err");
    for (matrix, refusal) in UNLISTED {
        // The report of the first batch's query, without the epilog.
        let report = expected(&format!("{}_x_0.out", matrix.to_lowercase()));
        let first_report = &report[..report.find("\n\n  Database: ").expect("the epilog")];
        for (format, split) in [
            ("0", None),
            ("6", None),
            ("0", Some("10")),
            ("6", Some("10")),
        ] {
            for threads in ["1", "4"] {
                let output = run_unlisted(matrix, &query, format, threads, split);
                let case = format!("{matrix} outfmt {format} BATCH_SIZE {split:?} n{threads}");
                let stdout = String::from_utf8_lossy(&output.stdout);
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(1), "{case}: {stderr}");
                let refused = if split.is_some() {
                    stderr.strip_prefix(warning.as_str())
                } else {
                    Some(&*stderr)
                };
                assert!(
                    refused.is_some_and(|text| !text.contains("Warning")
                        && text.contains(refusal)
                        && text.contains("not supported by LOSAT's TBLASTX")),
                    "{case}: {stderr}"
                );
                match (format, split) {
                    ("0", Some(_)) => assert_eq!(stdout, first_report, "{case}"),
                    ("0", None) => assert!(
                        first_report.starts_with(&*stdout) && !stdout.contains("Query="),
                        "{case}: {stdout}"
                    ),
                    _ => assert_eq!(stdout, "", "{case}"),
                }
            }
        }
    }
}

/// The file decides: a text that is not a matrix is NCBI's error 2 for any batch with letters, and a
/// matrix whose scores are all positive gives no query a valid context.
#[test]
fn a_matrix_file_is_read() {
    let [(_, x), _] = queries_without_context();
    unlisted_equals_ncbi(
        ("TEXTF", &x, "0"),
        (
            3,
            &fixture("textf_x_0.out"),
            b"BLAST engine error: Error: Unknown error code 2 \n",
        ),
    );
    let query = String::from_utf8(fixture("nq.fna")).expect("the query is text");
    let warning = fixture("all1_v.err");
    unlisted_equals_ncbi(
        ("ALL1", &query, "0"),
        (0, &fixture("all1_v_0.out"), &warning),
    );
    unlisted_equals_ncbi(("ALL1", &query, "6"), (0, b"", &warning));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:158-182
/// The matrix is read when a batch's score block is made: a first batch without a query (blank
/// lines on the pipe; every record cut by `-query_loc`) and one of queries without letters stop
/// before it with NCBI's own errors, after the prolog (outfmt 15: the document's start), also with
/// a name that LOSAT refuses (line D35-E1-TBX-EMPTYBATCH).
#[test]
fn a_batch_that_is_not_set_up_reads_no_matrix() {
    let blank = b"\n\n\n";
    for format in ["0", "15"] {
        equals_ncbi_with_stdin(
            &format!("identityx_blank_{format}"),
            &[
                "-query",
                "-",
                "-subject",
                SUBJECT,
                "-matrix",
                "IDENTITYX",
                "-outfmt",
                format,
            ],
            blank,
            3,
        );
    }
    let short = format!(">short\n{}\n", &SEQUENCE[..28]);
    equals_ncbi_with_stdin(
        "identityx_past_loc_db_0",
        &[
            "-query",
            "-",
            "-db",
            DB,
            "-matrix",
            "IDENTITYX",
            "-query_loc",
            "100-200",
        ],
        short.as_bytes(),
        3,
    );
    equals_ncbi_with_stdin(
        "identityx_no_letters_0",
        &["-query", "-", "-subject", SUBJECT, "-matrix", "IDENTITYX"],
        b">e1\n>e2\n",
        3,
    );
}

/// The batch's reader messages, the start of the JSON document and the batch's search strategy
/// request are written before its score block is made, so the refused run (exit status 1) writes
/// them, as NCBI does before it crashes (line D35-E1-TBX-EMPTYBATCH): the request is that of the
/// same search with an unknown name (NCBI's error, exit status 3) but for the name. NCBI BLAST+
/// 2.17.0's two files differ in the name alone too.
#[test]
fn a_refused_matrix_name_stops_the_batch_after_its_strategy_request() {
    let query = format!(">q1\n-{SEQUENCE}\n");
    let request = |name: &str, status: i32, error: &str| {
        let file = TempFile::keep_on_failure("losat_tblastx_matrix_strategy", "request.ss");
        let path: &Path = file.as_ref();
        let output = run_with_stdin(
            &[
                "-query",
                "-",
                "-subject",
                SUBJECT,
                "-matrix",
                name,
                "-outfmt",
                "15",
                "-export_search_strategy",
                path.to_str().expect("temp path is UTF-8"),
            ],
            "1",
            query.as_bytes(),
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(status), "{name}: {stderr}");
        assert_eq!(
            output.stdout,
            fixture("identityx_blank_15.out"),
            "{name}: the document's start"
        );
        let at = |text: &str| {
            stderr
                .find(text)
                .unwrap_or_else(|| panic!("{name}: no {text:?} in {stderr}"))
        };
        assert!(at("Hyphens are invalid") < at(error), "{name}: {stderr}");
        fs::read_to_string(path).unwrap_or_else(|error| panic!("{name}: the request: {error}"))
    };
    let refused = request("IDENTITYX", 1, "-matrix IDENTITYX is read as IDENTITY");
    assert!(
        refused.starts_with("Blast4-request ::= {"),
        "the refused run's request: {refused:.100}"
    );
    assert_eq!(
        refused.replace("\"IDENTITYX\"", "\"FOO\""),
        request("FOO", 3, "Unknown error code -1")
    );
}

/// The runs of LOSAT_X_PAIRPAR's own side that `LOSAT_X_REACH` recorded in `dir` (the second
/// column of its rows).
fn units_reached(dir: &Path) -> u64 {
    let mut runs = 0;
    for entry in fs::read_dir(dir).expect("reach directory") {
        let text = fs::read_to_string(entry.expect("reach file").path()).expect("reach file");
        for row in text.lines() {
            let fields: Vec<&str> = row.split('\t').collect();
            if fields.first() == Some(&"LOSAT_X_PAIRPAR") {
                runs += fields[1].parse::<u64>().expect("reach count");
            }
        }
    }
    runs
}

/// Series SCT, SC7b: another matrix's search takes the unit path (PAIRLUT's group tables with its
/// neighbour words, PAIRPAR's units, the table walks of TBXUNGAP with its byte table) and prints
/// what the reference frame loop prints. A query of 3 kb (6,000 letters) against 20 kb of the
/// related genome: at one thread with the units (`LOSAT_X_REACH` records LOSAT_X_PAIRPAR's own
/// side) and without them (`LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS=1`, the reference frame loop), and at
/// four threads (the units of the one subject).
#[test]
fn another_matrix_takes_the_unit_path_with_the_reference_output() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dir =
        std::env::temp_dir().join(format!("losat_tblastx_matrix_units_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("temporary directory");
    let (query, subject) = (dir.join("q.fa"), dir.join("s.fa"));
    let head =
        |path: &str, bytes: usize| fs::read(root.join(path)).expect("FASTA")[..bytes].to_vec();
    fs::write(
        &query,
        head("tests/fasta/truncated/AP027131_50k.fasta", 3100),
    )
    .expect("query");
    fs::write(
        &subject,
        head("tests/fasta/truncated/AP027133_50k.fasta", 20400),
    )
    .expect("subject");
    let (query, subject) = (query.to_str().unwrap(), subject.to_str().unwrap());
    let on = Path::new("1");
    for matrix in [
        "BLOSUM45", "BLOSUM50", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250", "IDENTITY",
    ] {
        let args = [
            "-query", query, "-subject", subject, "-matrix", matrix, "-outfmt", "6",
        ];
        let reach = dir.join(format!("reach_{matrix}"));
        fs::create_dir_all(&reach).expect("reach directory");
        let units = run_with_env(&args, "1", b"", &[("LOSAT_X_REACH", &reach)]);
        assert!(units_reached(&reach) > 0, "{matrix}: the units did not run");
        let reach_off = dir.join(format!("reach_{matrix}_off"));
        fs::create_dir_all(&reach_off).expect("reach directory");
        let reference = run_with_env(
            &args,
            "1",
            b"",
            &[
                ("LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS", on),
                ("LOSAT_X_REACH", &reach_off),
            ],
        );
        assert_eq!(units_reached(&reach_off), 0, "{matrix}: the units ran");
        let four = run(&args, "4");
        for output in [&units, &reference, &four] {
            assert_eq!(output.status.code(), Some(0), "{matrix}");
            assert!(output.stderr.is_empty(), "{matrix}");
        }
        assert!(!reference.stdout.is_empty(), "{matrix}: no hits");
        assert_eq!(
            String::from_utf8_lossy(&units.stdout),
            String::from_utf8_lossy(&reference.stdout),
            "{matrix} n1"
        );
        assert_eq!(
            String::from_utf8_lossy(&four.stdout),
            String::from_utf8_lossy(&reference.stdout),
            "{matrix} n4"
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

// NCBI BLAST+ 2.17.0 prints the bytes of the name as typed.
#[cfg(unix)]
#[test]
fn a_name_that_is_not_utf8_is_printed_as_typed() {
    use std::os::unix::ffi::OsStrExt;
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/unlisted_matrix");
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .current_dir(fixtures)
        .args([
            "tblastx", "-query", "n.x.fa", "-subject", "n.v.fa", "-matrix",
        ])
        .arg(std::ffi::OsStr::from_bytes(b"IDENTITY\xff"))
        .output()
        .expect("run LOSAT");
    assert_eq!(output.status.code(), Some(0));
    let line = b"\nMatrix: IDENTITY\xff\n";
    let report = output.stdout.as_slice();
    assert!(
        report.windows(line.len()).any(|window| window == line),
        "{}",
        String::from_utf8_lossy(report)
    );
}
