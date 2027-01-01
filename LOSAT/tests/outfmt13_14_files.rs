//! BLAST JSON and XML2 as files (outfmt 13 and 14): what the frozen-fixture rows of the manifests
//! (`files` column) cannot show. BLASTP and BLASTN first (OF5c part 1), then BLASTX, TBLASTN and TBLASTX
//! (part 2: the last section of this file). The names of the side files and of the entries of
//! the master file for the `-out` spellings of NCBI BLAST+ 2.17.0 (DESIGN_OF5 1.7, probes `naming/`
//! of `outfmt-20261019/S/probe5`), a side file that already exists (`stale14`) or cannot be opened
//! (`unwritable13`, `unwritable14`), a missing directory, the master of a run with no query and of
//! an empty query file, the `-subject` report that NCBI holds back one query (a failed batch loses
//! it, DESIGN_OF5 5.2 row 22), and the callers that have no output file.
//!
//! The bytes of NCBI are in `tests/fixtures/outfmt13_14`: the side files of the search of
//! `qprot.faa` against `outfmt16/sprot.faa` (`naming_<n>.xml|json`; the same for every spelling,
//! the file name does not enter a report) and of `outfmt16/qnucl_valid.fna` against
//! `outfmt16/snucl.fna` (`blastn_<n>`), the master of each spelling (`master_<case>`: they list the
//! names of the side files), and the files of the failed batch (`badbatch_{sub,db}_{13,14}.out*`:
//! `BATCH_SIZE=100 blastp -query qprot_bad.faa -subject sprot.faa | -db db/sprot -num_threads 1 -outfmt N
//! -out badbatch_{sub,db}_N.out`, run in `tests/fixtures/outfmt16`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2316-2353, :2425-2457.

mod run_local_support;
mod temp_support;

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

use losat::api::Program;
use run_local_support::Files;
use temp_support::{home_and_worker_log, Finished, RunFiles};

fn engine() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).to_path_buf()
}

fn inputs() -> PathBuf {
    engine().join("tests/fixtures/outfmt16")
}

fn frozen() -> PathBuf {
    engine().join("tests/fixtures/outfmt13_14")
}

/// NCBI's frozen file `name`, in LOSAT's words (NCBI's bytes through `losat::wording`, AGENTS.md
/// rule 8).
fn read_frozen(name: &str) -> Vec<u8> {
    let bytes = fs::read(frozen().join(name)).unwrap_or_else(|error| panic!("{name}: {error}"));
    losat::wording::losat_output_bytes(&bytes).into_owned()
}

fn temp_dir(stem: &str) -> PathBuf {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .expect("system time before Unix epoch")
        .as_nanos();
    let dir = std::env::temp_dir().join(format!(
        "losat_outfmt1314_{stem}_{}_{}",
        std::process::id(),
        nanos
    ));
    fs::create_dir_all(&dir).expect("temp dir");
    dir
}

/// LOSAT with an empty home, a worker log and `env`: the home and the log are removed when the
/// returned files are dropped (the log is kept when the test panics).
fn command(env: &[(&str, &str)]) -> (Command, RunFiles) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let name_text = name.to_string_lossy();
        if name_text.starts_with("LOSAT_") || name_text.starts_with("NCBI") {
            command.env_remove(name);
        }
    }
    for name in ["BATCH_SIZE", "CHUNK_SIZE", "BLASTDB"] {
        command.env_remove(name);
    }
    let files = home_and_worker_log(&mut command, "losat_outfmt1314");
    command.envs(env.iter().copied());
    (command, files)
}

fn run_in(dir: &Path, args: &[&str], env: &[(&str, &str)]) -> Finished<Output> {
    let (mut command, files) = command(env);
    let output = command
        .current_dir(dir)
        .args(args)
        .output()
        .expect("run LOSAT");
    Finished::new(output, files)
}

fn run_with_stdin(dir: &Path, args: &[&str], stdin: &[u8]) -> Finished<Output> {
    use std::io::Write;
    let (mut command, files) = command(&[]);
    let mut child = command
        .current_dir(dir)
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run LOSAT");
    child.stdin.take().unwrap().write_all(stdin).unwrap();
    Finished::new(child.wait_with_output().expect("wait for LOSAT"), files)
}

/// The names of the entries of a directory, sorted.
fn names(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

fn assert_ok(output: &Output, what: &str) {
    assert_eq!(
        output.status.code(),
        Some(0),
        "{what}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output.stdout.is_empty(), "{what}: standard output");
    assert!(output.stderr.is_empty(), "{what}: {:?}", output.stderr);
}

/// `S/probe5/out/naming` (DESIGN_OF5 1.7): the `-out` spelling, the format, the files that appear
/// (the master first) and the frozen master of NCBI, which lists `X_1.xml` for `d/X.XML`,
/// `Y.Json_1.json` for `d/Y.Json` (the XML rule for the master's names: DECISIONS 8), `k_1.json` for
/// `d/k.xml`, `m.a.json_1.json` for `d/m.a.json`, `j.json_1.xml`, `z_1.xml`, `_1.xml` and `rel_1.xml`.
const NAMING: [(&str, &str, [&str; 3], &str); 8] = [
    ("upper14", "14", ["X.XML", "X_1.xml", "X_2.xml"], "d/X.XML"),
    (
        "upper13",
        "13",
        ["Y.Json", "Y_1.json", "Y_2.json"],
        "d/Y.Json",
    ),
    ("noext14", "14", ["z", "z_1.xml", "z_2.xml"], "d/z"),
    (
        "json14",
        "14",
        ["j.json", "j.json_1.xml", "j.json_2.xml"],
        "d/j.json",
    ),
    (
        "xml13",
        "13",
        ["k.xml", "k.xml_1.json", "k.xml_2.json"],
        "d/k.xml",
    ),
    (
        "twodot13",
        "13",
        ["m.a.json", "m.a_1.json", "m.a_2.json"],
        "d/m.a.json",
    ),
    ("dotonly14", "14", [".xml", "_1.xml", "_2.xml"], "d/.xml"),
    (
        "rel14",
        "14",
        ["rel.xml", "rel_1.xml", "rel_2.xml"],
        "rel.xml",
    ),
];

fn blastp_args<'a>(
    query: &'a str,
    subject: &'a str,
    format: &'a str,
    out: &'a str,
) -> Vec<&'a str> {
    vec![
        "blastp",
        "-query",
        query,
        "-subject",
        subject,
        "-num_threads",
        "1",
        "-outfmt",
        format,
        "-out",
        out,
    ]
}

#[test]
fn blastp_names_the_side_files_and_the_master_entries_as_ncbi() {
    let query = frozen().join("qprot.faa");
    let subject = inputs().join("sprot.faa");
    let (query, subject) = (query.to_str().unwrap(), subject.to_str().unwrap());
    for (case, format, expected, out) in NAMING {
        for threads in ["1", "4", "8", "16"] {
            let root = temp_dir(case);
            fs::create_dir_all(root.join("d")).unwrap();
            // `rel.xml` is relative to the working directory (probe `naming/rel14`).
            let (cwd, out) = if case == "rel14" {
                (root.join("d"), out.to_string())
            } else {
                (root.clone(), out.to_string())
            };
            let mut args = blastp_args(query, subject, format, &out);
            let at = args.iter().position(|a| *a == "-num_threads").unwrap();
            args[at + 1] = threads;
            let output = run_in(&cwd, &args, &[]);
            assert_ok(&output, case);
            let dir = root.join("d");
            assert_eq!(
                names(&dir).into_iter().collect::<BTreeSet<_>>(),
                expected
                    .iter()
                    .map(|name| name.to_string())
                    .collect::<BTreeSet<_>>(),
                "{case}"
            );
            let extension = if format == "14" { "xml" } else { "json" };
            assert_eq!(
                fs::read(dir.join(expected[0])).unwrap(),
                read_frozen(&format!("master_{case}")),
                "{case}: the master file"
            );
            for n in 1..=2 {
                assert_eq!(
                    fs::read(dir.join(expected[n])).unwrap(),
                    read_frozen(&format!("naming_{n}.{extension}")),
                    "{case}: {}",
                    expected[n]
                );
            }
            fs::remove_dir_all(root).ok();
        }
    }
}

#[test]
fn blastn_writes_the_same_files() {
    let query = inputs().join("qnucl_valid.fna");
    let subject = inputs().join("snucl.fna");
    for (format, out, expected, extension, master) in [
        (
            "13",
            "d/Y.Json",
            ["Y.Json", "Y_1.json", "Y_2.json"],
            "json",
            "master_blastn13",
        ),
        (
            "14",
            "d/z",
            ["z", "z_1.xml", "z_2.xml"],
            "xml",
            "master_blastn14",
        ),
    ] {
        for threads in ["1", "4", "8", "16"] {
            let root = temp_dir("blastn");
            fs::create_dir_all(root.join("d")).unwrap();
            let output = run_in(
                &root,
                &[
                    "blastn",
                    "-query",
                    query.to_str().unwrap(),
                    "-subject",
                    subject.to_str().unwrap(),
                    "-num_threads",
                    threads,
                    "-outfmt",
                    format,
                    "-out",
                    out,
                ],
                &[],
            );
            assert_ok(&output, out);
            let dir = root.join("d");
            assert_eq!(names(&dir), {
                let mut sorted = expected.map(String::from).to_vec();
                sorted.sort();
                sorted
            });
            assert_eq!(
                fs::read(dir.join(expected[0])).unwrap(),
                read_frozen(master)
            );
            for n in 1..=2 {
                assert_eq!(
                    fs::read(dir.join(expected[n])).unwrap(),
                    read_frozen(&format!("blastn_{n}.{extension}")),
                    "{out} {}",
                    expected[n]
                );
            }
            fs::remove_dir_all(root).ok();
        }
    }
}

/// Probe `naming/stale14`: a side file is opened for writing and cut; a file of another number,
/// left by an earlier run, stays as it was.
#[test]
fn an_existing_side_file_is_replaced_and_one_of_another_number_stays() {
    let root = temp_dir("stale");
    let dir = root.join("d");
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("s_1.xml"), "old\n").unwrap();
    fs::write(dir.join("s_3.xml"), "stale\n").unwrap();
    let query = frozen().join("qprot.faa");
    let subject = inputs().join("sprot.faa");
    let output = run_in(
        &root,
        &blastp_args(
            query.to_str().unwrap(),
            subject.to_str().unwrap(),
            "14",
            "d/s.xml",
        ),
        &[],
    );
    assert_ok(&output, "stale14");
    assert_eq!(
        fs::read(dir.join("s_1.xml")).unwrap(),
        read_frozen("naming_1.xml")
    );
    assert_eq!(
        fs::read(dir.join("s_2.xml")).unwrap(),
        read_frozen("naming_2.xml")
    );
    assert_eq!(fs::read(dir.join("s_3.xml")).unwrap(), b"stale\n");
    assert_eq!(
        fs::read(dir.join("s.xml")).unwrap(),
        read_frozen("master_stale14")
    );
    fs::remove_dir_all(root).ok();
}

/// Probes `naming/unwritable14`, `unwritable13`: a directory has the name of the second (14) or
/// the first (13) side file. NCBI: `Command line argument error: Cannot open output file`, exit
/// status 1; the side files before it stay, the master file exists and is empty.
#[test]
fn a_side_file_that_cannot_be_opened_stops_the_run_with_ncbis_message() {
    let query = frozen().join("qprot.faa");
    let subject = inputs().join("sprot.faa");
    for (format, out, blocked, written) in [
        (
            "14",
            "w/u.xml",
            "w/u_2.xml",
            Some(("w/u_1.xml", "naming_1.xml")),
        ),
        ("13", "w/v.json", "w/v_1.json", None),
    ] {
        let root = temp_dir("unwritable");
        fs::create_dir_all(root.join(blocked)).unwrap();
        let output = run_in(
            &root,
            &blastp_args(
                query.to_str().unwrap(),
                subject.to_str().unwrap(),
                format,
                out,
            ),
            &[],
        );
        assert_eq!(output.status.code(), Some(1), "{out}");
        assert!(output.stdout.is_empty(), "{out}");
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            "Command line argument error: Cannot open output file\n",
            "{out}"
        );
        assert_eq!(
            fs::read(root.join(out)).unwrap(),
            b"",
            "{out}: the master stays empty"
        );
        if let Some((file, frozen_name)) = written {
            assert_eq!(fs::read(root.join(file)).unwrap(), read_frozen(frozen_name));
        }
        assert!(root.join(blocked).is_dir(), "{out}");
        let expected_count = if written.is_some() { 3 } else { 2 };
        assert_eq!(names(&root.join("w")).len(), expected_count, "{out}");
        fs::remove_dir_all(root).ok();
    }
}

/// Probes `naming/missingdir14`, `missingdir16`: `-out` in a directory that does not exist is the
/// argument error of every format, before the search.
#[test]
fn an_output_in_a_missing_directory_is_an_argument_error_before_the_search() {
    let query = frozen().join("qprot.faa");
    let subject = inputs().join("sprot.faa");
    for format in ["13", "14", "15", "16"] {
        let root = temp_dir("missing");
        let output = run_in(
            &root,
            &blastp_args(
                query.to_str().unwrap(),
                subject.to_str().unwrap(),
                format,
                "nodir/x.xml",
            ),
            &[],
        );
        assert_eq!(output.status.code(), Some(1), "{format}");
        assert!(output.stdout.is_empty(), "{format}");
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            "Command line argument error: Argument \"out\". File is not accessible:  `nodir/x.xml'\n",
            "{format}"
        );
        assert_eq!(names(&root).len(), 0, "{format}: nothing is written");
        fs::remove_dir_all(root).ok();
    }
}

/// `UseXInclude`: outfmt 13 and 14 to standard output (no `-out`, or `-out -`) are NCBI's error
/// after `Query is Empty!`, before any search.
#[test]
fn outfmt_13_and_14_to_standard_output_ask_for_a_file_name() {
    let query = frozen().join("qprot.faa");
    let subject = inputs().join("sprot.faa");
    let root = temp_dir("stdout");
    for (format, number) in [("13", "13"), ("14", "14")] {
        for out in [None, Some("-")] {
            let mut args = vec![
                "blastp",
                "-query",
                query.to_str().unwrap(),
                "-subject",
                subject.to_str().unwrap(),
                "-outfmt",
                format,
            ];
            if let Some(out) = out {
                args.extend(["-out", out]);
            }
            let output = run_in(&root, &args, &[]);
            assert_eq!(output.status.code(), Some(1), "{format} {out:?}");
            assert!(output.stdout.is_empty());
            assert_eq!(
                String::from_utf8_lossy(&output.stderr),
                format!("LOSAT query/options error: Please provide a file name for outfmt {number}.\nPlease refer to the LOSAT user manual.\n"),
                "{format} {out:?}"
            );
        }
    }
    assert_eq!(names(&root).len(), 0);
    fs::remove_dir_all(root).ok();
}

/// Probes `blastp_sub_emptypipe_fmt1[34]`: a run with no query formatted (an empty pipe) writes a
/// master file with no entry and no side file; `blastp_sub_emptyfile_fmt1[34]`: an empty query
/// file is `Query is Empty!` and an empty master file. (Bytes of NCBI, `-subject` and `-db`.)
#[test]
fn a_run_with_no_query_writes_a_master_with_no_entry() {
    let subject = inputs().join("sprot.faa");
    let db = inputs().join("db/sprot");
    let master14 = "<?xml version=\"1.0\"?>\n<BlastXML2\nxmlns=\"http://www.ncbi.nlm.nih.gov\"\nxmlns:xi=\"http://www.w3.org/2003/XInclude\"\nxmlns:xs=\"http://www.w3.org/2001/XMLSchema-instance\"\nxs:schemaLocation=\"http://www.ncbi.nlm.nih.gov http://www.ncbi.nlm.nih.gov/data_specs/schema_alt/NCBI_BlastOutput2.xsd\">\n</BlastXML2>\n";
    let master13 = "{\n\t\"BlastJSON\": [\n\t]\n}";
    for (format, expected) in [("14", master14), ("13", master13)] {
        for target in [
            ["-subject", subject.to_str().unwrap()],
            ["-db", db.to_str().unwrap()],
        ] {
            for threads in ["1", "4", "8", "16"] {
                let root = temp_dir("emptypipe");
                let mut args = vec!["blastp", "-query", "-"];
                args.extend(target);
                args.extend(["-num_threads", threads, "-outfmt", format, "-out", "o.out"]);
                let output = run_with_stdin(&root, &args, b"");
                assert_ok(&output, &format!("{format} {target:?}"));
                assert_eq!(names(&root), ["o.out"], "{format} {target:?}");
                assert_eq!(
                    String::from_utf8_lossy(&fs::read(root.join("o.out")).unwrap()),
                    expected,
                    "{format} {target:?}"
                );
                fs::remove_dir_all(root).ok();
            }
        }
        // an empty query file
        let root = temp_dir("emptyfile");
        fs::write(root.join("empty.fa"), b"").unwrap();
        let output = run_in(
            &root,
            &[
                "blastp",
                "-query",
                "empty.fa",
                "-subject",
                subject.to_str().unwrap(),
                "-outfmt",
                format,
                "-out",
                "o.out",
            ],
            &[],
        );
        assert_eq!(output.status.code(), Some(0));
        assert!(output.stdout.is_empty());
        assert_eq!(
            String::from_utf8_lossy(&output.stderr),
            "Warning: [blastp] Query is Empty!\n"
        );
        assert_eq!(names(&root), ["empty.fa", "o.out"]);
        assert_eq!(fs::read(root.join("o.out")).unwrap(), b"");
        fs::remove_dir_all(root).ok();
    }
}

/// Design §5.2 row 22 (`blastp_{sub,db}_badbatch_fmt1[34]`): with `BATCH_SIZE=100` the third
/// query's batch fails to read. `-db` has written the files of the two queries before it;
/// `-subject` only the first one's (the second is held back and lost); neither run has an epilog,
/// so the master file stays empty.
#[test]
fn a_failed_batch_keeps_the_db_files_and_loses_the_held_subject_file() {
    let dir = inputs();
    for format in ["13", "14"] {
        let extension = if format == "14" { "xml" } else { "json" };
        for (mode, target, files) in [
            ("sub", ["-subject", "sprot.faa"], 1),
            ("db", ["-db", "db/sprot"], 2),
        ] {
            for threads in ["1", "4", "8", "16"] {
                let work = temp_dir("badbatch");
                let out = work.join(format!("badbatch_{mode}_{format}.out"));
                let mut args = vec!["blastp", "-query", "qprot_bad.faa"];
                args.extend(target);
                args.extend([
                    "-num_threads",
                    threads,
                    "-outfmt",
                    format,
                    "-out",
                    out.to_str().unwrap(),
                ]);
                let output = run_in(&dir, &args, &[("BATCH_SIZE", "100")]);
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(1), "{mode} {format}: {stderr}");
                // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
                assert!(
                    stderr.starts_with(&*losat::wording::losat_text(
                        "LOSAT query error: CFastaReader: Near line 10"
                    )),
                    "{mode} {format}: {stderr}"
                );
                assert!(output.stdout.is_empty(), "{mode} {format}");
                let master = out.file_name().unwrap().to_string_lossy().into_owned();
                assert_eq!(
                    fs::read(&out).unwrap(),
                    b"",
                    "{mode} {format} threads {threads}: the master stays empty"
                );
                let mut expected_names = vec![master.clone()];
                for n in 1..=files {
                    let name = format!("{master}_{n}.{extension}");
                    assert_eq!(
                        fs::read(work.join(&name)).unwrap(),
                        read_frozen(&name),
                        "{mode} {format} threads {threads}: {name}"
                    );
                    expected_names.push(name);
                }
                expected_names.sort();
                assert_eq!(names(&work), expected_names, "{mode} {format}");
                fs::remove_dir_all(work).ok();
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// OF5c part 2: BLASTX, TBLASTN and TBLASTX.
//
// The bytes of NCBI BLAST+ 2.17.0 are in `tests/fixtures/outfmt13_14/<case>.out[_<n>.xml|json]`; each case
// was run in `tests/fixtures/outfmt16` as `[BATCH_SIZE=100] PROGRAM -query QUERY -subject ... | -db ...
// -num_threads 1 -outfmt N -out <case>.out`:
//  * `badbatch_blastx_{sub,db}_N`: `qnx_bad.fna` (two queries of 10,003 bases, one batch each, then a
//    third whose batch fails to read; BLASTX reads batches of 10,002 bases and not `BATCH_SIZE`);
//  * `multibatch_blastx_{sub,db}_N`: `qnx_late.fna` (two batches, both read);
//  * `badbatch_tblastn_{sub,db}_N`: `BATCH_SIZE=100`, `qprot_bad.faa` against `snucl.fna` | `db/snucl`;
//  * `badbatch_tblastx_{sub,db}_N`: `BATCH_SIZE=100`, `qnucl_bad.fna`, `-evalue 1e-20 -max_hsps 2`;
//  * `holdmix_blastx_db_N`: `qnx_late.fna` against `db/sprot_mixtax` with `BLASTDB` the taxonomy
//    database `high_bytes_utf8` (the name of 9606 has bytes >= 0x80; NCBI never looks that taxid up);
//  * `taxbad_blastx_db_N`: the same taxonomy database with `db/sprot_tax`, whose 9606 the second batch
//    reports (`.err`: the standard error of the run; `.rc`: its exit status).
// ---------------------------------------------------------------------------------------------

const BAD_BATCH: &str = "LOSAT query error: CFastaReader: Near line";

/// The names of the frozen files of `case`: its master file and its side files, sorted.
fn frozen_names(case: &str) -> Vec<String> {
    let master = format!("{case}.out");
    let mut found: Vec<String> = names(&frozen())
        .into_iter()
        .filter(|name| *name == master || name.starts_with(&format!("{master}_")))
        .collect();
    found.sort();
    assert!(!found.is_empty(), "no frozen files for {case}");
    found
}

/// Runs `args` (with `-num_threads`, `-outfmt` and `-out <work>/<case>.out` added) in
/// `tests/fixtures/outfmt16` at one, four, eight and sixteen threads and checks that exactly the
/// files of NCBI's run appear, with its bytes, with `rc` and a standard error that starts as
/// `stderr_start` (and is empty when that is empty). Returns nothing; every run is in its own
/// directory.
fn equals_frozen_files(
    case: &str,
    format: &str,
    args: &[&str],
    env: &[(&str, &str)],
    rc: i32,
    stderr_start: &str,
) {
    let expected = frozen_names(case);
    for threads in ["1", "4", "8", "16"] {
        let work = temp_dir(case);
        let out = work.join(format!("{case}.out"));
        let mut argv = args.to_vec();
        argv.extend([
            "-num_threads",
            threads,
            "-outfmt",
            format,
            "-out",
            out.to_str().unwrap(),
        ]);
        let output = run_in(&inputs(), &argv, env);
        let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
        let label = format!("{case} threads {threads}");
        assert_eq!(output.status.code(), Some(rc), "{label}: {stderr}");
        assert!(output.stdout.is_empty(), "{label}: standard output");
        if stderr_start.is_empty() {
            assert_eq!(stderr, "", "{label}");
        } else {
            // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
            assert!(
                stderr.starts_with(&*losat::wording::losat_text(stderr_start)),
                "{label}: {stderr}"
            );
        }
        assert_eq!(names(&work), expected, "{label}: the files");
        for name in &expected {
            assert_eq!(
                fs::read(work.join(name)).unwrap(),
                read_frozen(name),
                "{label}: {name}"
            );
        }
        fs::remove_dir_all(work).ok();
    }
}

fn blastx_args<'a>(query: &'a str, target: [&'a str; 2]) -> Vec<&'a str> {
    let mut args = vec!["blastx", "-query", query];
    args.extend(target);
    args
}

/// BLASTX over several query batches (it reads batches of 10,002 bases): the master lists the side files of
/// every batch's queries, in query order, at every thread count.
#[test]
fn blastx_writes_the_files_of_several_query_batches() {
    for format in ["13", "14"] {
        for (mode, target) in [
            ("sub", ["-subject", "sprot.faa"]),
            ("db", ["-db", "db/sprot"]),
        ] {
            equals_frozen_files(
                &format!("multibatch_blastx_{mode}_{format}"),
                format,
                &blastx_args("qnx_late.fna", target),
                &[],
                0,
                "",
            );
        }
    }
}

/// Design §5.2 row 22 for BLASTX (`badbatch_blastx_*`): the third query's batch fails to read. `-db` has written
/// the files of the two queries before it; `-subject` only the first one's (the second is held back and lost);
/// neither run has an epilog, so the master stays empty.
#[test]
fn blastx_failed_batch_keeps_the_db_files_and_loses_the_held_subject_file() {
    for format in ["13", "14"] {
        for (mode, target) in [
            ("sub", ["-subject", "sprot.faa"]),
            ("db", ["-db", "db/sprot"]),
        ] {
            equals_frozen_files(
                &format!("badbatch_blastx_{mode}_{format}"),
                format,
                &blastx_args("qnx_bad.fna", target),
                &[],
                1,
                BAD_BATCH,
            );
        }
    }
}

/// The same for TBLASTN (`BATCH_SIZE=100`: the third query's batch fails).
#[test]
fn tblastn_failed_batch_keeps_the_db_files_and_loses_the_held_subject_file() {
    for format in ["13", "14"] {
        for (mode, target) in [
            ("sub", ["-subject", "snucl.fna"]),
            ("db", ["-db", "db/snucl"]),
        ] {
            let mut args = vec!["tblastn", "-query", "qprot_bad.faa"];
            args.extend(target);
            equals_frozen_files(
                &format!("badbatch_tblastn_{mode}_{format}"),
                format,
                &args,
                &[("BATCH_SIZE", "100")],
                1,
                BAD_BATCH,
            );
        }
    }
}

/// The same for TBLASTX (`-subject` has written no file at all: the first query's report is held back, too).
#[test]
fn tblastx_failed_batch_keeps_the_db_files_and_loses_the_held_subject_file() {
    for format in ["13", "14"] {
        for (mode, target) in [
            ("sub", ["-subject", "snucl.fna"]),
            ("db", ["-db", "db/snucl"]),
        ] {
            let mut args = vec!["tblastx", "-query", "qnucl_bad.fna"];
            args.extend(target);
            args.extend(["-evalue", "1e-20", "-max_hsps", "2"]);
            equals_frozen_files(
                &format!("badbatch_tblastx_{mode}_{format}"),
                format,
                &args,
                &[("BATCH_SIZE", "100")],
                1,
                BAD_BATCH,
            );
        }
    }
}

/// A first batch that fails to read (`firstbad` of the 15/16 tests; NCBI is the same in 13 and 14, cases run
/// against 2.17.0): no report is made, so no side file and an empty master file.
#[test]
fn a_first_batch_that_fails_to_read_leaves_an_empty_master_and_no_side_file() {
    for (program, query, target_sub, target_db) in [
        (
            "blastx",
            "qnx_firstbad.fna",
            ["-subject", "sprot.faa"],
            ["-db", "db/sprot"],
        ),
        (
            "tblastn",
            "qprot_bad.faa",
            ["-subject", "snucl.fna"],
            ["-db", "db/snucl"],
        ),
        (
            "tblastx",
            "qnucl_bad.fna",
            ["-subject", "snucl.fna"],
            ["-db", "db/snucl"],
        ),
    ] {
        for format in ["13", "14"] {
            for target in [target_sub, target_db] {
                let work = temp_dir("firstbad");
                let out = work.join("o.out");
                let mut args = vec![program, "-query", query];
                args.extend(target);
                args.extend(["-outfmt", format, "-out", out.to_str().unwrap()]);
                let output = run_in(&inputs(), &args, &[]);
                let stderr = String::from_utf8_lossy(&output.stderr);
                let label = format!("{program} {format} {target:?}");
                assert_eq!(output.status.code(), Some(1), "{label}: {stderr}");
                // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
                assert!(
                    stderr.starts_with(&*losat::wording::losat_text(BAD_BATCH)),
                    "{label}: {stderr}"
                );
                assert!(output.stdout.is_empty(), "{label}");
                assert_eq!(names(&work), ["o.out"], "{label}");
                assert_eq!(fs::read(&out).unwrap(), b"", "{label}");
                fs::remove_dir_all(work).ok();
            }
        }
    }
}

/// Design 4.5: TBLASTN `-matrix blosum62` (lower case) with queries (probe `tblastn_sub_lcmatrix_fmt1[34]`): the
/// report data constructor throws after the formatter is made, so rc 3, an empty master and no side file.
#[test]
fn tblastn_matrix_error_leaves_an_empty_master_and_no_side_file() {
    for format in ["13", "14"] {
        for target in [["-subject", "snucl.fna"], ["-db", "db/snucl"]] {
            let work = temp_dir("lcmatrix");
            let out = work.join("o.out");
            let mut args = vec!["tblastn", "-query", "qprot_unsearched.faa"];
            args.extend(target);
            args.extend([
                "-matrix",
                "blosum62",
                "-outfmt",
                format,
                "-out",
                out.to_str().unwrap(),
            ]);
            let output = run_in(&inputs(), &args, &[]);
            let label = format!("{format} {target:?}");
            assert_eq!(output.status.code(), Some(3), "{label}");
            assert_eq!(
                String::from_utf8_lossy(&output.stderr),
                "LOSAT engine error: unsupported score matrix\n",
                "{label}"
            );
            assert!(output.stdout.is_empty(), "{label}");
            assert_eq!(names(&work), ["o.out"], "{label}");
            assert_eq!(fs::read(&out).unwrap(), b"", "{label}");
            fs::remove_dir_all(work).ok();
        }
    }
}

/// A `-db` search whose taxonomy database has a name with bytes >= 0x80 for a sequence that is never reported
/// writes what NCBI writes (`holdmix_blastx_db_N`: NCBI never looks that taxid up), the side files and the
/// master included.
#[test]
fn blastx_with_an_unreported_taxonomy_name_writes_the_files_as_ncbi_does() {
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/high_bytes_utf8");
    for format in ["13", "14"] {
        equals_frozen_files(
            &format!("holdmix_blastx_db_{format}"),
            format,
            &blastx_args("qnx_late.fna", ["-db", "db/sprot_mixtax"]),
            &[("BLASTDB", taxdb.to_str().unwrap())],
            0,
            "",
        );
    }
}

/// An unopenable side file of that run: the side files are written in order, and the run stops at the one it
/// cannot open with NCBI's message (the files before it stay; the master stays empty).
#[test]
fn blastx_stops_at_a_side_file_it_cannot_open() {
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/high_bytes_utf8");
    for (format, extension) in [("13", "json"), ("14", "xml")] {
        for (blocked, written) in [(2, 1), (1, 0)] {
            let work = temp_dir("holdblocked");
            let out = work.join("holdmix_blastx_db.out");
            fs::create_dir(work.join(format!("holdmix_blastx_db.out_{blocked}.{extension}")))
                .unwrap();
            let mut args = blastx_args("qnx_late.fna", ["-db", "db/sprot_mixtax"]);
            args.extend(["-outfmt", format, "-out", out.to_str().unwrap()]);
            let output = run_in(&inputs(), &args, &[("BLASTDB", taxdb.to_str().unwrap())]);
            let label = format!("{format} blocked {blocked}");
            assert_eq!(output.status.code(), Some(1), "{label}");
            assert!(output.stdout.is_empty(), "{label}");
            assert_eq!(
                String::from_utf8_lossy(&output.stderr),
                "Command line argument error: Cannot open output file\n",
                "{label}"
            );
            assert_eq!(
                fs::read(&out).unwrap(),
                b"",
                "{label}: the master stays empty"
            );
            let mut expected = vec!["holdmix_blastx_db.out".to_string()];
            expected.push(format!("holdmix_blastx_db.out_{blocked}.{extension}"));
            for n in 1..=written {
                let name = format!("holdmix_blastx_db.out_{n}.{extension}");
                assert_eq!(
                    fs::read(work.join(&name)).unwrap(),
                    read_frozen(&format!("holdmix_blastx_db_{format}.out_{n}.{extension}")),
                    "{label}: {name}"
                );
                expected.push(name);
            }
            expected.sort();
            assert_eq!(names(&work), expected, "{label}");
            fs::remove_dir_all(work).ok();
        }
    }
}

/// DECISIONS 28/30 for 13 and 14: a taxonomy database name with a byte >= 0x80 that the second batch reports
/// (`high_bytes_utf8`, `db/sprot_tax`, `qnx_late.fna`) is written as NCBI BLAST+ 2.17.0 writes it
/// (`taxbad_blastx_db_{13,14}`: `BLASTDB=.../high_bytes_utf8 blastx -query qnx_late.fna -db db/sprot_tax
/// -num_threads 1 -outfmt N -out taxbad_blastx_db_N.out`, run in `tests/fixtures/outfmt16`): the JSON side
/// files hold the name as it is and the master lists both (exit status 0); the second XML2 side file is cut at
/// the byte, the master stays empty, and `Error: NCBI C++ Exception:` and its trace follow on standard error,
/// exit status 255.
#[test]
fn a_taxonomy_name_outside_us_ascii_in_a_later_batch_is_written_as_ncbi_writes_it() {
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/high_bytes_utf8");
    for (format, rc) in [("13", 0), ("14", 255)] {
        let case = format!("taxbad_blastx_db_{format}");
        let err = String::from_utf8(read_frozen(&format!("{case}.err"))).unwrap();
        equals_frozen_files(
            &case,
            format,
            &blastx_args("qnx_late.fna", ["-db", "db/sprot_tax"]),
            &[("BLASTDB", taxdb.to_str().unwrap())],
            rc,
            &err,
        );
    }
}

fn write_fasta(path: &Path, records: &[(&str, String)]) {
    let mut text = String::new();
    for (title, sequence) in records {
        text.push_str(&format!(">{title}\n{sequence}\n"));
    }
    fs::write(path, text).unwrap();
}

/// The title that NCBI BLAST+ 2.17.0 cannot make (punctuation alone) for 13 and 14 (as `a_title_of_punctuation_is_refused_in_15_and_16`):
/// in a query title (also in a later batch) or a `-subject` title it is refused where NCBI makes the report: the
/// side files of the reports before are written, the refused report's is empty (NCBI opens it before it makes the
/// report), and the master is empty. (The titles NCBI does write are the rows
/// `db.xb.*`, and the `-db` name `tests/xml_dbname.rs`.)
#[test]
fn a_title_of_punctuation_is_refused_in_13_and_14_after_the_files_of_the_reports_before() {
    let protein = "MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPKEMATPGWWNTDTLHMSEMGLWMHKYPKCMCVMVRPTDQSLRHWKIMHDANFEKLKIFHYMVGHGRTASEG";
    let codons: std::collections::HashMap<char, &str> = [
        ('A', "GCT"),
        ('C', "TGC"),
        ('D', "GAT"),
        ('E', "GAA"),
        ('F', "TTC"),
        ('G', "GGT"),
        ('H', "CAC"),
        ('I', "ATC"),
        ('K', "AAA"),
        ('L', "CTG"),
        ('M', "ATG"),
        ('N', "AAC"),
        ('P', "CCT"),
        ('Q', "CAG"),
        ('R', "CGT"),
        ('S', "TCT"),
        ('T', "ACC"),
        ('V', "GTG"),
        ('W', "TGG"),
        ('Y', "TAC"),
    ]
    .into_iter()
    .collect();
    let nucleotide: String = protein.chars().map(|c| codons[&c]).collect();
    let mut padded = String::new();
    while padded.len() < 10_003 {
        padded.push_str("ACGTTGCAAGCTTGCA");
    }
    let refused_title = |stderr: &str, what: &str| {
        stderr.contains(&format!(
            "{what} with punctuation that NCBI BLAST+ 2.17.0 crashes on when it makes the definition line is not supported by LOSAT's BLASTX"
        ))
    };
    for format in ["13", "14"] {
        for threads in ["1", "4", "8", "16"] {
            let work = temp_dir("q2");
            let (query, subject) = (work.join("q.fa"), work.join("s.fa"));
            let out = work.join("o.out");
            let run = || {
                run_in(
                    &work,
                    &[
                        "blastx",
                        "-query",
                        query.to_str().unwrap(),
                        "-subject",
                        subject.to_str().unwrap(),
                        "-num_threads",
                        threads,
                        "-outfmt",
                        format,
                        "-out",
                        out.to_str().unwrap(),
                    ],
                    &[],
                )
            };
            let extension = if format == "13" { "json" } else { "xml" };
            let side = |n: usize| format!("o.out_{n}.{extension}");
            // `before`: the reports before the refused one.
            let check = |output: &Output, what: &str, before: usize, label: &str| {
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(1), "{label}: {stderr}");
                assert!(refused_title(&stderr, what), "{label}: {stderr}");
                assert!(output.stdout.is_empty(), "{label}");
                let mut expected = vec!["o.out".to_string()];
                expected.extend((1..=before + 1).map(side));
                expected.extend(["q.fa".to_string(), "s.fa".to_string()]);
                assert_eq!(names(&work), expected, "{label}");
                for n in 1..=before + 1 {
                    let written = fs::read(work.join(side(n))).unwrap();
                    assert_eq!(written.is_empty(), n > before, "{label}: side file {n}");
                    fs::remove_file(work.join(side(n))).unwrap();
                }
                assert_eq!(fs::read(&out).unwrap(), b"", "{label}: the master is empty");
            };
            write_fasta(&subject, &[("s1 subject", protein.to_string())]);
            // a query title: the first query's, or the second's in the next batch
            for (first, second, before, label) in [
                (", ,", "q2 ok", 0, "first"),
                ("q1 ok", ", ,", 1, "second, same batch"),
            ] {
                write_fasta(
                    &query,
                    &[(first, nucleotide.clone()), (second, nucleotide.clone())],
                );
                check(
                    &run(),
                    "a query title",
                    before,
                    &format!("{format} {threads} {label}"),
                );
            }
            write_fasta(
                &query,
                &[("q1 ok", padded.clone()), (", ,", nucleotide.clone())],
            );
            check(
                &run(),
                "a query title",
                1,
                &format!("{format} {threads} later batch"),
            );
            // a subject title with a hit, in a batch after one without hits
            write_fasta(
                &query,
                &[("q1 no hit", padded.clone()), ("q2 ok", nucleotide.clone())],
            );
            write_fasta(
                &subject,
                &[
                    (
                        "s1 ok",
                        "WQERTYIPASDFGHKLCVNMWQERTYIPASDFGHKLCVNM".to_string(),
                    ),
                    (", ,", protein.to_string()),
                ],
            );
            check(
                &run(),
                "a subject title",
                1,
                &format!("{format} {threads} subject"),
            );
            fs::remove_dir_all(work).ok();
        }
    }
}

/// DECISIONS 22 (superseded 2026-12-01) for 13 and 14: BLASTX copies a query that is not a regular file
/// into an unnamed temporary file before the search (the read before the search) and writes
/// the files of the same query as a regular file, as NCBI does: the master and the side files, by
/// `-query -` and by `-query /dev/stdin` on a pipe.
#[cfg(unix)]
#[test]
fn a_blastx_query_that_is_not_a_regular_file_writes_the_regular_files_in_13_and_14() {
    let text = b">q1 plain\nATGGATTTCGAACAGCGGCATGAACCGTAA\n".to_vec();
    let subject = inputs().join("sprot.faa");
    for format in ["13", "14"] {
        let reference_dir = temp_dir("pipe_reference");
        fs::write(reference_dir.join("q.fa"), &text).unwrap();
        let reference = run_in(
            &reference_dir,
            &[
                "blastx",
                "-query",
                "q.fa",
                "-subject",
                subject.to_str().unwrap(),
                "-outfmt",
                format,
                "-out",
                "o.out",
            ],
            &[],
        );
        assert_ok(&reference, &format!("{format}: the regular file"));
        let mut expected = names(&reference_dir);
        expected.retain(|name| name != "q.fa");
        assert!(expected.contains(&"o.out".to_string()), "{format}");
        for query in ["-", "/dev/stdin"] {
            let work = temp_dir("pipe");
            let output = run_with_stdin(
                &work,
                &[
                    "blastx",
                    "-query",
                    query,
                    "-subject",
                    subject.to_str().unwrap(),
                    "-outfmt",
                    format,
                    "-out",
                    "o.out",
                ],
                &text,
            );
            let label = format!("{format} {query}");
            assert_ok(&output, &label);
            assert_eq!(output.stdout, reference.stdout, "{label}");
            assert_eq!(output.stderr, reference.stderr, "{label}");
            assert_eq!(names(&work), expected, "{label}");
            for name in &expected {
                assert_eq!(
                    fs::read(work.join(name)).unwrap(),
                    fs::read(reference_dir.join(name)).unwrap(),
                    "{label}: {name}"
                );
            }
            fs::remove_dir_all(work).ok();
        }
        fs::remove_dir_all(reference_dir).ok();
    }
}

/// An empty query file is `Query is Empty!` and an empty master; an empty pipe (TBLASTN, TBLASTX) a master with
/// no entry (run against NCBI BLAST+ 2.17.0 for the OF5c part 2 report; BLASTX's too, probed 2026-12-01 for
/// line RG-KB item 7e: its copy of a pipe keeps the pipe's rule, `IsIStreamEmpty` never calls it empty).
#[test]
fn an_empty_query_gives_an_empty_master_or_a_master_with_no_entry_in_the_other_programs() {
    let master14 = "<?xml version=\"1.0\"?>\n<BlastXML2\nxmlns=\"http://www.ncbi.nlm.nih.gov\"\nxmlns:xi=\"http://www.w3.org/2003/XInclude\"\nxmlns:xs=\"http://www.w3.org/2001/XMLSchema-instance\"\nxs:schemaLocation=\"http://www.ncbi.nlm.nih.gov http://www.ncbi.nlm.nih.gov/data_specs/schema_alt/NCBI_BlastOutput2.xsd\">\n</BlastXML2>\n";
    let master13 = "{\n\t\"BlastJSON\": [\n\t]\n}";
    let subject = inputs().join("snucl.fna");
    let db = inputs().join("db/snucl");
    for program in ["tblastn", "tblastx", "blastx"] {
        let (subject, db) = if program == "blastx" {
            (inputs().join("sprot.faa"), inputs().join("db/sprot"))
        } else {
            (subject.clone(), db.clone())
        };
        for (format, expected) in [("14", master14), ("13", master13)] {
            for target in [
                ["-subject", subject.to_str().unwrap()],
                ["-db", db.to_str().unwrap()],
            ] {
                for threads in ["1", "4", "8", "16"] {
                    let root = temp_dir("emptypipe2");
                    let mut args = vec![program, "-query", "-"];
                    args.extend(target);
                    args.extend(["-num_threads", threads, "-outfmt", format, "-out", "o.out"]);
                    let output = run_with_stdin(&root, &args, b"");
                    let label = format!("{program} {format} {target:?}");
                    assert_ok(&output, &label);
                    assert_eq!(names(&root), ["o.out"], "{label}");
                    assert_eq!(
                        String::from_utf8_lossy(&fs::read(root.join("o.out")).unwrap()),
                        expected,
                        "{label}"
                    );
                    fs::remove_dir_all(root).ok();
                }
            }
            // an empty query file
            let root = temp_dir("emptyfile2");
            fs::write(root.join("empty.fa"), b"").unwrap();
            let output = run_in(
                &root,
                &[
                    program,
                    "-query",
                    "empty.fa",
                    "-subject",
                    subject.to_str().unwrap(),
                    "-outfmt",
                    format,
                    "-out",
                    "o.out",
                ],
                &[],
            );
            assert_eq!(output.status.code(), Some(0), "{program} {format}");
            assert!(output.stdout.is_empty());
            assert_eq!(
                String::from_utf8_lossy(&output.stderr),
                format!("Warning: [{program}] Query is Empty!\n")
            );
            assert_eq!(names(&root), ["empty.fa", "o.out"]);
            assert_eq!(fs::read(root.join("o.out")).unwrap(), b"");
            fs::remove_dir_all(root).ok();
        }
    }
}

/// 13 and 14 to standard output for BLASTX, TBLASTN and TBLASTX are NCBI's error as for the other programs
/// (`src/cli_v2_tests.rs` checks the message of each program; here: nothing is written and no search starts).
#[test]
fn outfmt_13_and_14_to_standard_output_ask_for_a_file_name_in_every_program() {
    let root = temp_dir("stdout2");
    for (program, query, target) in [
        ("blastx", "qnx_late.fna", ["-subject", "sprot.faa"]),
        ("tblastn", "qprot_bad.faa", ["-subject", "snucl.fna"]),
        ("tblastx", "qnucl_valid.fna", ["-subject", "snucl.fna"]),
    ] {
        for format in ["13", "14"] {
            for out in [None, Some("-")] {
                let mut args = vec![program, "-query", query];
                args.extend(target);
                args.extend(["-outfmt", format]);
                if let Some(out) = out {
                    args.extend(["-out", out]);
                }
                let output = run_in(&inputs(), &args, &[]);
                let label = format!("{program} {format} {out:?}");
                assert_eq!(output.status.code(), Some(1), "{label}");
                assert!(output.stdout.is_empty(), "{label}");
                assert!(
                    String::from_utf8_lossy(&output.stderr)
                        .contains(&format!("Please provide a file name for outfmt {format}.")),
                    "{label}: {}",
                    String::from_utf8_lossy(&output.stderr)
                );
            }
        }
    }
    assert_eq!(names(&root).len(), 0);
    fs::remove_dir_all(root).ok();
}

/// `api::run_to_file` writes outfmt 13 and 14 as the command line writes them with `-out r` in
/// every program: the master file and each side file, by the names of the files, and the command
/// line's standard error to the diagnostics. The same test of the crate
/// (`api/local_blast_tests/outfmt13_14.rs`) holds the other half: the caller's receiver of side
/// files (`OutputSink::Files`, LOSAT Web) of `run_local` gets what `run_to_file` writes.
#[test]
fn run_local_writes_outfmt_13_and_14_to_a_receiver_as_the_command_line_writes_files() {
    let work = temp_dir("receiver");
    let pquery = {
        // qprot_bad.faa has a bad third record: use the first two
        let valid = work.join("qprot_valid.faa");
        let text = fs::read_to_string(inputs().join("qprot_bad.faa")).unwrap();
        fs::write(&valid, text.split(">q3").next().unwrap()).unwrap();
        valid
    };
    let (sprot, snucl) = (inputs().join("sprot.faa"), inputs().join("snucl.fna"));
    let (nquery, xquery) = (
        inputs().join("qnucl_valid.fna"),
        inputs().join("qnx_late.fna"),
    );
    let cases: [(Program, &Path, &Path, &[&str]); 5] = [
        (Program::Blastp, &frozen().join("qprot.faa"), &sprot, &[]),
        (Program::Blastn, &nquery, &snucl, &[]),
        (Program::Blastx, &xquery, &sprot, &[]),
        (Program::Tblastn, &pquery, &snucl, &[]),
        (
            Program::Tblastx,
            &nquery,
            &snucl,
            &["-evalue", "1e-20", "-max_hsps", "2"],
        ),
    ];
    // The master file, the side files `r_<n>.<ext>` in the order of their numbers, and the
    // command line's standard error or the diagnostics.
    let side_files = |dir: &Path, ext: &str| {
        let mut sides = Vec::new();
        for n in 1.. {
            let name = format!("r_{n}.{ext}");
            match fs::read(dir.join(&name)) {
                Ok(bytes) => sides.push((name, bytes)),
                Err(_) => break,
            }
        }
        sides
    };
    for (program, query, subject, extra) in cases {
        for (format, ext) in [("13", "json"), ("14", "xml")] {
            let what = format!("{} {format}", program.name());
            let dir = work.join(format!("{}_{format}", program.name()));
            fs::create_dir_all(&dir).unwrap();
            let mut argv = vec![
                program.name(),
                "-query",
                query.to_str().unwrap(),
                "-subject",
                subject.to_str().unwrap(),
            ];
            argv.extend_from_slice(extra);
            let mut cli_argv = argv.clone();
            cli_argv.extend_from_slice(&["-num_threads", "1", "-outfmt", format, "-out", "r"]);
            let cli_run = run_in(&dir, &cli_argv, &[]);
            assert_ok(&cli_run, &what);
            let cli_sides = side_files(&dir, ext);
            assert!(
                cli_sides.len() >= 2,
                "{what}: {} side files",
                cli_sides.len()
            );
            let cli_master = fs::read(dir.join("r")).unwrap();

            let library_dir = work.join(format!("{}_{format}_api", program.name()));
            fs::create_dir_all(&library_dir).unwrap();
            let mut options = extra.to_vec();
            options.extend_from_slice(&["-num_threads", "1"]);
            let (result, diagnostics) = Files::new(program, query, subject).write_file(
                format,
                &options,
                &library_dir.join("r"),
            );
            result.unwrap_or_else(|error| panic!("{what}: {error}"));
            assert!(
                fs::read(library_dir.join("r")).unwrap() == cli_master,
                "{what}: master"
            );
            assert!(
                side_files(&library_dir, ext) == cli_sides,
                "{what}: side files"
            );
            assert_eq!(
                String::from_utf8_lossy(&diagnostics),
                String::from_utf8_lossy(&cli_run.stderr),
                "{what}: diagnostics"
            );
        }
    }
    fs::remove_dir_all(work).ok();
}

// ---- OF5c review fixes (DECISIONS 35) ----

/// The inputs of the probes `W1` of the OF5c review: three query batches (BLASTX reads batches of 10,002 bases) of
/// which the third is `third_query`, and a `-subject` file whose second sequence has no hit.
fn write_three_batches(work: &Path, third_query: &str) -> (PathBuf, PathBuf) {
    let protein = "MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPKEMATPGWWNTDTLHMSEMGLWMHKYPKCMCVMVRPTDQSLRHWKIMHDANFEKLKIFHYMVGHGRTASEG";
    let codons: std::collections::HashMap<char, &str> = [
        ('A', "GCT"),
        ('C', "TGC"),
        ('D', "GAT"),
        ('E', "GAA"),
        ('F', "TTC"),
        ('G', "GGT"),
        ('H', "CAC"),
        ('I', "ATC"),
        ('K', "AAA"),
        ('L', "CTG"),
        ('M', "ATG"),
        ('N', "AAC"),
        ('P', "CCT"),
        ('Q', "CAG"),
        ('R', "CGT"),
        ('S', "TCT"),
        ('T', "ACC"),
        ('V', "GTG"),
        ('W', "TGG"),
        ('Y', "TAC"),
    ]
    .into_iter()
    .collect();
    let nucleotide: String = protein.chars().map(|c| codons[&c]).collect();
    let mut padded = String::new();
    while padded.len() < 10_003 {
        padded.push_str("ACGTTGCAAGCTTGCA");
    }
    let (query, subject) = (work.join("q.fa"), work.join("s.fa"));
    write_fasta(
        &query,
        &[
            ("q1 no hit", padded.clone()),
            ("q2 hit", format!("{nucleotide}{padded}")),
            ("q3 later", third_query.to_string()),
        ],
    );
    write_fasta(
        &subject,
        &[
            ("s1 subject", protein.to_string()),
            (
                "s2 no hit",
                "WQERTYIPASDFGHKLCVNMWQERTYIPASDFGHKLCVNM".to_string(),
            ),
        ],
    );
    (query, subject)
}

/// DECISIONS 35 S1 (OF5c review, probe `W1` and its later-batch-failure variant): a run opens each side file
/// when NCBI does, so a directory in the place of side file 1 stops the run when the first report
/// is written (a `-subject` run writes it when the second arrives), with NCBI's message alone: the third batch is
/// not read, so neither its reader warning nor its failure comes first. The directory stays and the master is empty.
#[test]
fn blastx_stops_at_an_unopenable_side_file_before_it_reads_the_later_batches() {
    let warned = format!("{}ACGTJJACGT{}", "ACGT".repeat(2400), "ACGT".repeat(100));
    for (format, extension) in [("13", "json"), ("14", "xml")] {
        for (label, third) in [("warning", warned.as_str()), ("bad batch", "ACGT%%%%")] {
            for threads in ["1", "4", "8", "16"] {
                let work = temp_dir("early");
                let (query, subject) = write_three_batches(&work, third);
                let out = work.join("o.out");
                let side = work.join(format!("o.out_1.{extension}"));
                fs::create_dir(&side).unwrap();
                let output = run_in(
                    &work,
                    &[
                        "blastx",
                        "-query",
                        query.to_str().unwrap(),
                        "-subject",
                        subject.to_str().unwrap(),
                        "-evalue",
                        "1e-5",
                        "-num_threads",
                        threads,
                        "-outfmt",
                        format,
                        "-out",
                        out.to_str().unwrap(),
                    ],
                    &[],
                );
                let what = format!("{format} {label} {threads}");
                assert_eq!(output.status.code(), Some(1), "{what}");
                assert!(output.stdout.is_empty(), "{what}");
                assert_eq!(
                    String::from_utf8_lossy(&output.stderr),
                    "Command line argument error: Cannot open output file\n",
                    "{what}"
                );
                assert_eq!(fs::read(&out).unwrap(), b"", "{what}: the master is empty");
                assert!(side.is_dir(), "{what}");
                assert_eq!(
                    names(&work),
                    [
                        "o.out",
                        format!("o.out_1.{extension}").as_str(),
                        "q.fa",
                        "s.fa"
                    ],
                    "{what}"
                );
                fs::remove_dir_all(work).ok();
            }
        }
    }
}

/// The same run with nothing in the way writes the files and the master, and no other file, the third
/// query's warning included.
#[test]
fn blastx_with_free_side_files_writes_them_all_and_nothing_else() {
    let warned = format!("{}ACGTJJACGT{}", "ACGT".repeat(2400), "ACGT".repeat(100));
    for (format, extension) in [("13", "json"), ("14", "xml")] {
        let work = temp_dir("free");
        let (query, subject) = write_three_batches(&work, &warned);
        let out = work.join("o.out");
        // an existing side file is replaced; a higher number stays
        fs::write(
            work.join(format!("o.out_1.{extension}")),
            b"stale stale stale",
        )
        .unwrap();
        fs::write(work.join(format!("o.out_9.{extension}")), b"stale").unwrap();
        let output = run_in(
            &work,
            &[
                "blastx",
                "-query",
                query.to_str().unwrap(),
                "-subject",
                subject.to_str().unwrap(),
                "-evalue",
                "1e-5",
                "-num_threads",
                "1",
                "-outfmt",
                format,
                "-out",
                out.to_str().unwrap(),
            ],
            &[],
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(0), "{format}: {stderr}");
        assert!(
            stderr.contains("Ignoring invalid residues"),
            "{format}: {stderr}"
        );
        let mut expected = vec![
            "o.out".to_string(),
            format!("o.out_1.{extension}"),
            format!("o.out_2.{extension}"),
            format!("o.out_3.{extension}"),
            format!("o.out_9.{extension}"),
            "q.fa".to_string(),
            "s.fa".to_string(),
        ];
        expected.sort();
        assert_eq!(names(&work), expected, "{format}");
        assert_ne!(
            fs::read(work.join(format!("o.out_1.{extension}"))).unwrap(),
            b"stale stale stale"
        );
        assert_eq!(
            fs::read(work.join(format!("o.out_9.{extension}"))).unwrap(),
            b"stale"
        );
        fs::remove_dir_all(work).ok();
    }
}

/// `-export_search_strategy /dev/stderr`: the third query's warning comes before the request of its own batch and
/// after those of the batches before, as in NCBI BLAST+ 2.17.0 (probe of line OWN-BX, 2027-01-01, standard error as a
/// pipe), also with a `-subject` title that LOSAT refuses where it has a hit (until then such a run held its files,
/// and the warning came after every request).
/// Linux only: the path of standard error.
#[cfg(target_os = "linux")]
#[test]
fn blastx_warns_between_the_strategy_requests_as_ncbi() {
    let warned = format!("{}ACGTJJACGT{}", "ACGT".repeat(2400), "ACGT".repeat(100));
    for format in ["13", "14"] {
        let work = temp_dir("requests");
        let (query, subject) = write_three_batches(&work, &warned);
        let records = fs::read_to_string(&subject).unwrap();
        fs::write(
            &subject,
            format!("{records}>, ,\nWWWWCCCCHHHHWWWWCCCCHHHH\n"),
        )
        .unwrap();
        let output = run_in(
            &work,
            &[
                "blastx",
                "-query",
                query.to_str().unwrap(),
                "-subject",
                subject.to_str().unwrap(),
                "-evalue",
                "1e-5",
                "-num_threads",
                "1",
                "-outfmt",
                format,
                "-out",
                work.join("o.out").to_str().unwrap(),
                "-export_search_strategy",
                "/dev/stderr",
            ],
            &[],
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(0), "{format}: {stderr}");
        let order: Vec<&str> = stderr
            .lines()
            .filter_map(|line| {
                ["Blast4-request", "Ignoring invalid residues"]
                    .into_iter()
                    .find(|text| line.contains(text))
            })
            .collect();
        assert_eq!(
            order,
            [
                "Blast4-request",
                "Blast4-request",
                "Ignoring invalid residues",
                "Blast4-request"
            ],
            "{format}"
        );
        fs::remove_dir_all(work).ok();
    }
}

/// A write to a side file that fails after it was opened (the file is a link to `/dev/full`) posts NCBI 2.17.0's
/// errors in all five programs (line RG item T6a, survey T6 D8; PD exception 7
/// withdrawn): a document that NCBI's file buffer writes before its end fails there, the buffer's write fault
/// (`Error: (802.5) [<program>] CObjectOStream: error at byte <N>: stack is empty: write fault`), and the run stops
/// with an empty master and no side file after the failed one; a document that the file's buffer holds to its end
/// fails at its last flush, posts NCBI's chain of `cannot close output stream`, and the run goes on (the master
/// written). NCBI's run ends with exit status 0 in both; LOSAT's ends as a failed write: exit status 6 and "BLAST
/// failed to write output" once after NCBI's posts (`cli::NativeError::write_failure`; Owner decision RGCUT-1,
/// 2026-12-04).
/// Linux only: macOS and Windows have no `/dev/full`.
#[cfg(target_os = "linux")]
#[test]
fn a_side_file_write_error_gives_one_answer_in_every_program() {
    let query = frozen().join("qprot.faa");
    let sprot = inputs().join("sprot.faa");
    let qnucl = inputs().join("qnucl_valid.fna");
    let snucl = inputs().join("snucl.fna");
    let db_snucl = inputs().join("db/snucl");
    let db_sprot = inputs().join("db/sprot");
    let (query, sprot, qnucl, snucl, db_snucl, db_sprot) = (
        query.to_str().unwrap().to_string(),
        sprot.to_str().unwrap().to_string(),
        qnucl.to_str().unwrap().to_string(),
        snucl.to_str().unwrap().to_string(),
        db_snucl.to_str().unwrap().to_string(),
        db_sprot.to_str().unwrap().to_string(),
    );
    let strs = |args: &[&str]| args.iter().map(|a| a.to_string()).collect::<Vec<_>>();
    // (label, arguments before -outfmt)
    let cases: Vec<(&str, Vec<String>)> = vec![
        (
            "blastp -subject",
            strs(&["blastp", "-query", &query, "-subject", &sprot]),
        ),
        (
            "blastp -db",
            strs(&["blastp", "-query", &query, "-db", &db_sprot]),
        ),
        (
            "blastn -subject",
            strs(&["blastn", "-query", &qnucl, "-subject", &snucl]),
        ),
        (
            "blastn -db",
            strs(&["blastn", "-query", &qnucl, "-db", &db_snucl]),
        ),
        (
            "tblastn -subject",
            strs(&["tblastn", "-query", &query, "-subject", &snucl]),
        ),
        (
            "tblastn -db",
            strs(&["tblastn", "-query", &query, "-db", &db_snucl]),
        ),
        (
            "tblastx -subject",
            strs(&[
                "tblastx", "-query", &qnucl, "-subject", &snucl, "-evalue", "1e-20",
            ]),
        ),
        (
            "tblastx -db",
            strs(&[
                "tblastx", "-query", &qnucl, "-db", &db_snucl, "-evalue", "1e-20",
            ]),
        ),
        (
            "blastx -subject",
            strs(&[
                "blastx",
                "-query",
                inputs().join("qnx_late.fna").to_str().unwrap(),
                "-subject",
                &sprot,
                "-evalue",
                "1e-5",
            ]),
        ),
        (
            "blastx -db",
            strs(&[
                "blastx",
                "-query",
                inputs().join("qnx_late.fna").to_str().unwrap(),
                "-db",
                &db_sprot,
            ]),
        ),
    ];
    for (format, extension) in [("13", "json"), ("14", "xml")] {
        for (label, args) in &cases {
            let work = temp_dir("devfull");
            let mut args = args.clone();
            let out = work.join("o.out");
            std::os::unix::fs::symlink("/dev/full", work.join(format!("o.out_1.{extension}")))
                .unwrap();
            args.extend(strs(&[
                "-num_threads",
                "1",
                "-outfmt",
                format,
                "-out",
                out.to_str().unwrap(),
            ]));
            let args: Vec<&str> = args.iter().map(String::as_str).collect();
            let output = run_in(&inputs(), &args, &[]);
            let what = format!("{label} {format}");
            let full_stderr = String::from_utf8_lossy(&output.stderr);
            let program = args[0];
            assert_eq!(output.status.code(), Some(6), "{what}: {full_stderr}");
            assert!(output.stdout.is_empty(), "{what}");
            // NCBI's posts, then LOSAT's end of the failed write once.
            let stderr = full_stderr
                .strip_suffix("BLAST failed to write output\n")
                .unwrap_or_else(|| panic!("{what}: {full_stderr}"));
            assert!(
                !stderr.contains("BLAST failed to write output"),
                "{what}: {full_stderr}"
            );
            // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
            let fault = losat::wording::losat_text(&format!(
                "Error: (802.5) [{program}] CObjectOStream: error at byte "
            ))
            .into_owned();
            let at = stderr
                .find(&fault)
                .unwrap_or_else(|| panic!("{what}: {stderr}"));
            let rest = &stderr[at + fault.len()..];
            let digits = rest.chars().take_while(char::is_ascii_digit).count();
            assert!(digits > 0, "{what}: {stderr}");
            match &rest[digits..] {
                ": stack is empty: write fault\n" => {
                    assert_eq!(fs::read(&out).unwrap(), b"", "{what}: the master is empty");
                    assert!(
                        !work.join(format!("o.out_2.{extension}")).exists(),
                        "{what}: no side file after the failed one"
                    );
                }
                chain => {
                    let n = &rest[..digits];
                    // NCBI's chain of the failed close, in LOSAT's words (`wording::losat_text`).
                    let ncbi = format!(
                        ": stack is empty: cannot close output stream\n\
                         Error: (CIOException::eFlush) [{program}] COStreamBuffer::Flush: failed\n\
                         Error: (CSerialException::eIoError) [{program}] byte {n}: cannot close \
                         output stream\n\
                         Error: (802.4) [{program}] Cannot close serializing output stream \
                         (CSerialException::eIoError) byte {n}: cannot close output stream\n"
                    );
                    assert_eq!(chain, losat::wording::losat_text(&ncbi), "{what}");
                    assert!(!fs::read(&out).unwrap().is_empty(), "{what}: the master");
                }
            }
            fs::remove_dir_all(work).ok();
        }
    }
}
