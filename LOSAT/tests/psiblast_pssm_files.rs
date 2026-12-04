//! psiblast's PSSM files when a run fails (line PS, PS3, the review's B1, B2 and S1). NCBI writes a
//! query's `-out_pssm` file after its report (`SavePssmToFile`), so a run that fails before its
//! reports are out leaves every PSSM file as it was, and a file that cannot be written ends the run
//! after that query's report. LOSAT stages the files before the reports and writes them after
//! (`algorithm::psiblast::pssm::PssmFiles`). The runs need Linux's `/dev/full` (every write fails
//! with ENOSPC) and `/dev/stdout`.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:319-321

use std::path::{Path, PathBuf};
use std::process::Command;
#[cfg(target_os = "linux")]
use std::process::Output;

mod temp_support;
use temp_support::{unique_dir, TempFile, TempPath};

const BIN: &str = env!("CARGO_BIN_EXE_losat");

/// One `losat psiblast -db tests/db_search/paja -query tests/fasta/psiblast/<query>
/// -save_pssm_after_last_round <args>` from `LOSAT/`, with `HOME` the empty directory `home` and
/// without the variables that change a search (`LOSAT_BLASTX_WORKER_LOG` stays: an
/// `--all-features` binary writes its probe there).
#[cfg(target_os = "linux")]
fn psiblast(query: &str, args: &[&str], home: &Path) -> Output {
    let mut command = losat_psiblast(home);
    command
        .args(["-db", "tests/db_search/paja"])
        .args(["-query", &format!("tests/fasta/psiblast/{query}")])
        .args(["-num_threads", "1", "-save_pssm_after_last_round"])
        .args(args);
    command.output().expect("run LOSAT CLI")
}

/// `losat psiblast` from `LOSAT/`, with `HOME` the directory `home` and without the variables that
/// change a search.
fn losat_psiblast(home: &Path) -> Command {
    let mut command = Command::new(BIN);
    command
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .arg("psiblast");
    for (name, _) in std::env::vars() {
        if name.starts_with("LOSAT_X_")
            || name == "LOSAT_TIMING"
            || name.starts_with("NCBI")
            || name.starts_with("BLAST")
            || matches!(
                name.as_str(),
                "BATCH_SIZE" | "BL2SEQ_LEGACY" | "CHUNK_SIZE" | "PRE_FETCH_SEQS_LIMIT"
            )
        {
            command.env_remove(name);
        }
    }
    command.env("HOME", home).env("USERPROFILE", home);
    command
}

/// An empty directory of the test's own for the PSSM files, and one for HOME: the two are in a
/// directory that is removed (with the files) when the first value, which the test keeps to its
/// end, is dropped.
fn scratch(tag: &str) -> (TempPath, PathBuf, PathBuf) {
    let base = unique_dir(&format!("losat_psiblast_pssm_{tag}"));
    let (files, home) = (base.join("files"), base.join("home"));
    std::fs::create_dir_all(&files).unwrap();
    std::fs::create_dir_all(&home).unwrap();
    (base, files, home)
}

#[cfg(target_os = "linux")]
fn names(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().into_string().unwrap())
        .collect();
    names.sort();
    names
}

fn path(path: &Path) -> &str {
    path.to_str().unwrap()
}

// NCBI 2.17.0 (the review of PS3, `pre_full`, `full2`): `-out /dev/full` fails with status 6 and
// "BLAST failed to write output" before `SavePssmToFile`; no PSSM file is made and an existing
// one keeps its bytes.
#[cfg(target_os = "linux")]
#[test]
fn a_report_write_error_leaves_the_pssm_files_as_they_were() {
    let (_base, dir, home) = scratch("full");
    let file = dir.join("p.asn");
    let failed = |args: &[&str]| {
        let output = psiblast("two.faa", args, &home);
        assert_eq!(output.status.code(), Some(6), "{args:?}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains("BLAST failed to write output"),
            "{args:?}"
        );
    };
    failed(&["-out_pssm", path(&file), "-out", "/dev/full"]);
    failed(&[
        "-out_pssm",
        path(&file),
        "-save_each_pssm",
        "-out_ascii_pssm",
        path(&dir.join("p.txt")),
        "-out",
        "/dev/full",
    ]);
    assert!(names(&dir).is_empty());
    let previous = b"previous file\n";
    for name in ["p.asn", "p.asn.1"] {
        std::fs::write(dir.join(name), previous).unwrap();
    }
    failed(&["-out_pssm", path(&file), "-out", "/dev/full"]);
    failed(&[
        "-out_pssm",
        path(&file),
        "-save_each_pssm",
        "-out",
        "/dev/full",
    ]);
    assert_eq!(names(&dir), ["p.asn", "p.asn.1"]);
    for name in ["p.asn", "p.asn.1"] {
        assert_eq!(std::fs::read(dir.join(name)).unwrap(), previous, "{name}");
    }
    // The same run with a report that can be written replaces them.
    let output = psiblast(
        "two.faa",
        &["-out_pssm", path(&file), "-outfmt", "6"],
        &home,
    );
    assert_eq!(output.status.code(), Some(0));
    assert!(std::fs::read(&file)
        .unwrap()
        .starts_with(b"PssmWithParameters ::= {"));
    assert_eq!(names(&dir), ["p.asn", "p.asn.1"]);
}

// NCBI 2.17.0 (the review of PS3; the rejection row db.ps.asn.rej.nodir.7 has the same stdout): an
// -out_pssm file that cannot be written ends the run after the first query's report, without the
// epilog; NCBI then writes its serial-stream error with status 0, LOSAT its refusal.
#[cfg(target_os = "linux")]
#[test]
fn an_unwritable_pssm_file_stops_after_the_querys_report() {
    let (_base, dir, home) = scratch("devfull");
    let output = psiblast(
        "two.faa",
        &["-out_pssm", "/dev/full", "-outfmt", "7"],
        &home,
    );
    let ncbi = losat::wording::losat_output_bytes(
        &std::fs::read(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/db_search/db.ps.asn.rej.nodir.7.out"),
        )
        .unwrap(),
    )
    .into_owned();
    assert_eq!(output.status.code(), Some(1));
    assert_eq!(output.stdout, ncbi);
    assert!(String::from_utf8_lossy(&output.stderr)
        .contains("a -out_pssm file that cannot be written (/dev/full: "));
    assert!(names(&dir).is_empty());
}

// The review of PS3 (B2): NCBI writes a PSSM file that is also a report stream among the reports'
// bytes in an order of their buffers (`devout`, `devfile`, `outalias`), which LOSAT refuses before
// the search.
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_file_that_is_a_report_stream_is_refused_before_the_search() {
    let (_base, dir, home) = scratch("alias");
    let report = dir.join("r.txt");
    for (args, text) in [
        (
            vec!["-out_pssm", "/dev/stdout"],
            "an -out_pssm file that is also the standard output (/dev/stdout) is not supported by LOSAT's PSIBLAST",
        ),
        (
            vec!["-out_ascii_pssm", "/dev/stdout"],
            "an -out_ascii_pssm file that is also the standard output (/dev/stdout) is not supported by LOSAT's PSIBLAST",
        ),
        (
            vec!["-out_pssm", path(&report), "-out", path(&report)],
            "an -out_pssm file that is also the -out file (",
        ),
    ] {
        let output = psiblast("two.faa", &args, &home);
        assert_eq!(output.status.code(), Some(1), "{args:?}");
        assert!(output.stdout.is_empty(), "{args:?}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(text),
            "{args:?}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
}

// NCBI 2.17.0 (the review of PS4a, S3; probes s3.file.6, s3.stdin.6, s3.stdin.trunc and
// s3.stdin.empty of `PS/tmp/fix4a`): `-in_pssm -` reads the PSSM from the standard input, as
// `CArg_InputFile` reads `-` (ncbiargs.cpp:717-721); the search gives the bytes of the run that names
// the file, and NCBI's errors name the file `-`.
#[test]
fn in_pssm_dash_reads_the_standard_input() {
    let (_base, _, home) = scratch("stdin");
    let pssm =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/db_search/db.ps.asn.rnd.6.asn");
    let run = |in_pssm: &str, stdin: std::process::Stdio| {
        let mut command = losat_psiblast(&home);
        command
            .args(["-in_pssm", in_pssm, "-db", "tests/db_search/paja"])
            .args(["-comp_based_stats", "0", "-evalue", "1000", "-outfmt", "6"])
            .args(["-num_threads", "1"])
            .stdin(stdin);
        command.output().expect("run LOSAT CLI")
    };
    let named = run(path(&pssm), std::process::Stdio::null());
    let piped = run("-", std::fs::File::open(&pssm).unwrap().into());
    assert_eq!(named.status.code(), Some(0));
    assert!(!named.stdout.is_empty());
    assert_eq!(
        (piped.status.code(), &piped.stdout, &piped.stderr),
        (named.status.code(), &named.stdout, &named.stderr)
    );
    let truncated = std::fs::read(&pssm).unwrap();
    let half = TempFile::new("losat_psiblast_pssm_stdin_cut", "cut.asn");
    std::fs::write(&half, &truncated[..truncated.len() / 2]).unwrap();
    let cut = run("-", std::fs::File::open(&half).unwrap().into());
    drop(half);
    assert_eq!(cut.status.code(), Some(1));
    assert_eq!(
        cut.stderr,
        b"LOSAT query/options error: Unrecognized format for PSSM in - (must be PssmWithParameters)\nPlease refer to the LOSAT user manual.\n"
    );
    let empty = run("-", std::process::Stdio::null());
    assert_eq!(empty.status.code(), Some(1));
    assert_eq!(
        empty.stderr,
        b"LOSAT query/options error: Unsupported format for PSSM\nPlease refer to the LOSAT user manual.\n"
    );
}

// Line PS, PS5a (DECISIONS 15; NCBI 2.17.0 step-1 cases f.bad.asn, f.bad.ascii): with more rounds
// the PSSM files are written between the rounds, the first at the start of round 2, after round 1's
// report. An `-out_pssm` file that cannot be written ends the run there (NCBI: its serial-stream
// write error, status 0; LOSAT: its refusal), without round 2 and the epilog; an `-out_ascii_pssm`
// file that cannot be opened gets nothing, as NCBI's `ofstream`, and the run goes on to its end,
// which is then LOSAT's write failure (NCBI: status 0; Owner decision RGCUT-1, 2026-12-04).
#[cfg(target_os = "linux")]
#[test]
fn an_unwritable_pssm_file_stops_the_rounds_after_the_round_before() {
    let (_base, dir, home) = scratch("rounds");
    let run = |iterations: &str, args: &[&str]| {
        let mut command = losat_psiblast(&home);
        command
            .args(["-db", "tests/db_search/paja"])
            .args(["-query", "tests/fasta/psiblast/tk.faa"])
            .args([
                "-num_threads",
                "1",
                "-num_iterations",
                iterations,
                "-outfmt",
                "6",
            ])
            .args(args);
        command.output().expect("run LOSAT CLI")
    };
    let rounds = |args: &[&str]| run("3", args);
    let one_round = run("1", &[]);
    assert_eq!(one_round.status.code(), Some(0));
    let stopped = rounds(&["-out_pssm", "/dev/full"]);
    assert_eq!(stopped.status.code(), Some(1));
    assert_eq!(stopped.stdout, one_round.stdout);
    assert!(String::from_utf8_lossy(&stopped.stderr)
        .contains("a -out_pssm file that cannot be written (/dev/full: "));
    let missing = dir.join("nodir").join("f.txt");
    let failed = rounds(&["-out_ascii_pssm", path(&missing)]);
    assert_eq!(failed.status.code(), Some(6));
    assert!(failed.stdout.ends_with(b"\nSearch has CONVERGED!\n"));
    assert_eq!(failed.stdout, rounds(&[]).stdout);
    assert!(failed.stderr.ends_with(b"BLAST failed to write output\n"));
    assert!(names(&dir).is_empty());
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:246-248 (cited at
// `algorithm::psiblast::in_pssm_files`): with `-in_pssm` the first `SavePssmToFile` writes the
// input PSSM before round 1, after the prolog (NCBI 2.17.0, `-in_pssm tk.asn -num_iterations 2
// -out_pssm nodir/f.asn -outfmt 0`: the prolog, then its serial-stream write error, status 0).
// LOSAT writes the same prolog and refuses there (DECISIONS 10 of line PS); an `-out_ascii_pssm`
// file that cannot be opened gets nothing, and the run ends after its reports with LOSAT's write
// failure (NCBI: status 0; Owner decision RGCUT-1, 2026-12-04).
#[cfg(target_os = "linux")]
#[test]
fn an_unwritable_pssm_file_of_in_pssm_stops_before_round_1() {
    let (_base, dir, home) = scratch("in_pssm_rounds");
    let run = |outfmt: &str, args: &[&str]| {
        let mut command = losat_psiblast(&home);
        command
            .args(["-db", "tests/db_search/paja"])
            .args(["-in_pssm", "tests/fixtures/db_search/db.ps.asn.rnd.6.asn"])
            .args([
                "-num_threads",
                "1",
                "-num_iterations",
                "2",
                "-outfmt",
                outfmt,
            ])
            .args(args);
        command.output().expect("run LOSAT CLI")
    };
    let full = run("0", &[]);
    assert_eq!(full.status.code(), Some(0));
    let stopped = run("0", &["-out_pssm", "/dev/full"]);
    assert_eq!(stopped.status.code(), Some(1));
    let prolog_end = full
        .stdout
        .windows(6)
        .position(|window| window == b"Query=")
        .expect("a Query= line");
    let prolog = full.stdout[..prolog_end]
        .split(|&byte| byte == b'\n')
        .take_while(|line| !line.starts_with(b"Results from round"))
        .map(|line| line.len() + 1)
        .sum::<usize>();
    assert_eq!(stopped.stdout, full.stdout[..prolog]);
    assert!(String::from_utf8_lossy(&stopped.stderr)
        .contains("a -out_pssm file that cannot be written (/dev/full: "));
    let tabular = run("6", &["-out_pssm", "/dev/full"]);
    assert_eq!(tabular.status.code(), Some(1));
    assert!(tabular.stdout.is_empty());
    let missing = dir.join("nodir").join("f.txt");
    let failed = run("6", &["-out_ascii_pssm", path(&missing)]);
    assert_eq!(failed.status.code(), Some(6));
    assert_eq!(failed.stdout, run("6", &[]).stdout);
    assert!(failed.stderr.ends_with(b"BLAST failed to write output\n"));
    // The same with `/dev/full`, the report in XML2 and the search strategy on standard output
    // with it (the form of a row that the strategy fixtures held with NCBI's status 0).
    let strategy = [
        "-out_ascii_pssm",
        "/dev/full",
        "-export_search_strategy",
        "-",
    ];
    let failed = run("20", &strategy);
    assert_eq!(failed.status.code(), Some(6));
    assert_eq!(failed.stdout, run("20", &strategy[2..]).stdout);
    assert!(failed.stderr.ends_with(b"BLAST failed to write output\n"));
    assert!(names(&dir).is_empty());
}

// A PSSM that stops the run (`algorithm::psiblast::pssm::PssmStop`; here an `-out_pssm` file of the
// second query that cannot be opened, a folder) ends it with its own error and status, after the
// files of the queries before it, also where one of their `-out_ascii_pssm` files cannot be
// written: the run's own error is kept, as a stop error comes first in the rounds.
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_stop_keeps_its_error_after_a_failed_ascii_pssm_file() {
    let (_base, dir, home) = scratch("stop_ascii");
    std::fs::create_dir(dir.join("p.2")).unwrap();
    let out_pssm = dir.join("p");
    let run = |args: &[&str]| {
        let common = [
            "-save_each_pssm",
            "-outfmt",
            "6",
            "-out_pssm",
            path(&out_pssm),
        ];
        psiblast("two.faa", &[&common[..], args].concat(), &home)
    };
    let stopped = run(&[]);
    assert_eq!(stopped.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&stopped.stderr).contains(&format!(
        "a -out_pssm file that cannot be written ({}: ",
        path(&dir.join("p.2"))
    )));
    let missing = dir.join("nodir").join("a");
    let failed = run(&["-out_ascii_pssm", path(&missing)]);
    assert_eq!(failed.status.code(), Some(1));
    assert_eq!(failed.stdout, stopped.stdout);
    assert_eq!(failed.stderr, stopped.stderr);
    assert_eq!(names(&dir), ["p.1", "p.2"]);
}

// Owner decision RGCUT-1 (2026-12-04): a failed run ends with a status other than 0. NCBI writes
// an `-out_ascii_pssm` file through an `ofstream` that it never checks, so a file that cannot be
// written (`/dev/full`) or opened (a missing folder) gets nothing and NCBI's run ends with status
// 0 (NCBI 2.17.0, `-num_iterations 2 -out_ascii_pssm /dev/full`). LOSAT writes the same reports,
// then ends with its write failure (`BLAST failed to write output`, status 6), with the rounds'
// files (`rounds::RoundFiles`) and with the file of one round (`-save_pssm_after_last_round`,
// `pssm::PssmFiles::commit`).
#[cfg(target_os = "linux")]
#[test]
fn a_failed_write_of_the_ascii_pssm_file_ends_with_the_write_failure() {
    let (_base, dir, home) = scratch("ascii_failure");
    let rounds = |args: &[&str]| {
        let mut command = losat_psiblast(&home);
        command
            .args(["-db", "tests/db_search/paja"])
            .args(["-query", "tests/fasta/psiblast/tk.faa"])
            .args(["-num_threads", "1", "-num_iterations", "2", "-outfmt", "7"])
            .args(args);
        command.output().expect("run LOSAT CLI")
    };
    let one_round = |args: &[&str]| psiblast("two.faa", &[args, &["-outfmt", "7"]].concat(), &home);
    let (written_file, missing) = (dir.join("p.txt"), dir.join("nodir").join("f.txt"));
    for (label, run) in [
        ("rounds", &rounds as &dyn Fn(&[&str]) -> Output),
        ("one round", &one_round),
    ] {
        let written = run(&["-out_ascii_pssm", path(&written_file)]);
        assert_eq!(written.status.code(), Some(0), "{label}");
        assert!(
            std::fs::metadata(&written_file).unwrap().len() > 0,
            "{label}"
        );
        std::fs::remove_file(&written_file).unwrap();
        for target in ["/dev/full", path(&missing)] {
            let failed = run(&["-out_ascii_pssm", target]);
            assert_eq!(failed.status.code(), Some(6), "{label} {target}");
            assert_eq!(failed.stdout, written.stdout, "{label} {target}");
            assert_eq!(
                failed.stderr,
                [written.stderr.as_slice(), b"BLAST failed to write output\n"].concat(),
                "{label} {target}"
            );
        }
        // The same with the reports in an `-out` file: the file has every report.
        let out = dir.join("out.txt");
        let failed = run(&["-out_ascii_pssm", "/dev/full", "-out", path(&out)]);
        assert_eq!(failed.status.code(), Some(6), "{label} -out");
        assert!(failed.stdout.is_empty(), "{label} -out");
        assert_eq!(std::fs::read(&out).unwrap(), written.stdout, "{label} -out");
        assert_eq!(
            failed.stderr,
            [written.stderr.as_slice(), b"BLAST failed to write output\n"].concat(),
            "{label} -out"
        );
        std::fs::remove_file(&out).unwrap();
    }
    assert!(names(&dir).is_empty());
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:123-129
// psiblast's preliminary search of a valid query reads a database whose sequence file is
// missing: the reader's error reaches the application (no `CLocalBlast` catch), after the prolog,
// exit 2, with the file's absolute path (NCBI 2.17.0 from `LOSAT/` with this relative `-db`;
// probe `y.g.ps.tk.nopsq.0` of the PS5c review; line PS DECISIONS 31). The path depends on the
// checkout, so this is a test here rather than a frozen row (Unix paths).
#[cfg(unix)]
#[test]
fn a_missing_sequence_file_is_the_readers_database_error() {
    let (_base, _, home) = scratch("nopsq");
    let output = losat_psiblast(&home)
        .args(["-query", "tests/fasta/psiblast/tk.faa"])
        .args(["-db", "tests/db_search/arch_sprot_nopsq"])
        .args(["-outfmt", "0", "-num_threads", "1"])
        .output()
        .expect("run LOSAT CLI");
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert_eq!(output.status.code(), Some(2), "{stdout}");
    let psq = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/arch_sprot_nopsq.psq");
    assert_eq!(
        String::from_utf8_lossy(&output.stderr),
        format!(
            "LOSAT database error: Error: File ({}) not found.\n",
            psq.display()
        )
    );
    assert!(
        stdout.starts_with(concat!("PSIBLAST (LOSAT ", env!("CARGO_PKG_VERSION"), ")"))
            && stdout
                .ends_with("Database: arch_sprot\n           2 sequences; 279 total letters\n\n"),
        "{stdout}"
    );
}

// NCBI 2.17.0 (line RG item X7-1r, probe x71r ps.ox.save; rows db.x7.ps.ox.i1.save.reject and
// db.x7.ps.o.i1.save): one round with -save_pssm_after_last_round saves each query's PSSM after
// its report. With qo, then qx, whose database copy lcl|Query_2 NCBI's scope finds as that query,
// LOSAT writes both reports, saves qo's PSSM (NCBI's bytes of qo alone) and refuses where NCBI
// makes qx's PSSM from the found query's letters (`algorithm::psiblast::pssm::PssmStop`).
#[test]
fn one_round_saves_the_pssm_of_the_query_before_a_found_query() {
    let (_base, dir, home) = scratch("x7r_ox");
    let file = dir.join("ox.pssm");
    let output = losat_psiblast(&home)
        .args([
            "-db",
            "tests/db_search/x7r/r4pexact2",
            "-query",
            "tests/db_search/x7r/r4qox.fa",
            "-num_iterations",
            "1",
            "-save_pssm_after_last_round",
            "-out_ascii_pssm",
            path(&file),
            "-outfmt",
            "6 qseqid sseqid evalue",
            "-num_threads",
            "1",
        ])
        .output()
        .unwrap();
    let frozen = |name: &str| {
        std::fs::read(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/db_search")
                .join(name),
        )
        .unwrap()
    };
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{stderr}");
    assert_eq!(
        output.stdout,
        losat::wording::losat_output_bytes(&frozen("db.x7.ps.ox.i1.save.reject.out")).into_owned()
    );
    assert!(stderr.contains("has the Seq-id lcl|Query_2"), "{stderr}");
    assert_eq!(
        std::fs::read(&file).unwrap(),
        frozen("db.x7.ps.o.i1.save.pssm")
    );
}

// NCBI 2.17.0 (line RG item X7-1r, probe x71r ps.xo.save; row db.x7.ps.xo.i1.save.reject): with
// the found query first (qx, whose database copy lcl|Query_1 NCBI's scope finds as that query),
// then qo, LOSAT writes qx's report and refuses where NCBI makes qx's PSSM from the found query's
// letters, before any PSSM is saved: the file is not made (review 1 of X7-1r).
#[test]
fn one_round_saves_no_pssm_where_the_first_query_is_found() {
    let (_base, dir, home) = scratch("x7r_xo");
    let file = dir.join("xo.pssm");
    let output = losat_psiblast(&home)
        .args([
            "-db",
            "tests/db_search/x7r/r3pexact",
            "-query",
            "tests/db_search/x7r/r4qxo.fa",
            "-num_iterations",
            "1",
            "-save_pssm_after_last_round",
            "-out_ascii_pssm",
            path(&file),
            "-outfmt",
            "6 qseqid sseqid evalue",
            "-num_threads",
            "1",
        ])
        .output()
        .unwrap();
    let frozen = std::fs::read(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/db_search/db.x7.ps.xo.i1.save.reject.out"),
    )
    .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{stderr}");
    assert_eq!(
        output.stdout,
        losat::wording::losat_output_bytes(&frozen).into_owned()
    );
    assert!(stderr.contains("has the Seq-id lcl|Query_1"), "{stderr}");
    assert!(!file.exists(), "{}", file.display());
}
