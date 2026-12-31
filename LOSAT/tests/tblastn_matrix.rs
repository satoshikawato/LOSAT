//! TBLASTN `-ungapped -matrix` with a name that NCBI's tables do not have (line WQA, D35-E1): a
//! name read as IDENTITY (`IDENTITYX`), and a matrix file in `BLASTMAT`
//! (`tests/fixtures/unlisted_matrix`). NCBI BLAST+ 2.17.0 reports a query batch without a valid
//! context without hits, and crashes (rc 134 or 139) on one with a valid context, which LOSAT
//! refuses (`common::unknown_matrix::batch_error`). NCBI's bytes are in
//! `tests/fixtures/tblastn_matrix` (`<case>.out`, `<case>.err`: `tblastn ARGS -num_threads 1`, run
//! from LOSAT/ with `BLASTMAT` set).

use std::path::Path;
use std::process::{Command, Output};

mod temp_support;

const SUBJECT: [&str; 2] = ["-subject", "tests/db_search/tn_amb_s.fna"];
const DB: [&str; 2] = ["-db", "tests/db_search/xslice"];
/// The beginning of LOSAT's refusals.
const REFUSALS: [(&str, &str); 2] = [
    ("IDENTITYX", "-matrix IDENTITYX is read as IDENTITY without"),
    (
        "MYMAT",
        "-matrix MYMAT is not a matrix of NCBI BLAST+'s tables",
    ),
];

fn fixture(name: &str) -> String {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/tblastn_matrix")
        .join(name);
    let bytes = std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    String::from_utf8(temp_support::expected_losat_bytes(bytes)).unwrap()
}

/// LOSAT's search of the queries `query` (`<query>.faa` of the fixtures) with `-matrix matrix`: its
/// exit status, standard output and standard error.
fn run(
    matrix: &str,
    query: &str,
    args: &[&str],
    threads: &str,
    batch_size: Option<&str>,
) -> (Option<i32>, String, String) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI") {
            command.env_remove(&name);
        }
    }
    for name in ["BATCH_SIZE", "CHUNK_SIZE", "BLASTDB"] {
        command.env_remove(name);
    }
    if let Some(size) = batch_size {
        command.env("BATCH_SIZE", size);
    }
    let Output {
        status,
        stdout,
        stderr,
    } = command
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .env("BLASTMAT", "tests/fixtures/unlisted_matrix")
        .arg("tblastn")
        .args([
            "-query",
            &format!("tests/fixtures/tblastn_matrix/{query}.faa"),
        ])
        .args(["-ungapped", "-comp_based_stats", "0", "-matrix", matrix])
        .args(["-num_threads", threads])
        .args(args)
        .output()
        .expect("run LOSAT");
    (
        status.code(),
        String::from_utf8(stdout).unwrap(),
        String::from_utf8(stderr).unwrap(),
    )
}

/// LOSAT writes NCBI's bytes of `<matrix>.<case>` and exits with `status`, at 1 and 4 threads.
fn equals_ncbi(matrix: &str, case: &str, query: &str, args: &[&str], status: i32) {
    let case = format!("{matrix}.{case}");
    let expected = (
        Some(status),
        fixture(&format!("{case}.out")),
        fixture(&format!("{case}.err")),
    );
    for threads in ["1", "4"] {
        assert_eq!(
            run(matrix, query, args, threads, None),
            expected,
            "{case} n{threads}"
        );
    }
}

/// `x` is a query of X only, `xe` that one and a query without letters, `low` one in lower case.
#[test]
fn a_batch_without_a_valid_context_is_reported_without_hits() {
    for (matrix, _) in REFUSALS {
        for query in ["x", "xe"] {
            for (format, status) in [("0", 0), ("6", 0), ("15", 3)] {
                let args = [&SUBJECT[..], &["-outfmt", format]].concat();
                equals_ncbi(matrix, &format!("{query}.{format}"), query, &args, status);
            }
        }
        equals_ncbi(matrix, "x.db.0", "x", &DB, 0);
        let masked = [&SUBJECT[..], &["-lcase_masking"]].concat();
        equals_ncbi(matrix, "low.l.0", "low", &masked, 0);
        // The archive has no warning; its bytes are not frozen (their size).
        let (status, archive, messages) = run(
            matrix,
            "x",
            &[&SUBJECT[..], &["-outfmt", "11"]].concat(),
            "1",
            None,
        );
        assert_eq!((status, messages.as_str()), (Some(0), ""), "{matrix}");
        assert!(archive.contains(matrix), "{archive}");
    }
}

/// The scores of the name or of the file decide whether a context is valid, not BLOSUM62's: B and Z
/// alone are valid with BLOSUM62's scores (`MYMAT`) and not with IDENTITY's, and no query is with
/// scores of 1 only.
#[test]
fn the_scores_of_the_matrix_decide_which_context_is_valid() {
    equals_ncbi("IDENTITYX", "bz.0", "bz", &SUBJECT, 0);
    let (status, _, messages) = run("MYMAT", "bz", &SUBJECT, "1", None);
    assert_eq!(status, Some(1), "{messages}");
    assert!(messages.contains(REFUSALS[1].1), "{messages}");
    equals_ncbi("ALL1", "v.0", "v", &SUBJECT, 0);
    equals_ncbi(
        "ALL1",
        "v.15",
        "v",
        &[&SUBJECT[..], &["-outfmt", "15"]].concat(),
        3,
    );
}

#[test]
fn a_file_that_is_not_a_matrix_is_ncbis_error() {
    equals_ncbi("TEXTF", "x.0", "x", &SUBJECT, 3);
}

/// `xv` is a query of X only and one with a valid context: one batch, or two with `BATCH_SIZE=10`,
/// whose first is reported before the refusal.
#[test]
fn a_batch_with_a_valid_context_is_refused_after_the_reports_before() {
    for (matrix, refusal) in REFUSALS {
        for (query, args) in [
            ("xv", SUBJECT.to_vec()),
            ("v", DB.to_vec()),
            ("low", SUBJECT.to_vec()),
            (
                "low",
                [&SUBJECT[..], &["-lcase_masking", "-soft_masking", "true"]].concat(),
            ),
        ] {
            let (status, report, messages) = run(matrix, query, &args, "1", None);
            assert_eq!(status, Some(1), "{matrix} {query} {messages}");
            assert!(messages.contains(refusal), "{matrix} {query} {messages}");
            assert!(!report.contains("Query="), "{matrix} {query} {report}");
        }
        let first = fixture(&format!("{matrix}.x.0.out"));
        let end = first.find("***** No hits found *****").unwrap();
        for (format, threads) in [("0", "1"), ("0", "4"), ("6", "1")] {
            let args = [&SUBJECT[..], &["-outfmt", format]].concat();
            let (status, report, messages) = run(matrix, "xv", &args, threads, Some("10"));
            assert_eq!(status, Some(1), "{messages}");
            let warning = fixture(&format!("{matrix}.x.0.err"));
            let rest = messages.strip_prefix(&warning).expect("batch 1's warning");
            assert!(rest.contains(refusal), "{rest}");
            assert!(!rest.contains("Karlin"), "{rest}");
            if format == "0" {
                assert!(report.starts_with(&first[..end]), "{report}");
                assert_eq!(report.matches("Query=").count(), 1, "{report}");
            } else {
                assert_eq!(report, "");
            }
        }
    }
}

// NCBI BLAST+ 2.17.0 crashes (exit status 139) at the compressed lookup table.
#[test]
fn the_compressed_lookup_table_is_refused_without_a_valid_context() {
    for (matrix, _) in REFUSALS {
        for args in [["-word_size", "5"], ["-task", "tblastn-fast"]] {
            let args = [&SUBJECT[..], &args].concat();
            let (status, _, messages) = run(matrix, "x", &args, "1", None);
            assert_eq!(status, Some(1), "{matrix} {messages}");
            let refusal =
                format!("-matrix {matrix} with the compressed lookup table (-word_size 5)");
            assert!(messages.contains(&refusal), "{messages}");
        }
    }
}

// NCBI BLAST+ 2.17.0 prints the bytes of the name as typed.
#[cfg(unix)]
#[test]
fn a_name_that_is_not_utf8_is_printed_as_typed() {
    use std::os::unix::ffi::OsStrExt;
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args(["tblastn", "-query", "tests/fixtures/tblastn_matrix/x.faa"])
        .args(SUBJECT)
        .args(["-ungapped", "-comp_based_stats", "0", "-matrix"])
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
