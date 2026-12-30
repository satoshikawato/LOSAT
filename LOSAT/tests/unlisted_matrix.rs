//! An ungapped search whose `-matrix` NCBI's tables do not have (`common::unknown_matrix`): a name
//! that the matrix loader reads as IDENTITY (`IDENTITYX`) and matrix files in `BLASTMAT` (`MYMAT`:
//! BLOSUM62's scores; `ALL1`: every score 1; `TEXTF`: not a matrix), in BLASTP and BLASTX.
//! `tests/fixtures/unlisted_matrix` holds the bytes of NCBI BLAST+ 2.17.0 (`<program>.<query>.out`
//! and `.err`: `PROGRAM -query Q -subject sp.fa -matrix MYMAT -ungapped -comp_based_stats 0
//! -num_threads 1`, run there with `BLASTMAT` naming it; `all1` with `-matrix ALL1`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:498-523 (the score block of a
//! query batch, then the Karlin blocks of its contexts)

use std::ffi::OsStr;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

mod temp_support;
use temp_support::{expected_losat_bytes, Finished, TempFile};

const PROGRAMS: [&str; 2] = ["blastp", "blastx"];
const MATRICES: [&str; 2] = ["IDENTITYX", "MYMAT"];

fn dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/unlisted_matrix")
}

fn fixture(name: &str) -> String {
    let path = dir().join(name);
    let bytes = fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()));
    String::from_utf8(expected_losat_bytes(bytes)).expect("text")
}

/// NCBI's report of `case` with `matrix` for the matrix of its run (its name in the epilog is the
/// one difference).
fn report(case: &str, matrix: &str) -> String {
    fixture(&format!("{case}.out")).replace("\nMatrix: MYMAT\n", &format!("\nMatrix: {matrix}\n"))
}

/// The part of the pairwise report `report` of one query before its epilog. NCBI BLAST+ 2.17.0's
/// output, cut by its crash on the next batch, is the first bytes of it (to `No hits found`).
fn report_without_epilog(report: &str) -> String {
    let epilog = report.find("\n\n  Database: ").expect("the epilog");
    report[..epilog].to_string()
}

/// The search of the query file `query` (`x`: no letter but X or N; `e`: no letters; `v`: a valid
/// context) with `matrix` in `outfmt`, with `batch_size` for `BATCH_SIZE`.
fn run(
    program: &str,
    matrix: &str,
    query: &str,
    outfmt: &str,
    threads: &str,
    batch_size: Option<&str>,
) -> Finished<Output, TempFile> {
    let args = ["-outfmt", outfmt, "-num_threads", threads];
    run_with(program, matrix.as_ref(), query, &args, batch_size)
}

/// `run` with the arguments `args`.
fn run_with(
    program: &str,
    matrix: &OsStr,
    query: &str,
    args: &[&str],
    batch_size: Option<&str>,
) -> Finished<Output, TempFile> {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI") || text.starts_with("BLAST") {
            command.env_remove(&name);
        }
    }
    command.env_remove("BATCH_SIZE").env_remove("CHUNK_SIZE");
    if let Some(letters) = batch_size {
        command.env("BATCH_SIZE", letters);
    }
    let log = TempFile::keep_on_failure("losat_unlisted_matrix_worker", "worker.log");
    let kind = if program == "blastp" { "p" } else { "n" };
    let output = command
        .env("LOSAT_BLASTX_WORKER_LOG", &log)
        .env("BLASTMAT", dir())
        .current_dir(dir())
        .args([program, "-query", &format!("{kind}.{query}.fa")])
        .args(["-subject", "sp.fa", "-ungapped", "-comp_based_stats", "0"])
        .arg("-matrix")
        .arg(matrix)
        .args(args)
        .stdin(Stdio::null())
        .output()
        .expect("run LOSAT");
    Finished::new(output, log)
}

/// The exit status, standard output and standard error of a run.
fn ends(output: &Output) -> (Option<i32>, String, String) {
    (
        output.status.code(),
        String::from_utf8_lossy(&output.stdout).into_owned(),
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

/// The refusal's line of the crash of NCBI BLAST+ on a batch with a valid context.
fn assert_refusal(line: &str, program: &str, matrix: &str) {
    let start = if matrix == "MYMAT" {
        "-matrix MYMAT is not a matrix of NCBI BLAST+'s tables"
    } else {
        "-matrix IDENTITYX is read as IDENTITY without"
    };
    let end = format!("LOSAT's {}\n", program.to_uppercase());
    assert!(
        line.contains(start) && line.ends_with(&end) && line.lines().count() == 1,
        "{program} {matrix}: {line}"
    );
    assert!(!line.contains("engine error"), "{program} {matrix}: {line}");
}

#[test]
fn a_batch_without_a_valid_context_is_reported_without_hits() {
    let head = "{\n\"BlastOutput2\": [\n";
    let failure = "LOSAT engine error: unsupported score matrix\n";
    for program in PROGRAMS {
        for matrix in MATRICES {
            for query in ["x", "xe"] {
                let case = format!("{program}.{query}");
                let warnings = fixture(&format!("{case}.err"));
                for threads in ["1", "4"] {
                    let at = |outfmt| ends(&run(program, matrix, query, outfmt, threads, None));
                    let pairwise = (Some(0), report(&case, matrix), warnings.clone());
                    assert_eq!(at("0"), pairwise, "{case} {matrix} n{threads}");
                    let tabular = (Some(0), String::new(), warnings.clone());
                    assert_eq!(at("6"), tabular, "{case} {matrix} n{threads}");
                    let json = (Some(3), head.to_string(), failure.to_string());
                    assert_eq!(at("15"), json, "{case} {matrix} n{threads}");
                }
                let (status, archive, errors) = ends(&run(program, matrix, query, "11", "1", None));
                assert_eq!((status, errors.as_str()), (Some(0), ""), "{case} {matrix}");
                assert!(!archive.is_empty(), "{case} {matrix}");
            }
        }
    }
}

// NCBI BLAST+ 2.17.0 crashes on such a batch (exit status 139 or 134).
#[test]
fn a_batch_with_a_valid_context_is_refused_after_the_reports_before_it() {
    for program in PROGRAMS {
        for matrix in MATRICES {
            for threads in ["1", "4"] {
                for outfmt in ["0", "6", "15"] {
                    let (status, out, err) =
                        ends(&run(program, matrix, "xv", outfmt, threads, None));
                    assert_eq!(status, Some(1), "{program} {matrix} {outfmt}: {err}");
                    assert!(!out.contains("Query= "), "{program} {matrix} {outfmt}");
                    assert_refusal(&err, program, matrix);
                }
                // The first batch holds the X query alone.
                let warnings = fixture(&format!("{program}.x.err"));
                let first = report_without_epilog(&report(&format!("{program}.x"), matrix));
                for (outfmt, report) in [("0", first.as_str()), ("6", "")] {
                    let (status, out, err) =
                        ends(&run(program, matrix, "xv", outfmt, threads, Some("10")));
                    assert_eq!(status, Some(1), "{program} {matrix} {outfmt}: {err}");
                    assert_eq!(out, report, "{program} {matrix} {outfmt} n{threads}");
                    let refusal = err
                        .strip_prefix(&warnings)
                        .unwrap_or_else(|| panic!("{program} {matrix} {outfmt}: {err}"));
                    assert_refusal(refusal, program, matrix);
                }
            }
        }
    }
}

#[test]
fn a_matrix_file_decides_with_its_own_scores() {
    for program in PROGRAMS {
        // Not a matrix: NCBI's error, though the batch has no valid context.
        let error = "LOSAT engine error: Error: Unknown error code 2 \n";
        for outfmt in ["0", "6", "15"] {
            let (status, _, err) = ends(&run(program, "TEXTF", "x", outfmt, "1", None));
            assert_eq!((status, err.as_str()), (Some(3), error), "{program}");
        }
        // Scores of 1 alone: no letters have a Karlin block.
        let case = format!("{program}.all1");
        let expected = (
            Some(0),
            report(&case, "ALL1"),
            fixture(&format!("{case}.err")),
        );
        assert_eq!(
            ends(&run(program, "ALL1", "v", "0", "1", None)),
            expected,
            "{case}"
        );
    }
}

// NCBI BLAST+ 2.17.0 crashes (exit status 139) on every batch with letters: its compressed lookup
// table reads the matrix's frequency ratios. A batch that its score block fails comes first.
#[test]
fn the_compressed_lookup_table_is_refused_without_a_valid_context() {
    for program in PROGRAMS {
        let fast = format!("{program}-fast");
        let sizes = [
            (["-word_size", "5"], "5"),
            (["-word_size", "7"], "7"),
            (["-task", fast.as_str()], "5"),
        ];
        for (args, word) in sizes {
            for matrix in ["IDENTITYX", "MYMAT", "ALL1"] {
                for query in ["x", "xe"] {
                    let output = run_with(program, matrix.as_ref(), query, &args, None);
                    let refusal = format!(
                        "Error: -matrix {matrix} with the compressed lookup table (-word_size {word}), with which NCBI BLAST+'s {program} crashes, is not supported by LOSAT's {}\n",
                        program.to_uppercase()
                    );
                    let (status, _, err) = ends(&output);
                    assert_eq!(
                        (status, err),
                        (Some(1), refusal),
                        "{program} {args:?} {query}"
                    );
                }
            }
            let (status, _, err) = ends(&run_with(program, "TEXTF".as_ref(), "x", &args, None));
            let error = "LOSAT engine error: Error: Unknown error code 2 \n";
            assert_eq!(
                (status, err.as_str()),
                (Some(3), error),
                "{program} {args:?}"
            );
        }
    }
}

// NCBI BLAST+ 2.17.0 prints the bytes of the name as typed.
#[cfg(unix)]
#[test]
fn a_name_that_is_not_utf8_is_printed_as_typed() {
    use std::os::unix::ffi::OsStrExt;
    for program in PROGRAMS {
        let output = run_with(program, OsStr::from_bytes(b"IDENTITY\xff"), "x", &[], None);
        assert_eq!(output.status.code(), Some(0), "{program}");
        let report = output.stdout.as_slice();
        let line = b"\nMatrix: IDENTITY\xff\n";
        assert!(
            report.windows(line.len()).any(|window| window == line),
            "{program}: {}",
            String::from_utf8_lossy(report)
        );
    }
}
