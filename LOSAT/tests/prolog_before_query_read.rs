//! The prolog comes before the queries are read (line D35-E1-PROLOG): NCBI BLAST+ 2.17.0 writes
//! its prolog (`PrintProlog`, flushed by its pair of `NcbiEndl`) before it reads its first batch
//! of queries (`GetNextSeqBatch`), so a run that ends at the prolog reads none of its queries.
//! BLASTN, the blastp family (blastp, psiblast, rpsblast, deltablast) and TBLASTX write theirs
//! there too: a run of 4 MiB of queries on a standard input pipe with `-out /dev/full` (the
//! prolog's flush fails: nothing is written) ends at the prolog, as the run of the same records
//! in a file ends, and leaves the pipe unread past what it holds. Before line D35-E1-PROLOG, these
//! programs read every query first: the pipe's writer wrote all of its records.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:393 (the prolog's flush)
//! NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:258-279
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-259
//! NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:506-515
//! NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:191-196
//! NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:288-293
//! NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:173-178
//! The runs need `/dev/full`: Linux only.
#![cfg(target_os = "linux")]

mod temp_support;

use std::io::Write;
use std::path::Path;
use std::process::{Command, Output, Stdio};

use temp_support::{home_and_worker_log, unique_dir, Finished, RunFiles};

const NUCLEOTIDES: &str = "ACGT";
const RESIDUES: &str = "ACDEFGHIKLMNPQRSTVWY";

fn fixture(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/db_search")
        .join(name)
        .to_str()
        .expect("fixture path is UTF-8")
        .to_string()
}

/// LOSAT of `args` in the directory `dir`, with an empty home and a worker log (no `LOSAT_`,
/// `NCBI` or batch variable of the test's environment): the command, and its files, which live
/// until the run ends.
fn losat(dir: &Path, args: &[String]) -> (Command, RunFiles) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI") || text.starts_with("SEQ_ID_") {
            command.env_remove(name);
        }
    }
    for name in ["BATCH_SIZE", "CHUNK_SIZE", "BLASTDB"] {
        command.env_remove(name);
    }
    let files = home_and_worker_log(&mut command, "losat_prolog_before_query_read");
    command.current_dir(dir).args(args);
    (command, files)
}

/// The run of `losat`.
fn run(dir: &Path, args: &[String]) -> Finished<Output> {
    let (mut command, files) = losat(dir, args);
    let output = command.output().expect("run LOSAT");
    Finished::new(output, files)
}

/// `program -query <query> <subjects> -outfmt 0 -out /dev/full`.
fn command_line(program: &str, query: &str, subjects: &[String]) -> Vec<String> {
    let mut args = vec![program.to_string(), "-query".to_string(), query.to_string()];
    args.extend(subjects.iter().cloned());
    args.extend(["-outfmt", "0", "-out", "/dev/full"].map(String::from));
    args
}

/// The runs of `program` with each subject or database arguments of `cases` end at the prolog,
/// whose write fails: the run of 4 MiB of records of `letters` on a standard input pipe ends as
/// the run of the same records in a file (exit status and standard error; no byte on standard
/// output), with an error, and its writer meets the closed pipe after what the pipe holds, not at
/// the end of its records.
fn assert_ends_at_its_prolog_before_it_reads_a_query(
    program: &str,
    letters: &str,
    cases: &[Vec<String>],
) {
    let dir = unique_dir(&format!("losat_prolog_before_query_read_{program}"));
    // 4 MiB of records: more than a pipe holds (64 KiB on Linux by default, 1 MiB at most for a
    // process without privileges).
    let line = format!("{}\n", letters.repeat(80 / letters.len()));
    let mut records = String::new();
    let mut ordinal = 0;
    while records.len() < 4 << 20 {
        ordinal += 1;
        records.push_str(&format!(">q{ordinal}\n{}", line.repeat(12)));
    }
    let file = dir.join("queries.fa");
    std::fs::write(&file, &records).expect("write the queries");
    let file = file.to_str().expect("temp path is UTF-8").to_string();
    for subjects in cases {
        let label = format!("{program} {subjects:?}");
        let from_file = run(&dir, &command_line(program, &file, subjects));
        let (mut command, _files) = losat(&dir, &command_line(program, "-", subjects));
        let mut child = command
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .expect("run LOSAT");
        let mut input = child.stdin.take().expect("the queries' pipe");
        let bytes = records.clone().into_bytes();
        let writer = std::thread::spawn(move || {
            let mut written = 0;
            for chunk in bytes.chunks(4096) {
                if input.write_all(chunk).is_err() {
                    break;
                }
                written += chunk.len();
            }
            written
        });
        let output = child.wait_with_output().expect("wait for LOSAT");
        let written = writer.join().expect("the queries' writer");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(
            (output.status.code(), stderr.as_ref()),
            (
                from_file.status.code(),
                String::from_utf8_lossy(&from_file.stderr).as_ref()
            ),
            "{label}"
        );
        assert!(
            !matches!(output.status.code(), Some(0) | None),
            "{label}: exit status {:?}",
            output.status.code()
        );
        assert!(!stderr.is_empty(), "{label}: standard error");
        assert!(output.stdout.is_empty(), "{label}: standard output");
        assert!(
            from_file.stdout.is_empty(),
            "{label}: standard output of the query file"
        );
        assert!(
            written < records.len(),
            "{label}: {program} read all {written} bytes of its queries before its prolog"
        );
    }
}

#[test]
fn blastn_ends_at_its_prolog_before_it_reads_a_query() {
    assert_ends_at_its_prolog_before_it_reads_a_query(
        "blastn",
        NUCLEOTIDES,
        &[
            vec!["-db".to_string(), fixture("ids/nucl_v5")],
            vec!["-subject".to_string(), fixture("ids/ids_q.fna")],
        ],
    );
}

#[test]
fn blastp_ends_at_its_prolog_before_it_reads_a_query() {
    assert_ends_at_its_prolog_before_it_reads_a_query(
        "blastp",
        RESIDUES,
        &[
            vec!["-db".to_string(), fixture("ids/prot_v5")],
            vec!["-subject".to_string(), fixture("ids/ids_q.faa")],
        ],
    );
}

#[test]
fn psiblast_ends_at_its_prolog_before_it_reads_a_query() {
    assert_ends_at_its_prolog_before_it_reads_a_query(
        "psiblast",
        RESIDUES,
        &[
            vec!["-db".to_string(), fixture("ids/prot_v5")],
            vec!["-subject".to_string(), fixture("ids/ids_q.faa")],
        ],
    );
}

#[test]
fn rpsblast_ends_at_its_prolog_before_it_reads_a_query() {
    assert_ends_at_its_prolog_before_it_reads_a_query(
        "rpsblast",
        RESIDUES,
        &[vec!["-db".to_string(), fixture("delta/deltatest")]],
    );
}

#[test]
fn deltablast_ends_at_its_prolog_before_it_reads_a_query() {
    let rpsdb = ["-rpsdb".to_string(), fixture("delta/deltatest")];
    let mut database = vec!["-db".to_string(), fixture("ids/prot_v5")];
    database.extend(rpsdb.clone());
    let mut subject = vec!["-subject".to_string(), fixture("ids/ids_q.faa")];
    subject.extend(rpsdb);
    assert_ends_at_its_prolog_before_it_reads_a_query("deltablast", RESIDUES, &[database, subject]);
}

#[test]
fn tblastx_ends_at_its_prolog_before_it_reads_a_query() {
    assert_ends_at_its_prolog_before_it_reads_a_query(
        "tblastx",
        NUCLEOTIDES,
        &[
            vec!["-db".to_string(), fixture("ids/nucl_v5")],
            vec!["-subject".to_string(), fixture("ids/ids_q.fna")],
        ],
    );
}
