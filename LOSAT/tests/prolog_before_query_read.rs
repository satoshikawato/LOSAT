//! The prolog comes before the queries are read (line D35-E1-PROLOG): NCBI BLAST+ 2.17.0 writes
//! its prolog (`PrintProlog`, flushed by its pair of `NcbiEndl`) before it reads its first batch
//! of queries (`GetNextSeqBatch`), so a run that ends at the prolog reads none of its queries.
//! BLASTN, the blastp family (blastp, psiblast, rpsblast, deltablast), TBLASTX and TBLASTN write
//! theirs there too: a run of 4 MiB of queries on a standard input pipe with `-out /dev/full` (the
//! prolog's flush fails: nothing is written) ends at the prolog, as the run of the same records
//! in a file ends, and leaves the pipe unread past what it holds. Before line D35-E1-PROLOG
//! (TBLASTN: D35-E1-PROLOG-TN), these programs read every query first: the pipe's writer wrote all
//! of its records.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:393 (the prolog's flush)
//! NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:258-279
//! NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-259
//! NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:506-515
//! NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:191-196
//! NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:288-293
//! NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:173-178
//! NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:270-278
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
/// `NCBI` or batch variable of the test's environment) and the variables `envs`: the command, and
/// its files, which live until the run ends.
fn losat(dir: &Path, args: &[String], envs: &[(&str, &str)]) -> (Command, RunFiles) {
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
    command
        .current_dir(dir)
        .args(args)
        .envs(envs.iter().copied());
    (command, files)
}

/// The run of `losat`.
fn run(dir: &Path, args: &[String], envs: &[(&str, &str)]) -> Finished<Output> {
    let (mut command, files) = losat(dir, args, envs);
    let output = command.output().expect("run LOSAT");
    Finished::new(output, files)
}

/// The run of `losat` with `records` written to its standard input, a pipe: its output, and the
/// bytes that the pipe's writer wrote before LOSAT closed it.
fn run_on_pipe(
    dir: &Path,
    args: &[String],
    envs: &[(&str, &str)],
    records: &str,
) -> (Output, usize) {
    let (mut command, _files) = losat(dir, args, envs);
    let mut child = command
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run LOSAT");
    let mut input = child.stdin.take().expect("the queries' pipe");
    let bytes = records.to_string().into_bytes();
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
    (output, written)
}

/// 4 MiB of records of `letters`, 960 letters each: more than a pipe holds (64 KiB on Linux by
/// default, 1 MiB at most for a process without privileges).
fn records_of(letters: &str) -> String {
    let line = format!("{}\n", letters.repeat(80 / letters.len()));
    let mut records = String::new();
    let mut ordinal = 0;
    while records.len() < 4 << 20 {
        ordinal += 1;
        records.push_str(&format!(">q{ordinal}\n{}", line.repeat(12)));
    }
    records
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
    let records = records_of(letters);
    let file = dir.join("queries.fa");
    std::fs::write(&file, &records).expect("write the queries");
    let file = file.to_str().expect("temp path is UTF-8").to_string();
    for subjects in cases {
        let label = format!("{program} {subjects:?}");
        let from_file = run(&dir, &command_line(program, &file, subjects), &[]);
        let (output, written) =
            run_on_pipe(&dir, &command_line(program, "-", subjects), &[], &records);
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

/// What `stdout`, the bytes of a run that ended before its first query, leaves of `whole`, the
/// bytes of the same search of queries: `whole` starts with `stdout` and goes on, after the
/// prolog's blank lines, with `next` (the first query's report, or its first round's), so
/// `stdout` is the whole prolog.
fn assert_whole_prolog(label: &str, stdout: &[u8], whole: &[u8], next: &[&str]) {
    assert!(
        !stdout.is_empty() && whole.len() > stdout.len() && whole.starts_with(stdout),
        "{label}: the prolog of the search of queries: {}",
        String::from_utf8_lossy(stdout)
    );
    let rest = &whole[stdout.len()..];
    let rest = &rest[rest.iter().take_while(|&&byte| byte == b'\n').count()..];
    assert!(
        next.iter().any(|next| rest.starts_with(next.as_bytes())),
        "{label}: the report after the prolog: {}",
        String::from_utf8_lossy(&rest[..rest.len().min(200)])
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:258-281
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:135-143
// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
/// The runs of `program` with each argument list of `cases` (subjects, a database, a search
/// strategy) and the environment variables `envs` end after the prolog, before their first batch
/// of queries, with an error that holds `error`: NCBI sets its batch sizes after the prolog
/// (the mixer's `CHUNK_SIZE`, then `BATCH_SIZE`), where a value that it cannot take throws, and
/// with a size of 0 its loop asks the reader whether it is at its end (`End()`, a peek) and reads
/// a first batch of no record, which the query factory refuses. The run of 4 MiB of records of
/// `letters` on a standard input pipe (`-query <pipe>`) ends as the run of the same records in a
/// file (exit status, standard output and standard error): standard output holds the whole
/// outfmt 0 prolog (that of the search of one of the records without `envs`), and the writer
/// meets the closed pipe after what the pipe holds, not at the end of its records.
fn assert_ends_before_its_first_batch_without_a_query(
    program: &str,
    letters: &str,
    pipe: &str,
    envs: &[(&str, &str)],
    error: &str,
    cases: &[Vec<String>],
) {
    let dir = unique_dir(&format!("losat_prolog_before_query_read_batch_{program}"));
    let records = records_of(letters);
    let file = dir.join("queries.fa");
    std::fs::write(&file, &records).expect("write the queries");
    let file = file.to_str().expect("temp path is UTF-8").to_string();
    let one = dir.join("query.fa");
    let first_record = &records[..records[1..].find('>').expect("a second record") + 1];
    std::fs::write(&one, first_record).expect("write the query");
    let one = one.to_str().expect("temp path is UTF-8").to_string();
    let args_of = |query: &str, case: &[String]| {
        let mut args = vec![program.to_string(), "-query".to_string(), query.to_string()];
        args.extend(case.iter().cloned());
        args.extend(["-outfmt", "0"].map(String::from));
        args
    };
    for case in cases {
        let label = format!("{program} {envs:?} {case:?}");
        let from_file = run(&dir, &args_of(file.as_str(), case.as_slice()), envs);
        let (output, written) = run_on_pipe(&dir, &args_of(pipe, case.as_slice()), envs, &records);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8_lossy(&output.stdout).as_ref(),
                stderr.as_ref()
            ),
            (
                from_file.status.code(),
                String::from_utf8_lossy(&from_file.stdout).as_ref(),
                String::from_utf8_lossy(&from_file.stderr).as_ref()
            ),
            "{label}"
        );
        assert!(
            !matches!(output.status.code(), Some(0) | None),
            "{label}: exit status {:?}",
            output.status.code()
        );
        assert!(stderr.contains(error), "{label}: standard error {stderr}");
        let searched = run(&dir, &args_of(one.as_str(), case.as_slice()), &[]);
        assert_eq!(
            searched.status.code(),
            Some(0),
            "{label}: the search of a query"
        );
        assert_whole_prolog(&label, &output.stdout, &searched.stdout, &["Query= "]);
        assert!(
            written < records.len(),
            "{label}: {program} read all {written} bytes of its queries before its first batch"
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

#[test]
fn tblastn_ends_at_its_prolog_before_it_reads_a_query() {
    assert_ends_at_its_prolog_before_it_reads_a_query(
        "tblastn",
        RESIDUES,
        &[
            vec!["-db".to_string(), fixture("ids/nucl_v5")],
            vec!["-subject".to_string(), fixture("ids/ids_q.fna")],
        ],
    );
}

/// BLASTN with a batch size of 0 (`CHUNK_SIZE` 1000 without `BATCH_SIZE`: the mixer's maximum is
/// 0) reads no query: its first batch has no record (review r1 of line D35-E1-PROLOG, L-2).
#[test]
fn blastn_ends_at_a_batch_size_of_0_before_it_reads_a_query() {
    assert_ends_before_its_first_batch_without_a_query(
        "blastn",
        NUCLEOTIDES,
        "-",
        &[("CHUNK_SIZE", "1000")],
        "Empty sequence list",
        &[
            vec!["-db".to_string(), fixture("ids/nucl_v5")],
            vec!["-subject".to_string(), fixture("ids/ids_q.fna")],
        ],
    );
}

/// TBLASTX with `BATCH_SIZE=0` reads no query: its first batch has no record (review r1 of line
/// D35-E1-PROLOG, L-2).
#[test]
fn tblastx_ends_at_a_batch_size_of_0_before_it_reads_a_query() {
    assert_ends_before_its_first_batch_without_a_query(
        "tblastx",
        NUCLEOTIDES,
        "-",
        &[("BATCH_SIZE", "0")],
        "Empty sequence list",
        &[
            vec!["-db".to_string(), fixture("ids/nucl_v5")],
            vec!["-subject".to_string(), fixture("ids/ids_q.fna")],
        ],
    );
}

/// TBLASTN with `BATCH_SIZE=0` reads no query: its first batch has no record (line
/// D35-E1-PROLOG-TN).
#[test]
fn tblastn_ends_at_a_batch_size_of_0_before_it_reads_a_query() {
    assert_ends_before_its_first_batch_without_a_query(
        "tblastn",
        RESIDUES,
        "-",
        &[("BATCH_SIZE", "0")],
        "Empty sequence list",
        &[
            vec!["-db".to_string(), fixture("ids/nucl_v5")],
            vec!["-subject".to_string(), fixture("ids/ids_q.fna")],
        ],
    );
}

/// BLASTN's application running a TBLASTX search strategy sets its batch sizes after the prolog,
/// before it reads a query, where a `CHUNK_SIZE` that is not a multiple of 3 or a `BATCH_SIZE`
/// that is no number stops it (review r1 of line D35-E1-PROLOG, L-1). The queries come from
/// `-query /dev/stdin`: `-query -` is the default, which keeps the strategy's queries.
#[test]
fn blastn_running_tblastx_ends_at_its_batch_sizes_before_it_reads_a_query() {
    let strategy = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/strategy/import/ss/tblastx.sub.ss")
        .to_str()
        .expect("fixture path is UTF-8")
        .to_string();
    let cases = [
        vec![
            "-import_search_strategy".to_string(),
            strategy.clone(),
            "-db".to_string(),
            fixture("ids/nucl_v5"),
        ],
        vec![
            "-import_search_strategy".to_string(),
            strategy,
            "-subject".to_string(),
            fixture("ids/ids_q.fna"),
        ],
    ];
    for (envs, error) in [
        (
            [("CHUNK_SIZE", "10000")],
            "Split query chunk size must be divisible by 3",
        ),
        ([("BATCH_SIZE", "abc")], "'abc'"),
    ] {
        assert_ends_before_its_first_batch_without_a_query(
            "blastn",
            NUCLEOTIDES,
            "/dev/stdin",
            &envs,
            error,
            &cases,
        );
    }
}

/// The refusal of an `-out_pssm` name that LOSAT does not write (a symbolic link to a missing
/// file) comes after the outfmt 0 prolog, before the first query's report (review r1 of line
/// D35-E1-PROLOG, L-6): `program` of `database` (and `extra`) with the query file of one record
/// and `-num_iterations 2`, whose PSSM files are `-out_pssm <name>` with `-save_each_pssm` when
/// `numbered` (the first query's file `<name>.1`, a name that needs the queries' count, so the
/// check comes after they are read). The refused run exits with status 1 and its refusal, and
/// writes the whole prolog of the run with another name; the link is left as it was.
fn assert_refuses_its_pssm_file_after_its_prolog(program: &str, extra: &[String], numbered: bool) {
    let dir = unique_dir(&format!("losat_prolog_before_query_read_pssm_{program}"));
    let link = if numbered { "F.1" } else { "dang" };
    std::os::unix::fs::symlink("nowhere/p.asn", dir.join(link)).expect("make the link");
    let database = fixture("delta/dbs");
    let query = fixture("delta/q_serpin.faa");
    let args_of = |name: &str| {
        let mut args = [
            program,
            "-db",
            database.as_str(),
            "-query",
            query.as_str(),
            "-num_iterations",
            "2",
            "-outfmt",
            "0",
            "-out_pssm",
            name,
        ]
        .map(String::from)
        .to_vec();
        if numbered {
            args.push("-save_each_pssm".to_string());
        }
        args.extend(extra.iter().cloned());
        args
    };
    let label = format!("{program} -out_pssm {link}");
    let refused = run(&dir, &args_of(if numbered { "F" } else { "dang" }), &[]);
    let stderr = String::from_utf8_lossy(&refused.stderr);
    assert_eq!(refused.status.code(), Some(1), "{label}: {stderr}");
    let refusal = format!(
        "({link}) is not supported by LOSAT's {}",
        program.to_ascii_uppercase()
    );
    assert!(
        stderr.contains(&refusal),
        "{label}: standard error {stderr}"
    );
    let other = run(&dir, &args_of(if numbered { "G" } else { "ok.asn" }), &[]);
    assert_eq!(
        other.status.code(),
        Some(0),
        "{label}: the run with another name: {}",
        String::from_utf8_lossy(&other.stderr)
    );
    assert_whole_prolog(
        &label,
        &refused.stdout,
        &other.stdout,
        &["Results from round 1", "Query= "],
    );
    assert_eq!(
        std::fs::read_link(dir.join(link)).expect("the link"),
        Path::new("nowhere/p.asn"),
        "{label}: the link"
    );
    assert!(
        !dir.join("nowhere").exists(),
        "{label}: the link's directory"
    );
}

#[test]
fn psiblast_refuses_its_pssm_file_after_its_prolog() {
    assert_refuses_its_pssm_file_after_its_prolog("psiblast", &[], false);
}

#[test]
fn psiblast_refuses_a_numbered_pssm_file_after_its_prolog() {
    assert_refuses_its_pssm_file_after_its_prolog("psiblast", &[], true);
}

#[test]
fn deltablast_refuses_its_pssm_file_after_its_prolog() {
    assert_refuses_its_pssm_file_after_its_prolog(
        "deltablast",
        &["-rpsdb".to_string(), fixture("delta/deltatest")],
        false,
    );
}
