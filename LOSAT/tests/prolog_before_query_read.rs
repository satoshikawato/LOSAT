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

/// The PSSM fixture `name` of `tests/fixtures/pssm`, unpacked into the directory `dir` for
/// `-in_pssm`: its name there.
fn unpacked_pssm(dir: &Path, name: &str) -> String {
    let packed = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/pssm")
        .join(format!("{name}.asn.gz"));
    let packed = std::fs::File::open(packed).expect("open the PSSM");
    let mut file = std::fs::File::create(dir.join(format!("{name}.asn"))).expect("make the PSSM");
    std::io::copy(&mut flate2::read::GzDecoder::new(packed), &mut file).expect("unpack the PSSM");
    format!("{name}.asn")
}

/// The `-subject` file whose record `lcl|Query_1` NCBI's scope finds as the query of `q1_tfp`.
fn subject_of_the_pssm_query() -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta/psiblast/q1_subj_q1.faa")
        .to_str()
        .expect("fixture path is UTF-8")
        .to_string()
}

fn psiblast_of_pssm(pssm: &str, outfmt: &str, extra: &[&str]) -> Vec<String> {
    ["psiblast", "-in_pssm", pssm, "-outfmt", outfmt]
        .iter()
        .chain(extra)
        .map(|arg| arg.to_string())
        .collect()
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:506, 537, 548, 248
/// psiblast `-in_pssm`: LOSAT's refusals of what NCBI does with the PSSM after its prolog come
/// after it, as a FASTA query's: an `-out_pssm` name (`SavePssmToFile` in `DoIterations`), a PSSM
/// that NCBI writes back only in part (NCBI 2.17.0 probe `f.ratio`: its prolog, then the C++
/// exception of the file), and a `-subject` record that the scope finds as the PSSM's query
/// (`AddTopLevelSeqEntry`, :537). Before line D35-E1-INPSSM they came before the prolog.
#[test]
fn psiblast_in_pssm_refuses_after_its_prolog() {
    let dir = unique_dir("losat_prolog_before_query_read_in_pssm");
    std::os::unix::fs::symlink("nowhere/p.asn", dir.join("dang")).expect("make the link");
    let q1 = unpacked_pssm(&dir, "q1_tfp");
    let ratio = unpacked_pssm(&dir, "ps5_ratio30_noparams");
    let database = fixture("delta/dbs");
    let subject = subject_of_the_pssm_query();
    let db = ["-db", database.as_str()];
    let subjects = ["-subject", subject.as_str()];
    for (pssm, search, refused, refusal) in [
        (
            &q1,
            db,
            &["-out_pssm", "dang"][..],
            "(dang) is not supported by LOSAT's PSIBLAST",
        ),
        (
            &ratio,
            db,
            &["-out_pssm", "p"][..],
            "a PSSM of frequency ratios only without params.rpsdbparams with -out_pssm",
        ),
        (
            &q1,
            subjects,
            &["-parse_deflines"][..],
            "a query and a subject record have the Seq-id lcl|Query_1",
        ),
    ] {
        let label = format!("psiblast -in_pssm {pssm} {search:?} {refused:?}");
        let run_of = |pssm: &str, extra: &[&str]| {
            run(
                &dir,
                &psiblast_of_pssm(pssm, "0", &[&search[..], extra].concat()),
                &[],
            )
        };
        let ended = run_of(pssm, refused);
        let stderr = String::from_utf8_lossy(&ended.stderr);
        assert_eq!(ended.status.code(), Some(1), "{label}: {stderr}");
        assert!(stderr.contains(refusal), "{label}: {stderr}");
        // The prolog of a run that NCBI and LOSAT both make (it does not depend on the PSSM).
        let whole = run_of(&q1, &[]);
        assert_eq!(whole.status.code(), Some(0), "{label}: the run without it");
        assert_whole_prolog(
            &label,
            &ended.stdout,
            &whole.stdout,
            &["Results from round 1", "Query= "],
        );
        assert!(!dir.join("p").exists(), "{label}: the PSSM file");
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:482-503, 537, 548
/// psiblast `-in_pssm`: a run that ends at NCBI's formatter ends there with NCBI's error, before
/// the refusals of `psiblast_in_pssm_refuses_after_its_prolog`, that of the archive's PSSM
/// (`WriteArchive`, :275) and the object manager's posts about the PSSM's query (:537), which the
/// error archive of `-outfmt 11` does not hold (NCBI 2.17.0 probes `e.reopen.*` and
/// `f.ratio.reopen`: exit status 255, the exception of the alias file's `NSEQ n1`, no PSSM file).
/// With `-subject` the formatter's end is the XInclude error (:503). Before line D35-E1-INPSSM
/// the refusals and the posts came first.
#[test]
fn psiblast_in_pssm_ends_at_its_formatter_before_its_refusals() {
    let dir = unique_dir("losat_prolog_before_query_read_in_pssm_formatter");
    std::os::unix::fs::symlink("nowhere/p.asn", dir.join("dang")).expect("make the link");
    for entry in std::fs::read_dir(fixture("ids")).expect("read the fixtures") {
        let entry = entry.expect("fixture entry");
        if entry.file_name().to_string_lossy().starts_with("prot_v5.") {
            std::fs::copy(entry.path(), dir.join(entry.file_name())).expect("copy the database");
        }
    }
    std::fs::write(dir.join("alx.pal"), "TITLE t\nDBLIST prot_v5\nNSEQ n1\n")
        .expect("write the alias");
    std::fs::write(dir.join("ids.txt"), "XP_000001.1\n").expect("write the list");
    let q1 = unpacked_pssm(&dir, "q1_tfp");
    let ratio = unpacked_pssm(&dir, "ps5_ratio30_noparams");
    let posts = unpacked_pssm(&dir, "d3om_f33_failed_then_empty_region");
    let subject = subject_of_the_pssm_query();
    let reopened = ["-db", "alx", "-seqidlist", "ids.txt"];
    let conversion = "Cannot convert string 'n1' to Int8";
    for (pssm, outfmt, extra, status, error) in [
        (
            &q1,
            "0",
            [&reopened[..], &["-out_pssm", "dang"]].concat(),
            255,
            conversion,
        ),
        (
            &ratio,
            "0",
            [&reopened[..], &["-out_pssm", "p"]].concat(),
            255,
            conversion,
        ),
        (&ratio, "11", reopened.to_vec(), 255, conversion),
        (&posts, "11", reopened.to_vec(), 255, conversion),
        (
            &q1,
            "13",
            vec!["-subject", subject.as_str(), "-parse_deflines"],
            1,
            "Please provide a file name for outfmt 13.",
        ),
    ] {
        let label = format!("psiblast -in_pssm {pssm} -outfmt {outfmt} {extra:?}");
        let ended = run(&dir, &psiblast_of_pssm(pssm, outfmt, &extra), &[]);
        let stderr = String::from_utf8_lossy(&ended.stderr);
        let stdout = String::from_utf8_lossy(&ended.stdout);
        assert_eq!(ended.status.code(), Some(status), "{label}: {stderr}");
        assert!(stderr.contains(error), "{label}: {stderr}");
        assert!(!stderr.contains("not supported"), "{label}: {stderr}");
        if outfmt == "11" {
            assert!(
                stdout.contains("request-id \"Error\""),
                "{label}: the error archive: {stdout}"
            );
        } else {
            assert!(stdout.is_empty(), "{label}: standard output {stdout}");
        }
        for text in [&stderr, &stdout] {
            assert!(!text.contains("Failed to parse"), "{label}: {text}");
        }
        assert!(!dir.join("p").exists(), "{label}: the PSSM file");
    }
}

/// The options of a run of two rounds, whose batches hold one query each.
const TWO_ROUNDS: [&str; 2] = ["-num_iterations", "2"];

/// `program` of the queries `query` and the database `database`, or the subjects of a file named
/// `*.fa` (deltablast's domain database is `delta/deltatest`), with `-out_pssm <name>` and the
/// options `extra`.
fn run_with_pssm_file(
    program: &str,
    (query, database): (&str, &str),
    name: &str,
    extra: &[&str],
) -> Vec<String> {
    let database = fixture(database);
    let domains = fixture("delta/deltatest");
    let subjects = if database.ends_with(".fa") {
        "-subject"
    } else {
        "-db"
    };
    let mut args = vec![program, "-query", query, subjects, &database];
    args.extend(["-outfmt", "0", "-out_pssm", name]);
    if program == "deltablast" {
        args.extend(["-rpsdb", &domains]);
    }
    args.extend(extra);
    args.into_iter().map(String::from).collect()
}

/// `program` (`run_with_pssm_file`) with an `-out_pssm` name that LOSAT refuses ends with NCBI's
/// error of its first batch of queries, not with the refusal: the queries are `query`, the error
/// holds `error` and the exit status is `status`. Standard output holds the whole prolog, that of
/// the run of the query file `whole` (with its own options), as in NCBI 2.17.0's run (probes
/// `ps.*` and `dl.*`: no PSSM file, and none asked for).
fn assert_ends_at_its_first_batch_before_its_pssm_file(
    program: &str,
    database: &str,
    (query, extra): (&str, &[&str]),
    (status, error): (i32, &str),
    (whole, whole_extra): (&str, &[&str]),
) {
    let label = format!("{program} {extra:?}");
    let dir = unique_dir(&format!(
        "losat_prolog_before_query_read_batch_{program}_{status}"
    ));
    std::os::unix::fs::symlink("nowhere/p.asn", dir.join("dang")).expect("make the link");
    std::fs::write(dir.join("ended.fa"), query).expect("write the query");
    let ended = run(
        &dir,
        &run_with_pssm_file(program, ("ended.fa", database), "dang", extra),
        &[],
    );
    let stderr = String::from_utf8_lossy(&ended.stderr);
    assert_eq!(ended.status.code(), Some(status), "{label}: {stderr}");
    assert!(
        stderr.contains(error) && !stderr.contains("not supported"),
        "{label}: {stderr}"
    );
    let whole = run(
        &dir,
        &run_with_pssm_file(program, (whole, database), "ok.asn", whole_extra),
        &[],
    );
    assert_eq!(whole.status.code(), Some(0), "{label}: a query it reads");
    assert_whole_prolog(
        &label,
        &ended.stdout,
        &whole.stdout,
        &["Results from round 1", "Query= "],
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:515, 340, 248
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:236-242, 293, 297, 353
/// The read error of the first batch comes before the refusal of the PSSM file, which NCBI writes
/// only after it has read and searched the batch (probes `ps.badid*`, `dl.badid.nodir`):
/// deltablast's batch of one round holds both records of a file whose second one it cannot read
/// (probe `n.dl.goodbad`: the read error, no PSSM file). Before line D35-E1-READERR the refusal
/// came first.
#[test]
fn the_first_batchs_read_error_comes_before_the_pssm_file_refusal() {
    let serpin = fixture("delta/q_serpin.faa");
    let bad = ">gi|abc bad\nMKVLAAGIVG\n";
    let good = std::fs::read_to_string(&serpin).expect("read the query");
    let good_and_bad = format!("{good}\n{bad}");
    let rounds = [&TWO_ROUNDS[..], &["-parse_deflines"]].concat();
    for (program, query, extra) in [
        ("psiblast", bad, &rounds[..]),
        ("deltablast", bad, &rounds[..]),
        (
            "deltablast",
            good_and_bad.as_str(),
            &["-parse_deflines"][..],
        ),
    ] {
        assert_ends_at_its_first_batch_before_its_pssm_file(
            program,
            "delta/dbs",
            (query, extra),
            (1, "Could not construct seq-id from 'gi|abc'"),
            (&serpin, extra),
        );
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:213-229, 246-258
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:326-353
/// So does the error of the first batch's search: psiblast's set-up of a query of X alone, and
/// deltablast's domain stage of it (`CDeltaBlast::Run`, before `SavePssmToFile`; probes
/// `ps.allx.nodir`, `dl.allx.nodir`); with `-phi_pattern` and rounds, the second `SetOptions`'
/// error (`-word_size 5`, which PHI-BLAST's options take) and the pattern that round 1 does not
/// find in the query (probes `n.phi.ws5.*`, `n.nopat.*`); and round 1's set-up for subjects with
/// fewer letters than sequences without the Gumbel block (`-searchsp`; probes `ps.short`, `ps.al`,
/// `dl.al`). Before lines D35-E1-READERR and D35-E1-INPSSM the refusal came first.
#[test]
fn the_first_batchs_search_error_comes_before_the_pssm_file_refusal() {
    let all_x = format!(">x\n{}\n", "X".repeat(30));
    let serpin = fixture("delta/q_serpin.faa");
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let kinase = tests.join("fasta/psiblast/tk.faa");
    let kinase = kinase.to_str().expect("fixture path is UTF-8");
    let pattern = tests.join("fixtures/phi/ploop.pat");
    let pattern = pattern.to_str().expect("fixture path is UTF-8");
    let read = |path: &str| std::fs::read_to_string(path).expect("read the query");
    let (serpin_text, kinase_text) = (read(&serpin), read(kinase));
    let phi = [&TWO_ROUNDS[..], &["-phi_pattern", pattern]].concat();
    let phi_of_5 = [&phi[..], &["-word_size", "5"]].concat();
    let dir = unique_dir("losat_prolog_before_query_read_short_subjects");
    let short_file = |name: &str, text: &str| {
        let path = dir.join(name);
        std::fs::write(&path, text).expect("write the subjects");
        path.to_str().expect("temporary path is UTF-8").to_string()
    };
    let short_subjects = short_file("short.fa", ">a\nM\n>b\n\n>c\n\n");
    let alias = format!("TITLE t\nDBLIST {}\nLENGTH 10\nNSEQ 86\n", fixture("paja"));
    let short_alias = short_file("short.pal", &alias);
    let short_alias = short_alias.trim_end_matches(".pal");
    let without_gumbel = [&TWO_ROUNDS[..], &["-searchsp", "1000"]].concat();
    let too_short = |program, subjects| {
        (
            program,
            subjects,
            (serpin_text.as_str(), &without_gumbel[..]),
            (3, "The average subject length is too short"),
            (&*serpin, &TWO_ROUNDS[..]),
        )
    };
    for (program, database, ended, end, whole) in [
        (
            "psiblast",
            "delta/dbs",
            (all_x.as_str(), &TWO_ROUNDS[..]),
            (3, "Could not calculate ungapped Karlin-Altschul parameters"),
            (&*serpin, &TWO_ROUNDS[..]),
        ),
        (
            "deltablast",
            "delta/dbs",
            (all_x.as_str(), &TWO_ROUNDS[..]),
            (3, "NULL alignments"),
            (&*serpin, &TWO_ROUNDS[..]),
        ),
        (
            "psiblast",
            "paja",
            (kinase_text.as_str(), &phi_of_5[..]),
            (1, "Word-size must be less than 5 for psiblast"),
            (kinase, &phi[..]),
        ),
        (
            "psiblast",
            "paja",
            (serpin_text.as_str(), &phi[..]),
            (
                3,
                "The pattern [AG]-X(4)-G-K-[ST] was not found in the query.",
            ),
            (kinase, &phi[..]),
        ),
        too_short("psiblast", short_subjects.as_str()),
        too_short("psiblast", short_alias),
        too_short("deltablast", short_alias),
    ] {
        assert_ends_at_its_first_batch_before_its_pssm_file(program, database, ended, end, whole);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:244
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180
/// With `-phi_pattern` the errors of the first batch come in the run's order (`-searchsp`,
/// subjects of fewer letters than sequences; NCBI 2.17.0 probes `notq_short`, `found_short`,
/// `notq_nokarlin_short`, `nokarlin_short` and `later_empty` of line WQA-LOG D35-E1-READERR): the
/// second `SetOptions`' (over a database without sequences too), the pattern's, the subjects'. A
/// batch without a Karlin block (gap costs 13, 1) is not searched: a report without hits, exit
/// status 0, no PSSM file, so nothing is refused.
#[test]
fn the_first_phi_batchs_errors_come_in_the_runs_order_before_the_pssm_file_refusal() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let kinase = tests.join("fasta/psiblast/tk.faa");
    let kinase = kinase.to_str().expect("fixture path is UTF-8");
    let pattern = tests.join("fixtures/phi/ploop.pat");
    let pattern = pattern.to_str().expect("fixture path is UTF-8");
    let serpin = fixture("delta/q_serpin.faa");
    let dir = unique_dir("losat_prolog_before_query_read_phi_order");
    std::os::unix::fs::symlink("nowhere/p.asn", dir.join("dang")).expect("make the link");
    let alias = format!("TITLE t\nDBLIST {}\nLENGTH 10\nNSEQ 86\n", fixture("paja"));
    std::fs::write(dir.join("short.pal"), alias).expect("write the alias file");
    let database = dir.join("short");
    let database = database.to_str().expect("temporary path is UTF-8");
    let phi = ["-phi_pattern", pattern, "-searchsp", "1000"];
    let phi = [&TWO_ROUNDS[..], &phi].concat();
    let unsearched = [&phi[..], &["-gapopen", "13", "-gapextend", "1"]].concat();
    let word_of_5 = [&phi[..], &["-word_size", "5"]].concat();
    let empty = tests.join("seqdb/db/empty");
    let empty = empty.to_str().expect("fixture path is UTF-8");
    let not_found = "was not found in the query.";
    let too_short = "The average subject length is too short";
    let word_size = "Word-size must be less than 5 for psiblast";
    for (query, database, extra, status, error) in [
        (&*serpin, database, &phi, 3, not_found),
        (kinase, database, &phi, 3, too_short),
        (&*serpin, database, &unsearched, 3, not_found),
        (kinase, database, &unsearched, 0, ""),
        (&*serpin, database, &word_of_5, 1, word_size),
        (kinase, empty, &word_of_5, 1, word_size),
    ] {
        let args = run_with_pssm_file("psiblast", (query, database), "dang", extra);
        let ended = run(&dir, &args, &[]);
        let stderr = String::from_utf8_lossy(&ended.stderr);
        assert_eq!(ended.status.code(), Some(status), "{args:?}: {stderr}");
        assert!(
            stderr.contains(error) && !stderr.contains("not supported"),
            "{args:?}: {stderr}"
        );
        let stdout = String::from_utf8_lossy(&ended.stdout);
        assert!(!stdout.is_empty(), "{args:?}: the prolog");
        assert_eq!(stdout.contains("Query= "), status == 0, "{args:?}");
        assert!(!dir.join("nowhere").exists(), "{args:?}: no PSSM file");
    }
}

/// The read error of a later batch (here the second record: a batch of `-num_iterations 2` holds one
/// query) does not come first: NCBI has written the first query's PSSM file by then (it has
/// alignments; probes `n.ps.goodbad`, `n.dl.goodbad.it2`), so LOSAT's refusal of that file ends the
/// run after the prolog (unchanged by line D35-E1-READERR, whose rule is the first batch's).
#[test]
fn a_later_records_read_error_comes_after_the_pssm_file_refusal() {
    let dir = unique_dir("losat_prolog_before_query_read_later_record");
    std::os::unix::fs::symlink("nowhere/p.asn", dir.join("dang")).expect("make the link");
    let mut queries = std::fs::read(fixture("delta/q_serpin.faa")).expect("read the query");
    queries.extend_from_slice(b"\n>gi|abc bad\nMKVLAAGIVG\n");
    std::fs::write(dir.join("later.fa"), queries).expect("write the queries");
    let extra = [&TWO_ROUNDS[..], &["-parse_deflines"]].concat();
    for program in ["psiblast", "deltablast"] {
        let args = run_with_pssm_file(program, ("later.fa", "delta/dbs"), "dang", &extra);
        let ended = run(&dir, &args, &[]);
        let stderr = String::from_utf8_lossy(&ended.stderr);
        assert_eq!(ended.status.code(), Some(1), "{program}: {stderr}");
        assert!(
            stderr.contains("(dang) is not supported") && !stderr.contains("gi|abc"),
            "{program}: {stderr}"
        );
        assert!(!ended.stdout.is_empty(), "{program}: the prolog");
    }
}
