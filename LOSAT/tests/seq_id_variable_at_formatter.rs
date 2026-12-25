//! A Seq-id variable (`SEQ_ID_AVOID_GI`) with a database with parsed Seq-ids: LOSAT reads the
//! first headers of the database (`.nhr` / `.phr`) where NCBI BLAST+ 2.17.0 makes its formatter,
//! after the check of the XInclude formats, not where the database opens (`FormatterReads`, line
//! D35-E1). So a search that ends before, at the XInclude error of `-outfmt 13` or `14` without a
//! file `-out` or at `Query is Empty!`, ends as NCBI ends it and reads no header, and a search that
//! goes on writes NCBI's report of the variable, which ranks a `gi` after every other id (line
//! DBID item seqrank-env; until then LOSAT refused the variable for such a database, at the
//! formatter since line D35-E1). The nine search programs, each with a database with parsed
//! Seq-ids (`tests/db_search/ids/nucl_v5`, `prot_v5`; the domain database
//! `tests/db_search/delta/deltatest` of rpsblast, rpstblastn and deltablast's `-rpsdb`). The runs
//! that end before the formatter give the bytes of the same run without the variable. BLASTN, the
//! blastp family (blastp, psiblast, rpsblast, deltablast) and TBLASTX read their queries after the
//! formatter, as NCBI does: a run that ends at the formatter reads none of its queries from
//! standard input (d).
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:888-899

mod temp_support;

use std::path::Path;
use std::process::{Command, Output};

use temp_support::{home_and_worker_log, unique_dir, Finished, RunFiles};

fn fixture(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/db_search")
        .join(name)
        .to_str()
        .expect("fixture path is UTF-8")
        .to_string()
}

/// The nine programs: name, its query (protein or nucleotide) and its database arguments.
fn programs() -> Vec<(&'static str, String, Vec<String>)> {
    let protein = fixture("ids/ids_q.faa");
    let nucleotide = fixture("ids/ids_q.fna");
    let nucl_db = || vec!["-db".to_string(), fixture("ids/nucl_v5")];
    let prot_db = || vec!["-db".to_string(), fixture("ids/prot_v5")];
    let domain_db = || vec!["-db".to_string(), fixture("delta/deltatest")];
    let mut delta = prot_db();
    delta.extend(["-rpsdb".to_string(), fixture("delta/deltatest")]);
    vec![
        ("blastn", nucleotide.clone(), nucl_db()),
        ("blastp", protein.clone(), prot_db()),
        ("blastx", nucleotide.clone(), prot_db()),
        ("tblastn", protein.clone(), nucl_db()),
        ("tblastx", nucleotide.clone(), nucl_db()),
        ("psiblast", protein.clone(), prot_db()),
        ("rpsblast", protein.clone(), domain_db()),
        ("rpstblastn", nucleotide, domain_db()),
        ("deltablast", protein, delta),
    ]
}

/// LOSAT of `args` in the directory `dir`, with an empty home, a worker log and, if `variable`,
/// `SEQ_ID_AVOID_GI=1` (no other `LOSAT_`, `NCBI`, `SEQ_ID_` or batch variable of the test's
/// environment): the command, and its files, which live until the run ends.
fn losat(dir: &Path, args: &[String], variable: bool) -> (Command, RunFiles) {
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
    let files = home_and_worker_log(&mut command, "losat_seq_id_formatter");
    if variable {
        command.env("SEQ_ID_AVOID_GI", "1");
    }
    command.current_dir(dir).args(args);
    (command, files)
}

/// The run of `losat`.
fn run(dir: &Path, args: &[String], variable: bool) -> Finished<Output> {
    let (mut command, files) = losat(dir, args, variable);
    let output = command.output().expect("run LOSAT");
    Finished::new(output, files)
}

fn command_line(program: &str, query: &str, database: &[String], outfmt: &str) -> Vec<String> {
    let mut args = vec![program.to_string(), "-query".to_string(), query.to_string()];
    args.extend(database.iter().cloned());
    args.extend(["-outfmt".to_string(), outfmt.to_string()]);
    args
}

/// The run of `args` with the variable ends as the run without it: exit status `status`, no byte
/// on standard output and the same standard error, which holds NCBI's words `words`.
fn assert_ends_as_without(dir: &Path, args: &[String], status: i32, words: &str, label: &str) {
    let with = run(dir, args, true);
    let without = run(dir, args, false);
    let stderr = String::from_utf8_lossy(&with.stderr);
    assert_eq!(
        (with.status.code(), stderr.as_ref()),
        (
            Some(status),
            String::from_utf8_lossy(&without.stderr).as_ref()
        ),
        "{label}"
    );
    assert!(stderr.contains(words), "{label}: {stderr}");
    assert!(with.stdout.is_empty(), "{label}: standard output");
    assert!(
        without.stdout.is_empty(),
        "{label}: standard output without the variable"
    );
}

/// (a) `-outfmt 13` and `14` without `-out`: NCBI's XInclude error, as without the variable.
#[test]
fn the_xinclude_error_ends_as_without_the_seq_id_variable() {
    let dir = unique_dir("losat_seq_id_formatter_xi");
    for (program, query, database) in programs() {
        for outfmt in ["13", "14"] {
            assert_ends_as_without(
                &dir,
                &command_line(program, &query, &database, outfmt),
                1,
                &format!("Please provide a file name for outfmt {outfmt}."),
                &format!("{program} -outfmt {outfmt}"),
            );
        }
    }
}

/// (b) An empty query: NCBI's `Query is Empty!` (exit status 0), as without the variable.
#[test]
fn an_empty_query_ends_as_without_the_seq_id_variable() {
    let dir = unique_dir("losat_seq_id_formatter_empty");
    let empty = dir.join("empty.fa");
    std::fs::write(&empty, b"").expect("write the empty query");
    let empty = empty.to_str().expect("temp path is UTF-8").to_string();
    for (program, _, database) in programs() {
        assert_ends_as_without(
            &dir,
            &command_line(program, &empty, &database, "6"),
            0,
            &format!("Warning: [{program}] Query is Empty!\n"),
            program,
        );
    }
}

/// (c) A search that goes on (`-outfmt 6`; blastn with `-task blastn`, whose search has hits):
/// NCBI's report of the variable, frozen from NCBI BLAST+ 2.17.0 in `tests/db_search/ids/avoid_gi`
/// (a subject whose `gi` ranked first without it is named by its accession: blastp's `CAA90002.1`
/// becomes `XP_900001.1`), exit status 0 and the standard error of the run without it. The only
/// guard of the blastp family's reads at the formatter (`BlastpDatabase::read_at_formatter`): a
/// search that skipped them stops with LOSAT's internal error where its report asks for them.
#[test]
fn a_search_that_goes_on_writes_ncbis_report_of_the_seq_id_variable() {
    let dir = unique_dir("losat_seq_id_formatter_report");
    for (program, query, mut database) in programs() {
        if program == "blastn" {
            database.extend(["-task".to_string(), "blastn".to_string()]);
        }
        let args = command_line(program, &query, &database, "6");
        let with = run(&dir, &args, true);
        let without = run(&dir, &args, false);
        let stderr = String::from_utf8_lossy(&with.stderr);
        assert_eq!(
            (with.status.code(), stderr.as_ref()),
            (Some(0), String::from_utf8_lossy(&without.stderr).as_ref()),
            "{program}"
        );
        let expected = std::fs::read(fixture(&format!("ids/avoid_gi/{program}.6.out")))
            .expect("read NCBI's report");
        assert!(!expected.is_empty(), "{program}: NCBI's report has hits");
        assert_eq!(
            String::from_utf8_lossy(&with.stdout),
            String::from_utf8_lossy(&expected),
            "{program}: standard output"
        );
    }
}

/// (d) The queries from standard input: NCBI reads the first batch of queries after its formatter
/// (blastn_app.cpp:279, blastp_app.cpp:259, psiblast_app.cpp:515, rpsblast_app.cpp:196,
/// deltablast_app.cpp:293, tblastx_app.cpp:178), so a run that ends at the formatter, at the
/// XInclude error of (a) (with `-db` or `-subject`; with the variable too, which until line DBID
/// item seqrank-env ended such a run at the formatter with LOSAT's refusal), reads none of them.
/// Their writer meets the closed pipe after what the pipe holds, not at the end of its 4 MiB of
/// records, and the run ends as the run of the same records in a file. `cases`: the subject or
/// database arguments, the format, whether the variable is set and NCBI's words of the end.
fn assert_ends_at_its_formatter_before_it_reads_a_query(
    program: &str,
    residues: &str,
    cases: &[(Vec<String>, &str, bool, &str)],
) {
    use std::io::Write;
    use std::process::Stdio;
    let dir = unique_dir(&format!("losat_seq_id_formatter_stdin_{program}"));
    // 4 MiB of records: more than a pipe holds (64 KiB on Linux by default, 1 MiB at most for a
    // process without privileges).
    let line = format!("{}\n", residues.repeat(80 / residues.len()));
    let mut records = String::new();
    let mut ordinal = 0;
    while records.len() < 4 << 20 {
        ordinal += 1;
        records.push_str(&format!(">q{ordinal}\n{}", line.repeat(12)));
    }
    let file = dir.join("queries.fa");
    std::fs::write(&file, &records).expect("write the queries");
    let file = file.to_str().expect("temp path is UTF-8").to_string();
    for (subjects, outfmt, variable, words) in cases {
        let (outfmt, variable, words) = (*outfmt, *variable, *words);
        let label = format!("{program} {subjects:?} -outfmt {outfmt} variable {variable}");
        let from_file = run(
            &dir,
            &command_line(program, &file, subjects, outfmt),
            variable,
        );
        let (mut command, _files) = losat(
            &dir,
            &command_line(program, "-", subjects, outfmt),
            variable,
        );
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
        assert_eq!(output.status.code(), Some(1), "{label}: {stderr}");
        assert!(stderr.contains(words), "{label}: {stderr}");
        assert!(output.stdout.is_empty(), "{label}: standard output");
        assert!(
            from_file.stdout.is_empty(),
            "{label}: standard output of the query file"
        );
        assert!(
            written < records.len(),
            "{label}: {program} read all {written} bytes of its queries before its formatter"
        );
    }
}

/// The cases of (d) for `program`: the XInclude error with the database `database` and, where the
/// program takes them, with the subjects `subject`; the XInclude error with the database and the
/// variable (a search of another format goes on there and reads its queries, (c)).
fn formatter_cases(
    database: Vec<String>,
    subject: Option<Vec<String>>,
) -> Vec<(Vec<String>, &'static str, bool, &'static str)> {
    let xinclude = "Please provide a file name for outfmt 13.";
    let mut cases = vec![(database.clone(), "13", false, xinclude)];
    if let Some(subject) = subject {
        cases.push((subject, "13", false, xinclude));
    }
    cases.push((
        database,
        "14",
        true,
        "Please provide a file name for outfmt 14.",
    ));
    cases
}

/// The letters of the generated nucleotide queries of (d).
const NUCLEOTIDES: &str = "ACGT";
/// The letters of the generated protein queries of (d).
const RESIDUES: &str = "ACDEFGHIKLMNPQRSTVWY";

/// (d) for BLASTN. Until form (b) of #2207 (line D35-E1), BLASTN read every query before its
/// formatter.
#[test]
fn blastn_ends_at_its_formatter_before_it_reads_a_query() {
    assert_ends_at_its_formatter_before_it_reads_a_query(
        "blastn",
        NUCLEOTIDES,
        &formatter_cases(
            vec!["-db".to_string(), fixture("ids/nucl_v5")],
            Some(vec!["-subject".to_string(), fixture("ids/ids_q.fna")]),
        ),
    );
}

/// (d) for blastp. Until line D35-E1-ORDER, the blastp family (`blastp::run`) and TBLASTX read
/// every query before their formatter.
#[test]
fn blastp_ends_at_its_formatter_before_it_reads_a_query() {
    assert_ends_at_its_formatter_before_it_reads_a_query(
        "blastp",
        RESIDUES,
        &formatter_cases(
            vec!["-db".to_string(), fixture("ids/prot_v5")],
            Some(vec!["-subject".to_string(), fixture("ids/ids_q.faa")]),
        ),
    );
}

/// (d) for psiblast's FASTA queries (`-query`; `-in_pssm` and `-in_msa` exclude it, and neither
/// NCBI nor LOSAT reads a query input with them).
#[test]
fn psiblast_ends_at_its_formatter_before_it_reads_a_query() {
    assert_ends_at_its_formatter_before_it_reads_a_query(
        "psiblast",
        RESIDUES,
        &formatter_cases(
            vec!["-db".to_string(), fixture("ids/prot_v5")],
            Some(vec!["-subject".to_string(), fixture("ids/ids_q.faa")]),
        ),
    );
}

/// (d) for rpsblast, with its domain database.
#[test]
fn rpsblast_ends_at_its_formatter_before_it_reads_a_query() {
    assert_ends_at_its_formatter_before_it_reads_a_query(
        "rpsblast",
        RESIDUES,
        &formatter_cases(vec!["-db".to_string(), fixture("delta/deltatest")], None),
    );
}

/// (d) for deltablast, with `-rpsdb` (with the subjects too: the domain database opens at the first
/// domain search, which these runs never reach).
#[test]
fn deltablast_ends_at_its_formatter_before_it_reads_a_query() {
    let domain = || ["-rpsdb".to_string(), fixture("delta/deltatest")];
    let mut database = vec!["-db".to_string(), fixture("ids/prot_v5")];
    database.extend(domain());
    let mut subject = vec!["-subject".to_string(), fixture("ids/ids_q.faa")];
    subject.extend(domain());
    assert_ends_at_its_formatter_before_it_reads_a_query(
        "deltablast",
        RESIDUES,
        &formatter_cases(database, Some(subject)),
    );
}

/// (d) for TBLASTX.
#[test]
fn tblastx_ends_at_its_formatter_before_it_reads_a_query() {
    assert_ends_at_its_formatter_before_it_reads_a_query(
        "tblastx",
        NUCLEOTIDES,
        &formatter_cases(
            vec!["-db".to_string(), fixture("ids/nucl_v5")],
            Some(vec!["-subject".to_string(), fixture("ids/ids_q.fna")]),
        ),
    );
}
