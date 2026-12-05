//! BLAST XML (outfmt 5) of BLASTX: the one title that NCBI BLAST+ 2.17.0 cannot make (punctuation
//! alone, such as `, ,`, on which `x_CleanAndCompress` reads past the end of the string) is refused
//! before the first byte, also when its record is in a later query batch or is a subject that only a
//! later batch hits (BLASTX holds its document until it knows), the document across several query
//! batches (one header, global Iteration numbers, one trailer), and the refusals of a later batch (OF4b
//! part 2): every refusal comes before the first byte of the output. The titles NCBI does write (a
//! byte >= 0x80, a control byte, a title whose encoding it cannot guess, the `-db` name) are the rows
//! `db.xb.blastx.*` of `tests/db_search_manifest/blastx.tsv` and `tests/xml_dbname.rs`.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:725-733

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::time::{SystemTime, UNIX_EPOCH};

mod temp_support;
use temp_support::{Finished, TempFile};

fn temp_dir(stem: &str) -> PathBuf {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("system time before Unix epoch")
        .as_nanos();
    let dir = std::env::temp_dir().join(format!(
        "losat_outfmt5_blastx_{stem}_{}_{}",
        std::process::id(),
        nanos
    ));
    fs::create_dir_all(&dir).expect("temp dir");
    dir
}

fn run_str(args: &[&str]) -> Finished<Output, TempFile> {
    run_env(args, &[])
}

fn run_env(args: &[&str], env: &[(&str, &str)]) -> Finished<Output, TempFile> {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") {
            command.env_remove(name);
        }
    }
    // An --all-features binary at 2+ threads keeps this variable (see the other tests).
    let log = TempFile::keep_on_failure("losat_outfmt5_worker", "worker.log");
    command.env("LOSAT_BLASTX_WORKER_LOG", &log);
    command.envs(env.iter().copied());
    let output = command.args(args).output().expect("run LOSAT");
    Finished::new(output, log)
}

const PROTEIN: &str = "MWMEHSVLKANFAVLRKVMDDPKIRDGPMAVMKGWENYCWPANMSWKVLMKYEFSSDIHPCNLWICWIPKEMATPGWWNTDTLHMSEMGLWMHKYPKCMCVMVRPTDQSLRHWKIMHDANFEKLKIFHYMVGHGRTASEG";

/// One codon per amino acid.
fn codon(letter: char) -> &'static str {
    match letter {
        'A' => "GCT",
        'C' => "TGC",
        'D' => "GAT",
        'E' => "GAA",
        'F' => "TTC",
        'G' => "GGT",
        'H' => "CAC",
        'I' => "ATC",
        'K' => "AAA",
        'L' => "CTG",
        'M' => "ATG",
        'N' => "AAC",
        'P' => "CCT",
        'Q' => "CAG",
        'R' => "CGT",
        'S' => "TCT",
        'T' => "ACC",
        'V' => "GTG",
        'W' => "TGG",
        'Y' => "TAC",
        other => panic!("no codon for {other}"),
    }
}

fn back_translate(protein: &str) -> String {
    protein.chars().map(codon).collect()
}

fn fasta(path: &Path, records: &[(&[u8], &[u8])]) {
    let mut text = Vec::new();
    for (title, sequence) in records {
        text.extend_from_slice(b">");
        text.extend_from_slice(title);
        text.push(b'\n');
        text.extend_from_slice(sequence);
        text.push(b'\n');
    }
    fs::write(path, text).expect("write FASTA");
}

fn refused_as(output: &Output, what: &str, label: &str) {
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{label}: {stderr}");
    assert!(output.stdout.is_empty(), "{label}: nothing is written");
    assert!(
        stderr.contains(&format!(
            "{what} with punctuation that NCBI BLAST+ 2.17.0 crashes on when it makes the definition line is not supported by LOSAT's BLASTX"
        )),
        "{label}: {stderr}"
    );
}

/// The title of punctuation that NCBI's `x_CleanAndCompress` reads past the end of.
const PUNCTUATION: &[u8] = b", ,";

/// 30 queries of about 1,500 letters (the batch holds 10,002 letters, so several batches),
/// each the back-translation of the protein, on alternate strands.
fn many_queries(path: &Path, bad_title: Option<(usize, &[u8])>) {
    let mut forward = back_translate(PROTEIN);
    forward.push_str(&"ACGTTGCAAGCTTGCA".repeat(60));
    let reverse: String = forward
        .bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'A',
        })
        .collect();
    let titles: Vec<String> = (0..30).map(|n| format!("q{n} plain")).collect();
    let mut records: Vec<(&[u8], &[u8])> = Vec::new();
    for n in 0..30 {
        let sequence = if n % 2 == 0 { &forward } else { &reverse };
        records.push((titles[n].as_bytes(), sequence.as_bytes()));
    }
    if let Some((index, title)) = bad_title {
        records[index].0 = title;
    }
    fasta(path, &records);
}

#[test]
fn several_batches_make_one_document_with_global_iteration_numbers() {
    let dir = temp_dir("batches");
    let (query, subject) = (dir.join("q.fa"), dir.join("s.fa"));
    many_queries(&query, None);
    fasta(&subject, &[(b"s1 subject", PROTEIN.as_bytes())]);
    for threads in ["1", "4", "8", "16"] {
        let output = run_str(&[
            "blastx",
            "-query",
            query.to_str().unwrap(),
            "-subject",
            subject.to_str().unwrap(),
            "-outfmt",
            "5",
            "-num_threads",
            threads,
        ]);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(0), "{stderr}");
        let text = String::from_utf8(output.stdout.clone()).expect("ASCII");
        assert_eq!(text.matches("<?xml").count(), 1);
        assert_eq!(text.matches("<BlastOutput_program>").count(), 1);
        assert_eq!(text.matches("<Iteration>").count(), 30);
        for n in 1..=30 {
            assert!(
                text.contains(&format!("<Iteration_iter-num>{n}</Iteration_iter-num>")),
                "{n}"
            );
        }
        // the numbers rise in the order of the document
        let numbers: Vec<u32> = text
            .split("<Iteration_iter-num>")
            .skip(1)
            .map(|rest| rest.split('<').next().unwrap().parse().unwrap())
            .collect();
        assert_eq!(numbers, (1..=30).collect::<Vec<u32>>());
        assert!(text.ends_with("</Iteration>\n</BlastOutput_iterations>\n</BlastOutput>\n\n"));
    }
    fs::remove_dir_all(dir).ok();
}

/// The run of `blastx -outfmt 5` on `query` and `subject` at 1 thread, at 4 threads, at 4
/// threads with the waves of queued batches instead of the flow, and with `-out`: each has
/// the same result. Returns the first.
fn runs(
    dir: &Path,
    query: &Path,
    subject: &Path,
    extra: &[&str],
) -> Vec<(String, Finished<Output, TempFile>, Vec<u8>)> {
    let mut results = Vec::new();
    let variants: [(&str, &str, &[(&str, &str)]); 3] = [
        ("1 thread", "1", &[]),
        ("4 threads", "4", &[]),
        ("4 threads, waves", "4", &[("LOSAT_X_BXFLOW", "0")]),
    ];
    for (what, threads, env) in variants {
        let out = dir.join(format!("out_{threads}_{}.xml", env.len()));
        let mut args = vec![
            "blastx",
            "-query",
            query.to_str().unwrap(),
            "-subject",
            subject.to_str().unwrap(),
            "-outfmt",
            "5",
            "-num_threads",
            threads,
        ];
        args.extend_from_slice(extra);
        let mut with_out = args.clone();
        with_out.extend_from_slice(&["-out", out.to_str().unwrap()]);
        let output = run_env(&with_out, env);
        let file = fs::read(&out).expect("the -out file is made before the search");
        results.push((what.to_string(), output, file));
        let output = run_env(&args, env);
        results.push((format!("{what}, stdout"), output, Vec::new()));
    }
    results
}

/// `refused` for every run of `runs`: rc 1, the message, nothing on standard output, and an
/// empty `-out` file.
fn all_refused(results: &[(String, Finished<Output, TempFile>, Vec<u8>)], what: &str) {
    for (variant, output, file) in results {
        refused_as(output, what, &format!("{what} ({variant})"));
        assert!(
            file.is_empty(),
            "{what} ({variant}): the -out file is empty"
        );
    }
}

#[test]
fn a_bad_query_title_in_a_later_batch_writes_nothing() {
    let dir = temp_dir("later_query");
    let (query, subject) = (dir.join("q.fa"), dir.join("s.fa"));
    many_queries(&query, Some((25, PUNCTUATION)));
    fasta(&subject, &[(b"s1 subject", PROTEIN.as_bytes())]);
    all_refused(&runs(&dir, &query, &subject, &[]), "a query title");
    // The last query of the file, and the first of a later batch.
    for index in [29, 12] {
        many_queries(&query, Some((index, PUNCTUATION)));
        all_refused(&runs(&dir, &query, &subject, &[]), "a query title");
    }
    fs::remove_dir_all(dir).ok();
}

/// 30 queries: the first 25 are the back-translation of `PROTEIN` (hits for the subject `s1`),
/// the others of `OTHER_PROTEIN_LONG` (a hit for the subject `s2`, which comes only in the batches
/// after the first). The titles of the subjects are those given.
fn late_hit_files(dir: &Path, s2_title: &[u8]) -> (PathBuf, PathBuf) {
    let (query, subject) = (dir.join("q.fa"), dir.join("s.fa"));
    let padding = "ACGTTGCAAGCTTGCA".repeat(60);
    let first = format!("{}{padding}", back_translate(PROTEIN));
    let late = format!("{}{padding}", back_translate(OTHER_PROTEIN_LONG));
    let titles: Vec<String> = (0..30).map(|n| format!("q{n} plain")).collect();
    let mut records: Vec<(&[u8], &[u8])> = Vec::new();
    for n in 0..30 {
        let sequence = if n < 25 { &first } else { &late };
        records.push((titles[n].as_bytes(), sequence.as_bytes()));
    }
    fasta(&query, &records);
    fasta(
        &subject,
        &[
            (b"s1 subject", PROTEIN.as_bytes()),
            (s2_title, OTHER_PROTEIN_LONG.as_bytes()),
        ],
    );
    (query, subject)
}

/// Only the exact matches are hits, so a query hits the subject it was made from alone.
const STRICT: &[&str] = &["-evalue", "1e-10"];

const OTHER_PROTEIN_LONG: &str =
    "MKVLAAGIVGLLSQPRTEWDNHYCFPSMKQDLERAIHTGWNVYFKCMLPQSTDERAGHIKNVWYFLMPQRSTE";

#[test]
fn a_bad_subject_title_whose_only_hit_is_in_a_later_batch_writes_nothing() {
    let dir = temp_dir("later_subject");
    // Control: the same searches with a plain title; s2 is hit by the late queries alone.
    let (query, subject) = late_hit_files(&dir, b"s2 plain");
    let control = run_str(&[
        "blastx",
        "-query",
        query.to_str().unwrap(),
        "-subject",
        subject.to_str().unwrap(),
        "-outfmt",
        "5",
        "-evalue",
        "1e-10",
    ]);
    assert_eq!(control.status.code(), Some(0));
    let text = String::from_utf8(control.stdout.clone()).expect("ASCII");
    assert_eq!(
        text.matches("<Hit_def>s2 plain</Hit_def>").count(),
        5,
        "{text}"
    );
    assert!(text.matches("<Hit_def>s1 subject</Hit_def>").count() >= 25);
    let (query, subject) = late_hit_files(&dir, PUNCTUATION);
    all_refused(&runs(&dir, &query, &subject, STRICT), "a subject title");
    fs::remove_dir_all(dir).ok();
}

#[test]
fn a_bad_subject_title_without_a_hit_gives_the_whole_document() {
    let dir = temp_dir("subject_no_hit");
    // No query hits s2: its title is never written, so the document is NCBI's (it equals the
    // document of the same searches with a plain title, which has been compared with
    // `blastx -outfmt 5 -num_threads 1` of NCBI BLAST+ 2.17.0), whatever the title.
    let write = |s2_title: &[u8]| {
        let (query, subject) = (dir.join("q.fa"), dir.join("s.fa"));
        many_queries(&query, None);
        fasta(
            &subject,
            &[
                (b"s1 subject", PROTEIN.as_bytes()),
                (s2_title, OTHER_PROTEIN_LONG.as_bytes()),
            ],
        );
        (query, subject)
    };
    let (query, subject) = write(b"s2 plain");
    let expected = runs(&dir, &query, &subject, STRICT);
    let reference = &expected[1].1.stdout;
    assert_eq!(expected[1].1.status.code(), Some(0));
    let text = String::from_utf8_lossy(reference);
    assert_eq!(text.matches("<Iteration>").count(), 30);
    assert!(!text.contains("s2 plain"), "no query hits s2");
    assert!(text.ends_with("</Iteration>\n</BlastOutput_iterations>\n</BlastOutput>\n\n"));
    // The title that LOSAT refuses where it is written (the hold keeps the document until the
    // last batch shows that nothing writes it), and one that NCBI writes when a hit reaches it.
    for title in [PUNCTUATION, "s2 caf\u{e9}".as_bytes()] {
        let (query, subject) = write(title);
        let results = runs(&dir, &query, &subject, STRICT);
        for (variant, output, file) in &results {
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert_eq!(output.status.code(), Some(0), "{variant}: {stderr}");
            if variant.ends_with(", stdout") {
                assert_eq!(&output.stdout, reference, "{variant}");
            } else {
                assert!(output.stdout.is_empty(), "{variant}");
                assert_eq!(file, reference, "{variant}: the -out file");
            }
        }
    }
    fs::remove_dir_all(dir).ok();
}

// A query that is not a regular file (OF4b review finding 1, DECISIONS 22 and its successor of
// 2026-12-01): the pre-scan of the query titles (DECISIONS 21) reads the input a second time,
// which a pipe cannot give, so the run copies such an input into an unnamed temporary file
// first, as RPSTBLASTN does, and writes the document NCBI writes for the same bytes.

#[cfg(unix)]
fn one_query_files(dir: &Path) -> (Vec<u8>, PathBuf) {
    let subject = dir.join("s.fa");
    let query = format!(
        "{}{}",
        back_translate(PROTEIN),
        "ACGTTGCAAGCTTGCA".repeat(20)
    );
    fasta(&subject, &[(b"s1 subject", PROTEIN.as_bytes())]);
    (format!(">q1 plain\n{query}\n").into_bytes(), subject)
}

/// `blastx` reading the query from a named pipe that a writer thread fills.
#[cfg(unix)]
fn run_fifo(
    dir: &Path,
    text: &[u8],
    subject: &Path,
    format: &str,
    out: Option<&Path>,
) -> Finished<Output, TempFile> {
    use std::io::Write;
    let fifo = dir.join(format!("query_{format}.fifo"));
    let made = Command::new("mkfifo").arg(&fifo).status().expect("mkfifo");
    assert!(made.success());
    let writer = {
        let (fifo, text) = (fifo.clone(), text.to_vec());
        // The open waits for the reader; the write may fail once a refusing run has gone.
        std::thread::spawn(move || {
            if let Ok(mut file) = fs::OpenOptions::new().write(true).open(fifo) {
                let _ = file.write_all(&text);
            }
        })
    };
    let mut args = vec![
        "blastx",
        "-query",
        fifo.to_str().unwrap(),
        "-subject",
        subject.to_str().unwrap(),
        "-outfmt",
        format,
        "-evalue",
        "1e-10",
    ];
    if let Some(out) = out {
        args.extend_from_slice(&["-out", out.to_str().unwrap()]);
    }
    let output = run_str(&args);
    writer.join().expect("writer thread");
    fs::remove_file(&fifo).ok();
    output
}

/// `blastx -query /dev/stdin` with a pipe on standard input.
#[cfg(unix)]
fn run_dev_stdin(
    text: &[u8],
    subject: &Path,
    format: &str,
    env: &[(&str, &str)],
) -> Finished<Output, TempFile> {
    use std::io::Write;
    use std::process::Stdio;
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") {
            command.env_remove(name);
        }
    }
    let log = TempFile::keep_on_failure("losat_outfmt5_worker", "worker.log");
    command.env("LOSAT_BLASTX_WORKER_LOG", &log);
    command.envs(env.iter().copied());
    let mut child = command
        .args([
            "blastx",
            "-query",
            "/dev/stdin",
            "-subject",
            subject.to_str().unwrap(),
            "-outfmt",
            format,
            "-evalue",
            "1e-10",
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run LOSAT");
    let mut stdin = child.stdin.take().expect("stdin");
    let text = text.to_vec();
    let writer = std::thread::spawn(move || {
        let _ = stdin.write_all(&text);
    });
    let output = child.wait_with_output().expect("wait");
    writer.join().expect("writer thread");
    Finished::new(output, log)
}

/// The document of the same query as a regular file.
#[cfg(unix)]
fn regular_file_document(dir: &Path, text: &[u8], subject: &Path) -> Vec<u8> {
    let query = dir.join("q.fa");
    fs::write(&query, text).unwrap();
    let document = run_str(&[
        "blastx",
        "-query",
        query.to_str().unwrap(),
        "-subject",
        subject.to_str().unwrap(),
        "-outfmt",
        "5",
        "-evalue",
        "1e-10",
    ]);
    assert_eq!(document.status.code(), Some(0));
    assert!(String::from_utf8_lossy(&document.stdout).contains("<Hit_def>s1 subject</Hit_def>"));
    document.stdout.clone()
}

#[cfg(unix)]
#[test]
fn a_named_pipe_query_gives_the_regular_files_document_for_outfmt_5() {
    let dir = temp_dir("fifo_query");
    let (text, subject) = one_query_files(&dir);
    let reference = regular_file_document(&dir, &text, &subject);
    let stdout = run_fifo(&dir, &text, &subject, "5", None);
    assert_eq!(stdout.status.code(), Some(0));
    assert_eq!(stdout.stdout, reference, "stdout");
    assert!(stdout.stderr.is_empty(), "stderr");
    let out = dir.join("out.xml");
    let output = run_fifo(&dir, &text, &subject, "5", Some(&out));
    assert_eq!(output.status.code(), Some(0));
    assert!(output.stdout.is_empty() && output.stderr.is_empty(), "-out");
    assert_eq!(fs::read(&out).expect("the -out file"), reference, "-out");
    // The other formats read the pipe once, as NCBI does.
    let tabular = run_fifo(&dir, &text, &subject, "6", None);
    assert_eq!(tabular.status.code(), Some(0));
    let rows = String::from_utf8(tabular.stdout.clone()).unwrap();
    assert!(rows.starts_with("q1\ts1\t"), "{rows}");
    fs::remove_dir_all(dir).ok();
}

#[cfg(unix)]
#[test]
fn dev_stdin_from_a_pipe_gives_the_regular_files_document_for_outfmt_5() {
    let dir = temp_dir("dev_stdin_query");
    let (text, subject) = one_query_files(&dir);
    let reference = regular_file_document(&dir, &text, &subject);
    let document = run_dev_stdin(&text, &subject, "5", &[]);
    assert_eq!(document.status.code(), Some(0));
    assert_eq!(document.stdout, reference, "/dev/stdin");
    assert!(document.stderr.is_empty(), "stderr");
    let tabular = run_dev_stdin(&text, &subject, "6", &[]);
    assert_eq!(tabular.status.code(), Some(0));
    let rows = String::from_utf8(tabular.stdout.clone()).unwrap();
    assert!(rows.starts_with("q1\ts1\t"), "{rows}");
    fs::remove_dir_all(dir).ok();
}

// Where the copy cannot be made (here the temporary directory does not exist; the WASI command
// makes it in the current directory), the run stops before the search with LOSAT's message, as
// RPSTBLASTN's does.
#[cfg(unix)]
#[test]
fn a_pipe_query_that_cannot_be_copied_is_refused_for_outfmt_5() {
    let dir = temp_dir("dev_stdin_no_tmp");
    let (text, subject) = one_query_files(&dir);
    let missing = dir.join("missing");
    let refused = run_dev_stdin(
        &text,
        &subject,
        "5",
        &[("TMPDIR", missing.to_str().unwrap())],
    );
    assert_eq!(refused.status.code(), Some(1));
    assert!(refused.stdout.is_empty(), "stdout");
    let stderr = String::from_utf8_lossy(&refused.stderr);
    assert!(
        stderr.contains("unsupported BLASTX query input for -outfmt 5: use a regular file"),
        "{stderr}"
    );
    fs::remove_dir_all(dir).ok();
}

#[test]
fn a_held_document_is_written_when_the_run_ends_with_a_reader_error() {
    // OF4b review finding 11: the hold (DECISIONS 21) ends a run that fails for any reason but
    // a refusal as the run without a hold does: the Iterations of the batches before the failed
    // one are written, the document has no trailer, rc 1 and the same message. The hold is on
    // when some `-subject` title could still be refused (s2, which no query hits).
    let dir = temp_dir("held_reader_error");
    let query = dir.join("q.fa");
    many_queries(&query, None);
    let mut text = fs::read(&query).unwrap();
    // 30 queries of about 1,400 letters: eight to a batch. The bad record is the 31st.
    text.extend_from_slice(b">q31 bad\nACGT%%%%\n");
    fs::write(&query, &text).unwrap();
    let subject = dir.join("s.fa");
    let mut results: Vec<(String, Vec<u8>, Vec<u8>)> = Vec::new();
    for (label, s2_title) in [("held", PUNCTUATION), ("not held", b"s2 plain".as_slice())] {
        fasta(
            &subject,
            &[
                (b"s1 subject", PROTEIN.as_bytes()),
                (s2_title, OTHER_PROTEIN_LONG.as_bytes()),
            ],
        );
        for threads in ["1", "4", "8", "16"] {
            for to_file in [false, true] {
                let out = dir.join(format!("out_{label}_{threads}.xml"));
                let mut args = vec![
                    "blastx",
                    "-query",
                    query.to_str().unwrap(),
                    "-subject",
                    subject.to_str().unwrap(),
                    "-outfmt",
                    "5",
                    "-num_threads",
                    threads,
                    "-evalue",
                    "1e-10",
                ];
                if to_file {
                    args.extend_from_slice(&["-out", out.to_str().unwrap()]);
                }
                let output = run_str(&args);
                let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
                assert_eq!(output.status.code(), Some(1), "{label} {threads}: {stderr}");
                // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
                assert!(
                    stderr.contains(&*losat::wording::losat_text("CFastaReader: ")),
                    "{label} {threads}: {stderr}"
                );
                let written = if to_file {
                    assert!(output.stdout.is_empty(), "{label} {threads}");
                    fs::read(&out).unwrap()
                } else {
                    output.stdout.clone()
                };
                results.push((
                    format!(
                        "{label}, {threads} threads, {}",
                        if to_file { "-out" } else { "stdout" }
                    ),
                    written,
                    output.stderr.clone(),
                ));
            }
        }
    }
    let (held, plain) = results.split_at(results.len() / 2);
    for ((label, written, stderr), (_, expected, expected_stderr)) in held.iter().zip(plain) {
        let text = String::from_utf8_lossy(written);
        assert!(text.matches("<Iteration>").count() >= 1, "{label}: {text}");
        assert!(!text.contains("</BlastOutput>"), "{label}: no trailer");
        assert_eq!(
            written, expected,
            "{label}: what the run without a hold writes"
        );
        assert_eq!(stderr, expected_stderr, "{label}");
    }
    fs::remove_dir_all(dir).ok();
}
