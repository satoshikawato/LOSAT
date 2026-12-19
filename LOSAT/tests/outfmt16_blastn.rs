//! BLAST XML2 and JSON (outfmt 16 and 15) of BLASTN: what the frozen-fixture rows cannot show.
//! The `-subject` report that NCBI holds back one query (a failed batch loses it), the documents
//! of a run with no query, and the title of punctuation alone that LOSAT refuses before the first byte
//! (NCBI crashes on it; the titles, taxonomy names and `-db` names with a byte >= 0x80 or a control byte
//! are written as NCBI writes them: the rows `db.xb.blastn.*` and `db.sa.x16_ntaxid.nonascii.*` of
//! `db_search_manifest/blastn.tsv` and `tests/xml_dbname.rs`), the prologs of the runs
//! that stop early, the taxonomy database that only outfmt 15 and 16 read, and the sink of a file. The bytes of NCBI BLAST+ 2.17.0 are in `tests/fixtures/outfmt16`
//! (`badbatch_blastn_{sub,db}_{15,16}.out`: `BATCH_SIZE=100 blastn -query qnucl_bad.fna -subject
//! snucl.fna | -db db/snucl -num_threads 1 -outfmt N`; `unsearched_blastn_*`: the same with
//! `qnucl_unsearched.fna`; `emptypipe_blastn_*` and `emptyfile_blastn_*`, run in that directory).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2363-2404, :2206-2219
//! (the `-subject` result is written when the next query's arrives, or by `PrintEpilog`, which a
//! failed batch does not reach).

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

mod temp_support;
use temp_support::{
    expected_losat_bytes, expected_losat_text, home_and_worker_log, Finished, RunFiles,
};

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/outfmt16")
}

fn temp_dir(stem: &str) -> PathBuf {
    let nanos = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .expect("system time before Unix epoch")
        .as_nanos();
    let dir = std::env::temp_dir().join(format!(
        "losat_outfmt16_blastn_{stem}_{}_{}",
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
        if name.to_string_lossy().starts_with("LOSAT_") {
            command.env_remove(name);
        }
    }
    // NCBI's variables change a report (and the search path): none leaks in, and `~/.ncbirc`
    // (which can name a taxonomy database or BLASTDB) is not read: HOME is an empty directory.
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("NCBI") {
            command.env_remove(name);
        }
    }
    for name in ["BATCH_SIZE", "CHUNK_SIZE", "BLASTDB"] {
        command.env_remove(name);
    }
    let files = home_and_worker_log(&mut command, "losat_outfmt16");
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

fn run_with_stdin(args: &[&str], stdin: &[u8]) -> Finished<Output> {
    use std::io::Write;
    let (mut command, files) = command(&[]);
    let mut child = command
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("run LOSAT");
    child.stdin.take().unwrap().write_all(stdin).unwrap();
    Finished::new(child.wait_with_output().expect("wait for LOSAT"), files)
}

const SUBJECT: &str = "snucl.fna";
const DB: &str = "db/snucl";

/// The command of a frozen case: `blastn -query QUERY (-subject snucl.fna | -db db/snucl)`, run in
/// `tests/fixtures/outfmt16` (the db name is part of the bytes).
fn args<'a>(query: &'a str, mode: &str, threads: &'a str, format: &'a str) -> Vec<&'a str> {
    let mut args = vec!["blastn", "-query", query];
    args.extend(if mode == "sub" {
        ["-subject", SUBJECT]
    } else {
        ["-db", DB]
    });
    args.extend(["-num_threads", threads, "-outfmt", format]);
    args
}

fn frozen(name: &str) -> String {
    expected_losat_text(String::from_utf8(fs::read(fixtures().join(name)).unwrap()).unwrap())
}

/// Design §5.2 row 22 for BLASTN (`badbatch_blastn_*`): with `BATCH_SIZE=100` every query is a
/// batch and the third one fails to read. `-db` has written the reports of the two queries
/// before it; `-subject` the first one's only (the second is held back and lost), and neither
/// has an epilog. The document of a failed run is the same in a `-out` file.
#[test]
fn a_failed_batch_keeps_the_db_report_and_loses_the_held_subject_report() {
    let dir = fixtures();
    for format in ["15", "16"] {
        for mode in ["sub", "db"] {
            let expected = frozen(&format!("badbatch_blastn_{mode}_{format}.out"));
            for threads in ["1", "4", "8", "16"] {
                let output = run_in(
                    &dir,
                    &args("qnucl_bad.fna", mode, threads, format),
                    &[("BATCH_SIZE", "100")],
                );
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(1), "{mode} {format}: {stderr}");
                // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
                assert!(
                    stderr.starts_with(&*losat::wording::losat_text(
                        "LOSAT query error: CFastaReader: Near line 13"
                    )),
                    "{mode} {format}: {stderr}"
                );
                assert_eq!(
                    String::from_utf8_lossy(&output.stdout),
                    expected,
                    "{mode} {format} threads {threads}"
                );
            }
            // a file sink: the same document (its start is written with the first report, or
            // by the error path when no report was written)
            let scratch = temp_dir("failed_out");
            let out = scratch.join("report.out");
            let mut args = args("qnucl_bad.fna", mode, "1", format);
            args.extend(["-out", out.to_str().unwrap()]);
            let output = run_in(&dir, &args, &[("BATCH_SIZE", "100")]);
            assert_eq!(output.status.code(), Some(1), "{mode} {format} -out");
            assert!(output.stdout.is_empty());
            assert_eq!(
                String::from_utf8_lossy(&fs::read(&out).unwrap()),
                expected,
                "{mode} {format} -out"
            );
            fs::remove_dir_all(scratch).ok();
        }
    }
}

/// A first batch that fails to read (the whole file is one batch, `firstbad_blastn_*`): NCBI has
/// written the prolog (`PrintProlog` comes before the first batch is read) and nothing else, in
/// both modes and with or without `-out`.
#[test]
fn a_first_batch_that_fails_to_read_leaves_the_prolog_alone() {
    let dir = fixtures();
    for format in ["15", "16"] {
        for mode in ["sub", "db"] {
            let expected = frozen(&format!("firstbad_blastn_{mode}_{format}.out"));
            for threads in ["1", "4", "8", "16"] {
                let output = run_in(&dir, &args("qnucl_bad.fna", mode, threads, format), &[]);
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(1), "{mode} {format}: {stderr}");
                // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
                assert!(
                    stderr.starts_with(&*losat::wording::losat_text(
                        "LOSAT query error: CFastaReader: Near line 13"
                    )),
                    "{mode} {format}: {stderr}"
                );
                assert_eq!(
                    String::from_utf8_lossy(&output.stdout),
                    expected,
                    "{mode} {format} threads {threads}"
                );
            }
            let scratch = temp_dir("firstbad_out");
            let out = scratch.join("report.out");
            let mut args = args("qnucl_bad.fna", mode, "1", format);
            args.extend(["-out", out.to_str().unwrap()]);
            let output = run_in(&dir, &args, &[]);
            assert_eq!(output.status.code(), Some(1), "{mode} {format} -out");
            assert_eq!(
                String::from_utf8_lossy(&fs::read(&out).unwrap()),
                expected,
                "{mode} {format} -out"
            );
            fs::remove_dir_all(scratch).ok();
        }
    }
}

/// A query of N only is a batch NCBI does not search when `BATCH_SIZE` puts it alone: its `Search`
/// has no `hits` member and ` \nNo hits found` after the message (`unsearched_blastn_*`:
/// `BATCH_SIZE=100`, queries `qn1`, `inv1`, `qn2`, `inv2`), while a query of N in a batch with a
/// valid one has the message alone (the frozen row `sa.x16.blastn.invalid`).
#[test]
fn a_query_of_an_unsearched_batch_has_no_hits_member_and_the_no_hits_suffix() {
    let dir = fixtures();
    for format in ["15", "16"] {
        for mode in ["sub", "db"] {
            let expected = frozen(&format!("unsearched_blastn_{mode}_{format}.out"));
            for threads in ["1", "4", "8", "16"] {
                let output = run_in(
                    &dir,
                    &args("qnucl_unsearched.fna", mode, threads, format),
                    &[("BATCH_SIZE", "100")],
                );
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(0), "{mode} {format}: {stderr}");
                assert_eq!(
                    String::from_utf8_lossy(&output.stdout),
                    expected,
                    "{mode} {format} threads {threads}"
                );
            }
        }
    }
}

/// A query of an unsearched batch lists no `query-masking` (`unsearchedmask_blastn_*`:
/// `BATCH_SIZE=10 blastn -lcase_masking`, queries `qn1` with a lower-case run, `inv_lc` of N with a
/// lower-case run, `qn2`): the run of `qn1` is the only region in the document.
#[test]
fn a_query_of_an_unsearched_batch_lists_no_masks() {
    let dir = fixtures();
    for format in ["15", "16"] {
        for mode in ["sub", "db"] {
            let expected = frozen(&format!("unsearchedmask_blastn_{mode}_{format}.out"));
            for threads in ["1", "4", "8", "16"] {
                let mut args = args("qnucl_unsearched_lc.fna", mode, threads, format);
                args.push("-lcase_masking");
                let output = run_in(&dir, &args, &[("BATCH_SIZE", "10")]);
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(0), "{mode} {format}: {stderr}");
                assert_eq!(
                    String::from_utf8_lossy(&output.stdout),
                    expected,
                    "{mode} {format} threads {threads}"
                );
            }
        }
    }
    assert_eq!(
        frozen("unsearchedmask_blastn_sub_16.out")
            .matches("<query-masking>")
            .count(),
        1
    );
}

/// A run with no query formatted writes the prolog and the epilog (`PrintProlog`, `PrintEpilog`;
/// `emptypipe_blastn_*`); an empty query file is `Query is Empty!` and no bytes
/// (`emptyfile_blastn_*`).
#[test]
fn an_empty_query_pipe_writes_the_prolog_and_the_epilog() {
    let dir = fixtures();
    for format in ["15", "16"] {
        for mode in ["sub", "db"] {
            let expected = frozen(&format!("emptypipe_blastn_{mode}_{format}.out"));
            for threads in ["1", "4", "8", "16"] {
                let (subject, db) = (
                    dir.join(SUBJECT).to_str().unwrap().to_string(),
                    dir.join(DB).to_str().unwrap().to_string(),
                );
                let mut args = vec!["blastn", "-query", "-"];
                args.extend(if mode == "sub" {
                    ["-subject", subject.as_str()]
                } else {
                    ["-db", db.as_str()]
                });
                args.extend(["-num_threads", threads, "-outfmt", format]);
                let output = run_with_stdin(&args, b"");
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert_eq!(output.status.code(), Some(0), "{mode} {format}: {stderr}");
                assert_eq!(
                    String::from_utf8_lossy(&output.stdout),
                    expected,
                    "{mode} {format}"
                );
            }
            // an empty query file
            let scratch = temp_dir("emptyfile");
            let empty = scratch.join("empty.fna");
            fs::write(&empty, b"").unwrap();
            let output = run_in(&dir, &args(empty.to_str().unwrap(), mode, "1", format), &[]);
            assert_eq!(output.status.code(), Some(0));
            assert!(output.stdout.is_empty(), "Query is Empty!: no bytes");
            assert_eq!(
                String::from_utf8_lossy(&output.stderr),
                frozen(&format!("emptyfile_blastn_{mode}_{format}.err"))
            );
            fs::remove_dir_all(scratch).ok();
        }
    }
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

const DNA: &[u8] = b"AACAGCACATACCGCGAATTGTTAGTCCTAATGTGGATGGAACACTCCGTGCTAAAAGCAAATTTTGCCGTGCTTCGTAAAGTGATGGACGACCCGAAAATACGGGATGGGCCCATGGCTGTAATGAAGGGCTGGGAGAACTATTGCTGGCC";
const OTHER_DNA: &[u8] = b"TCATGCTATCTATGGCACAAATGGACATTATTTTTGGAAGGTCGTTAGTGTCCGAGGGTCTCATAGATCCAGTTTAACGCCTTGGATTGATCATGCTATCTATGGCACAAATGGACATTATTTT";

/// The title of punctuation that NCBI's `x_CleanAndCompress` reads past the end of.
const PUNCTUATION: &[u8] = b", ,";

fn refused(output: &Output, what: &str) {
    refused_after(output, what, b"");
}

/// The refusal of `what`, after `written`: the bytes that NCBI flushed before it made the report.
fn refused_after(output: &Output, what: &str, written: &[u8]) {
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(1), "{what}: {stderr}");
    assert!(
        output.stdout == written,
        "{what}: wrote {} bytes, not the {} before the report",
        output.stdout.len(),
        written.len()
    );
    assert!(
        stderr.contains(&format!(
            "{what} with punctuation that NCBI BLAST+ 2.17.0 crashes on when it makes the definition line is not supported by LOSAT's BLASTN"
        )),
        "{stderr}"
    );
}

/// The title that NCBI BLAST+ 2.17.0 cannot make (punctuation alone: `x_CleanAndCompress` reads past
/// the end of it and NCBI crashes) is refused for 15 and 16 where NCBI makes the report that shows
/// it, after the reports before it, which NCBI wrote and flushed when it made them (remaining-gaps
/// DECISIONS D-SO-6, Owner-delegated 2026-11-27), as a query's title (first or second) or the
/// title of a subject that has a hit. A `-subject` report is made when the next query's result
/// arrives, or in the epilog: a refused first report writes nothing, not even the document's
/// start, which NCBI's stream holds until its first flush. (Outfmt 5 refuses before the first
/// byte, `tests/outfmt5_refusals.rs`; the titles NCBI does write are the rows `db.xb.*`, and the
/// `-db` name `tests/xml_dbname.rs`.)
#[test]
fn a_title_of_punctuation_is_refused_in_15_and_16() {
    let dir = temp_dir("q2");
    let (query, subject) = (dir.join("q.fna"), dir.join("s.fna"));
    let search = |format: &str| {
        run_in(
            &dir,
            &[
                "blastn",
                "-query",
                query.to_str().unwrap(),
                "-subject",
                subject.to_str().unwrap(),
                "-outfmt",
                format,
            ],
            &[],
        )
    };
    for format in ["15", "16"] {
        let tail: &[u8] = if format == "15" {
            b"]\n}\n"
        } else {
            b"</BlastXML2>\n"
        };
        // q1's document without its end: what NCBI has written when it makes q2's report.
        fasta(&query, &[(b"q1 ok", DNA)]);
        fasta(&subject, &[(b"s1 subject", DNA)]);
        let alone = search(format);
        assert!(alone.status.success() && alone.stdout.ends_with(tail));
        let before_q2 = &alone.stdout[..alone.stdout.len() - tail.len()];
        for title in [PUNCTUATION] {
            for position in 0..2 {
                let mut records: Vec<(&[u8], &[u8])> = vec![(b"q1 ok", DNA), (b"q2 ok", DNA)];
                records[position] = (title, DNA);
                fasta(&query, &records);
                let written = if position == 0 { &b""[..] } else { before_q2 };
                refused_after(&search(format), "a query title", written);
            }
        }
        // a subject title with a hit
        fasta(&query, &[(b"q1 ok", DNA)]);
        fasta(&subject, &[(b"s1 ok", OTHER_DNA), (PUNCTUATION, DNA)]);
        let output = run_in(
            &dir,
            &[
                "blastn",
                "-query",
                query.to_str().unwrap(),
                "-subject",
                subject.to_str().unwrap(),
                "-outfmt",
                format,
            ],
            &[],
        );
        refused(&output, "a subject title");
    }
    fs::remove_dir_all(dir).ok();
}

/// A `-out` file holds the bytes of standard output for 15 and 16, in a search that succeeds
/// (the prolog comes with the first report, `Xml2Document`) at every thread count; the frozen
/// row `sa.x16.blastn.minus` is the same search on standard output.
#[test]
fn a_file_sink_holds_the_document_of_standard_output() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let query = tests.join("fasta/outfmt0/x16n_q.fna");
    let subject = tests.join("fasta/outfmt0/x16n_s.fna");
    for format in ["15", "16"] {
        let expected = expected_losat_bytes(
            fs::read(
                tests
                    .join("fixtures/outfmt0")
                    .join(format!("sa.x16.blastn.minus.{format}.out")),
            )
            .unwrap(),
        );
        for threads in ["1", "4", "8", "16"] {
            let scratch = temp_dir("file_sink");
            let out = scratch.join("report.out");
            let output = run_in(
                &scratch,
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
                    out.to_str().unwrap(),
                ],
                &[],
            );
            assert_eq!(output.status.code(), Some(0), "{format}");
            assert!(output.stdout.is_empty(), "{format}");
            assert_eq!(
                String::from_utf8_lossy(&fs::read(&out).unwrap()),
                String::from_utf8_lossy(&expected),
                "{format} threads {threads}"
            );
            fs::remove_dir_all(scratch).ok();
        }
    }
}

/// What NCBI BLAST+ 2.17.0 wrote for `blastn -query QUERY (-subject snucl.fna | -db db/snucl)
/// EXTRA -outfmt N -num_threads 1` in `tests/fixtures/outfmt16` (`<stem>_{sub,db}_{15,16}.out`, and
/// `.err` when stderr was not empty), with `env` and the exit status `rc`: LOSAT at one, four,
/// eight and sixteen threads writes the same stdout, stderr and exit status.
fn equals_frozen(stem: &str, query: &str, extra: &[&str], env: &[(&str, &str)], rc: i32) {
    let dir = fixtures();
    for format in ["15", "16"] {
        for mode in ["sub", "db"] {
            let name = format!("{stem}_{mode}_{format}");
            let out = expected_losat_bytes(fs::read(dir.join(format!("{name}.out"))).unwrap());
            // NCBI's bytes in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
            let err = losat::wording::losat_output_bytes(
                &fs::read(dir.join(format!("{name}.err"))).unwrap_or_default(),
            )
            .into_owned();
            for threads in ["1", "4", "8", "16"] {
                let mut args = args(query, mode, threads, format);
                args.extend(extra);
                let output = run_in(&dir, &args, env);
                let case = format!("{name} threads {threads}");
                assert_eq!(output.status.code(), Some(rc), "{case}");
                assert_eq!(
                    String::from_utf8_lossy(&output.stdout),
                    String::from_utf8_lossy(&out),
                    "{case}: stdout"
                );
                assert_eq!(
                    String::from_utf8_lossy(&output.stderr),
                    String::from_utf8_lossy(&err),
                    "{case}: stderr"
                );
            }
        }
    }
}

/// A `CHUNK_SIZE` that leaves no query in the first batch (`CHUNK_SIZE=1000`,
/// `chunk_blastn_*`): NCBI has written the prolog and stops with `Empty CBlastQueryVector`
/// (exit status 3).
#[test]
fn a_zero_batch_size_leaves_the_prolog_alone() {
    equals_frozen(
        "chunk_blastn",
        "qnucl_unsearched.fna",
        &[],
        &[("CHUNK_SIZE", "1000")],
        3,
    );
}

/// Gap costs that no scoring system supports (`-task blastn -reward 1 -penalty -1 -gapopen 3
/// -gapextend 3`, `karlin_blastn_*`) fail the first batch's statistics after the prolog: exit
/// status 3 and NCBI's list of the supported costs.
#[test]
fn a_karlin_error_in_the_first_batch_leaves_the_prolog_alone() {
    equals_frozen(
        "karlin_blastn",
        "qnucl_valid.fna",
        &[
            "-task",
            "blastn",
            "-reward",
            "1",
            "-penalty",
            "-1",
            "-gapopen",
            "3",
            "-gapextend",
            "3",
        ],
        &[],
        3,
    );
}

/// The taxonomy database is read by the formats that prefetch the reported subjects (0, 5, 6, 7 and
/// 17, since DBID item T: the volume's lookup of each fetched subject's taxid) and by 15 and 16,
/// and by no other: a `taxdb.bti` of the search path whose record of the database's taxid (9606)
/// NCBI reads from unmapped memory (`btd_empty`, NCBI BLAST+ crashes) changes no byte of outfmt 8
/// and adds no line to standard error, while the other formats refuse it (rc 1, DBID DECISIONS 13
/// (3)) at 1, 4, 8 and 16 threads. BLASTN has written the outfmt 0 prolog by then, so outfmt 0
/// keeps those first lines (the start of the bytes without the taxonomy database, no `Query=`);
/// outfmt 5, 6, 7 and 17 write nothing.
/// Outfmt 15 and 16 keep their prologs (the first 20 or 275 bytes without the taxonomy database, up
/// to the first report), which NCBI's `PrintProlog` writes before its first batch: the refusal
/// comes at the batch whose loads make the lookup, after the prologs (line DBID item rf-1,
/// PD-LOSAT-NCBI-DEFECTS 1.131). NCBI BLAST+ 2.17.0 on these arguments dies at that load (SIGSEGV)
/// with the prolog still in its buffer; with `BLASTDB=tests/seqdb/taxdb/good` its output begins
/// with the same 20 (outfmt 15) or 275 (outfmt 16) bytes.
#[test]
fn the_taxdb_is_read_by_the_prefetching_formats_only() {
    let engine = Path::new(env!("CARGO_MANIFEST_DIR"));
    let (db, query) = (
        "tests/db_search/x16_ntaxid",
        "tests/db_search/x16_ntaxid_q.fna",
    );
    let damaged = "tests/seqdb/taxdb/btd_empty";
    let refusal = "unsupported database: the taxonomy record of taxid 9606";
    for format in ["8", "0", "5", "6", "7", "17"] {
        for threads in ["1", "4", "8", "16"] {
            let args = [
                "blastn",
                "-db",
                db,
                "-query",
                query,
                "-outfmt",
                format,
                "-num_threads",
                threads,
            ];
            let without = run_in(engine, &args, &[]);
            let with = run_in(engine, &args, &[("BLASTDB", damaged)]);
            let case = format!("outfmt {format} threads {threads}");
            assert_eq!(without.status.code(), Some(0), "{case}");
            assert!(!without.stdout.is_empty(), "{case}");
            if ["8"].contains(&format) {
                assert_eq!(with.status.code(), Some(0), "{case}");
                assert!(with.stderr.is_empty(), "{case}: {:?}", with.stderr);
                assert!(with.stdout == without.stdout, "{case}: stdout");
                continue;
            }
            assert_eq!(with.status.code(), Some(1), "{case}");
            let stderr = String::from_utf8_lossy(&with.stderr);
            assert!(stderr.contains(refusal), "{case}: {stderr}");
            if format == "0" {
                assert!(!with.stdout.is_empty(), "{case}");
                assert!(with.stdout.len() < without.stdout.len(), "{case}");
                assert!(
                    without.stdout.starts_with(&with.stdout),
                    "{case}: the prolog"
                );
                assert!(
                    !with.stdout.windows(6).any(|window| window == b"Query="),
                    "{case}"
                );
            } else {
                assert!(with.stdout.is_empty(), "{case}");
            }
        }
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:361-368
    for format in ["15", "16"] {
        let args = &["blastn", "-db", db, "-query", query, "-outfmt", format];
        let without = run_in(engine, args, &[]);
        let output = run_in(engine, args, &[("BLASTDB", damaged)]);
        assert_eq!(without.status.code(), Some(0), "outfmt {format}");
        assert_eq!(output.status.code(), Some(1), "outfmt {format}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(refusal),
            "outfmt {format}"
        );
        let prolog = if format == "15" { 20 } else { 275 };
        assert_eq!(
            output.stdout,
            without.stdout[..prolog],
            "outfmt {format}: the prolog"
        );
    }
}
