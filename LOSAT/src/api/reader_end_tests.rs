//! A query input whose reader fails on a later record, or that holds blank and comment lines only
//! (line WQA's D10, 2026-11-19): the library's search of the records read before the error
//! ([`read_input_records`]) writes the reports of the query batches before the batch that reads
//! the record, then fails with the reader's error, as the command line run of the same files
//! does; [`read_inputs`] fails before any report. The command line half runs in this process,
//! through each program's own `run`, and writes its report to `-out`.

use crate::utils::random_tests::Random;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::*;
use crate::api::{run, run_batches, run_batches_written, run_collect_written, validate, Program};
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::cli::{try_parse_from, Cli, Commands};

/// The command line's message of the bad line of `with_bad_record` (its line number follows), in
/// LOSAT's words (`crate::wording::QUERY_ERROR`, line NW2; NCBI's `CFastaReader: ` in LOSAT's
/// words, `crate::wording::losat_text`).
fn bad_line() -> String {
    crate::wording::losat_text(&format!(
        "{} CFastaReader: Near line ",
        crate::wording::QUERY_ERROR
    ))
    .into_owned()
}

/// A path of its own under the test directory (the counter tells apart two of one test).
fn temp_path(name: &str) -> PathBuf {
    static CALLS: AtomicUsize = AtomicUsize::new(0);
    crate::utils::test_dir::temp_dir().join(format!(
        "losat_reader_end_{}_{}_{name}",
        crate::utils::test_dir::process_id(),
        CALLS.fetch_add(1, Ordering::Relaxed)
    ))
}

/// Letters of `alphabet`, the same for the same `seed`.
fn letters(alphabet: &[u8], length: usize, seed: u64) -> Vec<u8> {
    Random::lcg(seed).picks(alphabet, length)
}

/// A nucleotide sequence whose first frame reads `protein` (one codon per residue).
fn coding(protein: &[u8]) -> Vec<u8> {
    protein
        .iter()
        .flat_map(|residue| match residue {
            b'A' => *b"GCT",
            b'C' => *b"TGT",
            b'D' => *b"GAT",
            b'E' => *b"GAA",
            b'F' => *b"TTT",
            b'G' => *b"GGT",
            b'H' => *b"CAT",
            b'I' => *b"ATT",
            b'K' => *b"AAA",
            b'L' => *b"CTG",
            b'M' => *b"ATG",
            b'N' => *b"AAT",
            b'P' => *b"CCG",
            b'Q' => *b"CAG",
            b'R' => *b"CGT",
            b'S' => *b"AGC",
            b'T' => *b"ACC",
            b'V' => *b"GTG",
            b'W' => *b"TGG",
            _ => *b"TAT",
        })
        .collect()
}

/// FASTA of `count` records `q1`, `q2`, ... of `sequence`, 60 letters a line.
fn fasta(count: usize, sequence: &[u8]) -> Vec<u8> {
    let mut text = Vec::new();
    for index in 1..=count {
        text.extend_from_slice(format!(">q{index}\n").as_bytes());
        for line in sequence.chunks(60) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    text
}

/// `text` and then a record whose first line of letters NCBI's reader refuses (`CheckDataLine`).
fn with_bad_record(mut text: Vec<u8>) -> Vec<u8> {
    text.extend_from_slice(b">bad\nACGTAC%%%%\n");
    text
}

/// One program's inputs: the query and subject sequences, and the number of query records that
/// fill more than NCBI's first query batch of that program (blastp 10000 letters, tblastn 20000,
/// blastx and tblastx 10002; blastn's first batch, `CBatchSizeMixer`'s, is smaller than 40 records
/// of 5000 letters).
struct Case {
    program: Program,
    query: Vec<u8>,
    subject: Vec<u8>,
    records: usize,
}

fn cases() -> Vec<Case> {
    let protein = |length| letters(b"ACDEFGHIKLMNPQRSTVWY", length, 7);
    vec![
        Case {
            program: Program::Blastn,
            query: letters(b"ACGT", 5000, 3),
            subject: letters(b"ACGT", 5000, 3),
            records: 40,
        },
        Case {
            program: Program::Blastp,
            query: protein(1100),
            subject: protein(1100),
            records: 12,
        },
        Case {
            program: Program::Tblastn,
            query: protein(2100),
            subject: coding(&protein(2100)),
            records: 12,
        },
        Case {
            program: Program::Blastx,
            query: coding(&protein(1100)),
            subject: protein(1100),
            records: 5,
        },
        Case {
            program: Program::Tblastx,
            query: coding(&protein(1100)),
            subject: coding(&protein(1100)),
            records: 5,
        },
    ]
}

/// The command line's run of `query` against `subject` in outfmt 6, in this process: its report
/// (`-out`) and its error.
fn command_line(program: Program, query: &[u8], subject: &[u8]) -> (Vec<u8>, Option<String>) {
    command_line_with(program, query, subject, &[], "6")
}

/// `command_line` with the options `options` and the format `outfmt`.
fn command_line_with(
    program: Program,
    query: &[u8],
    subject: &[u8],
    options: &[&str],
    outfmt: &str,
) -> (Vec<u8>, Option<String>) {
    let (query_path, subject_path, out) = (temp_path("q.fa"), temp_path("s.fa"), temp_path("out"));
    std::fs::write(&query_path, query).expect("write the query");
    std::fs::write(&subject_path, subject).expect("write the subject");
    let mut argv = vec![
        "losat",
        program.name(),
        "-query",
        query_path.to_str().unwrap(),
        "-subject",
        subject_path.to_str().unwrap(),
        "-outfmt",
        outfmt,
        "-out",
        out.to_str().unwrap(),
    ];
    argv.extend_from_slice(options);
    let cli: Cli = try_parse_from(argv).expect("the argv parses");
    let settings = ApplicationSettings::default();
    let result = match cli.command {
        Commands::Blastn(args) => crate::algorithm::blastn::run(args, settings),
        Commands::Blastp(args) => crate::algorithm::blastp::run(args, settings),
        Commands::Tblastn(args) => crate::algorithm::tblastn::TblastnArgs::run(args, settings),
        Commands::Blastx(args) => crate::algorithm::blastx::BlastxArgs::run(args, settings),
        Commands::Tblastx(args) => crate::algorithm::tblastx::run(args, settings),
        Commands::Psiblast(args) => crate::algorithm::psiblast::run(args, settings),
        _ => unreachable!("a search program"),
    };
    let report = std::fs::read(&out).unwrap_or_default();
    for path in [query_path, subject_path, out] {
        let _ = std::fs::remove_file(path);
    }
    let error = result
        .err()
        .map(|error| format!("{error:#}").trim_end().to_string());
    (report, error)
}

/// The library's search of the records of `query` and `subject` that `read_input_records` reads,
/// in outfmt 6: its report and its error.
fn library(program: Program, query: &[u8], subject: &[u8]) -> (Vec<u8>, Option<String>) {
    library_with(program, query, subject, &[], "6")
}

/// `library` with the options `options` and the format `outfmt`.
fn library_with(
    program: Program,
    query: &[u8],
    subject: &[u8],
    options: &[&str],
    outfmt: &str,
) -> (Vec<u8>, Option<String>) {
    let search = validate(program, options).expect("the options");
    let records = read_input_records(&search, query, subject).expect("the subject reads");
    let mut report = Vec::new();
    let mut diagnostics = Vec::new();
    let result = run(
        &search,
        records.inputs(),
        &mut [(outfmt, &mut report)],
        &mut diagnostics,
    );
    let error = result.err().map(|error| {
        String::from_utf8_lossy(error.message())
            .trim_end()
            .to_string()
    });
    (report, error)
}

/// The rows of `run_batches`'s search of `query` and `subject` with `options` (outfmt 6's, one an
/// HSP) before its error, and the error: of the call, or of the batch that ends the batches.
fn batches_with(
    program: Program,
    query: &[u8],
    subject: &[u8],
    options: &[&str],
) -> (usize, Option<String>) {
    let search = validate(program, options).expect("the options");
    let records = read_input_records(&search, query, subject).expect("the subject reads");
    let batches = match run_batches(&search, records.inputs()) {
        Ok(batches) => batches,
        Err(error) => {
            return (
                0,
                Some(
                    String::from_utf8_lossy(error.message())
                        .trim_end()
                        .to_string(),
                ),
            )
        }
    };
    let mut rows = 0;
    for batch in batches {
        match batch {
            Ok(batch) => rows += batch.hsps.len(),
            Err(error) => {
                return (
                    rows,
                    Some(
                        String::from_utf8_lossy(error.message())
                            .trim_end()
                            .to_string(),
                    ),
                )
            }
        }
    }
    (rows, None)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:216-222
// With `-parse_deflines` (the batches' Seq-id scopes, `query_batch::QueryScopes`) and with
// `-query_loc` (a cut of each record, the batch counting the whole record) the run ends alike
// (review L3, 2026-11-20).
#[test]
fn a_reader_error_ends_the_search_in_its_batch_as_on_the_command_line() {
    for options in [&[][..], &["-parse_deflines"], &["-query_loc", "10-200"]] {
        for case in cases() {
            let name = format!("{} {options:?}", case.program.name());
            // A subject with a defline, which `-parse_deflines` reads.
            let subject = fasta_named(&["s1".to_string()], &case.subject);
            let records = fasta(case.records, &case.query);
            let query = with_bad_record(records.clone());
            let (cli_report, cli_error) =
                command_line_with(case.program, &query, &subject, options, "6");
            let cli_error = cli_error.unwrap_or_else(|| panic!("{name}: the command line fails"));
            assert!(cli_error.starts_with(&bad_line()), "{name}: {cli_error}");
            assert!(!cli_report.is_empty(), "{name}: a batch before the error");
            let (report, error) = library_with(case.program, &query, &subject, options, "6");
            assert_eq!(error.as_deref(), Some(cli_error.as_str()), "{name}");
            assert!(
                report == cli_report,
                "{name}: the reports of the batches before"
            );
            // The batch of the record is not searched: the whole input has more rows.
            let (whole, whole_error) = library_with(case.program, &records, &subject, options, "6");
            assert_eq!(whole_error, None, "{name}");
            assert!(
                whole.len() > report.len(),
                "{name}: the last batch was searched"
            );
            assert!(whole.starts_with(&report), "{name}");
            // `run_batches`: the rows of the batches before, then the error.
            let (rows, batches_error) = batches_with(case.program, &query, &subject, options);
            assert_eq!(
                rows,
                cli_report.split(|&byte| byte == b'\n').count() - 1,
                "{name}"
            );
            assert_eq!(batches_error.as_deref(), Some(cli_error.as_str()), "{name}");
            // `read_inputs` fails before any report.
            let search = validate(case.program, options).unwrap();
            let early = read_inputs(&search, &query, &subject).unwrap_err();
            assert_eq!(early, Error::Input(cli_error.into_bytes()), "{name}");
        }
    }
}

/// `sequence` with another first letter (`A` or `C`, of both alphabets): the letters of a repeat
/// that is not the earlier record again.
fn other_letters(sequence: &[u8]) -> Vec<u8> {
    let mut other = sequence.to_vec();
    other[0] = if other[0] == b'A' { b'C' } else { b'A' };
    other
}

/// FASTA of records named `names`, each of `sequence`, 60 letters a line.
fn fasta_named(names: &[String], sequence: &[u8]) -> Vec<u8> {
    let mut text = Vec::new();
    for name in names {
        text.extend_from_slice(format!(">{name}\n").as_bytes());
        for line in sequence.chunks(60) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    text
}

// Under `-parse_deflines` with `-subject` a scope holds the batches that the reader delivers: a
// query repeating the Seq-id of an earlier query (with the same letters or other letters, in the
// same batch or an earlier batch) is searched as NCBI searches it on the command line, in `run`,
// and in `run_batches` (outfmt 6 and 5; line RG-KB item 7d and line DBID item U1d); a batch that
// a reader error ends adds none, so its error is the run's after the reports of the batches before
// (review M3, 2026-11-20).
#[test]
fn a_scope_holds_the_batches_that_the_reader_delivers() {
    let options = ["-parse_deflines"];
    for case in cases() {
        let subject = fasta_named(&["s1".to_string()], &case.subject);
        // One record more than `cases`, so that the last batch holds two.
        let count = case.records + 1;
        let mut names: Vec<String> = (1..=count).map(|index| format!("q{index}")).collect();
        for (variant, other) in [("in its batch", count - 2), ("in the first batch", 0)] {
            names[count - 1] = names[other].clone();
            // Pin both exact repeats and repeats with other letters against NCBI's behavior.
            for (shape, repeat_seq) in [
                ("exact", case.query.clone()),
                ("other", other_letters(&case.query)),
            ] {
                let mut duplicate = fasta_named(&names[..count - 1], &case.query);
                duplicate.extend_from_slice(&fasta_named(&names[count - 1..], &repeat_seq));
                let name = format!("{} {variant} ({shape})", case.program.name());
                for outfmt in ["6", "5"] {
                    // The second id alone: searched as in NCBI on the command line and in `run`.
                    let (cli_report, cli_error) =
                        command_line_with(case.program, &duplicate, &subject, &options, outfmt);
                    assert_eq!(cli_error, None, "{name} {outfmt}: no error");
                    assert!(!cli_report.is_empty(), "{name} {outfmt}: full report");
                    let (report, error) =
                        library_with(case.program, &duplicate, &subject, &options, outfmt);
                    assert_eq!(error, None, "{name} {outfmt}");
                    assert!(report == cli_report, "{name} {outfmt}: the reports");
                    // Then a record that the reader fails on, in the batch of the second id.
                    let failing = with_bad_record(duplicate.clone());
                    let (cli_report, cli_error) =
                        command_line_with(case.program, &failing, &subject, &options, outfmt);
                    let cli_error =
                        cli_error.unwrap_or_else(|| panic!("{name}: the reader's error"));
                    assert!(
                        cli_error.starts_with(&bad_line()),
                        "{name} {outfmt}: {cli_error}"
                    );
                    assert!(!cli_report.is_empty(), "{name} {outfmt}: the first batch");
                    let (report, error) =
                        library_with(case.program, &failing, &subject, &options, outfmt);
                    assert_eq!(
                        error.as_deref(),
                        Some(cli_error.as_str()),
                        "{name} {outfmt}"
                    );
                    assert!(report == cli_report, "{name} {outfmt}: the reports");
                }
                // `run_batches` matches the command line both within a batch and across batches.
                let (dup_report, dup_error) =
                    command_line_with(case.program, &duplicate, &subject, &options, "6");
                assert_eq!(dup_error, None, "{name}: cli");
                let dup_rows = dup_report.split(|&byte| byte == b'\n').count() - 1;
                let (rows, error) = batches_with(case.program, &duplicate, &subject, &options);
                assert_eq!(error, None, "{name}: run_batches");
                assert_eq!(rows, dup_rows, "{name}: run_batches");
                let failing = with_bad_record(duplicate.clone());
                let (fail_report, fail_error) =
                    command_line_with(case.program, &failing, &subject, &options, "6");
                let fail_rows = fail_report.split(|&byte| byte == b'\n').count() - 1;
                let (rows, error) = batches_with(case.program, &failing, &subject, &options);
                assert_eq!(error, fail_error, "{name}: run_batches bad record");
                assert_eq!(rows, fail_rows, "{name}: run_batches bad record");
            }
        }
    }
}

/// The command line's run of `query` against `subject` with `options` in outfmt 6 rows HSPs and
/// then fails with an error that holds `error`; the library's run and `run_batches` give the same
/// rows and error (`name` tells the case). Returns the command line's error.
fn ends_as_the_command_line(
    name: &str,
    program: Program,
    query: &[u8],
    subject: &[u8],
    options: &[&str],
    error: &str,
) -> String {
    let (cli_report, cli_error) = command_line_with(program, query, subject, options, "6");
    let cli_error = cli_error.unwrap_or_else(|| panic!("{name}: the command line fails"));
    assert!(cli_error.contains(error), "{name}: {cli_error}");
    let cli_rows = cli_report.split(|&byte| byte == b'\n').count() - 1;
    assert!(cli_rows > 0, "{name}: the batches before");
    let (report, library_error) = library_with(program, query, subject, options, "6");
    assert_eq!(library_error.as_deref(), Some(cli_error.as_str()), "{name}");
    assert!(report == cli_report, "{name}: the reports");
    let (rows, batches_error) = batches_with(program, query, subject, options);
    assert_eq!(
        (rows, batches_error.as_deref()),
        (cli_rows, Some(cli_error.as_str())),
        "{name}: run_batches"
    );
    cli_error
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:147-165
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast.cpp:126-142
// psiblast makes the PSSMs of a query that repeats an earlier record's ids of that record's whole
// letters (`query_batch::repeat_first_letters`), which in `run_batches` are another batch's: here 1094
// letters, of which the query has the first 364.
#[test]
fn psiblast_makes_a_later_batchs_pssms_of_the_earlier_records_letters() {
    let read = |name: &str| {
        let text = std::fs::read(format!("tests/db_search/delta/{name}")).expect(name);
        let start = text
            .iter()
            .position(|&byte| byte == b'\n')
            .expect("a title");
        text[start..].to_vec()
    };
    let mut query = Vec::new();
    for (title, file) in [
        (">a", "q_tail.faa"),
        (">b", "q_pk.faa"),
        (">a", "q_serpin.faa"),
    ] {
        query.extend_from_slice(title.as_bytes());
        query.extend_from_slice(&read(file));
    }
    let subject = std::fs::read("tests/db_search/delta/subj_serpin.faa").expect("the subjects");
    let made = crate::utils::test_dir::TempDir::unique("psiblast-repeat");
    let options = |name: &str| {
        let path = made.join(name);
        let path = path.to_str().expect("a path of text").to_string();
        let options = ["-parse_deflines", "-num_iterations", "2", "-save_each_pssm"];
        let mut options: Vec<String> = options.map(str::to_string).to_vec();
        options.extend(["-out_ascii_pssm".to_string(), path]);
        options
    };
    let program = Program::Psiblast;
    let cli = options("cli");
    let cli: Vec<&str> = cli.iter().map(String::as_str).collect();
    let (report, error) = command_line_with(program, &query, &subject, &cli, "6");
    assert_eq!(error, None);
    let rows = report
        .split(|&byte| byte == b'\n')
        .filter(|row| row.contains(&b'\t'));
    let batches = options("batches");
    let batches: Vec<&str> = batches.iter().map(String::as_str).collect();
    let (hsps, error) = batches_with(program, &query, &subject, &batches);
    assert_eq!(error, None);
    assert_eq!(hsps, rows.count());
    let files = |name: &str| -> Vec<Vec<u8>> {
        let file = |number: usize| std::fs::read(made.join(format!("{name}.{number}")));
        (1..).map_while(|number| file(number).ok()).collect()
    };
    let (of_cli, of_batches) = (files("cli"), files("batches"));
    assert!(!of_cli.is_empty(), "the PSSMs of the second rounds");
    assert!(of_cli == of_batches, "the PSSMs");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-652 (a batch whose
// queries all have no data stops the run, cited at `query_batch::no_data_batch_error`)
// A batch that NCBI fails is never searched and adds nothing to the scope of the run's queries,
// so a query with the id of an earlier one in that batch is not LOSAT's refusal: the batches
// before are reported and the run ends with NCBI's error, in the library's run and in
// `run_batches` as on the command line (review M-b of line WQA's D10, 2026-11-20).
#[test]
fn a_batch_that_ncbi_fails_adds_nothing_to_the_scope() {
    let protein = |length| letters(b"ACDEFGHIKLMNPQRSTVWY", length, 7);
    let options = ["-parse_deflines"];
    let named = |name: &str, sequence: &[u8]| fasta_named(&[name.to_string()], sequence);
    // A query `q1` longer than the first batch, then a second `q1` without residues, alone in the
    // next batch: `Sequence contains no data` after the first batch's report.
    for (program, query, subject) in [
        (Program::Blastp, protein(10500), protein(2000)),
        (Program::Tblastn, protein(20500), coding(&protein(2000))),
        (
            Program::Tblastx,
            coding(&protein(3500)),
            coding(&protein(700)),
        ),
    ] {
        let mut text = named("q1", &query);
        text.extend_from_slice(b">q1\n");
        ends_as_the_command_line(
            program.name(),
            program,
            &text,
            &named("s1", &subject),
            &options,
            "Sequence contains no data",
        );
    }
    // TBLASTX stops a batch whose queries all have fewer than three letters when one has none,
    // which BLASTP's rule (every query without letters) does not: the last batch, with the second
    // `q1`, fails on its search, after the first batch's report.
    let mut text = named("q1", &coding(&protein(3500)));
    text.extend_from_slice(b">e\n>t\nAC\n>q1\nA\n");
    ends_as_the_command_line(
        "tblastx: a batch of short queries",
        Program::Tblastx,
        &text,
        &named("s1", &coding(&protein(700))),
        &options,
        "Sequence contains no data",
    );
    // psiblast's batches hold one query with letters and the queries without letters before it:
    // `q1`, then `q2` (no residues) with `q3`, which `CPsiBlast` refuses, before the second `q1`.
    let mut text = named("q1", &protein(300));
    text.extend_from_slice(b">q2\n");
    text.extend_from_slice(&named("q3", &protein(300)));
    text.extend_from_slice(&named("q1", &protein(300)));
    ends_as_the_command_line(
        "psiblast",
        Program::Psiblast,
        &text,
        &named("s1", &protein(300)),
        &options,
        "PSI-BLAST only accepts one protein sequence as query",
    );
}

// TBLASTX searches two queries with one id across batches on the command line, in `run`, and in
// `run_batches` (line RG-KB item 7d and line DBID item U1d; NCBI BLAST+ 2.17.0 writes 744 rows
// for `q1`..`q5` and repeated `q1`, both exact and with other letters); NCBI's error of the first
// batch's set-up for an empty subject comes first on the command line and in `run_batches`.
#[test]
fn tblastx_searches_two_queries_of_one_id_across_batches() {
    let protein = |length| letters(b"ACDEFGHIKLMNPQRSTVWY", length, 7);
    let options = ["-parse_deflines"];
    let query = coding(&protein(1100));
    let names: Vec<String> = ["q1", "q2", "q3", "q4", "q5", "q1"]
        .iter()
        .map(|name| name.to_string())
        .collect();
    let subject = fasta_named(&["s1".to_string()], &coding(&protein(1100)));
    let empty = b">s1\n".to_vec();
    for (shape, repeat_seq) in [("exact", query.clone()), ("other", other_letters(&query))] {
        let mut text = fasta_named(&names[..5], &query);
        text.extend_from_slice(&fasta_named(&names[5..], &repeat_seq));
        let (cli_report, cli_error) =
            command_line_with(Program::Tblastx, &text, &subject, &options, "6");
        assert_eq!(cli_error, None, "tblastx ({shape}): no error");
        assert_eq!(
            cli_report.split(|&byte| byte == b'\n').count() - 1,
            744,
            "tblastx ({shape}): all rows"
        );
        let (report, error) = library_with(Program::Tblastx, &text, &subject, &options, "6");
        assert_eq!(error, None, "tblastx ({shape}): library");
        assert!(report == cli_report, "tblastx ({shape}): library report");
        let (rows, error) = batches_with(Program::Tblastx, &text, &subject, &options);
        assert_eq!(error, None, "tblastx ({shape}): run_batches");
        assert_eq!(rows, 744, "tblastx ({shape}): run_batches all rows");
        // A subject without letters: NCBI's error of the first batch's search comes first.
        let (cli_report, cli_error) =
            command_line_with(Program::Tblastx, &text, &empty, &options, "6");
        let cli_error = cli_error.expect("the search's error");
        assert!(cli_error.contains("average subject length"), "{cli_error}");
        assert!(cli_report.is_empty());
        let (rows, error) = batches_with(Program::Tblastx, &text, &empty, &options);
        assert_eq!((rows, error.as_deref()), (0, Some(cli_error.as_str())));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2783-2799 (a query whose letters
// give no Karlin-Altschul parameters, cited at `report::query_warnings::INVALID_QUERY_MESSAGE`)
// An error of NCBI's in the search of a batch comes before LOSAT's refusal of two queries with one
// id in a later batch, on the command line, in the library's run and in `run_batches` (line WQA D10
// round 4, 2026-11-20; NCBI BLAST+ 2.17.0, probes `fix-reader-error/r3-psiblast-probe` and
// `r4-probe`): psiblast's first query of only `X` stops the run there with no report (exit 3), as
// without the second `q1`, and so do subjects too short for `-searchsp` in BLASTP and in BLASTX's
// BLAST XML; before, LOSAT refused the second `q1`. Without such an error the run writes the
// reports of the batches before the refusal.
#[test]
fn an_error_of_ncbi_before_the_refusal_comes_first() {
    let options = ["-parse_deflines"];
    let protein = b"WNQQGYFFYHSSPALDGYTNTQRWQFAGQPMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";
    let named = |name: &str, sequence: &[u8]| fasta_named(&[name.to_string()], sequence);
    let subject = named("s1", protein);
    let mut text = named("q1", &[b'X'; 30]);
    text.extend_from_slice(&named("q2", protein));
    text.extend_from_slice(&named("q1", protein));
    // NCBI's stdout (empty) and stderr of `psiblast -query dup.fa -subject s.fa -parse_deflines
    // -outfmt 6` (exit 3).
    // NCBI's text in LOSAT's words (line NW2).
    let ncbi = crate::wording::losat_text("BLAST engine error: Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options").into_owned();
    let ncbi = ncbi.as_str();
    let (cli_report, cli_error) =
        command_line_with(Program::Psiblast, &text, &subject, &options, "6");
    assert_eq!(cli_error.as_deref(), Some(ncbi));
    assert!(cli_report.is_empty(), "NCBI writes no report");
    let (report, error) = library_with(Program::Psiblast, &text, &subject, &options, "6");
    assert_eq!((report.is_empty(), error.as_deref()), (true, Some(ncbi)));
    let (rows, error) = batches_with(Program::Psiblast, &text, &subject, &options);
    assert_eq!((rows, error.as_deref()), (0, Some(ncbi)));
    // `q1` with letters: CLI, `run`, and `run_batches` search both an exact repeat and a repeat
    // with other letters within the earlier record's length (3 rows, exit 0, as in NCBI BLAST+
    // 2.17.0); a repeat passing the earlier record's end stays refused (NCBI `psiblast` crashes).
    for (shape, repeat_seq) in [
        ("exact", protein.to_vec()),
        ("other", other_letters(protein)),
    ] {
        let mut text = named("q1", protein);
        text.extend_from_slice(&named("q2", protein));
        text.extend_from_slice(&named("q1", &repeat_seq));
        let (cli_report, cli_error) =
            command_line_with(Program::Psiblast, &text, &subject, &options, "6");
        assert_eq!(cli_error, None, "psiblast ({shape}): no error");
        assert_eq!(
            cli_report.split(|&byte| byte == b'\n').count() - 1,
            3,
            "psiblast ({shape}): 3 rows"
        );
        let (report, error) = library_with(Program::Psiblast, &text, &subject, &options, "6");
        assert_eq!(error, None, "psiblast ({shape}): library");
        assert!(report == cli_report, "psiblast ({shape}): library report");
        let (rows, error) = batches_with(Program::Psiblast, &text, &subject, &options);
        assert_eq!(error, None, "psiblast ({shape}): run_batches");
        assert_eq!(rows, 3, "psiblast ({shape}): run_batches rows");
    }
    let mut past_end = named("q1", &protein[..30]);
    past_end.extend_from_slice(&named("q2", protein));
    past_end.extend_from_slice(&named("q1", protein));
    ends_as_the_command_line(
        "psiblast: past-end refusal after the batches before",
        Program::Psiblast,
        &past_end,
        &subject,
        &options,
        "two query records have the Seq-id lcl|q1",
    );
    // NCBI's error of the first batch's search (subjects of 2, 0 and 0 letters with `-searchsp
    // 1000`: `The average subject length is too short`, exit 3, no report; NCBI BLAST+ 2.17.0, probe
    // `fix-reader-error/r4-probe` `bp_avg`, `nuc_avg`): BLASTP before the second `q1` of the next
    // batch, and BLASTX in BLAST XML, whose read before the search met the refusal first.
    // NCBI's text in LOSAT's words (line NW2).
    let ncbi =
        crate::wording::losat_text("BLAST engine error: The average subject length is too short")
            .into_owned();
    let ncbi = ncbi.as_str();
    let options = ["-parse_deflines", "-searchsp", "1000"];
    let protein = |length| letters(b"ACDEFGHIKLMNPQRSTVWY", length, 7);
    let subjects = b">s1\nMK\n>s2\n>s3\n";
    for (program, first, other, outfmt) in [
        (Program::Blastp, protein(10500), protein(300), "6"),
        (
            Program::Blastx,
            coding(&protein(3500)),
            coding(&protein(300)),
            "5",
        ),
    ] {
        let name = program.name();
        let mut text = named("q1", &first);
        text.extend_from_slice(&named("q2", &other));
        text.extend_from_slice(&named("q1", &other));
        let (cli_report, cli_error) = command_line_with(program, &text, subjects, &options, outfmt);
        assert_eq!(cli_error.as_deref(), Some(ncbi), "{name}");
        assert!(cli_report.is_empty(), "{name}: NCBI writes no report");
        let (report, error) = library_with(program, &text, subjects, &options, outfmt);
        assert_eq!(
            (report.is_empty(), error.as_deref()),
            (true, Some(ncbi)),
            "{name}"
        );
        let (rows, error) = batches_with(program, &text, subjects, &options);
        assert_eq!((rows, error.as_deref()), (0, Some(ncbi)), "{name}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-980 (`BLAST_GapAlignSetUp`,
// cited at `query_batch::refused_batch_error`)
// The batch of a repeated id stops at one point in every program, on the command line, in the
// library's run and in `run_batches` (line WQA D10 round 5, 2026-11-20; review 3 of D10, M1): where
// the batch's records with new ids have a valid context, NCBI's error of the batch's set-up for
// its subjects comes in place of any later failure, as NCBI BLAST+ 2.17.0 gives it on that very
// input (`q1`, `q2`, `q1` in one batch; subjects of 2, 0 and 0 letters with `-searchsp 1000`:
// exit 3, rows `db.pd.q1c.*.avgdup.subj.6`). Where they have none (a first `q1` of only `N`), NCBI
// sets up no valid context and exits 0 with the empty-subject and invalid-query warnings and no
// rows, on the command line, in `run` and in `run_batches` (the repeat is in the same batch).
#[test]
fn the_batch_of_a_repeated_id_stops_at_one_point_in_every_program() {
    // NCBI's text in LOSAT's words (line NW2).
    let ncbi =
        crate::wording::losat_text("BLAST engine error: The average subject length is too short")
            .into_owned();
    let ncbi = ncbi.as_str();
    let options = ["-parse_deflines", "-searchsp", "1000"];
    let protein = |length, seed| letters(b"ACDEFGHIKLMNPQRSTVWY", length, seed);
    let nucleotide = |length, seed| letters(b"ACGT", length, seed);
    let named = |name: &str, sequence: &[u8]| fasta_named(&[name.to_string()], sequence);
    let (protein_subjects, nucleotide_subjects) = (b">s1\nMK\n>s2\n>s3\n", b">s1\nAC\n>s2\n>s3\n");
    for program in [
        Program::Blastp,
        Program::Tblastn,
        Program::Blastn,
        Program::Blastx,
        Program::Tblastx,
    ] {
        let name = program.name();
        let protein_query = matches!(program, Program::Blastp | Program::Tblastn);
        let record = |seed| {
            if protein_query {
                protein(300, seed)
            } else {
                nucleotide(900, seed)
            }
        };
        let subjects: &[u8] = match program {
            Program::Blastp | Program::Blastx => protein_subjects,
            _ => nucleotide_subjects,
        };
        let mut text = named("q1", &record(11));
        text.extend_from_slice(&named("q2", &record(12)));
        text.extend_from_slice(&named("q1", &record(13)));
        let (cli_report, cli_error) = command_line_with(program, &text, subjects, &options, "6");
        assert_eq!(cli_error.as_deref(), Some(ncbi), "{name}");
        assert!(cli_report.is_empty(), "{name}: NCBI writes no report");
        let (report, error) = library_with(program, &text, subjects, &options, "6");
        assert_eq!(
            (report.is_empty(), error.as_deref()),
            (true, Some(ncbi)),
            "{name}"
        );
        let (rows, error) = batches_with(program, &text, subjects, &options);
        assert_eq!((rows, error.as_deref()), (0, Some(ncbi)), "{name}");
    }
    // BLASTX: a first `q1` of only `N` and a `q2` of only `N` (no valid context; NCBI exits 0
    // with empty-subject and invalid-query warnings, and no hits).
    let mut text = named("q1", &[b'N'; 90]);
    text.extend_from_slice(&named("q2", &[b'N'; 120]));
    text.extend_from_slice(&named("q1", &nucleotide(60, 14)));
    let expected_warnings = concat!(
        "Warning: [blastx] s2 : Subject sequence contains no data\n",
        "Warning: [blastx] s3 : Subject sequence contains no data\n",
        "Warning: [blastx] q1: Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options \n",
        "Warning: [blastx] q2: Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options \n",
        "Warning: [blastx] q1: Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options \n",
    );
    let (cli_report, cli_error) =
        command_line_with(Program::Blastx, &text, protein_subjects, &options, "6");
    assert_eq!(cli_error, None, "blastx N: cli no error");
    assert!(cli_report.is_empty(), "blastx N: cli empty report");
    let search = validate(Program::Blastx, &options).expect("the options");
    let records = read_input_records(&search, &text, protein_subjects).expect("the subject reads");
    let mut report = Vec::new();
    let mut diagnostics = Vec::new();
    run(
        &search,
        records.inputs(),
        &mut [("6", &mut report)],
        &mut diagnostics,
    )
    .expect("blastx N: library ok");
    assert!(report.is_empty(), "blastx N: library empty report");
    assert_eq!(
        String::from_utf8_lossy(&diagnostics),
        expected_warnings,
        "blastx N: library warnings"
    );
    let mut rows = 0;
    let mut batch_diagnostics = Vec::new();
    for batch in run_batches(&search, records.inputs()).expect("blastx N: run_batches") {
        let batch = batch.expect("blastx N: batch ok");
        rows += batch.hsps.len();
        batch_diagnostics.extend_from_slice(&batch.diagnostics);
    }
    assert_eq!(rows, 0, "blastx N: run_batches no rows");
    assert_eq!(
        String::from_utf8_lossy(&batch_diagnostics),
        expected_warnings,
        "blastx N: run_batches warnings"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-652 (cited at
// `query_batch::setup_queries_failure`)
// A batch whose every searched record is read past the end of the earlier record of its id stops
// with NCBI's set-up error (line RG-KB item 7b; the forms are NCBI BLAST+ 2.17.0's, strategy rows
// `*.pd.pastfirst.*`), in the library's run and in `run_batches` as on the command line: the
// `-query_loc` cut of the interval, the read from the interval's upper end on `-strand minus` and
// BLASTN's masks reach the scope of the library's run as the command line's (review F3 of item
// 7b). DUST fails at the first such record for every record of the batch; `-dust no` gives each
// record's own position.
#[test]
fn a_batch_read_past_its_earlier_records_stops_as_on_the_command_line() {
    let protein = |length, seed| letters(b"ACDEFGHIKLMNPQRSTVWY", length, seed);
    let nucleotide = |length, seed| letters(b"ACGT", length, seed);
    let named = |name: &str, sequence: &[u8]| fasta_named(&[name.to_string()], sequence);
    let segments = |positions: &[usize]| {
        let messages: Vec<String> = positions
            .iter()
            .map(|pos| format!("Warning: CSeqVector_CI: cannot locate segment at {pos}"))
            .collect();
        // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
        crate::wording::losat_text(&format!(
            "{} {}",
            crate::wording::ENGINE_ERROR,
            messages.join(" ")
        ))
        .into_owned()
    };
    // BLASTP with `-query_loc 101-10600`: `q1` of 10500 letters fills the first batch (10000
    // letters), and a `q1` of 11000, counted by the first's letters, the second; its interval (100
    // to 10599) passes the first's end 10400 letters after its start.
    let mut text = named("q1", &protein(10500, 7));
    text.extend_from_slice(&named("q1", &protein(11000, 8)));
    ends_as_the_command_line(
        "blastp -query_loc",
        Program::Blastp,
        &text,
        &named("s1", &protein(2000, 7)),
        &["-parse_deflines", "-query_loc", "101-10600"],
        &segments(&[10400]),
    );
    // BLASTX with `-strand minus`: `q1` of 10500 letters (the first batch, 10002 letters), whose
    // minus strand codes the subject, then a `q1` of 11000 letters: the read stops at 0.
    let reverse_complement = |letters: Vec<u8>| -> Vec<u8> {
        letters
            .iter()
            .rev()
            .map(|letter| match letter {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    };
    let mut text = named("q1", &reverse_complement(coding(&protein(3500, 7))));
    text.extend_from_slice(&named("q1", &nucleotide(11000, 9)));
    ends_as_the_command_line(
        "blastx -strand minus",
        Program::Blastx,
        &text,
        &named("s1", &protein(700, 7)),
        &["-parse_deflines", "-strand", "minus"],
        &segments(&[0]),
    );
    // BLASTN: `q1` of 2600 and `q2` of 2700 letters fill the first batch (5000 letters, the
    // mixer's first), then `q1` and `q2` of 3000 letters each pass their first's end. The size
    // of the second batch is the mixer's from the first batch's extensions
    // (`query_batch::BatchSizeMixer`): where only `q1` is a part of the subject, its one
    // extension puts that size beyond `Int4` (`INT_MIN`), so the second batch is the smallest, 100
    // letters, and holds the second `q1` alone; where `q2` is one too, the second batch holds
    // both repeats, and DUST fails at the first of them for each, `-dust no` at each one's own
    // position (NCBI BLAST+ 2.17.0 on these inputs, I-D50b of line WQA, 2026-12-01; this row,
    // added by 8363bfcd78 to this file while no module declared it, had expected two messages
    // from the one-extension input).
    let subject = named("s1", &nucleotide(5000, 3));
    for (q2_seed, cases) in [
        (4, [("DUST", &[2600][..]), ("-dust no", &[2600][..])]),
        (
            3,
            [("DUST", &[2600, 2600][..]), ("-dust no", &[2600, 2700][..])],
        ),
    ] {
        let mut text = named("q1", &nucleotide(2600, 3));
        text.extend_from_slice(&named("q2", &nucleotide(2700, q2_seed)));
        text.extend_from_slice(&named("q1", &nucleotide(3000, 5)));
        text.extend_from_slice(&named("q2", &nucleotide(3000, 6)));
        for (masks, positions) in cases {
            let options: &[&str] = match masks {
                "DUST" => &["-parse_deflines"],
                _ => &["-parse_deflines", "-dust", "no"],
            };
            let name = format!(
                "blastn {masks}, {} record(s) in the second batch",
                positions.len()
            );
            let message = segments(positions);
            let error = ends_as_the_command_line(
                &name,
                Program::Blastn,
                &text,
                &subject,
                options,
                &message,
            );
            assert_eq!(error, message, "{name}");
        }
    }
}

// The batches of `run_batches` end alike: the batches before, then the error in the batch that
// reads the record; a reader error in the first batch is the first batch's error.
#[test]
fn run_batches_ends_with_the_reader_error_in_its_batch() {
    let case = cases().remove(1);
    let records = fasta(case.records, &case.query);
    let query = with_bad_record(records.clone());
    let search = validate(case.program, &[]).unwrap();
    let read = read_input_records(&search, &query, &case.subject).unwrap();
    assert_eq!(read.query.len(), case.records);
    assert!(matches!(read.query_end, QueryEnd::Error(_)));
    let batches: Vec<_> = run_batches(&search, read.inputs()).unwrap().collect();
    let [first, second] = &batches[..] else {
        panic!("two batches, the second the error: {}", batches.len())
    };
    let first = first.as_ref().expect("the first batch");
    assert_eq!(first.query_indices, 0..10);
    assert!(!first.hsps.is_empty());
    let error = second.as_ref().expect_err("the batch of the record");
    assert!(
        error.message().starts_with(bad_line().as_bytes()),
        "{error}"
    );
    let (_, cli_error) = command_line(case.program, &query, &case.subject);
    assert_eq!(
        String::from_utf8_lossy(error.message()).trim_end(),
        cli_error.unwrap()
    );

    // An error in the first batch: no batch is searched.
    let query = with_bad_record(fasta(2, &case.query));
    let read = read_input_records(&search, &query, &case.subject).unwrap();
    let batches: Vec<_> = run_batches(&search, read.inputs()).unwrap().collect();
    assert_eq!(batches.len(), 1);
    assert!(batches[0].is_err());
}

// `run_batches` cuts its batches as NCBI's reader counts the records (`batches::batch_count`,
// `Batches::next_range`; review 5 of line WQA D10, L1): with `-parse_deflines` and `-subject`, a
// repeated id counts its first record's letters. BLASTP's batches hold 10000 letters: a `q1` of
// 9950 and a second `q1` of 10 (g2a's form) count 19900 and fill the first batch, which is
// searched (7 rows) before the next batch hits the bad record; a `q1` of 100 and a second `q1` of
// 9950 (g2b's) count 200, so the first batch reads on to the bad record and writes 0 rows.
// Counted by their own letters, the two would swap.
#[test]
fn run_batches_counts_a_repeated_id_by_its_first_records_letters() {
    let protein = |length, seed| letters(b"ACDEFGHIKLMNPQRSTVWY", length, seed);
    let named = |name: &str, sequence: &[u8]| fasta_named(&[name.to_string()], sequence);
    let subject = named("s1", &protein(200, 21));
    let options = ["-parse_deflines"];
    for (first, second, expected_rows) in [(9950, 10, 7), (100, 9950, 0)] {
        let mut text = named("q1", &protein(first, 22));
        text.extend_from_slice(&named("q1", &protein(second, 23)));
        let text = with_bad_record(text);
        let name = format!("q1 of {first}, q1 of {second}");
        let (cli_report, cli_error) =
            command_line_with(Program::Blastp, &text, &subject, &options, "6");
        let cli_error = cli_error.expect("the reader's error");
        assert!(cli_error.starts_with(&bad_line()), "{name}: {cli_error}");
        let cli_rows = cli_report.split(|&byte| byte == b'\n').count() - 1;
        assert_eq!(cli_rows, expected_rows, "{name}: cli rows");
        let (report, error) = library_with(Program::Blastp, &text, &subject, &options, "6");
        assert_eq!(
            error.as_deref(),
            Some(cli_error.as_str()),
            "{name}: library"
        );
        assert!(report == cli_report, "{name}: library report");
        let (rows, error) = batches_with(Program::Blastp, &text, &subject, &options);
        assert_eq!(
            (rows, error.as_deref()),
            (expected_rows, Some(cli_error.as_str())),
            "{name}: run_batches"
        );
    }
}

// A batch of `run_batches` is one batch in its call too (`one_query_batch`), in every program: the
// call does not hold the first `q1`, whose letters the second one counts by (the test above), and
// would end its batch at the second one's own. The last query of the batch has no letters in the
// `-query_loc` interval: alone in a batch it ends the run (`Sequence contains no data`), beside the
// second `q1` it does not.
#[test]
fn run_batches_cuts_a_batch_once() {
    let protein = |length, seed| letters(b"ACDEFGHIKLMNPQRSTVWY", length, seed);
    let named = |name: &str, sequence: &[u8]| fasta_named(&[name.to_string()], sequence);
    let options = ["-parse_deflines", "-query_loc", "20-300"];
    // The residues of the first `q1`, of the query that fills the first batch with it, and of the
    // second `q1`, longer than a batch (10000 residues, 20000, and twice 10002 nucleotides).
    for (program, [first, other, second]) in [
        (Program::Blastp, [300, 9800, 10500]),
        (Program::Tblastn, [300, 19800, 20500]),
        (Program::Blastx, [300, 3100, 3600]),
        (Program::Tblastx, [300, 3100, 3600]),
    ] {
        let name = program.name();
        let residues = |sequence: Vec<u8>, nucleotide| match nucleotide {
            true => coding(&sequence),
            false => sequence,
        };
        let query = |sequence| residues(sequence, matches!(name, "blastx" | "tblastx"));
        let subject = residues(protein(first, 31), matches!(name, "tblastn" | "tblastx"));
        let subject = named("s1", &subject);
        let mut text = named("q1", &query(protein(first, 31)));
        text.extend_from_slice(&named("q2", &query(protein(other, 32))));
        text.extend_from_slice(&named("q1", &query(protein(second, 33))));
        text.extend_from_slice(&named("q3", &query(protein(300, 34))[..19]));
        let (report, error) = command_line_with(program, &text, &subject, &options, "6");
        assert_eq!(error, None, "{name}");
        let of_first = |row: &&[u8]| row.starts_with(b"q1\t");
        let rows = report
            .split(|&byte| byte == b'\n')
            .filter(|row| !row.is_empty());
        assert!(
            rows.clone().filter(of_first).count() > 1,
            "{name}: both `q1`"
        );
        let whole = (rows.count(), None);
        let batches = batches_with(program, &text, &subject, &options);
        assert_eq!(batches, whole, "{name}: run_batches");
    }
    // psiblast's batch of one query with letters: the second `q1` counts by the first's none, so the
    // run reads `q3` into its batch, which ends the run; alone the second `q1` is refused.
    let mut text = b">q1\n".to_vec();
    for (name, seed) in [("q2", 2), ("q1", 3), ("q3", 2)] {
        text.extend_from_slice(&named(name, &protein(300, seed)));
    }
    let message = "PSI-BLAST only accepts one protein sequence as query";
    let error = ends_as_the_command_line(
        "psiblast",
        Program::Psiblast,
        &text,
        &named("s1", &protein(300, 2)),
        &options,
        message,
    );
    assert!(error.ends_with(message), "{error}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:378-380
// A `BATCH_SIZE` of 0 makes the first batch empty, which ends the run in these programs (BLASTN takes
// 0 as not set; psiblast, and deltablast in several rounds, read one query whatever it is);
// `run_batches` hands over all the records as that batch.
#[test]
fn a_batch_size_of_0_ends_the_batches() {
    let test = "a_batch_size_of_0_ends_the_batches";
    if !crate::lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "0")]) {
        return;
    }
    let protein = letters(b"ACDEFGHIKLMNPQRSTVWY", 300, 2);
    let (protein, coding) = (fasta(1, &protein), fasta(1, &coding(&protein)));
    for (program, query, subject) in [
        (Program::Blastp, &protein, &protein),
        (Program::Tblastn, &protein, &coding),
        (Program::Blastx, &coding, &protein),
        (Program::Tblastx, &coding, &coding),
    ] {
        let (report, error) = command_line_with(program, query, subject, &[], "6");
        assert!(report.is_empty() && error.is_some(), "{program:?}");
        let batches = batches_with(program, query, subject, &[]);
        assert_eq!(batches, (0, error), "{program:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-262
// BLASTN's first batch has the size 0 where `CHUNK_SIZE` is 1000 and `BATCH_SIZE` is not set or 0: the
// maximum of its batches is the chunk size less 1000. The run ends there, in `run_batches` too.
#[test]
fn a_chunk_size_of_1000_ends_blastns_batches() {
    let test = "a_chunk_size_of_1000_ends_blastns_batches";
    if !crate::lib_child_support::in_child(module_path!(), test, &[("CHUNK_SIZE", "1000")]) {
        return;
    }
    let sequence = fasta(1, &letters(b"ACGT", 300, 2));
    let (report, error) = command_line_with(Program::Blastn, &sequence, &sequence, &[], "6");
    assert!(report.is_empty());
    assert!(
        error
            .as_deref()
            .is_some_and(|error| error.contains("Empty sequence list")),
        "{error:?}"
    );
    let batches = batches_with(Program::Blastn, &sequence, &sequence, &[]);
    assert_eq!(batches, (0, error));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
// A query of blank and comment lines only is not NCBI's `Query is Empty!` (white space only): its
// first batch has no query, which every program refuses.
#[test]
fn a_query_of_comment_lines_only_is_a_batch_without_a_query() {
    for case in cases() {
        let name = case.program.name();
        let query = b"\n; a comment\n\n";
        let (cli_report, cli_error) = command_line(case.program, query, &case.subject);
        let cli_error = cli_error.unwrap_or_else(|| panic!("{name}: the command line fails"));
        assert!(
            cli_error.contains("Empty sequence list"),
            "{name}: {cli_error}"
        );
        let search = validate(case.program, &[]).unwrap();
        let read = read_input_records(&search, query, &case.subject).unwrap();
        assert!(read.query.is_empty());
        assert_eq!(read.query_end, QueryEnd::BlankLines, "{name}");
        let (report, error) = library(case.program, query, &case.subject);
        assert_eq!(error.as_deref(), Some(cli_error.as_str()), "{name}");
        assert_eq!(report, cli_report, "{name}");
    }
}

// Line RG-XT item lib-refusal-order-fmt: under `-parse_deflines`, a query of records of two
// readings (one `read_inputs` of the queries, one of the subjects) that a subject record finds as
// a record with other contents, which LOSAT refuses as `read_inputs` refuses it in one reading of
// both (`run::check_inputs`), ends the query records there as a reader's error on it ends them:
// `run` writes the reports of the query batches before and fails with the refusal, where the
// command line's run of those queries and a record that its reader fails on in that place fails,
// and `run_batches` gives the rows of those batches, then the refusal (before: both refused the
// records before any batch). Its search meets it after the options and the formats
// (`tests/library_api.rs`). BLASTX and TBLASTX refuse no such query (the next test).
#[test]
fn a_query_that_two_readings_refuse_ends_the_search_in_its_batch() {
    let options = ["-parse_deflines"];
    let found = ["lcl|kfound".to_string()];
    for case in cases() {
        if matches!(case.program, Program::Blastx | Program::Tblastx) {
            continue;
        }
        let name = case.program.name();
        let records = fasta(case.records, &case.query);
        // A subject record of the query's id with other letters (TBLASTN's: of the other molecule
        // type).
        let mut query = records.clone();
        query.extend_from_slice(&fasta_named(&found, &other_letters(&case.query)));
        let mut subject = fasta_named(&["s1".to_string()], &case.subject);
        subject.extend_from_slice(&fasta_named(&found, &case.subject));
        let search = validate(case.program, &options).unwrap();
        let refused = read_inputs(&search, &query, &subject).unwrap_err();
        assert!(
            refused.to_string().contains("lcl|kfound"),
            "{name}: {refused}"
        );
        let refusal = Error::Search(refused.message().to_vec());
        let (cli_report, cli_error) = command_line_with(
            case.program,
            &with_bad_record(records),
            &subject,
            &options,
            "6",
        );
        let cli_error = cli_error.unwrap_or_else(|| panic!("{name}: the command line fails"));
        assert!(cli_error.starts_with(&bad_line()), "{name}: {cli_error}");
        assert!(!cli_report.is_empty(), "{name}: a batch before the error");
        let (queries, _) = read_inputs(&search, &query, b"").unwrap();
        let (_, subjects) = read_inputs(&search, b"", &subject).unwrap();
        let two = Inputs::new(&queries, &subjects);
        let mut report = Vec::new();
        let mut diagnostics = Vec::new();
        let error = run(&search, two, &mut [("6", &mut report)], &mut diagnostics).unwrap_err();
        assert_eq!(error, refusal, "{name}");
        assert!(
            report == cli_report,
            "{name}: the reports of the batches before"
        );
        let mut rows = 0;
        let mut batches_error = None;
        for batch in run_batches(&search, two).unwrap() {
            match batch {
                Ok(batch) => rows += batch.hsps.len(),
                Err(error) => batches_error = Some(error),
            }
        }
        assert_eq!(
            rows,
            cli_report.split(|&byte| byte == b'\n').count() - 1,
            "{name}"
        );
        assert_eq!(batches_error, Some(refusal), "{name}");
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
// BLASTX and TBLASTX show each hit as the record that it is aligned to (line RG-ID E1 and E3), so a
// query whose id a subject record has with other contents is searched like the others: `read_inputs`
// reads it, and the records of one reading, of two readings (one of the queries, one of the
// subjects) and of `read_input_records` give the command line's report, whose last batch holds that
// query's rows, those of its own id's subject among them; `run_batches` gives as many.
#[test]
fn a_query_whose_id_a_subject_has_is_searched_where_hits_are_their_own_records() {
    let options = ["-parse_deflines"];
    let found = ["lcl|kfound".to_string()];
    let own_records = [Program::Blastx, Program::Tblastx];
    for case in (cases().into_iter()).filter(|case| own_records.contains(&case.program)) {
        let name = case.program.name();
        let mut query = fasta(case.records, &case.query);
        query.extend_from_slice(&fasta_named(&found, &other_letters(&case.query)));
        let mut subject = fasta_named(&["s1".to_string()], &case.subject);
        subject.extend_from_slice(&fasta_named(&found, &case.subject));
        let (cli_report, cli_error) =
            command_line_with(case.program, &query, &subject, &options, "6");
        assert_eq!(cli_error, None, "{name}");
        let itself = (cli_report.split(|&byte| byte == b'\n'))
            .filter(|row| row.starts_with(b"kfound\tkfound\t"))
            .count();
        assert!(itself > 0, "{name}: the query's hit of its own id");
        let search = validate(case.program, &options).unwrap();
        let one = read_inputs(&search, &query, &subject).unwrap();
        let (queries, _) = read_inputs(&search, &query, b"").unwrap();
        let (_, subjects) = read_inputs(&search, b"", &subject).unwrap();
        let records = read_input_records(&search, &query, &subject).unwrap();
        for (reading, inputs) in [
            ("one reading", Inputs::new(&one.0, &one.1)),
            ("two readings", Inputs::new(&queries, &subjects)),
            ("the records with their ids", records.inputs()),
        ] {
            let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
            run(&search, inputs, &mut [("6", &mut report)], &mut diagnostics)
                .unwrap_or_else(|error| panic!("{name}, {reading}: {error}"));
            assert!(report == cli_report, "{name}, {reading}: the report");
            let batches = run_batches(&search, inputs).unwrap();
            let rows: usize = batches.map(|batch| batch.unwrap().hsps.len()).sum();
            let lines = cli_report.split(|&byte| byte == b'\n').count() - 1;
            assert_eq!(rows, lines, "{name}, {reading}: run_batches");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:140-152
// The reader's error on a query record after a batch, read once (`read_input_records`), is the
// error that each search of the records meets in that record's batch (`QueryError::search_error`:
// kind and bytes, after the reports of the batches before), and the reader's messages about the
// record that it wrote before the error (`QueryError::warnings`, here NCBI's two warnings of the
// gap line `>?x`, which has no size and no `[key=value]`) are the last bytes the search writes to
// its diagnostics; `read_inputs` fails with `Error::Input` of the message instead.
#[test]
fn a_query_errors_search_error_and_warnings_are_the_searchs() {
    for case in cases() {
        let name = case.program.name();
        let subject = fasta_named(&["s1".to_string()], &case.subject);
        let mut query = fasta(case.records, &case.query);
        query.extend_from_slice(b">bad\n>?x\nACGTAC%%%%\n");
        let search = validate(case.program, &[]).unwrap();
        let records = read_input_records(&search, &query, &subject).unwrap();
        let QueryEnd::Error(error) = &records.query_end else {
            panic!("{name}: the reader's error on the last record");
        };
        let expected = error.search_error();
        assert!(matches!(expected, Error::Search(_)), "{name}: {expected:?}");
        assert!(
            expected.message().starts_with(bad_line().as_bytes()),
            "{name}"
        );
        let warnings = error.warnings();
        assert!(
            String::from_utf8_lossy(warnings).contains("Bad gap size at line "),
            "{name}: {}",
            String::from_utf8_lossy(warnings)
        );
        // `run`: the reports of the batches before, the warnings last, then the error.
        let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
        let ran = run(
            &search,
            records.inputs(),
            &mut [("6", &mut report)],
            &mut diagnostics,
        );
        assert_eq!(ran, Err(expected.clone()), "{name}: run");
        assert!(!report.is_empty(), "{name}: the batches before");
        assert!(
            diagnostics.ends_with(warnings),
            "{name}: {}",
            String::from_utf8_lossy(&diagnostics)
        );
        // `run_collect`, `run_to_file`, `run_batches`.
        let collected = crate::api::run_collect(&search, records.inputs(), &["6"]);
        assert_eq!(
            collected.err(),
            Some(expected.clone()),
            "{name}: run_collect"
        );
        let path = temp_path("search_error.out");
        let mut file_diagnostics = Vec::new();
        let written =
            crate::api::run_to_file(&search, records.inputs(), "6", &path, &mut file_diagnostics);
        let _ = std::fs::remove_file(&path);
        assert_eq!(written, Err(expected.clone()), "{name}: run_to_file");
        assert!(file_diagnostics.ends_with(warnings), "{name}: run_to_file");
        let batches = run_batches(&search, records.inputs()).unwrap();
        let batch_error = batches.into_iter().find_map(Result::err);
        assert_eq!(batch_error, Some(expected), "{name}: run_batches");
        // `read_inputs` fails before any search, with the reader's message.
        assert_eq!(
            read_inputs(&search, &query, &subject),
            Err(Error::Input(error.message().to_vec())),
            "{name}: read_inputs"
        );
    }
}

/// `run`'s search of `inputs` in the formats `formats`: what its writers hold when it returns, the
/// report of each format and the diagnostics, and its error.
fn run_written(
    search: &Search,
    inputs: Inputs<'_>,
    formats: &[&str],
) -> (Vec<Vec<u8>>, Vec<u8>, Result<(), Error>) {
    let mut writers: Vec<Vec<u8>> = formats.iter().map(|_| Vec::new()).collect();
    let mut diagnostics = Vec::new();
    let mut reports: Vec<(&str, &mut (dyn std::io::Write + Send))> = formats
        .iter()
        .copied()
        .zip(
            writers
                .iter_mut()
                .map(|writer| writer as &mut (dyn std::io::Write + Send)),
        )
        .collect();
    let result = run(search, inputs, &mut reports, &mut diagnostics);
    drop(reports);
    (writers, diagnostics, result)
}

/// The diagnostics of `run_batches_written`'s batches of `inputs` up to the end of the batches,
/// with `Batches::failed_diagnostics` after them, and the error that ends them.
fn batches_written(search: &Search, inputs: Inputs<'_>) -> (Vec<u8>, Option<Error>) {
    let mut batches = match run_batches_written(search, inputs) {
        Ok(batches) => batches,
        Err(failed) => return (failed.diagnostics, Some(failed.error)),
    };
    let mut diagnostics = Vec::new();
    let mut ended = None;
    for batch in batches.by_ref() {
        match batch {
            Ok(batch) => diagnostics.extend_from_slice(&batch.diagnostics),
            Err(error) => ended = Some(error),
        }
    }
    diagnostics.extend_from_slice(batches.failed_diagnostics());
    (diagnostics, ended)
}

// Line LIB-API item 2 (error-output): a call that fails gives what it wrote before its error.
// `run_collect_written`'s failure holds, per requested format in its order, the bytes that `run`'s
// writer of that format holds for the same call, and `run`'s diagnostics; the batches'
// diagnostics, with `Batches::failed_diagnostics` of the batch that fails, are `run`'s
// diagnostics. A reader error in a later query batch, after the reports of the batches before (one
// format; two formats, which `-num_alignments` puts in two searches), and in the first batch,
// before any tabular row (empty bytes). The subjects end with a record without letters, whose
// warning NCBI writes once per run (`input_files::write_empty_subject_warnings`), so that the
// diagnostics hold the run's own messages.
#[test]
fn a_failed_call_gives_what_run_wrote_before_its_error() {
    for case in cases() {
        let name = case.program.name();
        let mut subject = fasta_named(&["s1".to_string()], &case.subject);
        subject.extend_from_slice(b">empty\n");
        for options in [&[][..], &["-num_alignments", "5"]] {
            let search = validate(case.program, options).expect("the options");
            let formats: &[&str] = match options.is_empty() {
                true => &["6"],
                false => &["6", "0"],
            };
            // The bad record after the first batch's records, and among them: after two records of
            // 2000 letters at most, which the first batch of every program holds. Blastn's first
            // batch (the mixer's first, 5000 letters) is full after one record of `cases`' 5000
            // letters, so that the bad record after two of those is read by a later batch,
            // after the reports of the batches before it, by the command line too (NCBI 2.17.0
            // writes q1's and q2's).
            let short = &case.query[..case.query.len().min(2000)];
            for (records, sequence, later) in
                [(case.records, &case.query[..], true), (2, short, false)]
            {
                let context = format!(
                    "{name} {options:?} {records} records of {} letters",
                    sequence.len()
                );
                let query = with_bad_record(fasta(records, sequence));
                let read =
                    read_input_records(&search, &query, &subject).expect("the subject reads");
                let (writers, diagnostics, result) = run_written(&search, read.inputs(), formats);
                let error = result.expect_err(&context);
                assert!(
                    error.message().starts_with(bad_line().as_bytes()),
                    "{context}: {error}"
                );
                let failed =
                    run_collect_written(&search, read.inputs(), formats).expect_err(&context);
                assert_eq!(failed.error, error, "{context}");
                assert!(
                    failed.diagnostics == diagnostics,
                    "{context}: the diagnostics {:?} and run's {:?}",
                    String::from_utf8_lossy(&failed.diagnostics),
                    String::from_utf8_lossy(&diagnostics)
                );
                assert_eq!(failed.reports.len(), formats.len(), "{context}");
                for ((report, outfmt), written) in failed.reports.iter().zip(formats).zip(&writers)
                {
                    assert_eq!(report.outfmt, *outfmt, "{context}");
                    assert!(
                        report.bytes == *written,
                        "{context}: the report of outfmt {outfmt}"
                    );
                    assert!(report.spans.is_empty() && report.subject_headings.is_empty());
                }
                // The tabular report holds the batches before the error, or nothing.
                assert_eq!(writers[0].is_empty(), !later, "{context}");
                if later {
                    assert!(!diagnostics.is_empty(), "{context}: the run's warning");
                }
                if formats.len() == 1 {
                    let (written, ended) = batches_written(&search, read.inputs());
                    assert_eq!(ended, Some(error), "{context}: the batches");
                    assert!(
                        written == diagnostics,
                        "{context}: the batches' diagnostics {:?} and run's {:?}",
                        String::from_utf8_lossy(&written),
                        String::from_utf8_lossy(&diagnostics)
                    );
                }
            }
        }
    }
}

// A refusal of the records at the start of the call (`run::check_inputs`) fails
// `run_collect_written` and `run_batches_written` with what `run` writes to its diagnostics for
// the same refusal, and no report: under `-parse_deflines`, records read without their ids, which
// every call refuses, whatever its formats.
#[test]
fn a_refusal_at_the_start_gives_what_run_wrote_before_it() {
    let search = validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let query: &[u8] = b">q1 other\nMKVLAAGIVGLLLAAQPALAWWKKRR\n";
    let subject: &[u8] = b">s1 r\nMKVLAAGIVGLLLAAQPALAWWKKRR\n";
    let without_ids = validate(Program::Blastp, &[]).unwrap();
    let without_ids =
        read_input_records(&without_ids, query, subject).expect("the records read without ids");
    // Without the options of their reading (`Inputs::new`), which would refuse them first.
    let inputs = Inputs::new(&without_ids.query, &without_ids.subject);
    let text = "needs the records of read_inputs";
    for formats in [&["6"][..], &["11"], &["6", "11"]] {
        let (writers, diagnostics, result) = run_written(&search, inputs, formats);
        let error = result.expect_err(text);
        assert!(matches!(error, Error::Argv(_)), "{error:?}");
        assert!(error.to_string().contains(text), "{error}");
        assert!(writers.iter().all(Vec::is_empty), "{formats:?}: {text}");
        let failed = run_collect_written(&search, inputs, formats).expect_err(text);
        assert_eq!(failed.error, error);
        assert_eq!(failed.diagnostics, diagnostics);
        assert_eq!(failed.reports.len(), formats.len());
        assert!(failed.reports.iter().all(|report| report.bytes.is_empty()));
        let failed_batches = match run_batches_written(&search, inputs) {
            Ok(_) => panic!("the start refuses the records"),
            Err(failed) => failed,
        };
        assert_eq!(failed_batches.error, error);
        assert_eq!(failed_batches.diagnostics, diagnostics);
        assert!(failed_batches.reports.is_empty());
        // A `Failed` is an error over its error: its text, its source, and `?` into a boxed error.
        let boxed = || -> Result<(), Box<dyn std::error::Error>> {
            run_collect_written(&search, inputs, formats)?;
            Ok(())
        };
        let boxed = boxed().expect_err(text);
        assert_eq!(boxed.to_string(), error.to_string());
        assert_eq!(failed.to_string(), error.to_string());
        assert!(std::error::Error::source(&failed).is_none());
        assert!(std::error::Error::source(&*boxed).is_none());
    }
}

// A failed post to the file of `-logfile` (`/dev/full`, which takes tblastx's warning of
// `-max_target_seqs 1`, `RunLog::sink`) ends the call after its reports with LOSAT's error of a
// failed write (`RunLog::end`), as the command line's run writes its reports and then that error
// (`cli::log_end`): `run_collect_written`'s failure holds the whole reports, those of the call
// without `-logfile`, and the diagnostics, as `run`'s writers do (Linux only: `/dev/full`).
#[cfg(target_os = "linux")]
#[test]
fn a_failed_logfile_post_keeps_the_whole_reports() {
    let case = cases()
        .into_iter()
        .find(|case| matches!(case.program, Program::Tblastx))
        .expect("tblastx's case");
    let plain = validate(Program::Tblastx, &["-max_target_seqs", "1"]).expect("the options");
    let search = validate(
        Program::Tblastx,
        &["-max_target_seqs", "1", "-logfile", "/dev/full"],
    )
    .expect("the options");
    let query = fasta(1, &case.query);
    let subject = fasta_named(&["s1".to_string()], &case.subject);
    let read = read_input_records(&search, &query, &subject).expect("the records read");
    let formats = ["6", "0"];
    let whole = run_collect_written(&plain, read.inputs(), &formats).expect("the plain call");
    let (writers, diagnostics, result) = run_written(&search, read.inputs(), &formats);
    let error = result.expect_err("the failed post");
    assert!(
        error.to_string().contains("BLAST failed to write output"),
        "{error}"
    );
    let failed =
        run_collect_written(&search, read.inputs(), &formats).expect_err("the failed post");
    assert_eq!(failed.error, error);
    assert!(failed.diagnostics == diagnostics);
    assert_eq!(failed.reports.len(), formats.len());
    let reports = failed.reports.iter().zip(&whole.reports).zip(&writers);
    for ((report, expected), written) in reports {
        let outfmt = &expected.outfmt;
        assert_eq!(&report.outfmt, outfmt);
        assert!(!written.is_empty(), "the report of outfmt {outfmt}");
        assert!(
            report.bytes == *written && *written == expected.bytes,
            "the report of outfmt {outfmt}"
        );
    }
}
