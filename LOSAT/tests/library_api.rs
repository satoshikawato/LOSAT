//! The library API (`losat::api`, docs/losat_library_surface_plan.md §6): a search of records in
//! memory writes the bytes of the command line, one report per `-outfmt`, with the command line's
//! warnings; the typed values are the columns of `-outfmt 6` and the `Statistics` of outfmt 5; two
//! searches at once give the reports of each alone; the example writes nothing to standard error;
//! the options the API owns are refused.
//!
//! The command line is the oracle here: its reports are the frozen NCBI bytes of the regression
//! fixtures (`fast output regressions`), so a report equal to the command line's is NCBI's.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::library_examples::example_binary;

mod temp_support;
use temp_support::TempPath;

use losat::api::{
    describe, read_fasta, read_input_file, read_input_records, read_inputs, run, run_batches,
    run_blastdb_aliastool, run_blastdbcheck, run_blastdbcmd, run_collect, run_collect_written,
    run_convert2blastmask, run_dustmasker, run_makeblastdb, run_makembindex, run_makeprofiledb,
    run_rpsbproc, run_segmasker, run_to_file, run_windowmasker, validate, Error, FastaRecord,
    HspRecord, Inputs, MessageSeverity, Outcome, Program, QueryMessage, Role, Strand, TableRow,
    ValueKind, API_OWNED,
};

/// One search: a program, two fixtures of `tests/fasta`, options and the formats to compare.
struct Case {
    program: Program,
    query: &'static str,
    subject: &'static str,
    options: &'static [&'static str],
    formats: &'static [&'static str],
}

const CASES: &[Case] = &[
    Case {
        program: Program::Blastp,
        query: "outfmt0/e2e_many_query.faa",
        subject: "outfmt0/e2e_many_subject.faa",
        options: &["-evalue", "1e-5"],
        formats: &["6", "0", "7"],
    },
    // Two hit list sizes (`-num_alignments` without `-max_target_seqs`): two searches, each
    // format as the command line writes it alone.
    Case {
        program: Program::Blastp,
        query: "outfmt0/e2e_many_query.faa",
        subject: "outfmt0/e2e_many_subject.faa",
        options: &["-num_alignments", "1"],
        formats: &["0", "6"],
    },
    Case {
        program: Program::Blastn,
        query: "small_test.fasta",
        subject: "small_test.fasta",
        options: &["-task", "megablast"],
        formats: &["6", "0", "7"],
    },
    Case {
        program: Program::Tblastx,
        query: "outfmt0/tblastx_many_query.fasta",
        subject: "outfmt0/tblastx_many_subject.fasta",
        options: &["-query_gencode", "11", "-db_gencode", "11"],
        formats: &["6", "0", "7"],
    },
    Case {
        program: Program::Tblastn,
        query: "outfmt0/e2d_t_pq.faa",
        subject: "outfmt0/e2e_tblastn_subject.fna",
        options: &[],
        formats: &["6", "0", "7"],
    },
    Case {
        program: Program::Blastx,
        query: "outfmt0/sml_bx_split_q.fna",
        subject: "outfmt0/sml_bp_split_s.faa",
        options: &["-num_threads", "2"],
        formats: &["6", "0", "7"],
    },
    // A protein file read as a nucleotide query: the reader's warning is the command line's
    // standard error, and the API's diagnostics.
    Case {
        program: Program::Blastx,
        query: "outfmt0/sml_bx_tie_s.faa",
        subject: "outfmt0/sml_bx_tie_s.faa",
        options: &[],
        formats: &["6", "0"],
    },
    // psiblast's first round: blastp's search, a batch of one query, psiblast's report.
    Case {
        program: Program::Psiblast,
        query: "outfmt0/e2e_many_query.faa",
        subject: "outfmt0/e2e_many_subject.faa",
        options: &["-evalue", "1e-5"],
        formats: &["6", "0", "7"],
    },
    // psiblast's rounds (line RG item Q5): NCBI 2.17.0 finds 300 subjects in round 1 and 299 in
    // round 2, then writes `Search has CONVERGED!`.
    Case {
        program: Program::Psiblast,
        query: "outfmt0/e2e_many_query.faa",
        subject: "outfmt0/e2e_many_subject.faa",
        options: &["-evalue", "1e-5", "-num_iterations", "3"],
        formats: &["6", "0", "7"],
    },
    // deltablast's one round of a query batch of three queries.
    Case {
        program: Program::Deltablast,
        query: "../db_search/delta/q_three.faa",
        subject: "../db_search/delta/subj_serpin.faa",
        options: &["-rpsdb", DOMAINS],
        formats: &["6", "0", "7"],
    },
];

/// A domain database of deltablast's `-rpsdb`; that of its default, `cdd_delta`, is not the tests'.
const DOMAINS: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/db_search/delta/deltatest"
);

/// `options` with those that every search of `program` here needs: deltablast's `-rpsdb`.
fn search_options(program: Program, options: &[&'static str]) -> Vec<&'static str> {
    let mut options = options.to_vec();
    if program == Program::Deltablast {
        options.extend(["-rpsdb", DOMAINS]);
    }
    options
}

/// The psiblast rounds case above.
const ROUNDS_CASE: usize = 8;

/// The warnings case above.
const WARNINGS_CASE: usize = 6;

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

fn temp_path(name: &str) -> PathBuf {
    static CALLS: AtomicUsize = AtomicUsize::new(0);
    std::env::temp_dir().join(format!(
        "losat_library_api_{}_{}_{name}",
        std::process::id(),
        CALLS.fetch_add(1, Ordering::Relaxed)
    ))
}

/// A command of this crate's binaries without LOSAT's own variables, which change LOSAT's behavior
/// (`LOSAT_BLASTX_WORKER_LOG`, which the `blastx-worker-probe` feature requires, stays). NCBI's
/// variables (`NCBI_*`, `BLASTDB`, ...) stay: the library's calls in this process read them at
/// their start, as the command line does, so that both see the same environment.
pub(crate) fn command(binary: &str) -> Command {
    let mut command = Command::new(binary);
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") && text != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(&name);
        }
    }
    command
}

/// Runs the test `test` of this file alone in a child process of this test binary with the variables
/// `set`, which the library reads from the process's environment, where other tests run at once.
/// The caller's own `NCBI*`, `BATCH_SIZE`, `BLASTDB` and `PRE_FETCH_SEQS_LIMIT` do not reach the
/// child: until 2026-12-27 the tests passed without a run where one of those that they looked at was
/// set (two of the four looked at `NCBI*` and `BATCH_SIZE` only).
fn run_in_child(test: &str, set: &[(&str, &str)]) {
    let mut child = command(std::env::current_exe().unwrap().to_str().unwrap());
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("NCBI")
            || matches!(&*text, "BATCH_SIZE" | "BLASTDB" | "PRE_FETCH_SEQS_LIMIT")
        {
            child.env_remove(&name);
        }
    }
    let test = format!("library_api::{test}");
    let child = child
        .envs(set.iter().copied())
        .args([&*test, "--exact", "--nocapture", "--test-threads", "1"])
        .output()
        .unwrap();
    let stdout = String::from_utf8_lossy(&child.stdout);
    assert!(
        child.status.success() && stdout.contains("1 passed"),
        "{stdout}\n{}",
        String::from_utf8_lossy(&child.stderr)
    );
}

/// The command line's report for one `-outfmt`, and its standard error.
fn cli(case: &Case, query: &Path, subject: &Path, outfmt: &str) -> (Vec<u8>, Vec<u8>) {
    cli_with(case, query, subject, &[], outfmt)
}

/// `cli` with the options `extra` after those of the case.
fn cli_with(
    case: &Case,
    query: &Path,
    subject: &Path,
    extra: &[&str],
    outfmt: &str,
) -> (Vec<u8>, Vec<u8>) {
    let out = temp_path("cli.out");
    let output = command(env!("CARGO_BIN_EXE_losat"))
        .arg(case.program.name())
        .arg("-query")
        .arg(query)
        .arg("-subject")
        .arg(subject)
        .args(case.options)
        .args(extra)
        .arg("-outfmt")
        .arg(outfmt)
        .arg("-out")
        .arg(&out)
        .output()
        .expect("run the command line");
    assert!(
        output.status.success(),
        "{} -outfmt {outfmt} failed: {}",
        case.program,
        String::from_utf8_lossy(&output.stderr)
    );
    let bytes = std::fs::read(&out).expect("the command line's report");
    let _ = std::fs::remove_file(&out);
    (bytes, output.stderr)
}

/// The library's error for the case with `outfmt`.
fn api_error(case: &Case, query: &Path, subject: &Path, outfmt: &str) -> Error {
    let queries = read_fasta(case.program, Role::Query, &std::fs::read(query).unwrap()).unwrap();
    let subjects = read_fasta(
        case.program,
        Role::Subject,
        &std::fs::read(subject).unwrap(),
    )
    .unwrap();
    let search = validate(case.program, case.options).unwrap();
    run_collect(&search, Inputs::new(&queries, &subjects), &[outfmt]).unwrap_err()
}

/// The library's outcome for the case, with the fixtures' paths as the inputs' names (what the
/// command line shows for its `-query` and `-subject` arguments).
fn api(case: &Case, query: &Path, subject: &Path, extra: &[&str]) -> Outcome {
    let query_bytes = std::fs::read(query).expect("query fixture");
    let subject_bytes = std::fs::read(subject).expect("subject fixture");
    let query_records = read_fasta(case.program, Role::Query, &query_bytes).expect("query records");
    let subject_records =
        read_fasta(case.program, Role::Subject, &subject_bytes).expect("subject records");
    let options: Vec<&str> = case
        .options
        .iter()
        .copied()
        .chain(extra.iter().copied())
        .collect();
    let search = validate(case.program, &options).expect("the options of the case");
    let inputs = Inputs::new(&query_records, &subject_records)
        .named(query.to_str().unwrap(), subject.to_str().unwrap());
    run_collect(&search, inputs, case.formats)
        .unwrap_or_else(|error| panic!("{} {:?}: {error}", case.program, case.options))
}

/// The line ranges of a tabular report: one per row (not the comments of outfmt 7, nor the empty
/// line and `Search has CONVERGED!` that psiblast writes after a query's rounds converged).
pub(crate) fn rows(report: &[u8]) -> Vec<std::ops::Range<usize>> {
    let mut rows = Vec::new();
    let mut start = 0;
    for (at, &byte) in report.iter().enumerate() {
        let line = &report[start..at];
        if byte == b'\n'
            && !line.starts_with(b"#")
            && !line.is_empty()
            && line != b"Search has CONVERGED!"
        {
            rows.push(start..at + 1);
        }
        if byte == b'\n' {
            start = at + 1;
        }
    }
    rows
}

#[test]
fn the_reports_and_the_diagnostics_are_the_command_lines() {
    let (mut shown_links, mut shown_methods) = (0, 0);
    for case in CASES {
        let (query, subject) = (fixture(case.query), fixture(case.subject));
        let outcome = api(case, &query, &subject, &[]);
        assert_eq!(outcome.reports.len(), case.formats.len());
        let context = format!("{} {:?}", case.program, case.options);
        // The diagnostics are the first search's: with `-num_alignments` or `-num_descriptions`
        // the formats split by hit list size and the tabular formats are searched first
        // (`search_groups`), so they are the command line's standard error for the first tabular
        // format; otherwise for the first format.
        let split = case
            .options
            .iter()
            .any(|option| matches!(*option, "-num_alignments" | "-num_descriptions"));
        let diagnostics_format = case
            .formats
            .iter()
            .position(|outfmt| !split || outfmt.parse::<u32>().is_ok_and(|number| number > 4))
            .unwrap();
        let mut first_stderr = None;
        for (position, outfmt) in case.formats.iter().enumerate() {
            let (bytes, stderr) = cli(case, &query, &subject, outfmt);
            assert_eq!(outcome.reports[position].outfmt, *outfmt);
            assert!(
                outcome.reports[position].bytes == bytes,
                "{context} -outfmt {outfmt}: the report differs from the command line's\n--- api\n{}\n--- cli\n{}",
                String::from_utf8_lossy(&outcome.reports[position].bytes),
                String::from_utf8_lossy(&bytes)
            );
            if position == diagnostics_format {
                first_stderr = Some(stderr);
            }
        }
        assert_eq!(
            outcome.diagnostics,
            first_stderr.unwrap_or_default(),
            "{context}: diagnostics"
        );
        // Every HSP has its row in the tabular report of the records' search, and every row is
        // one HSP's: the rows of outfmt 6, in order, are the records' spans.
        let tabular = case
            .formats
            .iter()
            .position(|outfmt| *outfmt == "6")
            .unwrap();
        let report = &outcome.reports[tabular].bytes;
        let spans: Vec<_> = outcome.reports[tabular]
            .spans
            .iter()
            .map(|span| span.clone().expect("a row in outfmt 6"))
            .collect();
        assert_eq!(spans, rows(report), "{context}: the rows of outfmt 6");
        for report in &outcome.reports {
            assert_eq!(report.spans.len(), outcome.hsps.len(), "{context}");
            assert_eq!(report.subject_headings.len(), outcome.hsps.len());
        }
        for (index, hsp) in outcome.hsps.iter().enumerate() {
            assert_eq!(hsp.index, index);
            let row = &report[spans[index].clone()];
            let fields: Vec<&[u8]> = row[..row.len() - 1].split(|&b| b == b'\t').collect();
            assert_eq!(fields.len(), 12, "{context}: row {index}");
            // The printed coordinates are the record's.
            let number = |field: &[u8]| {
                std::str::from_utf8(field)
                    .unwrap()
                    .parse::<usize>()
                    .unwrap()
            };
            assert_eq!(
                (
                    number(fields[6]),
                    number(fields[7]),
                    number(fields[8]),
                    number(fields[9])
                ),
                (hsp.q_start, hsp.q_end, hsp.s_start, hsp.s_end),
                "{context}: coordinates of row {index}"
            );
            // The pairwise sections and headings, where format 0 is in the records' search: an
            // HSP has a section when the pairwise report shows its subject (the first
            // `-num_alignments` subjects, 250 by default), and then its subject's heading.
            if let Some(pairwise) = case.formats.iter().position(|outfmt| *outfmt == "0") {
                let report = &outcome.reports[pairwise];
                if case.options.contains(&"-num_alignments") {
                    assert!(
                        report.spans[index].is_none(),
                        "{context}: another search's report"
                    );
                } else {
                    let bytes = &report.bytes;
                    match (&report.spans[index], &report.subject_headings[index]) {
                        (Some(section), Some(heading)) => {
                            assert!(
                                bytes[section.clone()].starts_with(b" Score ="),
                                "{context}: section {index}"
                            );
                            assert!(
                                bytes[heading.clone()].starts_with(b">"),
                                "{context}: heading {index}"
                            );
                            assert!(heading.end <= section.start, "{context}: heading {index}");
                            let text = String::from_utf8_lossy(&bytes[section.clone()]);
                            // The score line shows the linked HSPs and the composition method.
                            match hsp.sum_n.filter(|linked| *linked > 1) {
                                Some(linked) => {
                                    assert!(
                                        text.contains(&format!("Expect({linked})")),
                                        "{context}: {text}"
                                    );
                                    shown_links += 1;
                                }
                                None => assert!(!text.contains("Expect("), "{context}: {text}"),
                            }
                            let method = match hsp.comp_adjust_method {
                                Some(1) => ", Method: Composition-based stats.",
                                Some(2) => ", Method: Compositional matrix adjust.",
                                _ => "",
                            };
                            if method.is_empty() {
                                assert!(!text.contains("Method:"), "{context}: {text}");
                            } else {
                                assert!(text.contains(method), "{context}: {text}");
                                shown_methods += 1;
                            }
                        }
                        (None, None) => {}
                        other => panic!("{context}: HSP {index} has a section without a heading or the reverse: {other:?}"),
                    }
                }
            }
        }
        // Every section of the pairwise report belongs to one HSP of the records' search.
        if let Some(pairwise) = case.formats.iter().position(|outfmt| *outfmt == "0") {
            if !case.options.contains(&"-num_alignments") {
                let bytes = &outcome.reports[pairwise].bytes;
                let shown = bytes
                    .split(|&b| b == b'\n')
                    .filter(|line| line.starts_with(b" Score ="))
                    .count();
                let sections = outcome.reports[pairwise].spans.iter().flatten().count();
                assert_eq!(sections, shown, "{context}: sections of outfmt 0");
                assert_eq!(
                    sections > 0,
                    !outcome.hsps.is_empty(),
                    "{context}: a case with hits has sections"
                );
            }
        }
        if !outcome.hsps.is_empty() {
            assert!(outcome.hsps.iter().any(|hsp| hsp.rank == 0));
        }
    }
    assert!(shown_links > 0, "a case with linked HSPs");
    assert!(
        shown_methods > 0,
        "a case with composition-based statistics"
    );
    // The warnings case has warnings, so the comparison above checked them.
    let case = &CASES[WARNINGS_CASE];
    let outcome = api(case, &fixture(case.query), &fixture(case.subject), &[]);
    assert!(
        String::from_utf8_lossy(&outcome.diagnostics).contains("Ignoring invalid residues"),
        "{}",
        String::from_utf8_lossy(&outcome.diagnostics)
    );
}

/// Searches with the coordinates and strands that the plain cases do not reach: intervals of the
/// records (`-query_loc`, `-subject_loc`) and the minus strand of a nucleotide query.
const RANGE_CASES: &[Case] = &[
    Case {
        program: Program::Blastn,
        query: "small_test.fasta",
        subject: "small_test.fasta",
        options: &["-task", "blastn", "-strand", "minus", "-evalue", "1"],
        formats: &[],
    },
    Case {
        program: Program::Blastn,
        query: "small_test.fasta",
        subject: "small_test.fasta",
        options: &[
            "-task",
            "megablast",
            "-query_loc",
            "101-3000",
            "-subject_loc",
            "201-5000",
        ],
        formats: &[],
    },
    Case {
        program: Program::Blastp,
        query: "outfmt0/e2e_many_query.faa",
        subject: "outfmt0/e2e_many_subject.faa",
        options: &["-evalue", "1e-5", "-query_loc", "11-150"],
        formats: &[],
    },
    Case {
        program: Program::Tblastx,
        query: "outfmt0/tblastx_many_query.fasta",
        subject: "outfmt0/tblastx_many_subject.fasta",
        options: &[
            "-query_gencode",
            "11",
            "-db_gencode",
            "11",
            "-query_loc",
            "11-170",
            "-subject_loc",
            "5-170",
        ],
        formats: &[],
    },
    Case {
        program: Program::Tblastn,
        query: "outfmt0/e2d_t_pq.faa",
        subject: "outfmt0/e2e_tblastn_subject.fna",
        options: &["-query_loc", "11-200", "-subject_loc", "101-6000"],
        formats: &[],
    },
    Case {
        program: Program::Blastx,
        query: "outfmt0/sml_bx_split_q.fna",
        subject: "outfmt0/sml_bp_split_s.faa",
        options: &["-query_loc", "12001-15000"],
        formats: &[],
    },
];

/// Every typed column of the HSP records, in the order of `check_columns`.
pub(crate) const COLUMNS: &str =
    "6 length nident positive mismatch gapopen gaps qlen slen qstart qend \
     sstart send qframe sframe sstrand score bitscore evalue qaccver saccver pident";

/// One row of `COLUMNS` against the record of its HSP.
pub(crate) fn check_columns(context: &str, hsp: &HspRecord, row: &[u8]) {
    let row = std::str::from_utf8(row).unwrap().trim_end();
    let fields: Vec<&str> = row.split('\t').collect();
    assert_eq!(fields.len(), 21, "{context}: {row}");
    assert_eq!(
        (hsp.query_id.as_bytes(), hsp.subject_id.as_bytes()),
        (fields[18].as_bytes(), fields[19].as_bytes()),
        "{context}: the ids of {row}"
    );
    assert_eq!(
        format!("{:.3}", hsp.percent_identity()),
        fields[20],
        "{context}: pident of {row}"
    );
    let number = |at: usize| fields[at].parse::<i64>().unwrap();
    assert_eq!(
        (
            hsp.length as i64,
            hsp.num_ident as i64,
            hsp.num_positives as i64,
            hsp.mismatch,
            hsp.gap_open as i64,
            hsp.gaps as i64,
        ),
        (
            number(0),
            number(1),
            number(2),
            number(3),
            number(4),
            number(5)
        ),
        "{context}: the counts of {row}"
    );
    assert_eq!(
        (hsp.query_length as i64, hsp.subject_length as i64),
        (number(6), number(7)),
        "{context}: the lengths of {row}"
    );
    assert_eq!(
        (
            hsp.q_start as i64,
            hsp.q_end as i64,
            hsp.s_start as i64,
            hsp.s_end as i64
        ),
        (number(8), number(9), number(10), number(11)),
        "{context}: the coordinates of {row}"
    );
    // A frame exists where the program translates; the columns print a number for the others.
    if let Some(frame) = hsp.query_frame {
        assert_eq!(i64::from(frame), number(12), "{context}: qframe of {row}");
    }
    if let Some(frame) = hsp.subject_frame {
        assert_eq!(i64::from(frame), number(13), "{context}: sframe of {row}");
    }
    let strand = match hsp.subject_strand {
        Some(Strand::Plus) => "plus",
        Some(Strand::Minus) => "minus",
        None => "N/A",
    };
    assert_eq!(strand, fields[14], "{context}: sstrand of {row}");
    assert_eq!(
        i64::from(hsp.raw_score),
        number(15),
        "{context}: score of {row}"
    );
    // The reports cut these to a few digits (`report::tabular`); a bit score in (99.9, 100) is
    // NCBI's ` 99` (`report::outfmt6::format_bitscore_ncbi`).
    let bits: f64 = fields[16].trim_start().parse().unwrap();
    assert!(
        (hsp.bit_score - bits).abs() <= 1.0 + hsp.bit_score / 1000.0,
        "{context}: bitscore of {row}: {}",
        hsp.bit_score
    );
    let evalue: f64 = fields[17].parse().unwrap();
    if evalue == 0.0 {
        assert!(hsp.e_value < 1e-179, "{context}: evalue of {row}");
    } else {
        let ratio = hsp.e_value / evalue;
        assert!(
            (0.5..=1.5).contains(&ratio),
            "{context}: evalue of {row}: {}",
            hsp.e_value
        );
    }
}

/// The letters of a row of an alignment, without its gaps, in upper case.
fn letters(row: &str) -> Vec<u8> {
    row.bytes()
        .filter(|&byte| byte != b'-')
        .map(|byte| byte.to_ascii_uppercase())
        .collect()
}

/// The reverse complement of nucleotide letters of the test fixtures, in upper case.
fn reverse_complement(letters: &[u8]) -> Vec<u8> {
    letters
        .iter()
        .rev()
        .map(|&letter| match letter.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

/// The intervals of a record against the letters of its rows: `query_range` and `subject_range`
/// hold the letters of the rows on the record's plus strand, and three letters of a translated
/// sequence hold one of its row.
fn check_ranges(
    context: &str,
    program: Program,
    hsp: &HspRecord,
    query: &FastaRecord,
    subject: &FastaRecord,
) {
    let (query_row, subject_row) = (
        letters(hsp.query_aligned.as_deref().expect("a query row")),
        letters(hsp.subject_aligned.as_deref().expect("a subject row")),
    );
    let upper = |record: &FastaRecord, range: std::ops::Range<usize>| -> Vec<u8> {
        record.seq()[range].to_ascii_uppercase()
    };
    let (query_range, subject_range) = (hsp.query_range(), hsp.subject_range());
    assert_eq!(query_range.end, hsp.q_start.max(hsp.q_end), "{context}");
    assert_eq!(subject_range.start + 1, hsp.s_start.min(hsp.s_end));
    match hsp.query_frame {
        Some(_) => assert_eq!(query_range.len(), 3 * query_row.len(), "{context}"),
        None => assert_eq!(upper(query, query_range), query_row, "{context}"),
    }
    match (hsp.subject_frame, hsp.subject_strand) {
        (Some(_), _) => assert_eq!(subject_range.len(), 3 * subject_row.len(), "{context}"),
        (None, Some(Strand::Minus)) => assert_eq!(
            reverse_complement(&upper(subject, subject_range)),
            subject_row,
            "{context}"
        ),
        (None, _) => assert_eq!(upper(subject, subject_range), subject_row, "{context}"),
    }
    // Which rows have frames and strands.
    let translated_query = matches!(program, Program::Blastx | Program::Tblastx);
    let translated_subject = matches!(program, Program::Tblastn | Program::Tblastx);
    assert_eq!(hsp.query_frame.is_some(), translated_query, "{context}");
    assert_eq!(hsp.subject_frame.is_some(), translated_subject, "{context}");
    let protein_query = matches!(
        program,
        Program::Blastp | Program::Psiblast | Program::Deltablast | Program::Tblastn
    );
    let protein_subject = matches!(
        program,
        Program::Blastp | Program::Psiblast | Program::Deltablast | Program::Blastx
    );
    assert_eq!(hsp.query_strand.is_none(), protein_query, "{context}");
    assert_eq!(hsp.subject_strand.is_none(), protein_subject, "{context}");
    if let Some(strand) = hsp.query_strand {
        assert_eq!(
            strand == Strand::Minus,
            hsp.q_start > hsp.q_end,
            "{context}"
        );
    }
}

// Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
/// A protein, and a nucleotide sequence that translates to it.
const PROTEIN: &str = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";
const NUCLEOTIDE: &str = "ATGAAAACCGCGTATATTGCGAAACAGCGCCAGATTAGCTTTGTGAAAAGCCATTTTAGCCGCCAGCTG\
                          GAAGAACGCCTGGGCCTGATTGAAGTGCAGGCGCCGATTCTGAGCCGCGTGGGCGATGGCACCCAGGAT\
                          AACCTGAGCGGCGCGGAAAAAGCGGTGCAGGTGAAAGTGAAAGCGCTGCCGGATGCGCAG";

/// The letters that `program` reads for the input of `role`.
fn letters_of(program: Program, role: Role) -> &'static str {
    match (program, role) {
        (Program::Blastp | Program::Psiblast | Program::Deltablast, _)
        | (Program::Blastx, Role::Subject)
        | (Program::Tblastn, Role::Query) => PROTEIN,
        _ => NUCLEOTIDE,
    }
}

/// The search of `case` with its options as written, `formats` asked for, from `query_bytes`.
fn search_case(case: &Case, query_bytes: &[u8], subject_bytes: &[u8], formats: &[&str]) -> Outcome {
    let queries = read_fasta(case.program, Role::Query, query_bytes).expect("query records");
    let subjects = read_fasta(case.program, Role::Subject, subject_bytes).expect("subject records");
    let search = validate(case.program, case.options).expect("the options of the case");
    run_collect(&search, Inputs::new(&queries, &subjects), formats)
        .unwrap_or_else(|error| panic!("{} {:?}: {error}", case.program, case.options))
}

#[test]
fn the_typed_values_are_the_columns_of_the_tabular_report() {
    let mut programs = std::collections::HashSet::new();
    for case in CASES.iter().chain(RANGE_CASES) {
        let context = format!("{} {:?}", case.program, case.options);
        let query_bytes = std::fs::read(fixture(case.query)).expect("query fixture");
        let subject_bytes = std::fs::read(fixture(case.subject)).expect("subject fixture");
        let outcome = search_case(case, &query_bytes, &subject_bytes, &[COLUMNS]);
        // Every case but the warnings case, whose query is no nucleotide sequence.
        assert_eq!(
            outcome.hsps.is_empty(),
            std::ptr::eq(case, &CASES[WARNINGS_CASE]),
            "{context}: the case's hits"
        );
        let report = &outcome.reports[0];
        assert_eq!(
            rows(&report.bytes).len(),
            outcome.hsps.len(),
            "{context}: rows"
        );
        // The records with their records' letters: the whole records, as the reports count them.
        let queries = read_fasta(case.program, Role::Query, &query_bytes).unwrap();
        let subjects = read_fasta(case.program, Role::Subject, &subject_bytes).unwrap();
        for hsp in &outcome.hsps {
            let row = report.spans[hsp.index]
                .clone()
                .unwrap_or_else(|| panic!("{context}: HSP {} has no row", hsp.index));
            check_columns(&context, hsp, &report.bytes[row]);
            check_ranges(
                &context,
                case.program,
                hsp,
                &queries[hsp.q_idx],
                &subjects[hsp.s_idx],
            );
        }
        programs.insert(case.program);
    }
    assert_eq!(
        programs.len(),
        subject_programs().count(),
        "every program with subject records is a case"
    );
}

/// The programs that search subject records: all but those of a profile database.
fn subject_programs() -> impl Iterator<Item = Program> {
    Program::ALL
        .iter()
        .copied()
        .filter(|program| !matches!(program, Program::Rpsblast | Program::Rpstblastn))
}

/// `<Statistics_NAME>value` of an `Iteration` of outfmt 5.
fn statistic(iteration: &str, name: &str) -> f64 {
    let open = format!("<Statistics_{name}>");
    let start = iteration.find(&open).expect("the statistic") + open.len();
    let end = start + iteration[start..].find('<').unwrap();
    iteration[start..end].parse().unwrap()
}

/// Each query's statistics against the `Statistics` of its `Iteration`, the first `iterations`
/// of the report being those of `searched`, in order; a query without a valid context prints -1.
pub(crate) fn check_statistics(context: &str, outcome: &Outcome, xml: &str, searched: &[usize]) {
    let iterations: Vec<&str> = xml.split("<Iteration>").skip(1).collect();
    assert_eq!(iterations.len(), searched.len(), "{context}: iterations");
    for (iteration, &query) in iterations.iter().zip(searched) {
        let close = |value: f64, name: &str| {
            let printed = statistic(iteration, name);
            assert!(
                (value - printed).abs() <= value.abs() * 1e-4,
                "{context}: query {query}: {name}: {value} and {printed}"
            );
        };
        match outcome.query_stats[query] {
            Some(stats) => {
                assert_eq!(
                    f64::from(stats.hsp_len),
                    statistic(iteration, "hsp-len"),
                    "{context}: query {query}"
                );
                close(stats.eff_space as f64, "eff-space");
                close(stats.lambda, "lambda");
                close(stats.kappa, "kappa");
                close(stats.entropy, "entropy");
            }
            None => assert_eq!(
                statistic(iteration, "kappa"),
                -1.0,
                "{context}: query {query}"
            ),
        }
    }
}

/// The command line's outfmt 5 report of `case`.
fn xml_report(case: &Case, query: &Path, subject: &Path) -> String {
    String::from_utf8(cli(case, query, subject, "5").0).unwrap()
}

#[test]
fn the_statistics_are_those_of_the_xml_report() {
    // LOSAT's psiblast writes no outfmt 5.
    let cases = CASES.iter().chain(RANGE_CASES);
    for case in cases.filter(|case| case.program != Program::Psiblast) {
        let context = format!("{} {:?}", case.program, case.options);
        let query_bytes = std::fs::read(fixture(case.query)).expect("query fixture");
        let subject_bytes = std::fs::read(fixture(case.subject)).expect("subject fixture");
        let queries = read_fasta(case.program, Role::Query, &query_bytes).unwrap();
        let typed = search_case(case, &query_bytes, &subject_bytes, &["6"]);
        assert_eq!(typed.query_stats.len(), queries.len(), "{context}");
        let xml = xml_report(case, &fixture(case.query), &fixture(case.subject));
        // deltablast's round 1 has a result, an `Iteration`, for each subject record.
        let results = match case.program {
            Program::Deltablast => read_fasta(case.program, Role::Subject, &subject_bytes)
                .unwrap()
                .len(),
            _ => 1,
        };
        let searched: Vec<usize> = (0..queries.len())
            .flat_map(|query| vec![query; results])
            .collect();
        check_statistics(&context, &typed, &xml, &searched);
        assert!(
            typed.query_stats.iter().any(Option::is_some),
            "{context}: a query with statistics"
        );
    }
}

#[test]
fn a_run_of_batches_numbers_the_statistics_by_query() {
    // Copies of a query file past NCBI's batch size: each program searches the batches apart, and
    // every copy of a query has the numbers of the first.
    let blastn = Case {
        program: Program::Blastn,
        query: "small_test.fasta",
        subject: "small_test.fasta",
        options: &["-task", "blastn"],
        formats: &[],
    };
    let blastp = Case {
        program: Program::Blastp,
        query: "outfmt0/e2e_many_query.faa",
        subject: "outfmt0/e2e_many_query.faa",
        options: &[],
        formats: &[],
    };
    for (case, copies) in [
        (&blastn, 20),
        // Past two of BLASTP's query blocks (`LOSAT_X_BPQBLOCK`, 50,000 letters).
        (&blastp, 600),
        (&CASES[3], 200),
        (&CASES[4], 100),
        (&CASES[5], 2),
    ] {
        let context = format!("{} {:?}", case.program, case.options);
        let once = std::fs::read(fixture(case.query)).expect("query fixture");
        let copied = once.repeat(copies);
        let subject_bytes = std::fs::read(fixture(case.subject)).expect("subject fixture");
        let queries = read_fasta(case.program, Role::Query, &copied).unwrap();
        let typed = search_case(case, &copied, &subject_bytes, &["6"]);
        let path = temp_path("copies.fa");
        std::fs::write(&path, &copied).unwrap();
        let xml = xml_report(case, &path, &fixture(case.subject));
        let _ = std::fs::remove_file(&path);
        let searched: Vec<usize> = (0..queries.len()).collect();
        check_statistics(&context, &typed, &xml, &searched);
        let per_copy = queries.len() / copies;
        for (query, stats) in typed.query_stats.iter().enumerate() {
            assert_eq!(*stats, typed.query_stats[query % per_copy], "{context}");
        }
        assert!(typed.query_stats[0].is_some(), "{context}");
    }
}

#[test]
fn a_query_without_a_valid_context_or_a_search_has_no_statistics() {
    let good = "ACGTTGCAAGGCTTAACCGGATATCGCGTACGATCGATTAGCTAGGATCTTAGGCTAACGTGCCATATTAGC\
                GGCATTCGATCGGATTACAGGCATCGATCGGCTAAGCTTAGGCATTCAGGCATTAGCGCATATCGATTAGGC";
    let fasta = format!(">tiny\nACG\n>good\n{good}\n>all_n\n{}\n", "N".repeat(150));
    let queries = read_fasta(Program::Blastn, Role::Query, fasta.as_bytes()).unwrap();
    let subject = format!(">s\n{good}\n");
    let subjects = read_fasta(Program::Blastn, Role::Subject, subject.as_bytes()).unwrap();
    let search = validate(Program::Blastn, &["-task", "blastn"]).unwrap();
    let outcome = run_collect(&search, Inputs::new(&queries, &subjects), &["6"]).unwrap();
    assert!(outcome.query_stats[1].is_some());
    assert_eq!(outcome.query_stats[2], None);
    // The query before the `-query_loc` interval is not searched and keeps its place.
    let search = validate(Program::Blastn, &["-task", "blastn", "-query_loc", "5-120"]).unwrap();
    let outcome = run_collect(&search, Inputs::new(&queries, &subjects), &["6"]).unwrap();
    assert_eq!(outcome.query_stats.len(), 3);
    assert_eq!(outcome.query_stats[0], None);
    assert!(outcome.query_stats[1].is_some());
    assert_eq!(outcome.query_stats[2], None);
    assert!(!outcome.hsps.is_empty());
    assert!(outcome.hsps.iter().all(|hsp| hsp.q_idx == 1));
}

#[test]
fn the_records_and_the_statistics_change_nothing_at_the_edges_of_the_inputs() {
    // `run_collect` asks each program for its hit list and the query statistics, `run` for
    // neither: without records, without residues, or with one of them missing, both give the
    // same reports and diagnostics, or the same error.
    for program in subject_programs() {
        let inputs = |role: Role| -> Vec<Vec<FastaRecord>> {
            let letters = letters_of(program, role);
            [
                String::new(),
                ">empty\n".to_string(),
                format!(">good\n{letters}\n"),
                format!(">empty\n>good\n{letters}\n>empty2\n"),
            ]
            .iter()
            .map(|fasta| read_fasta(program, role, fasta.as_bytes()).unwrap())
            .collect()
        };
        let search = validate(program, &search_options(program, &[])).unwrap();
        let formats = ["6", "0"];
        for query in &inputs(Role::Query) {
            for subject in &inputs(Role::Subject) {
                let inputs = Inputs::new(query, subject);
                let context = format!("{program}: {} {}", query.len(), subject.len());
                let collected = run_collect(&search, inputs, &formats);
                let (mut tabular, mut pairwise, mut diagnostics) =
                    (Vec::new(), Vec::new(), Vec::new());
                let written = run(
                    &search,
                    inputs,
                    &mut [("6", &mut tabular), ("0", &mut pairwise)],
                    &mut diagnostics,
                );
                match (collected, written) {
                    (Ok(outcome), Ok(())) => {
                        assert!(outcome.reports[0].bytes == tabular, "{context}");
                        assert!(outcome.reports[1].bytes == pairwise, "{context}");
                        assert_eq!(outcome.diagnostics, diagnostics, "{context}");
                        assert_eq!(outcome.query_stats.len(), query.len(), "{context}");
                    }
                    (Err(collected), Err(written)) => assert_eq!(collected, written, "{context}"),
                    other => panic!("{context}: {other:?}"),
                }
            }
        }
    }
}

/// The batches of `case` one after the other against the whole search, and how many there are.
fn check_batches(case: &Case, query_bytes: &[u8], subject_bytes: &[u8]) -> usize {
    let context = format!("{} {:?}", case.program, case.options);
    let whole = search_case(case, query_bytes, subject_bytes, &["6"]);
    let queries = read_fasta(case.program, Role::Query, query_bytes).unwrap();
    let subjects = read_fasta(case.program, Role::Subject, subject_bytes).unwrap();
    let search = validate(case.program, case.options).unwrap();
    let batches = run_batches(&search, Inputs::new(&queries, &subjects)).unwrap();
    assert_eq!(batches.query_count(), queries.len(), "{context}");
    let (mut hsps, mut stats, mut rounds, mut diagnostics) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut messages = Vec::new();
    let mut count = 0;
    for batch in batches {
        let batch = batch.unwrap_or_else(|error| panic!("{context}: {error}"));
        assert_eq!(batch.query_indices.start, stats.len(), "{context}");
        assert_eq!(
            batch.query_stats.len(),
            batch.query_indices.len(),
            "{context}"
        );
        assert_eq!(batch.rounds.len(), batch.query_indices.len(), "{context}");
        // The views of a batch number the queries as the inputs do.
        for (query, view) in batch.query_indices.clone().zip(batch.queries()) {
            assert_eq!(view.q_idx, query, "{context}");
            assert!(view.hsps.iter().all(|hsp| hsp.q_idx == query), "{context}");
        }
        hsps.extend(batch.hsps);
        stats.extend(batch.query_stats);
        rounds.extend(batch.rounds);
        messages.extend(batch.query_messages);
        diagnostics.extend(batch.diagnostics);
        count += 1;
    }
    assert_eq!(stats.len(), queries.len(), "{context}: every query");
    assert_eq!(messages, whole.query_messages, "{context}: the messages");
    assert!(hsps == whole.hsps, "{context}: the records");
    assert_eq!(stats, whole.query_stats, "{context}: the statistics");
    assert_eq!(rounds, whole.rounds, "{context}: the rounds");
    assert_eq!(
        String::from_utf8_lossy(&diagnostics),
        String::from_utf8_lossy(&whole.diagnostics),
        "{context}: the diagnostics"
    );
    count
}

#[test]
fn the_batches_one_after_the_other_are_the_whole_search() {
    for case in CASES.iter().chain(RANGE_CASES) {
        let query_bytes = std::fs::read(fixture(case.query)).expect("query fixture");
        let subject_bytes = std::fs::read(fixture(case.subject)).expect("subject fixture");
        check_batches(case, &query_bytes, &subject_bytes);
    }
    // Copies of a query file past NCBI's batch size.
    let blastn = Case {
        program: Program::Blastn,
        query: "small_test.fasta",
        subject: "small_test.fasta",
        options: &["-task", "blastn"],
        formats: &[],
    };
    let blastp = Case {
        program: Program::Blastp,
        query: "outfmt0/e2e_many_query.faa",
        subject: "outfmt0/e2e_many_query.faa",
        options: &[],
        formats: &[],
    };
    for (case, copies) in [
        (&blastn, 20),
        (&blastp, 60),
        (&CASES[3], 200),
        (&CASES[4], 100),
        (&CASES[5], 2),
        // Two queries of two rounds each: a batch per query, its rounds in it.
        (&CASES[ROUNDS_CASE], 2),
    ] {
        let once = std::fs::read(fixture(case.query)).expect("query fixture");
        let subject_bytes = std::fs::read(fixture(case.subject)).expect("subject fixture");
        let count = check_batches(case, &once.repeat(copies), &subject_bytes);
        assert!(count > 1, "{} batches of {}", count, case.program);
    }
}

/// The batches of one call at 2 threads, one after the other: the whole search's records
/// (`check_batches`, several batches of each program), whose tabular report is the command line's
/// of the same threads.
#[test]
fn the_batches_at_two_threads_are_the_whole_search_and_the_command_lines() {
    let with_threads = |case: &Case| -> Case {
        let mut options = case.options.to_vec();
        if !options.contains(&"-num_threads") {
            options.extend(["-num_threads", "2"]);
        }
        Case {
            program: case.program,
            query: case.query,
            subject: case.subject,
            options: Box::leak(options.into_boxed_slice()),
            formats: &[],
        }
    };
    let blastn = Case {
        program: Program::Blastn,
        query: "small_test.fasta",
        subject: "small_test.fasta",
        options: &["-task", "blastn"],
        formats: &[],
    };
    let blastp = Case {
        program: Program::Blastp,
        query: "outfmt0/e2e_many_query.faa",
        subject: "outfmt0/e2e_many_query.faa",
        options: &[],
        formats: &[],
    };
    for (case, copies) in [
        (&blastn, 20),
        (&blastp, 60),
        (&CASES[3], 200),
        (&CASES[4], 100),
        (&CASES[5], 2),
        (&CASES[ROUNDS_CASE], 2),
    ] {
        let case = with_threads(case);
        let query_bytes = std::fs::read(fixture(case.query))
            .expect("query fixture")
            .repeat(copies);
        let subject = fixture(case.subject);
        let subject_bytes = std::fs::read(&subject).expect("subject fixture");
        let count = check_batches(&case, &query_bytes, &subject_bytes);
        assert!(count > 1, "{} batches of {}", count, case.program);
        let query = temp_path("two_threads_query.fasta");
        std::fs::write(&query, &query_bytes).expect("the query file");
        let (cli_report, _) = cli(&case, &query, &subject, "6");
        let _ = std::fs::remove_file(&query);
        let whole = search_case(&case, &query_bytes, &subject_bytes, &["6"]);
        assert!(
            whole.reports[0].bytes == cli_report,
            "{} {:?}: the command line's report",
            case.program,
            case.options
        );
    }
}

#[test]
fn the_messages_of_the_run_come_once_with_the_first_batch() {
    // `-max_target_seqs 1` has a warning of the run, a subject without residues another.
    for program in subject_programs() {
        let options = search_options(program, &["-max_target_seqs", "1"]).leak();
        let case = Case {
            program,
            query: "",
            subject: "",
            options,
            formats: &[],
        };
        // A query longer than each program's batch size, twice, and one without residues
        // (with psiblast and deltablast, that one and the next are a batch that `CPsiBlast` does
        // not take).
        let letters = letters_of(program, Role::Query);
        let long = letters.repeat(25_000 / letters.len());
        let empty = if matches!(program, Program::Psiblast | Program::Deltablast) {
            ""
        } else {
            ">q3\n"
        };
        let query = format!(">q1\n{long}\n>q2\n{long}\n{empty}>q4\n{letters}\n");
        let letters = letters_of(program, Role::Subject);
        let subject = format!(">s1\n{letters}\n>empty\n");
        let batches = check_batches(&case, query.as_bytes(), subject.as_bytes());
        assert!(batches > 1, "{program}: {batches} batches");
        // The check above compared them with the search of all queries; they are there.
        let whole = search_case(&case, query.as_bytes(), subject.as_bytes(), &["6"]);
        let text = String::from_utf8_lossy(&whole.diagnostics).into_owned();
        assert_eq!(
            text.matches("Subject sequence contains no data").count(),
            1,
            "{program}: {text}"
        );
    }
}

#[test]
fn a_caller_stops_between_batches() {
    let case = &CASES[3];
    let once = std::fs::read(fixture(case.query)).expect("query fixture");
    let copied = once.repeat(200);
    let queries = read_fasta(case.program, Role::Query, &copied).unwrap();
    let subject_bytes = std::fs::read(fixture(case.subject)).expect("subject fixture");
    let subjects = read_fasta(case.program, Role::Subject, &subject_bytes).unwrap();
    let search = validate(case.program, case.options).unwrap();
    let mut batches = run_batches(&search, Inputs::new(&queries, &subjects)).unwrap();
    let first = batches.next().unwrap().unwrap();
    assert!(first.query_indices.end < batches.query_count());
    drop(batches);
    let whole = search_case(case, &copied, &subject_bytes, &["6"]);
    assert_eq!(first.hsps[..], whole.hsps[..first.hsps.len()]);
}

#[test]
fn the_views_hold_each_query_and_each_pair_together() {
    let mut pairs_seen = 0;
    for case in CASES.iter().chain(RANGE_CASES) {
        let context = format!("{} {:?}", case.program, case.options);
        let query_bytes = std::fs::read(fixture(case.query)).expect("query fixture");
        let subject_bytes = std::fs::read(fixture(case.subject)).expect("subject fixture");
        let outcome = search_case(case, &query_bytes, &subject_bytes, &["6"]);
        assert_eq!(outcome.queries().count(), outcome.query_stats.len());
        let mut seen = 0;
        let mut pairs = std::collections::HashSet::new();
        let mut first_rounds = std::collections::HashSet::new();
        for (q_idx, query) in outcome.queries().enumerate() {
            assert_eq!(query.q_idx, q_idx, "{context}");
            assert_eq!(
                query.stats,
                outcome.query_stats[q_idx].as_ref(),
                "{context}"
            );
            assert_eq!(query.round, None, "{context}");
            assert_eq!(outcome.query(q_idx), Some(query), "{context}");
            for subject in query.subjects() {
                // A pair is one run of the hit list in each round: it comes once a round.
                assert!(
                    pairs.insert((q_idx, subject.s_idx, subject.round)),
                    "{context}"
                );
                if first_rounds.insert((q_idx, subject.s_idx)) {
                    assert_eq!(query.subject(subject.s_idx), Some(subject), "{context}");
                }
                for hsp in subject.hsps {
                    assert_eq!(
                        (hsp.q_idx, hsp.s_idx, hsp.round),
                        (q_idx, subject.s_idx, subject.round),
                        "{context}"
                    );
                    assert_eq!(hsp.index, seen, "{context}: in the order of the hit list");
                    seen += 1;
                }
            }
            // The rounds of the query: its HSPs round by round, each with its statistics.
            let rounds = &outcome.rounds[q_idx];
            assert_eq!(rounds.stats[0], outcome.query_stats[q_idx], "{context}");
            let views: Vec<_> = query.rounds().collect();
            assert_eq!(views.len(), rounds.stats.len(), "{context}");
            let mut held = Vec::new();
            for (offset, view) in views.iter().enumerate() {
                let round = offset as u32 + 1;
                assert_eq!(view.round, Some(round), "{context}");
                assert_eq!(view.stats, rounds.stats[offset].as_ref(), "{context}");
                assert!(view.hsps.iter().all(|hsp| hsp.round == round), "{context}");
                assert_eq!(view.rounds().collect::<Vec<_>>(), [*view], "{context}");
                held.extend_from_slice(view.hsps);
            }
            assert!(held == query.hsps, "{context}: the rounds hold every HSP");
        }
        assert_eq!(seen, outcome.hsps.len(), "{context}: every HSP");
        assert_eq!(outcome.query(outcome.query_stats.len()), None);
        pairs_seen += pairs.len();
    }
    assert!(pairs_seen > 0);
}

#[test]
fn parsed_ids_show_as_on_the_command_line() {
    for program in [
        Program::Blastn,
        Program::Blastp,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
        Program::Psiblast,
    ] {
        let query = format!(
            ">gb|AB000001.1| a query\n{0}\n>lcl|mine a second query\n{0}\n",
            letters_of(program, Role::Query)
        );
        let subject = format!(
            ">sp|P69905.2|HBA_HUMAN a subject\n{0}\n>gnl|db|42 a second subject\n{0}\n",
            letters_of(program, Role::Subject)
        );
        let (query_path, subject_path) = (temp_path("ids_q.fa"), temp_path("ids_s.fa"));
        std::fs::write(&query_path, &query).unwrap();
        std::fs::write(&subject_path, &subject).unwrap();
        let options: &'static [&'static str] = &["-parse_deflines"];
        let case = Case {
            program,
            query: "",
            subject: "",
            options,
            formats: &[],
        };
        let search = validate(program, options).unwrap();
        let (queries, subjects) =
            read_inputs(&search, query.as_bytes(), subject.as_bytes()).unwrap();
        let inputs = Inputs::new(&queries, &subjects)
            .named(query_path.to_str().unwrap(), subject_path.to_str().unwrap());
        let formats = ["6", "0", "7"];
        let outcome = run_collect(&search, inputs, &formats).unwrap();
        // The ids of the records are those of the default report's columns.
        let (ids, _) = cli(&case, &query_path, &subject_path, "6 qaccver saccver");
        let ids: Vec<String> = String::from_utf8(ids)
            .unwrap()
            .lines()
            .map(str::to_owned)
            .collect();
        let shown: Vec<String> = outcome
            .hsps
            .iter()
            .map(|hsp| {
                let (query, subject) = (hsp.query_id.to_str(), hsp.subject_id.to_str());
                format!("{}\t{}", query.unwrap(), subject.unwrap())
            })
            .collect();
        assert_eq!(shown, ids, "{program:?}");
        for (position, outfmt) in formats.iter().enumerate() {
            let (bytes, _) = cli(&case, &query_path, &subject_path, outfmt);
            assert!(
                outcome.reports[position].bytes == bytes,
                "{program} -outfmt {outfmt}\n--- api\n{}\n--- cli\n{}",
                String::from_utf8_lossy(&outcome.reports[position].bytes),
                String::from_utf8_lossy(&bytes)
            );
        }
        assert!(!outcome.hsps.is_empty(), "{program}");
        // The records of `read_fasta` have no ids to show.
        let (plain_queries, plain_subjects) = (
            read_fasta(program, Role::Query, query.as_bytes()).unwrap(),
            read_fasta(program, Role::Subject, subject.as_bytes()).unwrap(),
        );
        let plain = Inputs::new(&plain_queries, &plain_subjects);
        let error = run_collect(&search, plain, &["6"]).unwrap_err();
        assert!(matches!(error, Error::Argv(_)), "{error}");
        assert!(run_batches(&search, plain).is_err());
        let _ = std::fs::remove_file(&query_path);
        let _ = std::fs::remove_file(&subject_path);
    }
}

/// Line RG-XT item X7-6: a `-parse_deflines` query whose Seq-id a subject record holds with other
/// contents (the x76 fixtures: blastp's and psiblast's `lcl|kco1`, blastx's `lcl|kcd8`, which NCBI
/// finds as the subject; rows `db.x76.{blastp,psiblast}.own_lcl.p2.*` and
/// `db.x76.blastx.disp.p1.f6`). The records of
/// `read_input_records` keep the ids of their reading, and their search resolves the find as the
/// command line does (BLASTP and BLASTX find none: each hit is the subject's own record, in the
/// pairwise report too): its reports are the command line's. `read_inputs`, whose records leave
/// those ids, refuses PSIBLAST's query, and so does a search of `read_input_records`' fields without
/// them, where their subjects find it (where the search meets the query, line RG-XT item
/// lib-refusal-order-fmt); with subjects of another reading that do not, the search is the
/// command line's of those subjects. BLASTP's and BLASTX's queries are refused nowhere: every
/// reading gives the command line's reports.
#[test]
fn a_subject_found_as_a_query_is_resolved_as_the_command_line() {
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/x76")
            .join(name)
    };
    let options: &'static [&'static str] = &["-evalue", "1e-10", "-parse_deflines"];
    for (program, query, id, formats) in [
        (
            Program::Blastp,
            "qpp_own_lcl_2.faa",
            "lcl|kco1",
            &["6", "0"][..],
        ),
        (
            Program::Blastx,
            "qpn_disp_1.fna",
            "lcl|kcd8",
            &["6", "0"][..],
        ),
        (
            Program::Psiblast,
            "qpp_own_lcl_2.faa",
            "lcl|kco1",
            &["6", "0"][..],
        ),
    ] {
        let case = Case {
            program,
            query: "",
            subject: "",
            options,
            formats: &[],
        };
        let (query_path, subject_path) = (fixture(query), fixture("kcp.fa"));
        let (query_bytes, subject_bytes) = (
            std::fs::read(&query_path).unwrap(),
            std::fs::read(&subject_path).unwrap(),
        );
        let search = validate(program, options).unwrap();
        let names = (query_path.to_str().unwrap(), subject_path.to_str().unwrap());
        // (a) The records with the ids of their reading: the command line's reports, each format
        // in a call of its own as each is a run of the command line (a call's reports check a
        // find together: psiblast's table beside its pairwise report keeps LOSAT's refusal).
        let records = read_input_records(&search, &query_bytes, &subject_bytes).unwrap();
        for outfmt in formats {
            let outcome = run_collect(&search, records.inputs().named(names.0, names.1), &[outfmt])
                .unwrap_or_else(|error| panic!("{program} -outfmt {outfmt}: {error}"));
            let (bytes, _) = cli(&case, &query_path, &subject_path, outfmt);
            assert!(
                outcome.reports[0].bytes == bytes,
                "{program} -outfmt {outfmt}\n--- api\n{}\n--- cli\n{}",
                String::from_utf8_lossy(&outcome.reports[0].bytes),
                String::from_utf8_lossy(&bytes)
            );
            assert!(!outcome.hsps.is_empty(), "{program} -outfmt {outfmt}");
        }
        let read = read_inputs(&search, &query_bytes, &subject_bytes);
        let lost = Inputs::new(&records.query, &records.subject).named(names.0, names.1);
        if matches!(program, Program::Blastp | Program::Blastx) {
            // (b), (c) The records of `read_inputs`, and the fields of the records without their
            // reading's ids: the command line's reports.
            let (queries, subjects) = read.unwrap_or_else(|error| panic!("{program}: {error}"));
            let of_read = Inputs::new(&queries, &subjects).named(names.0, names.1);
            for (reading, inputs) in [("read_inputs", of_read), ("the fields", lost)] {
                for outfmt in formats {
                    let context = format!("{program} {reading} -outfmt {outfmt}");
                    let outcome = run_collect(&search, inputs, &[outfmt])
                        .unwrap_or_else(|error| panic!("{context}: {error}"));
                    let (bytes, _) = cli(&case, &query_path, &subject_path, outfmt);
                    assert!(
                        outcome.reports[0].bytes == bytes,
                        "{context}\n--- api\n{}\n--- cli\n{}",
                        String::from_utf8_lossy(&outcome.reports[0].bytes),
                        String::from_utf8_lossy(&bytes)
                    );
                }
                assert_eq!(batches_error(&search, inputs), None, "{program} {reading}");
            }
        } else {
            // (b) `read_inputs` refuses the query, in the words of LOSAT's refusal.
            let refused = read.unwrap_err();
            assert!(matches!(refused, Error::Input(_)), "{program}: {refused}");
            let words = format!("a query and a subject record have the Seq-id {id} under");
            assert!(refused.to_string().contains(&words), "{program}: {refused}");
            // (c) The fields of the records without their reading's ids: the same refusal, where
            // the search meets the query (`Error::Search`, as a reader's error that it meets).
            let error = run_collect(&search, lost, formats).unwrap_err();
            assert!(matches!(error, Error::Search(_)), "{program}: {error}");
            assert_eq!(error.to_string(), refused.to_string(), "{program}");
            assert_eq!(batches_error(&search, lost), Some(error), "{program}");
        }
        // (d) Subjects of another reading that do not find the query: no refusal, the command
        // line's reports of those subjects.
        let others: String = std::str::from_utf8(&subject_bytes)
            .unwrap()
            .split('>')
            .skip(1)
            .filter(|record| !record.lines().next().unwrap().contains(&id[4..]))
            .map(|record| format!(">{record}"))
            .collect();
        assert!(others.len() < subject_bytes.len(), "{program}");
        let others_path = temp_path("x76_others.fa");
        std::fs::write(&others_path, &others).unwrap();
        let (_, other_subjects) = read_inputs(&search, b"", others.as_bytes()).unwrap();
        let mixed = Inputs::new(&records.query, &other_subjects)
            .named(names.0, others_path.to_str().unwrap());
        let outcome = run_collect(&search, mixed, &["6"])
            .unwrap_or_else(|error| panic!("{program}: {error}"));
        let (bytes, _) = cli(&case, &query_path, &others_path, "6");
        assert!(
            outcome.reports[0].bytes == bytes,
            "{program} others\n--- api\n{}\n--- cli\n{}",
            String::from_utf8_lossy(&outcome.reports[0].bytes),
            String::from_utf8_lossy(&bytes)
        );
        let _ = std::fs::remove_file(&others_path);
    }
}

/// Line RG-XT item X7-6, fix round F2 of #1991 (review R-c2, F1): the HSP records of a `-subject`
/// record found as a query hold what the table's columns print for its rows, the found query's
/// length, identities and letters, as the command line's (rows `db.x76.blastp.own_lcl.p2.f*`,
/// `db.x76.blastp.weak_unver.p2.f6`, `db.x76.blastn.own_lcl.p2.f*`, `db.x76.tblastx.own_lcl.p2.f*`),
/// and so do those of a database sequence found as a query (rows `db.x72.bp.own_lcl.*`,
/// `db.x72.bn.own_lcl.*`, `db.x72.tx.own_lcl.*`; TBLASTN's id and length). BLASTN's, BLASTP's,
/// BLASTX's and TBLASTX's hold the record's own.
#[test]
fn the_records_of_a_subject_found_as_a_query_are_the_columns_of_its_rows() {
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/x76")
            .join(name)
    };
    let options: &'static [&'static str] = &["-evalue", "1e-10", "-parse_deflines"];
    for (program, query, subject) in [
        (Program::Blastp, "qpp_own_lcl_2.faa", "kcp.fa"),
        (Program::Blastp, "qpp_weak_unver_2.faa", "kcp.fa"),
        (Program::Blastn, "qnn_own_lcl_2.fna", "kcn.fa"),
        (Program::Tblastx, "qnn_own_lcl_2.fna", "kcn.fa"),
        (Program::Blastx, "qpn_own_lcl_1.fna", "kcp.fa"),
    ] {
        let case = Case {
            program,
            query: "",
            subject: "",
            options,
            formats: &[],
        };
        let context = format!("{program} {query}");
        let (query_path, subject_path) = (fixture(query), fixture(subject));
        let (query_bytes, subject_bytes) = (
            std::fs::read(&query_path).unwrap(),
            std::fs::read(&subject_path).unwrap(),
        );
        let search = validate(program, options).unwrap();
        let records = read_input_records(&search, &query_bytes, &subject_bytes).unwrap();
        let inputs = records
            .inputs()
            .named(query_path.to_str().unwrap(), subject_path.to_str().unwrap());
        let collect = |formats: &[&str]| {
            run_collect(&search, inputs, formats)
                .unwrap_or_else(|error| panic!("{context}: {error}"))
        };
        check_found_records(&context, collect, |outfmt| {
            cli(&case, &query_path, &subject_path, outfmt).0
        });
    }
    for (program, query, db) in [
        (
            Program::Blastp,
            "db_search/kb12c/qpp_own_lcl_2.faa",
            "db_search/kb12c/kcp",
        ),
        (
            Program::Blastn,
            "db_search/kb12c/qnn_own_lcl_2.fna",
            "db_search/kb12c/kcn",
        ),
        (
            Program::Tblastx,
            "db_search/kb12c/qnn_own_lcl_2.fna",
            "db_search/kb12c/kcn",
        ),
        (
            Program::Blastx,
            "db_search/x76/qpn_own_lcl_1.fna",
            "db_search/kb12c/kcp",
        ),
    ] {
        let case = DatabaseCase {
            program,
            query,
            db,
            options,
        };
        let context = format!("{program} {query} -db {db}");
        let (_, records, search) = case.read();
        let db = engine_tests(case.db);
        let query_name = engine_tests(case.query);
        let inputs = Inputs::database(&records, &db).named(&query_name, "ignored");
        let collect = |formats: &[&str]| {
            run_collect(&search, inputs, formats)
                .unwrap_or_else(|error| panic!("{context}: {error}"))
        };
        check_found_records(&context, collect, |outfmt| case.cli(outfmt));
    }
    // Fix round F3 (review RR-c3b, N7): TBLASTN's records of a database sequence found as a query
    // hold the found query's `saccver` and `slen`, as its table (whose letter columns NCBI refuses
    // for such a sequence) prints them, and BLASTX's the sequence's own (line RG-ID E3: the rows of
    // NCBI BLAST+ 2.17.0 for a query of another id, 2027-01-01); one cell per case.
    const IDS: &str = "6 qseqid sseqid saccver slen evalue bitscore";
    for (program, query, db, found) in [
        (
            Program::Blastx,
            "db_search/x76/qpn_own_lcl_1.fna",
            "db_search/kb12c/kcp",
            ("kco1", 120),
        ),
        (
            Program::Blastx,
            "db_search/x76/qpn_weak_pir_2.fna",
            "db_search/kb12c/kcp",
            ("KCPIR7", 120),
        ),
        (
            Program::Blastx,
            "db_search/x76/qpn_weak_unver_2.fna",
            "db_search/kb12c/kcp",
            ("KCW91004", 120),
        ),
        (
            Program::Tblastn,
            "db_search/x76/qnp_own_ref_1.faa",
            "db_search/kb12c/kcn",
            ("NM_912002.1", 121),
        ),
        (
            Program::Tblastn,
            "db_search/x76/qnp_weak_pir_2.faa",
            "db_search/kb12c/kcn",
            ("KCPIR7", 320),
        ),
    ] {
        let case = DatabaseCase {
            program,
            query,
            db,
            options,
        };
        let context = format!("{program} {query} -db {db}");
        let (_, records, search) = case.read();
        let db = engine_tests(case.db);
        let query_name = engine_tests(case.query);
        let inputs = Inputs::database(&records, &db).named(&query_name, "ignored");
        let outcome = run_collect(&search, inputs, &[IDS])
            .unwrap_or_else(|error| panic!("{context}: {error}"));
        let report = &outcome.reports[0];
        assert!(
            report.bytes == case.cli(IDS),
            "{context}\n--- api\n{}",
            String::from_utf8_lossy(&report.bytes)
        );
        assert!(!outcome.hsps.is_empty(), "{context}");
        for hsp in &outcome.hsps {
            let span = report.spans[hsp.index]
                .clone()
                .unwrap_or_else(|| panic!("{context}: HSP {} has no row", hsp.index));
            let row = std::str::from_utf8(&report.bytes[span]).unwrap().trim_end();
            let fields: Vec<&str> = row.split('\t').collect();
            assert_eq!(
                (hsp.subject_id.as_bytes(), hsp.subject_length as i64),
                (fields[2].as_bytes(), fields[3].parse::<i64>().unwrap()),
                "{context}: the subject of {row}"
            );
        }
        assert!(
            outcome.hsps.iter().any(|hsp| {
                (hsp.subject_id.as_bytes(), hsp.subject_length as i64)
                    == (found.0.as_bytes(), found.1)
            }),
            "{context}: no record of {found:?}"
        );
    }
}

/// The reports of a call of `COLUMNS` and `6 sseq` (`collect`) are the command line's (`cli`),
/// and its records are their rows, also those of a call of the default table alone, which reads
/// no letters (`the_records_of_a_subject_found_as_a_query_are_the_columns_of_its_rows`).
fn check_found_records(
    context: &str,
    collect: impl Fn(&[&str]) -> Outcome,
    cli: impl Fn(&str) -> Vec<u8>,
) {
    let outcome = collect(&[COLUMNS, "6 sseq"]);
    assert!(
        collect(&["6"]).hsps == outcome.hsps,
        "{context}: the records of -outfmt 6 alone"
    );
    for (at, outfmt) in [COLUMNS, "6 sseq"].into_iter().enumerate() {
        let bytes = cli(outfmt);
        assert!(
            outcome.reports[at].bytes == bytes,
            "{context} -outfmt {outfmt}\n--- api\n{}\n--- cli\n{}",
            String::from_utf8_lossy(&outcome.reports[at].bytes),
            String::from_utf8_lossy(&bytes)
        );
    }
    assert!(!outcome.hsps.is_empty(), "{context}");
    for hsp in &outcome.hsps {
        let row = |at: usize| {
            let report = &outcome.reports[at];
            let span = report.spans[hsp.index]
                .clone()
                .unwrap_or_else(|| panic!("{context}: HSP {} has no row", hsp.index));
            &report.bytes[span]
        };
        check_columns(context, hsp, row(0));
        let shown = std::str::from_utf8(row(1)).unwrap().trim_end();
        let aligned = hsp
            .subject_aligned
            .as_deref()
            .unwrap_or_else(|| panic!("{context}: HSP {} has no subject row", hsp.index));
        assert!(
            aligned.eq_ignore_ascii_case(shown),
            "{context}: sseq of HSP {}\n{aligned}\n{shown}",
            hsp.index
        );
    }
}

/// Line RG-XT item X7-6, fix round F2 of #1991 (review R-c, FINDING 1): a call of several formats
/// checks a `-subject` find with the reports of every format of the call, as the command line
/// checks it with its one format's. TBLASTN's `lcl|kcd8` (`qnp_disp_1.faa`), which
/// its table writes and its pairwise report refuses (the command line's `-outfmt 0`), is refused
/// in a call of the formats 6 and 0 in either order, in the words of that refusal: the table
/// first never lets the pairwise report write the subject's own record. (BLASTX, whose hits are
/// their own records, writes both: `a_subject_found_as_a_query_is_resolved_as_the_command_line`.)
#[test]
fn a_call_of_several_formats_checks_a_subject_find_with_every_format() {
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/x76")
            .join(name)
    };
    let options: &'static [&'static str] = &["-evalue", "1e-10", "-parse_deflines"];
    let (query_path, subject_path) = (fixture("qnp_disp_1.faa"), fixture("kcn.fa"));
    let names = (query_path.to_str().unwrap(), subject_path.to_str().unwrap());
    let cli = cli_output(
        "tblastn",
        &[
            &["-query", names.0, "-subject", names.1],
            options,
            &["-outfmt", "0"],
        ]
        .concat(),
    );
    assert!(
        !cli.status.success(),
        "tblastn -outfmt 0: {}",
        String::from_utf8_lossy(&cli.stderr)
    );
    let search = validate(Program::Tblastn, options).unwrap();
    let records = read_input_records(
        &search,
        &std::fs::read(&query_path).unwrap(),
        &std::fs::read(&subject_path).unwrap(),
    )
    .unwrap();
    for formats in [&["6", "0"][..], &["0", "6"][..]] {
        let error = run_collect(&search, records.inputs().named(names.0, names.1), formats)
            .err()
            .unwrap_or_else(|| panic!("tblastn {formats:?}: written"));
        assert!(
            cli.stderr
                .ends_with(&[b"Error: ", error.message(), b"\n"].concat()),
            "tblastn {formats:?}\n--- api\n{error}\n--- cli\n{}",
            String::from_utf8_lossy(&cli.stderr)
        );
    }
}

/// Line RG-XT item X7-6, fix round F4 of #1991 (review RR3-c, R3c-1), and item X7-2h step 3: a
/// call of several formats decides a `-subject` record found by its own id as a query format by
/// format (`query_bioseq::per_format`; docs/manual/src/refusals-edge-cases.md), so a call that
/// mixes the pairwise report with BLAST XML or a table writes each format as the command line and
/// a call of that format alone write it (it refused such a mix as a whole before step 3). The
/// fixtures: BLASTP's and BLASTN's `lcl|kco1`, found by its own id (rows
/// `db.x76.blastp.own_lcl.p2.*`, `db.x76.blastn.own_lcl.p2.*` of `tests/multi_format_diff.py`).
#[test]
fn a_call_of_several_formats_writes_a_subject_find_as_each_format_alone() {
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/x76")
            .join(name)
    };
    let options: &'static [&'static str] = &["-evalue", "1e-10", "-parse_deflines"];
    for (program, query, subject) in [
        (Program::Blastp, "qpp_own_lcl_2.faa", "kcp.fa"),
        (Program::Blastn, "qnn_own_lcl_2.fna", "kcn.fa"),
    ] {
        let case = Case {
            program,
            query: "",
            subject: "",
            options,
            formats: &[],
        };
        let (query_path, subject_path) = (fixture(query), fixture(subject));
        let search = validate(program, options).unwrap();
        let records = read_input_records(
            &search,
            &std::fs::read(&query_path).unwrap(),
            &std::fs::read(&subject_path).unwrap(),
        )
        .unwrap();
        let inputs = records
            .inputs()
            .named(query_path.to_str().unwrap(), subject_path.to_str().unwrap());
        let collect = |formats: &[&str]| {
            run_collect(&search, inputs, formats)
                .unwrap_or_else(|error| panic!("{program} {formats:?}: {error}"))
        };
        for written in [&["0", "6"][..], &["0", "6", "7"], &["5", "6"], &["0", "5"]] {
            let outcome = collect(written);
            for (at, &outfmt) in written.iter().enumerate() {
                let alone = collect(&[outfmt]).reports.remove(0).bytes;
                let (cli_bytes, _) = cli(&case, &query_path, &subject_path, outfmt);
                assert!(
                    !alone.is_empty() && outcome.reports[at].bytes == alone && alone == cli_bytes,
                    "{program} {written:?}: -outfmt {outfmt}\n--- api\n{}\n--- alone\n{}\n--- cli\n{}",
                    String::from_utf8_lossy(&outcome.reports[at].bytes),
                    String::from_utf8_lossy(&alone),
                    String::from_utf8_lossy(&cli_bytes)
                );
            }
        }
    }
}

/// Line RG-XT item X7-2h step 3: BLASTP's call of several formats decides a record found as a
/// query format by format, as the call of each format alone does (`query_bioseq::per_format`;
/// docs/manual/src/refusals-edge-cases.md). A database or `-subject` record found by its own id
/// (`lcl|kco1`) or weakly (`gb|KCW91004.1`) is written in every mix of the pairwise report, XML and
/// the tables, each format as its call alone and the command line write it (as the differential
/// driver `tests/multi_format_diff.py` finds; a `-subject` record:
/// `a_call_of_several_formats_writes_a_subject_find_as_each_format_alone`), and so is a database
/// record of the generated id of a query without `-parse_deflines` (`db_search/of1/qid`), which
/// BLASTP writes as its own record (#2709; NCBI BLAST+ 2.17.0 writes the same where the record has
/// another id, 2027-01-01). PSIBLAST's pairwise report refuses that record alone and its tables write
/// it: its call of them fails with the pairwise report's own error, the command line's.
#[test]
fn a_blastp_call_of_several_formats_decides_a_find_as_each_format_alone() {
    const SETS: [&[&str]; 4] = [&["0", "6"], &["0", "6", "7"], &["5", "6"], &["0", "5"]];
    let options: &'static [&'static str] = &["-evalue", "1e-10", "-parse_deflines"];
    // Each format of `SETS` alone (`collect`) is the command line's (`cli`), and so is each
    // format of a call of a set.
    let check =
        |context: &str, collect: &dyn Fn(&[&str]) -> Outcome, cli: &dyn Fn(&str) -> Vec<u8>| {
            let alone: Vec<(&str, Vec<u8>)> = ["0", "5", "6", "7"]
                .into_iter()
                .map(|outfmt| {
                    let bytes = collect(&[outfmt]).reports.remove(0).bytes;
                    assert!(
                        !bytes.is_empty() && bytes == cli(outfmt),
                        "{context} -outfmt {outfmt} alone\n{}",
                        String::from_utf8_lossy(&bytes)
                    );
                    (outfmt, bytes)
                })
                .collect();
            for formats in SETS {
                let outcome = collect(formats);
                assert_eq!(
                    outcome.reports.len(),
                    formats.len(),
                    "{context} {formats:?}"
                );
                for (report, outfmt) in outcome.reports.iter().zip(formats) {
                    let (_, bytes) = alone.iter().find(|(name, _)| name == outfmt).unwrap();
                    assert!(
                        report.bytes == *bytes,
                        "{context} {formats:?}: -outfmt {outfmt}\n--- api\n{}",
                        String::from_utf8_lossy(&report.bytes)
                    );
                }
            }
        };
    for query in [
        "db_search/kb12c/qpp_own_lcl_1.faa",
        "db_search/kb12c/qpp_weak_unver_2.faa",
    ] {
        let case = DatabaseCase {
            program: Program::Blastp,
            query,
            db: "db_search/kb12c/kcp",
            options,
        };
        let context = format!("blastp {query} -db {}", case.db);
        let (_, records, search) = case.read();
        let (db, query_name) = (engine_tests(case.db), engine_tests(case.query));
        let inputs = Inputs::database(&records, &db).named(&query_name, "ignored");
        let collect = |formats: &[&str]| {
            run_collect(&search, inputs, formats)
                .unwrap_or_else(|error| panic!("{context} {formats:?}: {error}"))
        };
        check(&context, &collect, &|outfmt| case.cli(outfmt));
    }
    // The generated id `Query_1`, a record of the database: BLASTP writes the record, PSIBLAST's
    // pairwise report refuses it alone.
    let qid = |program| DatabaseCase {
        program,
        query: "db_search/of1/qid_q1.fa",
        db: "db_search/of1/qid",
        options: &[],
    };
    let case = qid(Program::Blastp);
    let (_, records, search) = case.read();
    let (db, query_name) = (engine_tests(case.db), engine_tests(case.query));
    let inputs = Inputs::database(&records, &db).named(&query_name, "ignored");
    let collect = |formats: &[&str]| {
        run_collect(&search, inputs, formats)
            .unwrap_or_else(|error| panic!("blastp qid {formats:?}: {error}"))
    };
    check("blastp qid", &collect, &|outfmt| case.cli(outfmt));
    let case = qid(Program::Psiblast);
    let (_, records, search) = case.read();
    let inputs = Inputs::database(&records, &db).named(&query_name, "ignored");
    for outfmt in ["6", "7"] {
        let bytes = run_collect(&search, inputs, &[outfmt])
            .unwrap_or_else(|error| panic!("qid -outfmt {outfmt}: {error}"))
            .reports
            .remove(0)
            .bytes;
        assert!(
            !bytes.is_empty() && bytes == case.cli(outfmt),
            "qid -outfmt {outfmt}"
        );
    }
    let refusal = run_collect(&search, inputs, &["0"]).expect_err("qid -outfmt 0 alone: written");
    let output = command(env!("CARGO_BIN_EXE_losat"))
        .args([
            "psiblast",
            "-query",
            query_name.as_str(),
            "-db",
            db.as_str(),
        ])
        .args(["-outfmt", "0"])
        .output()
        .expect("run the command line");
    assert!(
        !output.status.success()
            && output
                .stderr
                .ends_with(&[b"Error: ", refusal.message(), b"\n"].concat()),
        "qid -outfmt 0\n--- api\n{refusal}\n--- cli\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let error = run_collect(&search, inputs, &["6", "0", "7"]).expect_err("qid [6, 0, 7]: written");
    assert_eq!(error.to_string(), refusal.to_string(), "qid [6, 0, 7]");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1606-1626
/// TBLASTX over two assemblies that hold one id (`contig_1`, 600 letters and 750 or 752, with the
/// match on either strand): the reports that look the second one up show the first one's record,
/// whose length NCBI's minus frames are numbered by there, and the Seq-aligns (outfmt 8, 9, 11 and
/// 12), which look nothing up, keep the second one's own length. Each format of a call of both
/// kinds, in either order, writes its command line's bytes (until 2026-12-27 the Seq-aligns of
/// such a call took the first one's length: `from 0, to 299` for `from 150, to 449`).
#[test]
fn a_tblastx_call_places_the_seq_aligns_of_a_shared_id_by_the_subjects_own_length() {
    for names in [
        ["nctg_a", "nctg_g"],
        ["nctg_g", "nctg_a"],
        ["nctg_m", "nctg_mg"],
    ] {
        let db = names
            .map(|name| engine_tests(&format!("db_search/ids/{name}")))
            .join(" ");
        let query = engine_tests("db_search/ids/nctg_q.fna");
        let options = ["-evalue", "1e-5"];
        let search = validate(Program::Tblastx, &options).unwrap();
        let (records, _) = read_inputs(&search, &std::fs::read(&query).unwrap(), b"").unwrap();
        let inputs = Inputs::database(&records, &db).named(&query, "ignored");
        let cli = |outfmt: &str| {
            let output = command(env!("CARGO_BIN_EXE_losat"))
                .args(["tblastx", "-query", &query, "-db", &db, "-outfmt", outfmt])
                .args(options)
                .output()
                .expect("run the command line");
            assert!(output.status.success(), "{names:?} -outfmt {outfmt}");
            output.stdout
        };
        let alone: std::collections::BTreeMap<&str, Vec<u8>> =
            ["0", "5", "6", "7", "8", "9", "11", "12"]
                .map(|outfmt| (outfmt, cli(outfmt)))
                .into();
        for formats in [
            ["11", "6"],
            ["6", "11"],
            ["8", "6"],
            ["6", "8"],
            ["5", "11"],
            ["7", "11"],
            ["9", "6"],
            ["12", "5"],
            ["0", "8"],
            ["11", "0"],
        ] {
            let outcome = run_collect(&search, inputs, &formats)
                .unwrap_or_else(|error| panic!("{names:?} {formats:?}: {error}"));
            for (report, outfmt) in outcome.reports.iter().zip(formats) {
                assert!(
                    report.bytes == alone[outfmt],
                    "{names:?} {formats:?}: -outfmt {outfmt}\n--- api\n{}\n--- cli\n{}",
                    String::from_utf8_lossy(&report.bytes),
                    String::from_utf8_lossy(&alone[outfmt])
                );
            }
        }
    }
}

/// Line RG-XT item X7-2h step 4: BLASTN's and TBLASTX's calls of several formats decide a
/// database record found as a query (by its own id, `lcl|kco1`, or weakly, `pir||KCPIR7`) format
/// by format (`query_bioseq::per_format`), as the call of each format alone does: each format of
/// BLASTN's `[0, 6, 7, 17]` and `[6, 7, 18]` and TBLASTX's `[5, 6]`, `[6, 7, 18]` and `[0, 6, 7]`
/// writes the bytes of its call alone, which are the command line's (SAM but for its `@PG` command
/// line; TBLASTX's pairwise report writes the found query since line RG item X7-3 PR-D, rows
/// `db.x73.tbx.own_lcl.mp1d.f0h` and `db.x73.tbx.weak_pir.mp2na1.f0g`). Step 5: TBLASTN's protein
/// queries of the same ids against `kcn` write the
/// Seq-annots, the organism report, a table of ids and the pairwise report alone (`[8, 18]`,
/// `[18, 6 qaccver saccver sseqid]`, `[0, 8]`, `[8, 0]`; the pairwise report since X7-3 PR-D, rows
/// `db.x73.tbn.own_lcl.mp2d.f0` and its `weak_pir` row of the same query files' letters), and its
/// BLAST XML and default tables refuse the finds alone, so a call with one of them fails with the
/// error of its first format that fails alone (`FailsCall`), also where that format comes after one
/// that writes the find (`[0, 5]`, `[8, 5]`). BLASTX's nucleotide queries against `kcp` find no
/// record: each hit is the database's own (line RG-ID E3), and the calls of all these formats write
/// the bytes of each format alone.
#[test]
fn database_calls_of_several_formats_decide_a_find_as_each_format_alone() {
    let options: &'static [&'static str] = &["-evalue", "1e-10", "-parse_deflines"];
    let nucleotide = [
        "db_search/kb12c/qnn_own_lcl_2.fna",
        "db_search/kb12c/qnn_weak_pir_2.fna",
    ];
    let protein_written: &[&[&str]] = &[
        &["8", "18"],
        &["18", "6 qaccver saccver sseqid"],
        &["0", "8"],
        &["8", "0"],
    ];
    let protein_refused: &[&[&str]] = &[&["0", "5"], &["5", "0"], &["8", "5"], &["18", "7"]];
    let blastx_written = [protein_written, protein_refused].concat();
    let cases: [(Program, [&str; 2], &str, &[&[&str]], &[&[&str]]); 4] = [
        (
            Program::Blastn,
            nucleotide,
            "db_search/kb12c/kcn",
            &[&["0", "6", "7", "17"], &["6", "7", "18"]],
            &[],
        ),
        (
            Program::Tblastx,
            nucleotide,
            "db_search/kb12c/kcn",
            &[&["5", "6"], &["6", "7", "18"], &["0", "6", "7"]],
            &[],
        ),
        (
            Program::Tblastn,
            [
                "db_search/kb12c/qpp_own_lcl_2.faa",
                "db_search/kb12c/qpp_weak_pir_2.faa",
            ],
            "db_search/kb12c/kcn",
            protein_written,
            protein_refused,
        ),
        (
            Program::Blastx,
            nucleotide,
            "db_search/kb12c/kcp",
            &blastx_written,
            &[],
        ),
    ];
    for (program, queries, db, written, refused) in cases {
        for query in queries {
            let case = DatabaseCase {
                program,
                query,
                db,
                options,
            };
            let context = format!("{program} {query} -db {}", case.db);
            let (_, records, search) = case.read();
            let (db, query_name) = (engine_tests(case.db), engine_tests(case.query));
            let inputs = Inputs::database(&records, &db).named(&query_name, "ignored");
            let collect = |formats: &[&str]| {
                run_collect(&search, inputs, formats)
                    .unwrap_or_else(|error| panic!("{context} {formats:?}: {error}"))
            };
            for &formats in written {
                let outcome = collect(formats);
                assert_eq!(
                    outcome.reports.len(),
                    formats.len(),
                    "{context} {formats:?}"
                );
                for (report, &outfmt) in outcome.reports.iter().zip(formats) {
                    let alone = collect(&[outfmt]).reports.remove(0).bytes;
                    assert!(
                        !alone.is_empty() && report.bytes == alone,
                        "{context} {formats:?}: -outfmt {outfmt}\n--- api\n{}\n--- alone\n{}",
                        String::from_utf8_lossy(&report.bytes),
                        String::from_utf8_lossy(&alone)
                    );
                    if outfmt != "17" {
                        assert!(alone == case.cli(outfmt), "{context} -outfmt {outfmt}: cli");
                    }
                }
            }
            if refused.is_empty() {
                continue;
            }
            let alone =
                run_collect(&search, inputs, &["5"]).expect_err("the BLAST XML alone: written");
            let output = command(env!("CARGO_BIN_EXE_losat"))
                .args([
                    program.name(),
                    "-query",
                    query_name.as_str(),
                    "-db",
                    db.as_str(),
                ])
                .args(options)
                .args(["-outfmt", "5"])
                .output()
                .expect("run the command line");
            assert!(
                !output.status.success()
                    && output
                        .stderr
                        .ends_with(&[b"Error: ", alone.message(), b"\n"].concat()),
                "{context} -outfmt 5\n--- api\n{alone}\n--- cli\n{}",
                String::from_utf8_lossy(&output.stderr)
            );
            for &formats in refused {
                let error = run_collect(&search, inputs, formats)
                    .expect_err("a call with a format that refuses alone: written");
                // The error of the call's first format that fails alone, its command line's.
                let first = formats
                    .iter()
                    .find_map(|&outfmt| run_collect(&search, inputs, &[outfmt]).err())
                    .expect("a format of the call fails alone");
                assert_eq!(
                    error.to_string(),
                    first.to_string(),
                    "{context} {formats:?}"
                );
            }
        }
    }
}

/// The variable that runs [`run_batches_later_batch_finds_child`] in its child process.
const LATER_BATCH_CHILD: &str = "LOSAT_TEST_LATER_BATCH_CHILD";

/// A `-subject` record with the id of a query is shown as itself, whichever batch the query is in:
/// `run_batches` under `BATCH_SIZE=1` gives every batch of BLASTN's `qnn_batch_later.fna` (the
/// record `gb|KCW91004|`, the second batch's query `gb|KCW91004.1|`) and `qnn_batch_first.fna`
/// (`lcl|kco1`, the first batch's), with the rows of the command line. The variable is set in a child
/// process (`LATER_BATCH_CHILD`), not in this one, whose other tests run at once.
#[test]
fn run_batches_gives_a_subject_with_a_query_s_id_as_itself() {
    run_in_child(
        "run_batches_later_batch_finds_child",
        &[("BATCH_SIZE", "1"), (LATER_BATCH_CHILD, "1")],
    );
}

/// The run of the test above in its child process; without [`LATER_BATCH_CHILD`] it does
/// nothing.
#[test]
fn run_batches_later_batch_finds_child() {
    if std::env::var_os(LATER_BATCH_CHILD).is_none() {
        return;
    }
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/x76")
            .join(name)
    };
    let options: &'static [&'static str] = &["-evalue", "1e-10", "-parse_deflines"];
    let search = validate(Program::Blastn, options).unwrap();
    let subject_path = fixture("kcn.fa");
    let subject_bytes = std::fs::read(&subject_path).unwrap();
    for (query, subject) in [
        ("qnn_batch_later.fna", "KCW91004"),
        ("qnn_batch_first.fna", "kco1"),
    ] {
        let query_path = fixture(query);
        let query_bytes = std::fs::read(&query_path).unwrap();
        let records = read_input_records(&search, &query_bytes, &subject_bytes).unwrap();
        let inputs = records
            .inputs()
            .named(query_path.to_str().unwrap(), subject_path.to_str().unwrap());
        let mut hits = Vec::new();
        for (at, batch) in run_batches(&search, inputs).unwrap().enumerate() {
            let batch = batch.unwrap_or_else(|error| panic!("{query}: {error}"));
            assert_eq!(batch.query_indices, at..at + 1, "{query}");
            hits.push(batch.hsps.len());
        }
        assert_eq!(hits.len(), 2, "{query}");
        // The command line under the same `BATCH_SIZE`.
        let output = command(env!("CARGO_BIN_EXE_losat"))
            .arg("blastn")
            .arg("-query")
            .arg(&query_path)
            .arg("-subject")
            .arg(&subject_path)
            .args(options)
            .args(["-outfmt", "6 saccver"])
            .output()
            .expect("run the command line");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{query}: {stderr}");
        assert!(stderr.is_empty(), "{query}: {stderr}");
        let stdout = String::from_utf8_lossy(&output.stdout);
        assert_eq!(stdout.lines().count(), hits.iter().sum(), "{query}");
        assert!(
            stdout.lines().any(|name| name == subject),
            "{query}: {stdout}"
        );
    }
}

/// The variable that runs [`run_refuses_a_pair_of_queries_and_subjects_child`] in its child process.
const QUERY_PAIR_CHILD: &str = "LOSAT_TEST_QUERY_PAIR_CHILD";

/// Line DBID item s7v (review 15 of #2247): `gb|AAA00001.1|` and then `gb|AAA00001|` are the
/// queries and the subjects of one call, one query a batch, and the first query hits the second
/// subject: NCBI writes the first query in its place, then exits 3 (PSI-BLAST: crashes). The
/// records of `read_inputs` carry no scope, so PSI-BLAST's call reads its own, and refuses the pair
/// with the command line's words; in the scope of the subjects alone it
/// wrote the second subject's own row. In the other order it writes NCBI's four rows. BLASTP's hits
/// are their own records (line RG-ID E5): it writes each query's rows in both orders, those of
/// NCBI BLAST+ 2.17.0 for subjects of other ids (2027-01-01). The variable
/// is set in a child process (`QUERY_PAIR_CHILD`), not in this one, whose other tests run at once.
#[test]
fn run_refuses_a_pair_of_queries_and_subjects_in_two_batches() {
    run_in_child(
        "run_refuses_a_pair_of_queries_and_subjects_child",
        &[("BATCH_SIZE", "1"), (QUERY_PAIR_CHILD, "1")],
    );
}

/// The run of the test above in its child process; without [`QUERY_PAIR_CHILD`] it does nothing.
#[test]
fn run_refuses_a_pair_of_queries_and_subjects_child() {
    if std::env::var_os(QUERY_PAIR_CHILD).is_none() {
        return;
    }
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let ncbi = std::fs::read(tests.join("fixtures/db_search/db.x7.s7.v.bp.latr.f6.out")).unwrap();
    for program in [Program::Blastp, Program::Psiblast] {
        let search = validate(program, &["-evalue", "1e-3", "-parse_deflines"]).unwrap();
        let written = |name: &str| {
            let bytes = std::fs::read(tests.join("db_search/x7s7").join(name)).unwrap();
            let (queries, subjects) = read_inputs(&search, &bytes, &bytes).unwrap();
            let inputs = Inputs::new(&queries, &subjects);
            run_collect(&search, inputs, &["6 qseqid sseqid slen length"])
        };
        let pair = written("v_lat.fa");
        if program == Program::Blastp {
            let report = pair.unwrap_or_else(|error| panic!("{program:?}: {error}"));
            let [v, u] = ["gb|AAA00001.1|", "gb|AAA00001|"];
            assert_eq!(
                String::from_utf8_lossy(&report.reports[0].bytes),
                format!(
                    "{v}\t{u}\t106\t50\n\
                     {v}\t{v}\t50\t50\n\
                     {u}\t{u}\t106\t106\n\
                     {u}\t{v}\t50\t50\n"
                ),
            );
        } else {
            let refusal = pair.expect_err("the pair: written");
            let words = "a query and a subject record have the Seq-id gb|AAA00001.1| under";
            assert!(
                refusal.to_string().contains(words),
                "{program:?}: {refusal}"
            );
        }
        let outcome = written("v_latr.fa").unwrap_or_else(|error| panic!("{program:?}: {error}"));
        assert_eq!(outcome.reports[0].bytes, ncbi, "{program:?}");
    }
}

/// Line DBID item s7v (review 16 of #2247): the query `emb||LOCUSY` is a copy of a subject, and the
/// subject `gb||LOCUSY`, which no query hits, finds it by its name: the call reads the ids of the
/// records and writes NCBI's row, as LOSAT's command line does (before: `read_inputs` refused the
/// query).
#[test]
fn run_writes_a_copy_of_a_subject_that_another_subject_finds() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let subject = std::fs::read(tests.join("db_search/x7s7/n_lat.fa")).unwrap();
    let second = subject.iter().rposition(|&byte| byte == b'>').unwrap();
    // The first query's row of NCBI's report of both records as queries.
    let ncbi = std::fs::read(tests.join("fixtures/db_search/db.x7.s7.v.bp.latn.f6.out")).unwrap();
    let row = ncbi.split_inclusive(|&byte| byte == b'\n').next().unwrap();
    let search = validate(Program::Blastp, &["-evalue", "1e-3", "-parse_deflines"]).unwrap();
    let (queries, subjects) = read_inputs(&search, &subject[..second], &subject).unwrap();
    let inputs = Inputs::new(&queries, &subjects);
    let outcome = run_collect(&search, inputs, &["6 qseqid sseqid slen length"]).unwrap();
    assert_eq!(outcome.reports[0].bytes, row);
}

/// The variable that runs [`run_archive_of_a_first_batch_find_child`] in its child process.
const ARCHIVE_FIRST_FIND_CHILD: &str = "LOSAT_TEST_ARCHIVE_FIRST_FIND_CHILD";

/// Line RG-XT item X7-6c (lead decision 5): under `BATCH_SIZE=1` the BLASTX and TBLASTN archives
/// (outfmt 11) of `-subject` records under `-parse_deflines` whose first batch's query
/// `pir||KCPIR7` matches the record `pir|KCPIR7|`: TBLASTN's write in the second batch that query,
/// found for the record (row `db.x76.tblastn.batch_first.f11`, NCBI's bytes), BLASTX's the record
/// itself (row `db.x76.blastx.batch_first.f11`): a library
/// call of the archive alone writes the command line's bytes, as its archive's finds are those that
/// the run's resolve decided, which no per-pair check judges again (that check reads the queries of
/// the batch on, and refused the second batch: BLASTX's library alone, TBLASTN's library and
/// command line, whose batches share one loop). The variable is set in a child process
/// (`ARCHIVE_FIRST_FIND_CHILD`), not in this one, whose other tests run at once.
#[test]
fn run_writes_the_archive_of_a_first_batch_find_as_the_command_line() {
    run_in_child(
        "run_archive_of_a_first_batch_find_child",
        &[("BATCH_SIZE", "1"), (ARCHIVE_FIRST_FIND_CHILD, "1")],
    );
}

/// The run of the test above in its child process; without [`ARCHIVE_FIRST_FIND_CHILD`] it does
/// nothing.
#[test]
fn run_archive_of_a_first_batch_find_child() {
    if std::env::var_os(ARCHIVE_FIRST_FIND_CHILD).is_none() {
        return;
    }
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/x76")
            .join(name)
    };
    let options: &'static [&'static str] = &["-evalue", "1e-10", "-parse_deflines"];
    // Two archives, one per batch: the second is the one that was refused.
    let starts = |bytes: &[u8]| {
        bytes
            .split(|&byte| byte == b'\n')
            .filter(|line| line.starts_with(b"Blast4-archive ::= {"))
            .count()
    };
    for (program, name, query, subject) in [
        (Program::Blastx, "blastx", "qpn_batch_first.fna", "kcp.fa"),
        (Program::Tblastn, "tblastn", "qnp_batch_first.faa", "kcn.fa"),
    ] {
        let search = validate(program, options).unwrap();
        let (query_path, subject_path) = (fixture(query), fixture(subject));
        let query_bytes = std::fs::read(&query_path).unwrap();
        let subject_bytes = std::fs::read(&subject_path).unwrap();
        let records = read_input_records(&search, &query_bytes, &subject_bytes).unwrap();
        let inputs = records
            .inputs()
            .named(query_path.to_str().unwrap(), subject_path.to_str().unwrap());
        let (mut archive, mut diagnostics) = (Vec::new(), Vec::new());
        run(
            &search,
            inputs,
            &mut [("11", &mut archive)],
            &mut diagnostics,
        )
        .unwrap_or_else(|error| panic!("{name}: {error}"));
        let output = command(env!("CARGO_BIN_EXE_losat"))
            .arg(name)
            .arg("-query")
            .arg(&query_path)
            .arg("-subject")
            .arg(&subject_path)
            .args(options)
            .args(["-outfmt", "11"])
            .output()
            .expect("run the command line");
        assert!(
            output.status.success(),
            "{name}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert_eq!(starts(&output.stdout), 2, "{name}");
        assert_eq!(
            String::from_utf8_lossy(&archive),
            String::from_utf8_lossy(&output.stdout),
            "{name}"
        );
        assert_eq!(
            String::from_utf8_lossy(&diagnostics),
            String::from_utf8_lossy(&output.stderr),
            "{name}"
        );
    }
}

/// Line RG-XT item X7-6c, fix round 1 of #2096: BLASTX's `-subject` archive (outfmt 11) under
/// `-query_loc`, alone in a library call, writes the rows' NCBI bytes where a query's Seq-id matches
/// a subject's: of a query that the batch keeps with no reported pair
/// (`db.x76.blastx.qloc_nohit.f11`), of one that `-query_loc` skips (`db.x76.blastx.qloc_skip.f11`)
/// and of one with a reported pair (`db.x76.blastx.qloc.f11`). The archive holds the subject's own
/// record, the protein, in its place (line RG-ID E3: the rows are NCBI's archives of the searches
/// whose ids do not match; with these ids it puts the query's nucleotides there). The library's inputs are in memory; the command line on its standard
/// input, which cannot be read again, writes the same bytes.
#[test]
fn run_writes_the_blastx_archive_under_query_loc_as_the_rows() {
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join(name)
    };
    let subject_path = fixture("db_search/x76/kcp.fa");
    let subject_bytes = std::fs::read(&subject_path).unwrap();
    for (query, range, row) in [
        (
            "qpn_weak_pir_1.fna",
            "421-480",
            "db.x76.blastx.qloc_nohit.f11",
        ),
        ("skip_q.fna", "421-480", "db.x76.blastx.qloc_skip.f11"),
        ("qpn_weak_pir_1.fna", "2-180", "db.x76.blastx.qloc.f11"),
    ] {
        let context = format!("{query} -query_loc {range}");
        let options = ["-query_loc", range, "-evalue", "1e-10", "-parse_deflines"];
        let search = validate(Program::Blastx, &options).unwrap();
        let query_path = fixture(&format!("db_search/x76/{query}"));
        let query_bytes = std::fs::read(&query_path).unwrap();
        let records = read_input_records(&search, &query_bytes, &subject_bytes).unwrap();
        let inputs = records
            .inputs()
            .named(query_path.to_str().unwrap(), subject_path.to_str().unwrap());
        let (mut archive, mut diagnostics) = (Vec::new(), Vec::new());
        let outcome = run(
            &search,
            inputs,
            &mut [("11", &mut archive)],
            &mut diagnostics,
        );
        let cli = run_with_stdin(
            command(env!("CARGO_BIN_EXE_losat"))
                .args(["blastx", "-query", "-", "-subject"])
                .arg(&subject_path)
                .args(options)
                .args(["-outfmt", "11"]),
            std::str::from_utf8(&query_bytes).unwrap(),
        );
        let stderr = String::from_utf8_lossy(&cli.stderr);
        outcome.unwrap_or_else(|error| panic!("{context}: {error}"));
        // NCBI's bytes as LOSAT writes them (its own name in the archive, `wording`).
        let frozen = std::fs::read(fixture(&format!("fixtures/db_search/{row}.out"))).unwrap();
        let frozen = losat::wording::losat_output_bytes(&frozen).into_owned();
        assert!(
            archive == frozen,
            "{context}: library\n{}",
            String::from_utf8_lossy(&archive)
        );
        assert!(cli.status.success(), "{context}: {stderr}");
        assert!(
            cli.stdout == frozen,
            "{context}: command line\n{}",
            String::from_utf8_lossy(&cli.stdout)
        );
    }
}

/// Line RG-XT items X7-6c and X7-2h: in one call that writes the `-subject` archive (outfmt 11)
/// beside other formats, a record found by a query's own id is decided by each format alone
/// (`query_bioseq::per_format`): beside the pairwise report of BLASTP and BLASTN, beside
/// BLASTN's default tables (LOSAT Web's set of `-outfmt` 0, 6 and 7 with the run's `-outfmt
/// 11`), beside BLASTP's default table, which reads the found query's letters, beside BLAST XML
/// and beside BLASTN's SAM, each report is the command line's run of that format alone (rows
/// `db.x76.blastp.own_lcl.p2.f0`, `db.x76.blastp.own_lcl.p2.f7`, `db.x76.blastp.own_lcl.p2.f5`,
/// `db.x76.blastp.own_lcl.p2.f11`, `db.x76.blastn.own_lcl.p2.f7`,
/// `db.x76.blastn.own_lcl.p2.f17`), where a check of the call's formats together refused the
/// reported record beside the table, XML and SAM.
#[test]
fn the_subject_archive_beside_other_formats_writes_each_format_alone() {
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/x76")
            .join(name)
    };
    let options: &'static [&'static str] = &["-evalue", "1e-10", "-parse_deflines"];
    for (program, query, subject, formats) in [
        (
            Program::Blastp,
            "qpp_own_lcl_2.faa",
            "kcp.fa",
            &["0", "11"][..],
        ),
        (
            Program::Blastn,
            "qnn_own_lcl_2.fna",
            "kcn.fa",
            &["0", "6", "7", "11"][..],
        ),
        (
            Program::Blastp,
            "qpp_own_lcl_2.faa",
            "kcp.fa",
            &["6", "11"][..],
        ),
        (
            Program::Blastp,
            "qpp_own_lcl_2.faa",
            "kcp.fa",
            &["5", "11"][..],
        ),
        (
            Program::Blastn,
            "qnn_own_lcl_2.fna",
            "kcn.fa",
            &["17", "11"][..],
        ),
    ] {
        let case = Case {
            program,
            query: "",
            subject: "",
            options,
            formats: &[],
        };
        let context = format!("{program} {formats:?}");
        let (query_path, subject_path) = (fixture(query), fixture(subject));
        let (query_bytes, subject_bytes) = (
            std::fs::read(&query_path).unwrap(),
            std::fs::read(&subject_path).unwrap(),
        );
        let search = validate(program, options).unwrap();
        let records = read_input_records(&search, &query_bytes, &subject_bytes).unwrap();
        let inputs = records
            .inputs()
            .named(query_path.to_str().unwrap(), subject_path.to_str().unwrap());
        let outcome = run_collect(&search, inputs, formats)
            .unwrap_or_else(|error| panic!("{context}: {error}"));
        assert_eq!(outcome.reports.len(), formats.len(), "{context}");
        for (report, outfmt) in outcome.reports.iter().zip(formats) {
            assert_eq!(report.outfmt, *outfmt, "{context}");
            let (mut bytes, _) = cli(&case, &query_path, &subject_path, outfmt);
            if *outfmt == "17" {
                // SAM's `@PG` line holds the command line (`CL:`), which a library call has not.
                let sam = String::from_utf8(bytes).unwrap();
                let (before, field) = sam.split_once("\tCL:").expect("the @PG line's CL field");
                let (_, after) = field.split_once('\t').expect("the @PG line's PN field");
                bytes = format!("{before}\t{after}").into_bytes();
            }
            assert!(
                report.bytes == bytes,
                "{context} -outfmt {outfmt}\n--- api\n{}\n--- cli\n{}",
                String::from_utf8_lossy(&report.bytes),
                String::from_utf8_lossy(&bytes)
            );
        }
    }
}

/// The search of `program` with `options` on the FASTA bytes `query` and `subject`: its
/// `-outfmt 6` report is the command line's, and each HSP's ids are the bytes of its row's first
/// two columns (`Report::spans`) and those of `query_ids[q_idx]` and `subject_ids[s_idx]`. Returns
/// the query and subject numbers of the HSPs.
fn ids_of_the_rows(
    program: Program,
    options: &'static [&'static str],
    (query, subject): (&[u8], &[u8]),
    (query_ids, subject_ids): (&[&[u8]], &[&[u8]]),
) -> std::collections::BTreeSet<(usize, usize)> {
    let context = format!("{program} {options:?}");
    let (query_path, subject_path) = (temp_path("bytes_q.fa"), temp_path("bytes_s.fa"));
    std::fs::write(&query_path, query).unwrap();
    std::fs::write(&subject_path, subject).unwrap();
    let case = Case {
        program,
        query: "",
        subject: "",
        options,
        formats: &[],
    };
    let search = validate(program, options).unwrap();
    let (queries, subjects) = read_inputs(&search, query, subject).unwrap();
    let outcome = run_collect(&search, Inputs::new(&queries, &subjects), &["6"]).unwrap();
    let report = &outcome.reports[0];
    let (cli, _) = cli(&case, &query_path, &subject_path, "6");
    assert!(
        report.bytes == cli,
        "{context}: the report is the command line's"
    );
    let mut pairs = std::collections::BTreeSet::new();
    for hsp in &outcome.hsps {
        let row = &report.bytes[report.spans[hsp.index].clone().unwrap()];
        let columns: Vec<&[u8]> = row.split(|&byte| byte == b'\t').collect();
        assert_eq!(hsp.query_id, columns[0], "{context}");
        assert_eq!(hsp.subject_id, columns[1], "{context}");
        assert_eq!(hsp.query_id, query_ids[hsp.q_idx], "{context}");
        assert_eq!(hsp.subject_id, subject_ids[hsp.s_idx], "{context}");
        pairs.insert((hsp.q_idx, hsp.s_idx));
    }
    let _ = std::fs::remove_file(&query_path);
    let _ = std::fs::remove_file(&subject_path);
    pairs
}

/// FASTA records of `ids`, each with the title `title` and the letters that `program` reads for
/// `role`.
fn records_of(program: Program, role: Role, ids: &[&[u8]], title: &[u8]) -> Vec<u8> {
    let mut fasta = Vec::new();
    for id in ids {
        fasta.extend_from_slice(b">");
        fasta.extend_from_slice(id);
        fasta.extend_from_slice(title);
        fasta.extend_from_slice(b"\n");
        fasta.extend_from_slice(letters_of(program, role).as_bytes());
        fasta.extend_from_slice(b"\n");
    }
    fasta
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:214-217
// The ids are bytes (`std::string`) that the report writes as they are.
/// Titles whose first word holds bytes that are not UTF-8 (Latin-1's `é`, 0xE9; a continuation
/// byte alone, 0x80; 0xFF) or UTF-8's own letters of two and three bytes (`é`, `€`): in every
/// program, each record's id is the bytes of its column in the `-outfmt 6` row of the same run
/// (`Report::spans`), which is the command line's row.
#[test]
fn the_ids_are_the_bytes_of_the_tabular_report() {
    let query_ids: [&[u8]; 2] = [b"q\xE9", "q\u{e9}".as_bytes()];
    let subject_ids: [&[u8]; 2] = [b"s\x80\xFF", "s\u{e9}\u{20ac}".as_bytes()];
    for program in subject_programs() {
        let query = records_of(program, Role::Query, &query_ids, b" a title");
        let subject = records_of(program, Role::Subject, &subject_ids, b" a title");
        let options = search_options(program, &[]).leak();
        let pairs = ids_of_the_rows(
            program,
            options,
            (&query, &subject),
            (&query_ids, &subject_ids),
        );
        assert_eq!(pairs.len(), 4, "{program}: every query hits every subject");
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:77-86
/// With `-parse_deflines`, an id with a byte that is not ASCII (`lcl|q\xE9`, `gb|AB\xE9001.1|`)
/// stops before it, and the rest of the word goes to the title: NCBI BLAST+ 2.17.0 writes `q` and
/// `AB` in `qaccver` for these deflines (blastp, probed on 2026-11-20), and so does LOSAT in every
/// program, in the records too.
#[test]
fn a_parsed_id_stops_before_a_byte_that_is_not_ascii() {
    let deflines: [&[u8]; 2] = [b"lcl|q\xE9", b"gb|AB\xE9001.1|"];
    let (query_ids, subject_ids): ([&[u8]; 2], [&[u8]; 1]) = ([b"q", b"AB"], [b"s1"]);
    for program in subject_programs() {
        let query = records_of(program, Role::Query, &deflines, b" t");
        let subject = records_of(program, Role::Subject, &[b"s1"], b" t");
        let pairs = ids_of_the_rows(
            program,
            search_options(program, &["-parse_deflines"]).leak(),
            (&query, &subject),
            (&query_ids, &subject_ids),
        );
        assert_eq!(pairs.len(), 2, "{program}: both queries hit the subject");
    }
}

#[test]
fn the_value_kinds_read_the_defaults_of_the_options() {
    let kind_of = |program: Program, flag: &str| {
        describe(program)
            .parameters
            .iter()
            .find(|parameter| parameter.flag == flag)
            .unwrap_or_else(|| panic!("{program} {flag}"))
            .value_kind
    };
    assert_eq!(kind_of(Program::Blastn, "-evalue"), ValueKind::Real);
    assert_eq!(kind_of(Program::Blastp, "-num_threads"), ValueKind::Integer);
    assert_eq!(kind_of(Program::Blastn, "-ungapped"), ValueKind::Flag);
    assert_eq!(kind_of(Program::Blastp, "-task"), ValueKind::Text);
    assert_eq!(
        kind_of(Program::Tblastn, "-soft_masking"),
        ValueKind::Boolean
    );
    for &program in Program::ALL {
        for parameter in describe(program).parameters {
            let flag = format!("{program} {}", parameter.flag);
            assert_eq!(
                parameter.takes_value,
                parameter.value_kind != ValueKind::Flag,
                "{flag}"
            );
            let Some(default) = parameter.default.as_deref() else {
                continue;
            };
            match parameter.value_kind {
                ValueKind::Integer => assert!(default.parse::<i64>().is_ok(), "{flag}: {default}"),
                ValueKind::Real => assert!(default.parse::<f64>().is_ok(), "{flag}: {default}"),
                ValueKind::Boolean => assert!(
                    matches!(default, "true" | "false" | "t" | "f" | "T" | "F"),
                    "{flag}: {default}"
                ),
                _ => {}
            }
        }
    }
}

#[test]
fn every_structured_format_is_the_command_lines() {
    // The formats that hold the whole run in one document, from the search of each program.
    for case in [&CASES[0], &CASES[2], &CASES[3], &CASES[4], &CASES[5]] {
        const FORMATS: &[&str] = &["5", "8", "9", "10", "11", "12", "15", "16", "20"];
        let (query, subject) = (fixture(case.query), fixture(case.subject));
        let outcome = api(
            &Case {
                program: case.program,
                query: case.query,
                subject: case.subject,
                options: case.options,
                formats: FORMATS,
            },
            &query,
            &subject,
            &[],
        );
        for (report, outfmt) in outcome.reports.iter().zip(FORMATS) {
            let (bytes, _) = cli(case, &query, &subject, outfmt);
            assert!(
                report.bytes == bytes,
                "{} -outfmt {outfmt}: the report differs from the command line's",
                case.program
            );
        }
    }
}

/// The file of `outfmt` and the side files next to it, by name, removed.
pub(crate) fn take_files(directory: &Path) -> Vec<(String, Vec<u8>)> {
    let mut files: Vec<(String, Vec<u8>)> = std::fs::read_dir(directory)
        .unwrap()
        .map(|entry| {
            let path = entry.unwrap().path();
            let bytes = std::fs::read(&path).unwrap();
            std::fs::remove_file(&path).unwrap();
            (
                path.file_name().unwrap().to_string_lossy().into_owned(),
                bytes,
            )
        })
        .collect();
    files.sort();
    files
}

#[test]
fn a_report_in_a_file_has_its_side_files_as_on_the_command_line() {
    let directory = temp_path("files");
    std::fs::create_dir_all(&directory).unwrap();
    // Both write to one name: the master file names its side files by it.
    let out = directory.join("report.out");
    for case in [&CASES[0], &CASES[2], &CASES[3], &CASES[4], &CASES[5]] {
        for outfmt in ["13", "14", "6"] {
            let context = format!("{} -outfmt {outfmt}", case.program);
            let (query, subject) = (fixture(case.query), fixture(case.subject));
            let queries =
                read_fasta(case.program, Role::Query, &std::fs::read(&query).unwrap()).unwrap();
            let subjects = read_fasta(
                case.program,
                Role::Subject,
                &std::fs::read(&subject).unwrap(),
            )
            .unwrap();
            let search = validate(case.program, case.options).unwrap();
            let inputs = Inputs::new(&queries, &subjects)
                .named(query.to_str().unwrap(), subject.to_str().unwrap());
            let mut diagnostics = Vec::new();
            run_to_file(&search, inputs, outfmt, &out, &mut diagnostics).unwrap();
            let written = take_files(&directory);
            let status = command(env!("CARGO_BIN_EXE_losat"))
                .arg(case.program.name())
                .arg("-query")
                .arg(&query)
                .arg("-subject")
                .arg(&subject)
                .args(case.options)
                .args(["-outfmt", outfmt, "-out"])
                .arg(&out)
                .output()
                .unwrap();
            assert!(status.status.success(), "{context}");
            let frozen = take_files(&directory);
            assert_eq!(
                written.iter().map(|file| &file.0).collect::<Vec<_>>(),
                frozen.iter().map(|file| &file.0).collect::<Vec<_>>(),
                "{context}"
            );
            assert!(written == frozen, "{context}: the bytes");
            assert_eq!(diagnostics, status.stderr, "{context}: the warnings");
            assert_eq!(
                written.len() > 1,
                outfmt != "6",
                "{context}: the side files"
            );
        }
    }
    // Without a file there is no place for the side files: the command line's message.
    let (query, subject) = (fixture(CASES[0].query), fixture(CASES[0].subject));
    let error = api_error(&CASES[0], &query, &subject, "14");
    assert!(error.to_string().contains("provide a file name"), "{error}");
    // `-` is the command line's standard output, which the library does not write.
    let search = validate(Program::Blastp, &[]).unwrap();
    let error = run_to_file(
        &search,
        Inputs::new(&[], &[]),
        "6",
        Path::new("-"),
        &mut std::io::sink(),
    )
    .unwrap_err();
    assert!(matches!(error, Error::Argv(_)), "{error}");
    std::fs::remove_dir_all(&directory).unwrap();
}

// Series Q item Q6a: psiblast's PSSM files are written where the command line writes them, with
// its names: `-save_each_pssm` numbers them over the run, also over `run_batches`' batches of one
// query each (NCBI's `CAutoOutputFileReset`, made once per run, blast_args.cpp:1304-1318). Two
// queries (each makes a PSSM), with rounds and with the PSSM after the last round.
#[test]
fn the_pssm_files_are_the_command_lines() {
    let directory = temp_path("pssm");
    std::fs::create_dir_all(&directory).unwrap();
    let (query, subject) = (fixture("psiblast/q4c_tk_pol.faa"), fixture("PajaWSV.faa"));
    let queries = read_fasta(
        Program::Psiblast,
        Role::Query,
        &std::fs::read(&query).unwrap(),
    )
    .unwrap();
    let subjects = read_fasta(
        Program::Psiblast,
        Role::Subject,
        &std::fs::read(&subject).unwrap(),
    )
    .unwrap();
    assert_eq!(queries.len(), 2);
    let inputs =
        Inputs::new(&queries, &subjects).named(query.to_str().unwrap(), subject.to_str().unwrap());
    let (asn, ascii) = (directory.join("p.asn"), directory.join("p.txt"));
    let files = [
        "-out_pssm",
        asn.to_str().unwrap(),
        "-out_ascii_pssm",
        ascii.to_str().unwrap(),
    ];
    for options in [
        &["-num_iterations", "2", "-save_each_pssm"][..],
        &["-num_iterations", "2"],
        &["-save_pssm_after_last_round", "-save_each_pssm"],
        &[
            "-num_iterations",
            "3",
            "-save_pssm_after_last_round",
            "-save_each_pssm",
        ],
    ] {
        let options: Vec<&str> = options.iter().chain(&files).copied().collect();
        let context = options[..options.len() - 4].join(" ");
        let out = directory.join("report.out");
        let status = command(env!("CARGO_BIN_EXE_losat"))
            .arg("psiblast")
            .arg("-query")
            .arg(&query)
            .arg("-subject")
            .arg(&subject)
            .args(&options)
            .args(["-outfmt", "6", "-out"])
            .arg(&out)
            .output()
            .unwrap();
        assert!(status.status.success(), "{context}");
        let report = std::fs::read(&out).unwrap();
        std::fs::remove_file(&out).unwrap();
        let frozen = take_files(&directory);
        let names: Vec<&str> = frozen.iter().map(|file| file.0.as_str()).collect();
        if options.contains(&"-save_each_pssm") {
            assert!(
                names.contains(&"p.asn.2") && names.contains(&"p.txt.2"),
                "{context}: {names:?}"
            );
        } else {
            assert_eq!(names, ["p.asn", "p.txt"], "{context}");
        }
        let search = validate(Program::Psiblast, &options).unwrap();
        let collected = run_collect(&search, inputs, &["6"]).unwrap();
        assert_eq!(collected.reports[0].bytes, report, "{context}: run_collect");
        assert!(
            take_files(&directory) == frozen,
            "{context}: run_collect's files"
        );
        let mut written = Vec::new();
        run(
            &search,
            inputs,
            &mut [("6", &mut written)],
            &mut std::io::sink(),
        )
        .unwrap();
        assert_eq!(written, report, "{context}: run");
        assert!(take_files(&directory) == frozen, "{context}: run's files");
        run_to_file(&search, inputs, "6", &out, &mut std::io::sink()).unwrap();
        assert_eq!(
            std::fs::read(&out).unwrap(),
            report,
            "{context}: run_to_file"
        );
        std::fs::remove_file(&out).unwrap();
        assert!(
            take_files(&directory) == frozen,
            "{context}: run_to_file's files"
        );
        let batches: Vec<_> = run_batches(&search, inputs)
            .unwrap()
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(batches.len(), 2, "{context}: one query per batch");
        assert_eq!(
            batches.iter().map(|batch| batch.hsps.len()).sum::<usize>(),
            collected.hsps.len(),
            "{context}"
        );
        assert!(
            take_files(&directory) == frozen,
            "{context}: the batches' files"
        );
    }
    // A call whose formats take two searches (`-num_descriptions` with a report and a table, or
    // psiblast's outfmt 5, or 11 before another format: their hit lists are cut apart) would write
    // the files of two searches: refused before any search.
    let search = validate(
        Program::Psiblast,
        &[
            &["-num_iterations", "2", "-num_descriptions", "5"][..],
            &files,
        ]
        .concat(),
    )
    .unwrap();
    let refused = |error: &Error| {
        matches!(error, Error::Argv(_))
            && error.to_string().starts_with(
                "-out_pssm is not accepted by the library API with formats that take two searches",
            )
    };
    let error = run_collect(&search, inputs, &["0", "6"]).unwrap_err();
    assert!(refused(&error), "{error}");
    assert!(take_files(&directory).is_empty());
    let other_cuts = validate(
        Program::Psiblast,
        &[&["-num_iterations", "2"][..], &files].concat(),
    )
    .unwrap();
    for formats in [["11", "6"], ["5", "6"]] {
        let error = run_collect(&other_cuts, inputs, &formats).unwrap_err();
        assert!(refused(&error), "{formats:?}: {error}");
        assert!(take_files(&directory).is_empty(), "{formats:?}");
    }
    // The archive after a format that cuts a copy of the lists after the round's PSSM shares its
    // search at rounds, so the call writes the files of one search (LOSAT_X_PSIARCH,
    // `BlastpArgs::archive_joins`).
    let table = run_collect(&other_cuts, inputs, &["6"]).unwrap();
    let table_files = take_files(&directory);
    // The archive of `-subject` rounds fails at round 2, as its own run does, after the table and
    // the files are whole.
    let mut both = Vec::new();
    let error = run(
        &other_cuts,
        inputs,
        &mut [("6", &mut both), ("11", &mut std::io::sink())],
        &mut std::io::sink(),
    )
    .unwrap_err();
    assert!(error.to_string().contains("Empty reference for"), "{error}");
    assert_eq!(both, table.reports[0].bytes);
    assert!(take_files(&directory) == table_files, "[6, 11]: its files");
    // One round that saves its PSSM keeps the archive's own search.
    let one_round = validate(
        Program::Psiblast,
        &[&["-save_pssm_after_last_round"][..], &files].concat(),
    )
    .unwrap();
    let error = run_collect(&one_round, inputs, &["6", "11"]).unwrap_err();
    assert!(refused(&error), "one round, [6, 11]: {error}");
    assert!(take_files(&directory).is_empty(), "one round, [6, 11]");
    // One format, or formats of one hit list size, search once.
    run_collect(&search, inputs, &["6", "7"]).unwrap();
    assert!(!take_files(&directory).is_empty());
    // A query title that the ASN.1 PSSM cannot write as it is (here the third query's `é`, two
    // bytes outside the visible ASCII range): NCBI writes each such byte as `#` and posts error
    // 803.7 for it as it writes the file, once per file written, and ends with status 0
    // (objostrasn.cpp:413-444; psiblast_app.cpp:385-407 `SavePssmToFile`; NCBI BLAST+ 2.17.0's
    // standard error for this command, line NP M4a-1b2). Nothing is refused: the library's calls,
    // and its batches of one query each, write the command line's files and give its posts where
    // the library gives its diagnostics.
    let mut records = std::fs::read(&query).unwrap();
    records.extend_from_slice(b">third query \xc3\xa9\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n");
    let titled = temp_path("titled.faa");
    std::fs::write(&titled, &records).unwrap();
    let queries = read_fasta(Program::Psiblast, Role::Query, &records).unwrap();
    assert_eq!(queries.len(), 3);
    let inputs =
        Inputs::new(&queries, &subjects).named(titled.to_str().unwrap(), subject.to_str().unwrap());
    let options = [&["-save_pssm_after_last_round"][..], &files].concat();
    let written = command(env!("CARGO_BIN_EXE_losat"))
        .arg("psiblast")
        .arg("-query")
        .arg(&titled)
        .arg("-subject")
        .arg(&subject)
        .args(&options)
        .args(["-outfmt", "6"])
        .output()
        .unwrap();
    std::fs::remove_file(&titled).unwrap();
    assert!(written.status.success(), "{written:?}");
    let posts: Vec<u8> = [0xc3u8, 0xa9]
        .iter()
        .flat_map(|byte| {
            let mut post = format!(
                "Error: (803.7) [psiblast] PssmWithParameters.pssm.query.seq.descr.E.title\nBad char [0x{byte:02X}] in string at line 12\n"
            )
            .into_bytes();
            post.extend_from_slice(b"third query \xc3\xa9\n");
            post
        })
        .collect();
    assert_eq!(
        String::from_utf8_lossy(&written.stderr),
        String::from_utf8_lossy(&posts),
        "the command line's posts"
    );
    // Without `-save_each_pssm` each query's PSSM replaces the file of the query before: the
    // files left are the third query's.
    let frozen = take_files(&directory);
    let names: Vec<&str> = frozen.iter().map(|file| file.0.as_str()).collect();
    assert_eq!(names, ["p.asn", "p.txt"]);
    let asn = String::from_utf8(frozen[0].1.clone()).unwrap();
    assert!(asn.contains("        title \"third query ##\""), "{asn}");
    let search = validate(Program::Psiblast, &options).unwrap();
    let collected = run_collect(&search, inputs, &["6"]).unwrap();
    assert_eq!(collected.reports[0].bytes, written.stdout, "run_collect");
    assert_eq!(collected.diagnostics, posts, "run_collect's posts");
    assert!(take_files(&directory) == frozen, "run_collect's files");
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    run(&search, inputs, &mut [("6", &mut report)], &mut diagnostics).unwrap();
    assert_eq!(report, written.stdout, "run");
    assert_eq!(diagnostics, posts, "run's posts");
    assert!(take_files(&directory) == frozen, "run's files");
    let out = temp_path("titled.out");
    let mut diagnostics = Vec::new();
    run_to_file(&search, inputs, "6", &out, &mut diagnostics).unwrap();
    assert_eq!(std::fs::read(&out).unwrap(), written.stdout, "run_to_file");
    std::fs::remove_file(&out).unwrap();
    assert_eq!(diagnostics, posts, "run_to_file's posts");
    assert!(take_files(&directory) == frozen, "run_to_file's files");
    // The posts come with the batch of the query whose file NCBI writes then.
    let batches: Vec<_> = run_batches(&search, inputs)
        .unwrap()
        .collect::<Result<_, _>>()
        .unwrap();
    assert_eq!(batches.len(), 3, "one query per batch");
    let batch_posts: Vec<&[u8]> = batches
        .iter()
        .map(|batch| batch.diagnostics.as_slice())
        .collect();
    let none: &[u8] = &[];
    assert_eq!(
        batch_posts,
        [none, none, posts.as_slice()],
        "the batches' posts"
    );
    assert_eq!(
        batches.iter().map(|batch| batch.hsps.len()).sum::<usize>(),
        collected.hsps.len()
    );
    assert!(take_files(&directory) == frozen, "the batches' files");
    std::fs::remove_dir_all(&directory).unwrap();
}

// Line WQA D48 (I-D48b's finding, 2026-12-05): an `-out_ascii_pssm` text that its stream's buffer
// holds to the run's end (6,005 bytes, `psiblast_pssm_files.rs`
// `the_ascii_pssm_comes_after_the_runs_error_post`) fails only at the stream's deletion, on
// `/dev/full`: the command line's run ends after its report with `BLAST failed to write output`,
// exit status 6 (NCBI's ends with status 0; Owner decisions RGCUT-1, 2026-12-04, and 「失敗時は
// exit 6 に直す」, 2026-12-05, Q-WQA3=A). A library call ends with that error after the same
// report: `run`, `run_to_file`, `run_collect`, and the batches after their last (`run_batches`).
#[cfg(target_os = "linux")]
#[test]
fn an_ascii_pssm_file_that_fails_at_the_runs_end_fails_the_call() {
    let directory = temp_path("pssm_end");
    std::fs::create_dir_all(&directory).unwrap();
    let (query, subject) = (
        fixture("psiblast/q1b_gi.faa"),
        fixture("psiblast/q1_subj_ids.faa"),
    );
    let read = |role: Role, path: &Path| {
        read_fasta(Program::Psiblast, role, &std::fs::read(path).unwrap()).unwrap()
    };
    let (queries, subjects) = (read(Role::Query, &query), read(Role::Subject, &subject));
    let inputs =
        Inputs::new(&queries, &subjects).named(query.to_str().unwrap(), subject.to_str().unwrap());
    let options = [
        "-save_pssm_after_last_round",
        "-out_ascii_pssm",
        "/dev/full",
    ];
    let cli = command(env!("CARGO_BIN_EXE_losat"))
        .arg("psiblast")
        .arg("-query")
        .arg(&query)
        .arg("-subject")
        .arg(&subject)
        .args(options)
        .args(["-num_threads", "1", "-outfmt", "6"])
        .output()
        .unwrap();
    assert_eq!(cli.status.code(), Some(6));
    assert_eq!(cli.stderr, b"BLAST failed to write output\n");
    assert!(!cli.stdout.is_empty());
    let failed = |result: Result<(), Error>, call: &str| {
        let error = result.expect_err(call);
        assert!(matches!(error, Error::Search(_)), "{call}: {error}");
        assert_eq!(
            String::from_utf8_lossy(error.message()),
            "BLAST failed to write output\n",
            "{call}"
        );
    };
    let search = validate(Program::Psiblast, &options).unwrap();
    let mut written = Vec::new();
    let result = run(
        &search,
        inputs,
        &mut [("6", &mut written)],
        &mut std::io::sink(),
    );
    failed(result, "run");
    assert_eq!(written, cli.stdout, "run");
    let out = directory.join("report.out");
    failed(
        run_to_file(&search, inputs, "6", &out, &mut std::io::sink()),
        "run_to_file",
    );
    assert_eq!(std::fs::read(&out).unwrap(), cli.stdout, "run_to_file");
    failed(
        run_collect(&search, inputs, &["6"]).map(drop),
        "run_collect",
    );
    let mut batches = run_batches(&search, inputs).unwrap();
    assert!(batches.next().unwrap().is_ok(), "the one batch");
    failed(batches.next().unwrap().map(drop), "the batches' end");
    assert!(batches.next().is_none(), "the batches' end comes once");
    // A file that takes the text: every call ends well.
    let file = directory.join("p.txt");
    let search = validate(
        Program::Psiblast,
        &[
            "-save_pssm_after_last_round",
            "-out_ascii_pssm",
            file.to_str().unwrap(),
        ],
    )
    .unwrap();
    run_collect(&search, inputs, &["6"]).unwrap();
    assert_eq!(std::fs::metadata(&file).unwrap().len(), 6005);
    assert_eq!(run_batches(&search, inputs).unwrap().count(), 1);
    std::fs::remove_dir_all(&directory).unwrap();
}

// Line LIB-API, batches-failed-pssm: an `-out_ascii_pssm` file of the first query that cannot be
// opened (its name is a directory) ends the command line's run after its last query with `BLAST
// failed to write output`, exit status 6: the later query is searched and its files are written.
// So do the batches of `run_batches`, one query each: every batch comes, then the error. With the
// PSSM after the last round (`PssmFiles::end`) and with those of the rounds (`RoundFiles::end`).
#[test]
fn a_pssm_file_that_cannot_be_opened_fails_the_batches_after_their_last() {
    let directory = temp_path("pssm_open");
    let (query, subject) = (fixture("psiblast/q4c_tk_pol.faa"), fixture("PajaWSV.faa"));
    let read = |role: Role, path: &Path| {
        read_fasta(Program::Psiblast, role, &std::fs::read(path).unwrap()).unwrap()
    };
    let (queries, subjects) = (read(Role::Query, &query), read(Role::Subject, &subject));
    let inputs =
        Inputs::new(&queries, &subjects).named(query.to_str().unwrap(), subject.to_str().unwrap());
    let ascii = directory.join("p.txt");
    let blocked = directory.join("p.txt.1");
    // The files that a run leaves, in a new folder where the first name is a directory.
    let files_of = |call: &mut dyn FnMut()| {
        std::fs::create_dir_all(&blocked).unwrap();
        call();
        std::fs::remove_dir(&blocked).unwrap();
        take_files(&directory)
    };
    for rounds in [
        &["-save_pssm_after_last_round"][..],
        &["-num_iterations", "2"],
    ] {
        let context = rounds.join(" ");
        let files = [
            "-save_each_pssm",
            "-out_ascii_pssm",
            ascii.to_str().unwrap(),
        ];
        let options = [rounds, &files].concat();
        let frozen = files_of(&mut || {
            let cli = command(env!("CARGO_BIN_EXE_losat"))
                .arg("psiblast")
                .arg("-query")
                .arg(&query)
                .arg("-subject")
                .arg(&subject)
                .args(&options)
                .args(["-outfmt", "6"])
                .output()
                .unwrap();
            assert_eq!(cli.status.code(), Some(6), "{context}");
            // (after the search's own warnings, which the rounds of the first query give)
            let error = b"BLAST failed to write output\n";
            assert!(cli.stderr.ends_with(error), "{context}");
        });
        assert!(!frozen.is_empty(), "{context}: the later query's file");
        // The records of the same search without PSSM files.
        let plain = validate(Program::Psiblast, rounds.get(..2).unwrap_or(&[])).unwrap();
        let whole = run_collect(&plain, inputs, &["6"]).unwrap();
        let search = validate(Program::Psiblast, &options).unwrap();
        let written = files_of(&mut || {
            let mut batches = run_batches(&search, inputs).unwrap();
            let mut hsps = Vec::new();
            for query in 0..2 {
                let batch = batches.next().unwrap();
                let batch = batch.unwrap_or_else(|error| panic!("{context}, {query}: {error}"));
                assert_eq!(batch.query_indices, query..query + 1, "{context}");
                hsps.extend(batch.hsps);
            }
            assert!(hsps == whole.hsps, "{context}: the records");
            let error = batches.next().unwrap().expect_err("the batches' end");
            assert!(matches!(error, Error::Search(_)), "{context}: {error}");
            assert_eq!(
                String::from_utf8_lossy(error.message()),
                "BLAST failed to write output\n",
                "{context}"
            );
            assert!(batches.next().is_none(), "{context}: the end comes once");
        });
        assert!(written == frozen, "{context}: the batches' files");
    }
    std::fs::remove_dir_all(&directory).unwrap();
}

// Line WQA D48 review r1b M1 (2026-12-06): an `-out_pssm` text that the file's buffer holds whole
// (2,023 bytes; `psiblast_pssm_files.rs`
// `a_pssm_file_that_fails_only_at_its_close_gets_ncbis_posts_and_the_run_goes_on`) fails only at
// its object stream's `Close`, on `/dev/full`: NCBI's chain of posts goes to the call's
// diagnostics where the command line's goes to its standard error, the run goes on to its report's
// end, and the call ends with `BLAST failed to write output` as the command line's ends with exit
// status 6 (NCBI's with status 0; Owner 「失敗時は exit 6 に直す」, 2026-12-05, Q-WQA3=A).
#[cfg(target_os = "linux")]
#[test]
fn a_pssm_file_that_fails_at_its_close_fails_the_call_after_its_report() {
    let pssm =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/pssm/ps9_xml_bin_dl_ctrl.asnb");
    let database = engine_tests("db_search/paja");
    let options = [
        "-save_pssm_after_last_round",
        "-evalue",
        "1e-200",
        "-num_iterations",
        "2",
        "-out_pssm",
        "/dev/full",
    ];
    let cli = command(env!("CARGO_BIN_EXE_losat"))
        .arg("psiblast")
        .arg("-in_pssm")
        .arg(&pssm)
        .args(["-db", database.as_str(), "-num_threads", "1"])
        .args(options)
        .output()
        .unwrap();
    assert_eq!(cli.status.code(), Some(6));
    let posts = cli
        .stderr
        .strip_suffix(b"BLAST failed to write output\n")
        .expect("the command line's end");
    let close = b"cannot close output stream\n";
    assert_eq!(
        posts.windows(close.len()).filter(|at| at == close).count(),
        6,
        "two saves' chains"
    );
    let search = validate(Program::Psiblast, &options).unwrap();
    let inputs = Inputs::pssm_database(&pssm, &database);
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    let error = run(&search, inputs, &mut [("0", &mut report)], &mut diagnostics)
        .expect_err("the call fails");
    assert!(matches!(error, Error::Search(_)), "{error}");
    assert_eq!(
        String::from_utf8_lossy(error.message()),
        "BLAST failed to write output\n"
    );
    assert_eq!(report, cli.stdout);
    assert_eq!(diagnostics, posts);
}

#[test]
fn the_writers_of_a_run_receive_the_reports_of_the_collected_run() {
    for case in [&CASES[0], &CASES[1], &CASES[WARNINGS_CASE]] {
        let context = format!("{} {:?}", case.program, case.options);
        let (query, subject) = (fixture(case.query), fixture(case.subject));
        let collected = api(case, &query, &subject, &[]);
        let query_bytes = std::fs::read(&query).unwrap();
        let subject_bytes = std::fs::read(&subject).unwrap();
        let queries = read_fasta(case.program, Role::Query, &query_bytes).unwrap();
        let subjects = read_fasta(case.program, Role::Subject, &subject_bytes).unwrap();
        let search = validate(case.program, case.options).unwrap();
        let inputs = Inputs::new(&queries, &subjects)
            .named(query.to_str().unwrap(), subject.to_str().unwrap());
        let mut writers: Vec<Vec<u8>> = vec![Vec::new(); case.formats.len()];
        let mut diagnostics = Vec::new();
        {
            let mut reports: Vec<(&str, &mut (dyn std::io::Write + Send))> = case
                .formats
                .iter()
                .zip(writers.iter_mut())
                .map(|(outfmt, writer)| (*outfmt, writer as &mut (dyn std::io::Write + Send)))
                .collect();
            run(&search, inputs, &mut reports, &mut diagnostics)
                .unwrap_or_else(|error| panic!("{context}: {error}"));
        }
        for (written, report) in writers.iter().zip(&collected.reports) {
            assert!(written == &report.bytes, "{context}: {}", report.outfmt);
        }
        assert_eq!(diagnostics, collected.diagnostics, "{context}: diagnostics");
    }
}

#[test]
fn two_searches_at_once_give_the_reports_of_each_alone() {
    let cases = [&CASES[0], &CASES[3]];
    let alone: Vec<Outcome> = cases
        .iter()
        .map(|case| {
            api(
                case,
                &fixture(case.query),
                &fixture(case.subject),
                &["-num_threads", "2"],
            )
        })
        .collect();
    let together: Vec<Outcome> = std::thread::scope(|scope| {
        let handles: Vec<_> = cases
            .iter()
            .map(|case| {
                scope.spawn(move || {
                    api(
                        case,
                        &fixture(case.query),
                        &fixture(case.subject),
                        &["-num_threads", "2"],
                    )
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|handle| handle.join().expect("a search thread"))
            .collect()
    });
    for ((case, alone), together) in cases.iter().zip(&alone).zip(&together) {
        assert_eq!(alone, together, "{}: at once versus alone", case.program);
        assert!(
            !alone.hsps.is_empty(),
            "{}: the case has hits",
            case.program
        );
    }
}

/// One run of `run_batches`, split in two: the start (`run_batches`), then its batches.
struct BatchRun {
    search: losat::api::Search,
    queries: Vec<FastaRecord>,
    subjects: Vec<FastaRecord>,
    pssm: Option<(PathBuf, String)>,
}

impl BatchRun {
    /// psiblast `-in_pssm` of the PSSM whose query's annotations make NCBI's object manager fail
    /// its main thread's diagnostic stream (`Failed to parse location of`, 1204.6), after which
    /// its later posts print their headers alone (the fixture `db.ps.inpssm.d3.om.k01_failed_then_warn`).
    fn muting(directory: &Path, threads: &str) -> BatchRun {
        let case = PssmCase {
            program: Program::Psiblast,
            pssm: "fixtures/pssm/d3om_k01_failed_then_alwarn.asn.gz",
            subject: "db_search/paja",
            database: true,
            options: &[],
        };
        BatchRun {
            search: validate(
                Program::Psiblast,
                &["-comp_based_stats", "0", "-num_threads", threads],
            )
            .unwrap(),
            queries: Vec::new(),
            subjects: Vec::new(),
            pssm: Some((case.file(directory), engine_tests(case.subject).to_string())),
        }
    }

    /// blastp of a query that NCBI warns about (`Warning: [blastp] Query_1 p1: Could not
    /// calculate ungapped Karlin-Altschul parameters ...`), a post of the main thread.
    fn warning(threads: &str) -> BatchRun {
        let subjects = read_fasta(
            Program::Blastp,
            Role::Subject,
            &std::fs::read(fixture("outfmt0/e2e_many_subject.faa")).unwrap(),
        )
        .unwrap();
        BatchRun {
            search: validate(Program::Blastp, &["-num_threads", threads]).unwrap(),
            queries: read_fasta(
                Program::Blastp,
                Role::Query,
                b">p1\nXXXXXXXXXXXXXXXXXXXXXXXXX\n",
            )
            .unwrap(),
            subjects,
            pssm: None,
        }
    }

    fn inputs(&self) -> Inputs<'_> {
        match &self.pssm {
            Some((pssm, database)) => Inputs::pssm_database(pssm, database),
            None => Inputs::new(&self.queries, &self.subjects),
        }
    }

    /// The diagnostics of every batch.
    fn diagnostics(batches: losat::api::Batches<'_>) -> Vec<u8> {
        batches
            .flat_map(|batch| batch.unwrap().diagnostics)
            .collect()
    }

    fn alone(&self) -> Vec<u8> {
        BatchRun::diagnostics(run_batches(&self.search, self.inputs()).unwrap())
    }
}

// Line RG D3-1 review 4 B1: NCBI's object manager fails the main thread's diagnostic stream of
// one run (one application); in the library each call is a run, and a call's failed stream mutes
// no other call's posts, nor does another call's start unmute them: two calls whose batches one
// thread takes in turn, and two calls at once on two threads, write the diagnostics of each alone.
#[test]
fn a_failed_diagnostic_stream_is_its_own_runs() {
    let directory = temp_path("muted_streams");
    std::fs::create_dir_all(&directory).unwrap();
    let (muted_alone, warning_alone) = (
        BatchRun::muting(&directory, "1").alone(),
        BatchRun::warning("1").alone(),
    );
    assert!(
        muted_alone.starts_with(b"Error: (1204.6) [psiblast] Failed to parse location of \n"),
        "{}",
        String::from_utf8_lossy(&muted_alone)
    );
    assert!(
        warning_alone.starts_with(b"Warning: [blastp] Query_1 p1: Could not calculate"),
        "{}",
        String::from_utf8_lossy(&warning_alone)
    );
    // One thread takes the batches: both calls start, then the muting call's batch, then the
    // other's; and the other way round. With `-num_threads` 2 each batch has a pool of its own,
    // whose worker posts to its call's stream.
    for (threads, muting_first) in [("1", true), ("1", false), ("2", true), ("2", false)] {
        let muting = BatchRun::muting(&directory, threads);
        let warning = BatchRun::warning(threads);
        let place = format!("-num_threads {threads}, muting first {muting_first}");
        let mut muted = run_batches(&muting.search, muting.inputs()).unwrap();
        let mut warned = run_batches(&warning.search, warning.inputs()).unwrap();
        let (mut muted_text, mut warned_text) = (Vec::new(), Vec::new());
        if muting_first {
            muted_text.extend(muted.next().unwrap().unwrap().diagnostics);
            warned_text.extend(BatchRun::diagnostics(warned));
            muted_text.extend(BatchRun::diagnostics(muted));
        } else {
            warned_text.extend(warned.next().unwrap().unwrap().diagnostics);
            muted_text.extend(BatchRun::diagnostics(muted));
            warned_text.extend(BatchRun::diagnostics(warned));
        }
        assert_eq!(muted_text, muted_alone, "{place}");
        assert_eq!(warned_text, warning_alone, "{place}");
    }
    // Two threads: both calls start, then each searches on its thread (the muting call first),
    // with pools of two threads. The threads hand over by channels, not barriers: a thread that
    // panics drops its senders, the other thread's receive fails, and the test fails instead of
    // waiting forever.
    let (muting, warning) = (BatchRun::muting(&directory, "2"), BatchRun::warning("2"));
    let (muting_run, warning_run) = (&muting, &warning);
    let (muted_started, muted_started_seen) = std::sync::mpsc::channel::<()>();
    let (warned_started, warned_started_seen) = std::sync::mpsc::channel::<()>();
    let (muted_done, muted_done_seen) = std::sync::mpsc::channel::<()>();
    let (muted_text, warned_text) = std::thread::scope(|scope| {
        let muted = scope.spawn(move || {
            let batches = run_batches(&muting_run.search, muting_run.inputs()).unwrap();
            let _ = muted_started.send(());
            warned_started_seen.recv().expect("the other call started");
            let text = BatchRun::diagnostics(batches);
            let _ = muted_done.send(());
            text
        });
        let warned = scope.spawn(move || {
            let batches = run_batches(&warning_run.search, warning_run.inputs()).unwrap();
            let _ = warned_started.send(());
            muted_started_seen.recv().expect("the muting call started");
            muted_done_seen.recv().expect("the muting call searched");
            BatchRun::diagnostics(batches)
        });
        (muted.join().unwrap(), warned.join().unwrap())
    });
    assert_eq!(muted_text, muting.alone(), "two threads");
    assert_eq!(warned_text, warning.alone(), "two threads");
    assert_eq!(muted_text, muted_alone, "two threads: as with one");
    let _ = std::fs::remove_dir_all(&directory);
}

#[test]
fn the_example_prints_the_command_lines_report_and_writes_only_its_warnings_to_stderr() {
    let example = example_binary("library_search");
    for (case, warnings) in [(&CASES[0], false), (&CASES[WARNINGS_CASE], true)] {
        let (query, subject) = (fixture(case.query), fixture(case.subject));
        let (bytes, stderr) = cli(case, &query, &subject, "6");
        let output = command(example.to_str().unwrap())
            .arg(case.program.name())
            .arg(&query)
            .arg(&subject)
            .args(case.options)
            .output()
            .expect("run the example");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(
            output.stdout == bytes,
            "{}: the example's report differs",
            case.program
        );
        assert_eq!(output.stderr, stderr, "{}: standard error", case.program);
        assert_eq!(
            warnings,
            !stderr.is_empty(),
            "{}: the case's warnings",
            case.program
        );
    }
}

/// One database search: a program, a query and a database under `LOSAT/tests`, and options. The
/// whole set of database searches through the API is `tests/db_search_fixtures.py check --library`.
struct DatabaseCase {
    program: Program,
    query: &'static str,
    db: &'static str,
    options: &'static [&'static str],
}

const DATABASE_CASES: &[DatabaseCase] = &[
    DatabaseCase {
        program: Program::Blastn,
        query: "seqdb/nucl.fna",
        db: "seqdb/db/nucl_v5",
        options: &["-task", "blastn"],
    },
    DatabaseCase {
        program: Program::Blastp,
        query: "seqdb/prot.faa",
        db: "seqdb/db/prot_v5",
        options: &[],
    },
    // A sequence with parsed Seq-ids shows the ids of its definition lines.
    DatabaseCase {
        program: Program::Blastp,
        query: "db_search/ids/ids_q.faa",
        db: "db_search/ids/prot_v5",
        options: &[],
    },
    DatabaseCase {
        program: Program::Blastx,
        query: "db_search/bslice_q.fna",
        db: "db_search/bslice",
        options: &[],
    },
    DatabaseCase {
        program: Program::Blastx,
        query: "db_search/ids/ids_q.fna",
        db: "db_search/ids/prot_v5",
        options: &[],
    },
    DatabaseCase {
        program: Program::Tblastn,
        query: "db_search/tslice_q.faa",
        db: "db_search/tslice",
        options: &[],
    },
    DatabaseCase {
        program: Program::Tblastx,
        query: "db_search/xslice_q.fna",
        db: "db_search/xslice",
        options: &[],
    },
    DatabaseCase {
        program: Program::Psiblast,
        query: "fasta/psiblast/tk.faa",
        db: "db_search/paja",
        options: &[],
    },
    // psiblast's rounds: 9 subjects in round 1, 5 in round 2, converged (the fixture
    // `db.ps.it.it3.tk.7`); each round's hit list ranks its own subjects.
    DatabaseCase {
        program: Program::Psiblast,
        query: "fasta/psiblast/tk.faa",
        db: "db_search/paja",
        options: &["-num_iterations", "3"],
    },
    // psiblast's rounds of the second query record: `-query_loc` starts past the end of the first
    // (10 letters), which NCBI's reader skips (the fixture `db.ps.it.qloc.skip.6`).
    DatabaseCase {
        program: Program::Psiblast,
        query: "fasta/psiblast/q4a_skip.faa",
        db: "db_search/paja",
        options: &["-num_iterations", "2", "-query_loc", "20-300"],
    },
];

fn engine_tests(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join(name)
        .to_str()
        .unwrap()
        .to_string()
}

impl DatabaseCase {
    /// The query file's records and the search, as `-db` runs them.
    fn read(&self) -> (Vec<u8>, Vec<FastaRecord>, losat::api::Search) {
        let bytes = std::fs::read(engine_tests(self.query)).unwrap();
        let search = validate(self.program, self.options).unwrap();
        let (records, none) = read_inputs(&search, &bytes, b"").unwrap();
        assert!(none.is_empty());
        (bytes, records, search)
    }

    /// The command line's report for one `-outfmt`.
    fn cli(&self, outfmt: &str) -> Vec<u8> {
        let output = command(env!("CARGO_BIN_EXE_losat"))
            .arg(self.program.name())
            .arg("-query")
            .arg(engine_tests(self.query))
            .arg("-db")
            .arg(engine_tests(self.db))
            .args(self.options)
            .arg("-outfmt")
            .arg(outfmt)
            .output()
            .expect("run the command line");
        assert!(
            output.status.success(),
            "{} {} -outfmt {outfmt}: {}",
            self.program,
            self.db,
            String::from_utf8_lossy(&output.stderr)
        );
        output.stdout
    }
}

#[test]
fn a_database_search_is_the_command_lines() {
    for case in DATABASE_CASES {
        let context = format!("{} {}", case.program, case.db);
        let (_, records, search) = case.read();
        let db = engine_tests(case.db);
        let query_name = engine_tests(case.query);
        let inputs = Inputs::database(&records, &db).named(&query_name, "ignored");
        // psiblast writes the first three and the columns (`PsiblastArgs::check_outfmt`).
        let formats: &[&str] = match case.program {
            Program::Psiblast => &["6", "0", "7", COLUMNS],
            _ => &["6", "0", "7", COLUMNS, "5", "11"],
        };
        let outcome = run_collect(&search, inputs, formats).unwrap();
        for (report, outfmt) in outcome.reports.iter().zip(formats) {
            assert!(
                report.bytes == case.cli(outfmt),
                "{context} -outfmt {outfmt}"
            );
        }
        assert!(!outcome.hsps.is_empty(), "{context}");
        // The typed values are the columns, each row's span in every report that has rows.
        let table = &outcome.reports[3].bytes;
        let rows = rows(table);
        assert_eq!(rows.len(), outcome.hsps.len(), "{context}");
        for (hsp, row) in outcome.hsps.iter().zip(rows) {
            check_columns(&context, hsp, &table[row]);
            assert!(outcome.reports[0].spans[hsp.index].is_some(), "{context}");
            assert!(outcome.reports[1].spans[hsp.index].is_some(), "{context}");
            assert!(
                outcome.reports[1].subject_headings[hsp.index].is_some(),
                "{context}"
            );
        }
        // One sequence has one ordinal id, whichever query hit it.
        let mut ids = std::collections::HashMap::new();
        for hsp in &outcome.hsps {
            let id = ids
                .entry(hsp.s_idx)
                .or_insert_with(|| hsp.subject_id.clone());
            assert_eq!(*id, hsp.subject_id, "{context}");
        }
        // The statistics are those of the XML report.
        if let Some(xml) = outcome.reports.get(4) {
            let xml = String::from_utf8_lossy(&xml.bytes);
            let searched: Vec<usize> = (0..records.len()).collect();
            check_statistics(&context, &outcome, &xml, &searched);
        }
    }
}

/// Fix round F3 of #1991 (review RR-b3b, N3): under `-db_hard_mask` the Seq-align of a BLASTN HSP
/// counts a masked letter as a mismatch, and the shown rows count it from the stored letters
/// (`blastn::pairwise`; rows `db.dbmask.hard.*`). The record's identities are the rows', and its
/// mismatches are the alignment's length less those and the gaps, as the table whose fields read
/// the rows (`COLUMNS`) writes them: q4 against s1 of the alias `zh_a5` has 594 and 6 there, and 570
/// and 30 in NCBI's table without such fields (row `db.dbmask.hard.za5.mega.6`).
#[test]
fn a_hard_masked_blastn_record_has_the_mismatches_of_its_row() {
    let case = DatabaseCase {
        program: Program::Blastn,
        query: "db_search/dbmask/q.fna",
        db: "db_search/dbmask/zh_a5",
        options: &["-db_hard_mask", "11"],
    };
    let context = format!("{} {} -db_hard_mask 11", case.program, case.db);
    let (_, records, search) = case.read();
    let db = engine_tests(case.db);
    let query_name = engine_tests(case.query);
    let inputs = Inputs::database(&records, &db).named(&query_name, "ignored");
    let outcome = run_collect(&search, inputs, &[COLUMNS]).unwrap();
    let table = &outcome.reports[0].bytes;
    assert!(*table == case.cli(COLUMNS), "{context}");
    let rows = rows(table);
    assert_eq!(rows.len(), outcome.hsps.len(), "{context}");
    for (hsp, row) in outcome.hsps.iter().zip(rows) {
        check_columns(&context, hsp, &table[row]);
    }
    // The case keeps an HSP whose Seq-align counts (NCBI's frozen table: nident, mismatch) are not
    // its record's, else it pins nothing.
    let frozen = std::fs::read_to_string(engine_tests(
        "fixtures/db_search/db.dbmask.hard.za5.mega.6.out",
    ))
    .unwrap();
    let aligned: Vec<(usize, i64)> = frozen
        .lines()
        .map(|row| {
            let fields: Vec<&str> = row.split('\t').collect();
            (fields[13].parse().unwrap(), fields[4].parse().unwrap())
        })
        .collect();
    assert_eq!(aligned.len(), outcome.hsps.len(), "{context}");
    assert!(
        outcome
            .hsps
            .iter()
            .zip(&aligned)
            .any(|(hsp, &counts)| (hsp.num_ident, hsp.mismatch) != counts),
        "{context}: every record has the Seq-align's counts"
    );
}

/// A PSSM query (series Q item Q6b): `Inputs::pssm` and `Inputs::pssm_database`, the command
/// line's `-in_pssm` of psiblast and tblastn (PSI-TBLASTN), against records and a database. The
/// whole set of PSSM queries through the API is `tests/db_search_fixtures.py check --library`.
struct PssmCase {
    program: Program,
    /// Under `tests/`; `.gz` is inflated into a file of its own first (the harness does the same).
    pssm: &'static str,
    /// Under `tests/`: a FASTA subject set (`-subject`), or a database (`-db`).
    subject: &'static str,
    database: bool,
    options: &'static [&'static str],
}

const PSSM_CASES: &[PssmCase] = &[
    PssmCase {
        program: Program::Psiblast,
        pssm: "fixtures/pssm/ps4_tk_paja.asn.gz",
        subject: "fasta/PajaWSV.faa",
        database: false,
        options: &[],
    },
    PssmCase {
        program: Program::Psiblast,
        pssm: "fixtures/pssm/ps4_tk_paja.asn.gz",
        subject: "db_search/paja",
        database: true,
        options: &[],
    },
    // The rounds of a PSSM query (`-in_pssm` with `-num_iterations`, item PS5b of line PS).
    PssmCase {
        program: Program::Psiblast,
        pssm: "fixtures/pssm/ps4_tk_paja.asn.gz",
        subject: "db_search/paja",
        database: true,
        options: &["-num_iterations", "3"],
    },
    PssmCase {
        program: Program::Tblastn,
        pssm: "db_search/of1/tnq1.pssm",
        subject: "db_search/of1/tns.fa",
        database: false,
        options: &[],
    },
    PssmCase {
        program: Program::Tblastn,
        pssm: "fixtures/pssm/ps7_ts1_tslice.asn.gz",
        subject: "db_search/tslice",
        database: true,
        options: &[],
    },
];

impl PssmCase {
    /// The PSSM file as the command line reads it: the fixture, or its inflated copy in `directory`.
    fn file(&self, directory: &Path) -> PathBuf {
        let path = PathBuf::from(engine_tests(self.pssm));
        if !self.pssm.ends_with(".gz") {
            return path;
        }
        let mut bytes = Vec::new();
        std::io::Read::read_to_end(
            &mut flate2::read::GzDecoder::new(std::fs::read(&path).unwrap().as_slice()),
            &mut bytes,
        )
        .unwrap();
        let inflated = directory.join(path.file_stem().unwrap());
        std::fs::write(&inflated, bytes).unwrap();
        inflated
    }

    /// The command line's report for one `-outfmt`, and its standard error.
    fn cli(&self, pssm: &Path, extra: &[&str], outfmt: &str) -> (Vec<u8>, Vec<u8>) {
        let output = command(env!("CARGO_BIN_EXE_losat"))
            .arg(self.program.name())
            .arg("-in_pssm")
            .arg(pssm)
            .arg(if self.database { "-db" } else { "-subject" })
            .arg(engine_tests(self.subject))
            .args(self.options)
            .args(extra)
            .arg("-outfmt")
            .arg(outfmt)
            .output()
            .expect("run the command line");
        assert!(
            output.status.success(),
            "{} {} -outfmt {outfmt}: {}",
            self.program,
            self.pssm,
            String::from_utf8_lossy(&output.stderr)
        );
        (output.stdout, output.stderr)
    }
}

#[test]
fn a_pssm_query_is_the_command_lines() {
    let directory = temp_path("pssm_query");
    std::fs::create_dir_all(&directory).unwrap();
    for case in PSSM_CASES {
        let context = format!(
            "{} {} {} {:?}",
            case.program, case.pssm, case.subject, case.options
        );
        let pssm = case.file(&directory);
        let search = validate(case.program, case.options).unwrap();
        let subject = engine_tests(case.subject);
        let subjects = match case.database {
            true => Vec::new(),
            false => read_fasta(
                case.program,
                Role::Subject,
                &std::fs::read(&subject).unwrap(),
            )
            .unwrap(),
        };
        let inputs = match case.database {
            true => Inputs::pssm_database(&pssm, &subject),
            false => Inputs::pssm(&pssm, &subjects).named("ignored", &subject),
        };
        let formats = ["6", "0", "7", COLUMNS];
        let outcome = run_collect(&search, inputs, &formats)
            .unwrap_or_else(|error| panic!("{context}: {error}"));
        for (report, outfmt) in outcome.reports.iter().zip(formats) {
            let (stdout, stderr) = case.cli(&pssm, &[], outfmt);
            assert!(report.bytes == stdout, "{context} -outfmt {outfmt}");
            if outfmt == "6" {
                assert_eq!(
                    outcome.diagnostics, stderr,
                    "{context}: the diagnostics are the command line's"
                );
            }
        }
        // One query, the PSSM's: query 0, with its statistics and rounds.
        assert!(!outcome.hsps.is_empty(), "{context}");
        assert!(outcome.hsps.iter().all(|hsp| hsp.q_idx == 0), "{context}");
        assert_eq!(outcome.query_stats.len(), 1, "{context}");
        assert!(outcome.query_stats[0].is_some(), "{context}");
        assert_eq!(outcome.rounds.len(), 1, "{context}");
        let rounds = outcome.hsps.iter().map(|hsp| hsp.round).max().unwrap();
        assert_eq!(outcome.rounds[0].stats.len() as u32, rounds, "{context}");
        if case.options.contains(&"-num_iterations") {
            assert!(rounds > 1, "{context}");
        }
        let table = &outcome.reports[3].bytes;
        let rows = rows(table);
        assert_eq!(rows.len(), outcome.hsps.len(), "{context}");
        for (hsp, row) in outcome.hsps.iter().zip(rows) {
            check_columns(&context, hsp, &table[row]);
            assert!(outcome.reports[0].spans[hsp.index].is_some(), "{context}");
        }
        // One batch, the same records: NCBI reads no query batches for a PSSM query.
        let batches = run_batches(&search, inputs).unwrap();
        assert_eq!(batches.query_count(), 1, "{context}");
        let batches: Vec<_> = batches.map(Result::unwrap).collect();
        assert_eq!(batches.len(), 1, "{context}");
        assert_eq!(batches[0].query_indices, 0..1, "{context}");
        assert_eq!(batches[0].hsps, outcome.hsps, "{context}");
        assert_eq!(batches[0].query_stats, outcome.query_stats, "{context}");
        assert_eq!(batches[0].rounds, outcome.rounds, "{context}");
        // The writer of `run` and the file of `run_to_file` hold the same bytes.
        let mut written = Vec::new();
        let mut diagnostics = Vec::new();
        run(
            &search,
            inputs,
            &mut [("6", &mut written)],
            &mut diagnostics,
        )
        .unwrap();
        assert!(written == outcome.reports[0].bytes, "{context}");
        let out = directory.join("out.6");
        run_to_file(&search, inputs, "6", &out, &mut Vec::new()).unwrap();
        assert!(
            std::fs::read(&out).unwrap() == outcome.reports[0].bytes,
            "{context}"
        );
    }
    // The rounds of a PSSM query write the command line's PSSM files.
    let case = &PSSM_CASES[2];
    let pssm = case.file(&directory);
    let (api_file, cli_file) = (directory.join("api.txt"), directory.join("cli.txt"));
    let options = [
        case.options,
        &["-out_ascii_pssm", api_file.to_str().unwrap()],
    ]
    .concat();
    let search = validate(case.program, &options).unwrap();
    let database = engine_tests(case.subject);
    let outcome = run_collect(&search, Inputs::pssm_database(&pssm, &database), &["6"]).unwrap();
    let (stdout, _) = case.cli(&pssm, &["-out_ascii_pssm", cli_file.to_str().unwrap()], "6");
    assert!(outcome.reports[0].bytes == stdout);
    assert!(std::fs::read(&api_file).unwrap() == std::fs::read(&cli_file).unwrap());
    // Each format is written as the command line writes it alone: psiblast's `-in_pssm` writes
    // the XML2 and JSON documents (item PS15b-4 of line PS) with the other formats, whatever the
    // order of the formats.
    let search = validate(Program::Psiblast, &[]).unwrap();
    for formats in [&["6", "16"][..], &["16", "6"], &["0", "15"]] {
        let outcome =
            run_collect(&search, Inputs::pssm_database(&pssm, &database), formats).unwrap();
        assert_eq!(outcome.reports.len(), formats.len(), "{formats:?}");
        for (report, format) in outcome.reports.iter().zip(formats) {
            let (stdout, _) = PSSM_CASES[1].cli(&pssm, &[], format);
            assert!(report.bytes == stdout, "{formats:?}: outfmt {format}");
        }
    }
    let outcome = run_collect(
        &search,
        Inputs::pssm_database(&pssm, &database),
        &["6", "10", "20"],
    )
    .unwrap();
    assert_eq!(outcome.reports.len(), 3);
    // A PSSM file the command line cannot read is its error, and so is `-query_loc` with it.
    let missing = directory.join("none.asn");
    let search = validate(Program::Psiblast, &[]).unwrap();
    let subjects = read_fasta(
        Program::Psiblast,
        Role::Subject,
        &std::fs::read(fixture("PajaWSV.faa")).unwrap(),
    )
    .unwrap();
    let error = run_collect(&search, Inputs::pssm(&missing, &subjects), &["6"]).unwrap_err();
    let output = command(env!("CARGO_BIN_EXE_losat"))
        .args(["psiblast", "-in_pssm"])
        .arg(&missing)
        .arg("-subject")
        .arg(fixture("PajaWSV.faa"))
        .args(["-outfmt", "6"])
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert_eq!(
        error.message().trim_ascii_end(),
        output.stderr.trim_ascii_end(),
        "{error}"
    );
    let ranged = validate(Program::Tblastn, &["-query_loc", "1-10"]).unwrap();
    assert!(matches!(
        run_collect(&ranged, Inputs::pssm(&missing, &[]), &["6"]),
        Err(Error::Argv(_))
    ));
    // Under `-parse_deflines` a subject record with the PSSM query's id is refused, as on the
    // command line (the fixtures `db.ps.q1b.rej.subj.pd`, `db.tbn.inpssm.q1b.rej.subj.pd`): the
    // records of `read_inputs` were read in a scope of their own.
    for (program, subject) in [
        (Program::Psiblast, "fasta/psiblast/q1_subj_ids.faa"),
        (Program::Tblastn, "fasta/psiblast/q1b_gi_nt.fna"),
    ] {
        let search = validate(program, &["-parse_deflines"]).unwrap();
        let (_, subjects) =
            read_inputs(&search, b"", &std::fs::read(engine_tests(subject)).unwrap()).unwrap();
        let pssm = PathBuf::from(engine_tests("fixtures/pssm/q1b_gi.asn"));
        let error = run_collect(&search, Inputs::pssm(&pssm, &subjects), &["6"]).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("a query and a subject record have the Seq-id gi|4504347"),
            "{program}: {error}"
        );
    }
    std::fs::remove_dir_all(&directory).unwrap();
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:506, 537
/// A PSSM whose query's annotations fail the diagnostic stream (after the database is opened)
/// mutes what the run posts later, not what a later search of the call posts for the database: the
/// `-seqidlist` warning is whole in the archive of the call's second search, as in the command
/// line's archive, and not its header alone. Until line LIB-SESSION PR A the second search opened
/// the database again, with the stream failed, and its archive held the header alone. The archive
/// is where a later search's messages show: the call's diagnostics are the first search's.
#[test]
fn a_later_search_of_a_muting_pssm_keeps_the_list_warning_as_the_command_line() {
    let directory = temp_path("muted_list_warning");
    std::fs::create_dir_all(&directory).unwrap();
    let case = PssmCase {
        program: Program::Psiblast,
        pssm: "fixtures/pssm/d3om_k01_failed_then_alwarn.asn.gz",
        subject: "db_search/taxfilter/tfp",
        database: true,
        options: &["-comp_based_stats", "0"],
    };
    let pssm = case.file(&directory);
    let list = engine_tests("db_search/seqidlist/sl_tfp.txt");
    let extra = ["-seqidlist", list.as_str()];
    let database = engine_tests(case.subject);
    let search = validate(case.program, &[case.options, &extra].concat()).unwrap();
    let inputs = Inputs::pssm_database(&pssm, &database);
    // The first format is the first search's: XML's lists are cut before the PSSM, the archive's
    // are not cut, alone or in the search of outfmt 6 (`search_groups`).
    for formats in [&["5", "11"][..], &["11", "5"], &["5", "6", "11"]] {
        let outcome = run_collect(&search, inputs, formats)
            .unwrap_or_else(|error| panic!("{formats:?}: {error}"));
        assert_eq!(outcome.reports.len(), formats.len());
        for (index, (report, outfmt)) in outcome.reports.iter().zip(formats).enumerate() {
            let (stdout, stderr) = case.cli(&pssm, &extra, outfmt);
            if index == 0 {
                let text = String::from_utf8_lossy(&stderr);
                assert!(
                    text.starts_with("Warning: [psiblast] To obtain better run time performance"),
                    "the list's warning, whole: {text}"
                );
                assert!(
                    text.ends_with("\nWarning: (1207.4) [psiblast] \n"),
                    "a post after the stream failed, its header alone: {text}"
                );
                assert_eq!(outcome.diagnostics, stderr, "{formats:?}: the diagnostics");
            }
            if *outfmt == "11" {
                let archive = String::from_utf8_lossy(&stdout);
                assert!(
                    archive.contains("message \"Warning: [psiblast] To obtain better run time"),
                    "the command line's archive holds the list's warning"
                );
            }
            assert!(
                report.bytes == stdout,
                "{formats:?}: -outfmt {outfmt}\n--- call\n{}\n--- cli\n{}",
                String::from_utf8_lossy(&report.bytes),
                String::from_utf8_lossy(&stdout)
            );
        }
    }
    let _ = std::fs::remove_dir_all(&directory);
}

/// Two `-subject` records of one weak id family under `-parse_deflines` (`gb|AAA00001|` and
/// `gb|AAA00001.1|`, one accession without and with a version, `x7s7/v_s1.fa`): `read_inputs`
/// reads them, and every search of them writes NCBI's bytes, as the command line does (line DBID
/// item s7v): the table shows each record as itself (row `db.x7.s7.v.bp.f6`), alone and beside the
/// archive (NCBI's archive of such records: row `db.x7.s7.bp.v3.f11`,
/// `tests/db_search_fixtures.py check --library`), and `run_batches`, whose batches write the
/// tabular format, searches them too.
#[test]
fn weak_id_family_subjects_by_format() {
    const TABLE: &str = "6 qseqid sseqid slen pident";
    let search = validate(Program::Blastp, &["-parse_deflines", "-evalue", "1e-5"]).unwrap();
    let (queries, subjects) = read_inputs(
        &search,
        &std::fs::read(engine_tests("db_search/x7s7/v_q.fa")).unwrap(),
        &std::fs::read(engine_tests("db_search/x7s7/v_s1.fa")).unwrap(),
    )
    .unwrap();
    let inputs = Inputs::new(&queries, &subjects);
    let frozen = std::fs::read(engine_tests("fixtures/db_search/db.x7.s7.v.bp.f6.out")).unwrap();
    for formats in [&[TABLE][..], &["11", TABLE], &[TABLE, "11"]] {
        let outcome = run_collect(&search, inputs, formats)
            .unwrap_or_else(|error| panic!("{formats:?}: {error}"));
        let table = outcome
            .reports
            .iter()
            .find(|report| report.outfmt == TABLE)
            .unwrap();
        assert!(
            table.bytes == frozen,
            "{formats:?}\n{}",
            String::from_utf8_lossy(&table.bytes)
        );
    }
    let batches: Vec<_> = run_batches(&search, inputs)
        .unwrap()
        .collect::<Result<_, _>>()
        .unwrap();
    assert_eq!(
        batches.iter().map(|batch| batch.hsps.len()).sum::<usize>(),
        2
    );
}

/// Such a pair of which one record has no title (`x7s7/v_map_s.fa`: `gb|AAA00001| part A` and
/// `gb|AAA00001.1|`): a call of PSIBLAST is refused with the command line's message where one of its
/// formats makes titles; the tables, the archive and `run_batches` take the records. BLASTP writes
/// each hit as its own record (#2709), the untitled one too, in every format (row
/// `db.x7.s7.v.bp.map1.reject`, NCBI's bytes).
#[test]
fn an_untitled_weak_pair_is_refused_where_a_format_makes_titles() {
    let [query, subject] =
        ["v_map_q.fa", "v_map_s.fa"].map(|name| engine_tests(&format!("db_search/x7s7/{name}")));
    let options: &'static [&'static str] = &["-parse_deflines", "-evalue", "1e-3"];
    for program in [Program::Psiblast, Program::Blastp] {
        let case = Case {
            program,
            query: "",
            subject: "",
            options,
            formats: &[],
        };
        let search = validate(program, options).unwrap();
        let (queries, subjects) = read_inputs(
            &search,
            &std::fs::read(&query).unwrap(),
            &std::fs::read(&subject).unwrap(),
        )
        .unwrap();
        let inputs = Inputs::new(&queries, &subjects).named(&query, &subject);
        for formats in [&["0"][..], &["0", "6"], &["6", "0"], &["11", "5"]] {
            let outcome = run_collect(&search, inputs, formats);
            if program == Program::Blastp {
                let outcome =
                    outcome.unwrap_or_else(|error| panic!("{program} {formats:?}: {error}"));
                for report in outcome
                    .reports
                    .iter()
                    .filter(|report| report.outfmt != "11")
                {
                    let (bytes, _) = cli(&case, query.as_ref(), subject.as_ref(), &report.outfmt);
                    assert!(
                        !bytes.is_empty() && report.bytes == bytes,
                        "{program} {formats:?}: -outfmt {}",
                        report.outfmt
                    );
                }
                continue;
            }
            let error = outcome.unwrap_err();
            assert!(
                matches!(error, Error::Search(_)),
                "{program} {formats:?}: {error:?}"
            );
            assert_eq!(
                error.to_string(),
                untitled_pair_refusal(program, "gb|AAA00001.1|"),
                "{program} {formats:?}"
            );
        }
        for formats in [&["6"][..], &["11"], &["11", "6"]] {
            let outcome = run_collect(&search, inputs, formats)
                .unwrap_or_else(|error| panic!("{program} {formats:?}: {error}"));
            assert!(
                outcome
                    .reports
                    .iter()
                    .all(|report| !report.bytes.is_empty()),
                "{program} {formats:?}"
            );
        }
        let batches: Vec<_> = run_batches(&search, inputs)
            .unwrap()
            .collect::<Result<_, _>>()
            .unwrap();
        let whole = run_collect(&search, inputs, &["6"]).unwrap();
        assert!(!whole.hsps.is_empty());
        assert_eq!(
            batches.iter().map(|batch| batch.hsps.len()).sum::<usize>(),
            whole.hsps.len()
        );
    }
}

/// LOSAT's refusal of `program` of a pair of one accession with and without a version of which one
/// record has no title; `id`: the later record's.
fn untitled_pair_refusal(program: Program, id: &str) -> String {
    format!(
        "two subject records have the accession of {id} with and without a version under \
         -parse_deflines, one of them without a title (NCBI BLAST+'s reports make one and may \
         then show one record in the other's place); this is not supported by LOSAT's {}",
        program.name().to_uppercase()
    )
}

/// The `-subject` records of two readings in one call: a pair that they join is judged as a pair
/// of one reading is, and two records of one id are refused, as the reader refuses them in one
/// file. PSIBLAST refuses a pair of one weak family with an untitled record where a format makes
/// titles; BLASTP writes each as its own record (#2709; the lines of NCBI BLAST+ 2.17.0 where the
/// untitled record has an id of another family, 2027-01-01).
#[test]
fn the_subjects_of_two_readings_are_judged_as_one() {
    const LETTERS: &str = "MAKRLEDFGHPSTWYQAECRKLGIPMAKRLEDFGHPSTWYQAECRKLGIP";
    for program in [Program::Psiblast, Program::Blastp] {
        let search = validate(program, &["-parse_deflines"]).unwrap();
        let read = |defline: &str| {
            read_inputs(
                &search,
                format!(">q1 a\n{LETTERS}\n").as_bytes(),
                format!(">{defline}\n{LETTERS}\n").as_bytes(),
            )
            .unwrap()
        };
        let joined = |first: &str, second: &str| {
            let ((queries, mut subjects), (_, more)) = (read(first), read(second));
            subjects.extend(more);
            (queries, subjects)
        };
        let formats: [&[&str]; 4] = [&["0"], &["6"], &["11"], &["0", "6"]];

        let (queries, subjects) = joined("gb|AAA00001| x", "gb|AAA00001.1| y");
        for formats in formats {
            run_collect(&search, Inputs::new(&queries, &subjects), formats)
                .unwrap_or_else(|error| panic!("{program} {formats:?}: {error}"));
        }

        let (queries, subjects) = joined("gb|AAA00001|", "gb|AAA00001.1| y");
        let inputs = Inputs::new(&queries, &subjects);
        for formats in formats {
            let outcome = run_collect(&search, inputs, formats);
            if program == Program::Psiblast && formats.contains(&"0") {
                let error = outcome.unwrap_err();
                assert!(
                    matches!(error, Error::Search(_)),
                    "{program} {formats:?}: {error:?}"
                );
                assert_eq!(
                    error.to_string(),
                    untitled_pair_refusal(program, "gb|AAA00001.1|"),
                    "{program} {formats:?}"
                );
            } else {
                let outcome =
                    outcome.unwrap_or_else(|error| panic!("{program} {formats:?}: {error}"));
                if let Some(report) = outcome.reports.iter().find(|report| report.outfmt == "0") {
                    let report = String::from_utf8_lossy(&report.bytes);
                    for title in ["AAA00001.1 y", "AAA00001 unnamed protein product"] {
                        assert!(
                            report.contains(&format!("\n>{title}\n")),
                            "{program} {formats:?}: {report}"
                        );
                    }
                }
            }
        }
        let hsps: usize = run_batches(&search, inputs)
            .unwrap()
            .map(|batch| batch.unwrap().hsps.len())
            .sum();
        assert_eq!(hsps, 2);

        let (queries, subjects) = joined("gb|AAA00001.1| x", "gb|AAA00001.1| y");
        let inputs = Inputs::new(&queries, &subjects);
        let refused = |error: Error, context: &str| {
            assert!(matches!(error, Error::Search(_)), "{context}: {error:?}");
            assert!(
                error
                    .to_string()
                    .starts_with("two subject records have the Seq-id gb|AAA00001.1| "),
                "{context}: {error}"
            );
        };
        for formats in formats {
            refused(
                run_collect(&search, inputs, formats).unwrap_err(),
                &format!("{program} {formats:?}"),
            );
        }
        let Err(error) = run_batches(&search, inputs) else {
            panic!("run_batches searched two records of one id");
        };
        refused(error, "run_batches");
    }
}

/// The subjects of one reading that another reading's join (`InputRecords::subject`): the call
/// judges its subjects as those of one reading, whatever a call before it judged. The pair with an
/// untitled record is PSIBLAST's refusal; BLASTP writes both records (#2709).
#[test]
fn subjects_that_join_a_reading_are_judged_with_it() {
    const LETTERS: &str = "MAKRLEDFGHPSTWYQAECRKLGIPMAKRLEDFGHPSTWYQAECRKLGIP";
    for program in [Program::Psiblast, Program::Blastp] {
        let search = validate(program, &["-parse_deflines"]).unwrap();
        let read = |query: &str, defline: &str| {
            read_input_records(
                &search,
                query.as_bytes(),
                format!(">{defline}\n{LETTERS}\n").as_bytes(),
            )
            .unwrap()
        };
        let query = format!(">q1 a\n{LETTERS}\n");
        let mut records = read(&query, "gb|AAA00001|");
        let alone = run_collect(&search, records.inputs(), &["0"]).unwrap();
        records.subject.extend(read("", "gb|AAA00001.1| y").subject);
        for formats in [&["0"][..], &["6", "0"]] {
            let outcome = run_collect(&search, records.inputs(), formats);
            if program == Program::Blastp {
                let outcome =
                    outcome.unwrap_or_else(|error| panic!("{program} {formats:?}: {error}"));
                assert_eq!(outcome.hsps.len(), 2, "{program} {formats:?}");
                continue;
            }
            let error = outcome.unwrap_err();
            assert!(
                matches!(error, Error::Search(_)),
                "{program} {formats:?}: {error:?}"
            );
            assert_eq!(
                error.to_string(),
                untitled_pair_refusal(program, "gb|AAA00001.1|"),
                "{program} {formats:?}"
            );
        }
        let table = run_collect(&search, records.inputs(), &["6"]).unwrap();
        assert_eq!(table.hsps.len(), 2);
        // The reading's own subjects again: no pair is left.
        records.subject.truncate(1);
        let again = run_collect(&search, records.inputs(), &["0"]).unwrap();
        assert_eq!(again.reports[0].bytes, alone.reports[0].bytes);

        records.subject.extend(read("", "gb|AAA00001| y").subject);
        for formats in [&["0"][..], &["6"], &["11"]] {
            let error = run_collect(&search, records.inputs(), formats).unwrap_err();
            assert!(
                matches!(error, Error::Search(_)),
                "{program} {formats:?}: {error:?}"
            );
            let error = error.to_string();
            assert!(
                error.starts_with("two subject records have the Seq-id gb|AAA00001| "),
                "{program} {formats:?}: {error}"
            );
        }
    }
}

/// Records of two readings in one `InputRecords` (`query` and `subject` are the caller's to
/// change): each call is the command line's run of the same records in one file each, in every
/// format, though the ids of the first reading do not hold the records that joined it.
#[test]
fn records_that_join_a_reading_run_as_those_of_one_file() {
    const LETTERS: &str = "MAKRLEDFGHPSTWYQAECRKLGIPMAKRLEDFGHPSTWYQAECRKLGIP";
    let search = validate(Program::Blastp, &["-parse_deflines", "-evalue", "1e-3"]).unwrap();
    let read = |query: &str, subject: &str| {
        read_input_records(&search, query.as_bytes(), subject.as_bytes()).unwrap()
    };
    let record = |defline: &str, more: &str| format!(">{defline}\n{LETTERS}{more}\n");
    let run = |inputs: Inputs<'_>, format: &str| {
        run_collect(&search, inputs, &[format])
            .map(|outcome| String::from_utf8_lossy(&outcome.reports[0].bytes).into_owned())
            .map_err(|error| error.to_string())
    };
    let batches = |inputs: Inputs<'_>| {
        run_batches(&search, inputs)
            .unwrap()
            .map(|batch| batch.map(|batch| format!("{:?}", batch.hsps)))
            .collect::<Result<Vec<_>, _>>()
            .map_err(|error| error.to_string())
    };
    let query = record("gb|AAA00001.1| qtitle", "");
    let version = record("gb|AAA00001| stitle", "WWHHKKDD");
    let changed = record("gb|AAA00001.1| qtitle", "WWHHKKDD");
    let other = record("gb|BBB00002.1| other", "");
    let more = record("lcl|more unrelated", "KK");
    let (none, both) = (String::new(), [&*query, &version].concat());
    // The first reading; the query and the subject records that join it, or take the place of its
    // own (`true`).
    let cases = [
        // The query's copy, and a titled subject that finds the query.
        ("pair", (&query, &query), (&none, false), (&version, false)),
        // The same subject without another of its family.
        ("lone", (&query, &other), (&none, false), (&version, false)),
        // A query that the subjects of the reading find.
        ("query", (&more, &both), (&query, true), (&none, false)),
        // A query that is one record with a subject, joined to and in place of the reading's.
        ("copy", (&more, &query), (&query, false), (&none, false)),
        (
            "copy alone",
            (&more, &query),
            (&query, true),
            (&none, false),
        ),
        // A subject of the query's id with other letters in place of the query's copy.
        (
            "letters",
            (&query, &query),
            (&none, false),
            (&changed, true),
        ),
        // Records of other ids.
        ("other", (&query, &query), (&more, false), (&more, false)),
        (
            "other beside a find",
            (&query, &version),
            (&more, false),
            (&more, false),
        ),
    ];
    for (name, (query, subject), (queries, new_query), (subjects, new_subject)) in cases {
        let mut records = read(query, subject);
        let joined = |own: &str, new: bool, more: &str| match new {
            true => more.to_owned(),
            false => [own, more].concat(),
        };
        if new_query {
            records.query.clear();
        }
        records.query.extend(read(queries, "").query);
        if new_subject {
            records.subject.clear();
        }
        records.subject.extend(read("", subjects).subject);
        let whole = read(
            &joined(query, new_query, queries),
            &joined(subject, new_subject, subjects),
        );
        for format in [
            "0",
            "1",
            "2",
            "3",
            "4",
            "5",
            "6",
            "6 qseqid sseqid slen stitle",
            "7",
            "11",
        ] {
            let one = run(whole.inputs(), format);
            if format.starts_with(['0', '6']) {
                assert!(one.is_ok(), "{name} {format}: {one:?}");
            }
            assert_eq!(run(records.inputs(), format), one, "{name} {format}");
        }
        assert_eq!(batches(records.inputs()), batches(whole.inputs()), "{name}");
    }

    // The subject `gb|AAA00001|` is written as itself, with its title and length 58: the rows of
    // NCBI BLAST+ 2.17.0's run of the same records with `gb|AAA00001.1|` and `gb|AAA00001|` of the
    // subjects written `gb|BBB00001.1|` and `gb|CCC00001|`, those names put back (2027-01-01;
    // with the ids as they are NCBI shows that subject as the query: 50 and the query's title).
    let mut records = read(&query, &query);
    records.subject.extend(read("", &version).subject);
    let table = run(records.inputs(), "6 qseqid sseqid slen").unwrap();
    assert_eq!(
        table, "gb|AAA00001.1|\tgb|AAA00001.1|\t50\ngb|AAA00001.1|\tgb|AAA00001|\t58\n",
        "{table}"
    );
    let report = run(records.inputs(), "0").unwrap();
    assert!(report.contains("AAA00001 stitle") && report.contains("Length=58"));
}

/// All against all of one file whose subjects share a weak key (`x7s7/s_xy.fa`: one name under two
/// types; `x7s7/v_sn3.fa`: a name with and without an accession, titled): the records run without
/// the ids of their reading, of one reading and of two, as with them (the command line's run). The
/// run of `v_sn3.fa` is LOSAT's refusal of its two queries in one scope, in every format.
#[test]
fn a_file_against_itself_runs_with_the_subjects_of_one_weak_key() {
    let search = validate(Program::Blastp, &["-parse_deflines", "-evalue", "1e-3"]).unwrap();
    for file in ["db_search/x7s7/s_xy.fa", "db_search/x7s7/v_sn3.fa"] {
        let bytes = std::fs::read(engine_tests(file)).unwrap();
        let together = read_input_records(&search, &bytes, &bytes).unwrap();
        let (queries, subjects) =
            read_inputs(&search, &bytes, &bytes).unwrap_or_else(|error| panic!("{file}: {error}"));
        let (alone, _) = read_inputs(&search, &bytes, b"").unwrap();
        for format in ["0", "6", "11"] {
            let run = |inputs: Inputs<'_>| {
                run_collect(&search, inputs.named("q", "s"), &[format])
                    .map(|outcome| String::from_utf8_lossy(&outcome.reports[0].bytes).into_owned())
                    .map_err(|error| error.to_string())
            };
            let whole = run(together.inputs());
            assert_eq!(
                run(Inputs::new(&queries, &subjects)),
                whole,
                "{file} {format}"
            );
            assert_eq!(
                run(Inputs::new(&alone, &subjects)),
                whole,
                "{file} {format}: two readings"
            );
            if file.ends_with("s_xy.fa") {
                assert!(whole.is_ok(), "{file} {format}: {whole:?}");
            } else {
                let refusal = whole.expect_err(file);
                assert!(
                    refusal.starts_with("two query records have the name of gb|AAA00001.1|LOCN "),
                    "{file} {format}: {refusal}"
                );
            }
        }
    }
}

/// A query alignment (line LIB item 1.6): `Inputs::msa` and `Inputs::msa_database`, the command
/// line's `-in_msa` of psiblast, against records and a database. The PS6 alignments are those
/// `tests/db_search_manifest/psiblast.tsv` freezes from NCBI 2.17.0; the whole set of them
/// through the API is `tests/db_search_fixtures.py check --library` (rows `db.ps.inmsa.*`).
struct MsaCase {
    /// Under `tests/fixtures/msa`.
    alignment: &'static str,
    /// Under `tests/`: a FASTA subject set (`-subject`), or a database (`-db`).
    subject: &'static str,
    database: bool,
    options: &'static [&'static str],
    /// The frozen NCBI bytes of the outfmt 6 report, a row of the manifest (`db.ps.inmsa.*`), when
    /// the case is that row's.
    frozen: Option<&'static str>,
}

const MSA_CASES: &[MsaCase] = &[
    MsaCase {
        alignment: "ps6_b_db_0.aln",
        subject: "db_search/paja",
        database: true,
        options: &[],
        frozen: Some("db.ps.inmsa.b.db.6"),
    },
    MsaCase {
        alignment: "ps6_b_db_0.aln",
        subject: "fasta/PajaWSV.faa",
        database: false,
        options: &[],
        frozen: None,
    },
    MsaCase {
        alignment: "ps6_b_db_0.aln",
        subject: "db_search/paja",
        database: true,
        options: &["-msa_master_idx", "2"],
        frozen: None,
    },
    MsaCase {
        alignment: "ps6_b_db_0.aln",
        subject: "db_search/paja",
        database: true,
        options: &["-ignore_msa_master"],
        frozen: None,
    },
    // The rounds of an alignment query, with the master chosen.
    MsaCase {
        alignment: "ps6_nc_db_0.aln",
        subject: "db_search/paja",
        database: true,
        options: &["-msa_master_idx", "2", "-num_iterations", "2"],
        frozen: None,
    },
];

impl MsaCase {
    fn file(&self) -> PathBuf {
        PathBuf::from(engine_tests("fixtures/msa")).join(self.alignment)
    }

    /// The command line's report for one `-outfmt`, and its standard error.
    fn cli(&self, extra: &[&str], outfmt: &str) -> (Vec<u8>, Vec<u8>) {
        let output = command(env!("CARGO_BIN_EXE_losat"))
            .args(["psiblast", "-in_msa"])
            .arg(self.file())
            .arg(if self.database { "-db" } else { "-subject" })
            .arg(engine_tests(self.subject))
            .args(self.options)
            .args(extra)
            .arg("-outfmt")
            .arg(outfmt)
            .output()
            .expect("run the command line");
        assert!(
            output.status.success(),
            "{} {:?} -outfmt {outfmt}: {}",
            self.alignment,
            self.options,
            String::from_utf8_lossy(&output.stderr)
        );
        (output.stdout, output.stderr)
    }
}

/// The command line's standard error for a psiblast `-in_msa` run that fails, with `words`.
fn msa_cli_error(alignment: &Path, words: &[&str]) -> Vec<u8> {
    let output = command(env!("CARGO_BIN_EXE_losat"))
        .args(["psiblast", "-in_msa"])
        .arg(alignment)
        .arg("-subject")
        .arg(fixture("PajaWSV.faa"))
        .args(words)
        .args(["-outfmt", "6"])
        .output()
        .unwrap();
    assert!(!output.status.success(), "{alignment:?} {words:?}");
    output.stderr
}

#[test]
fn a_query_alignment_is_the_command_lines() {
    for case in MSA_CASES {
        let context = format!("{} {} {:?}", case.alignment, case.subject, case.options);
        let alignment = case.file();
        let search = validate(Program::Psiblast, case.options).unwrap();
        let subject = engine_tests(case.subject);
        let subjects = match case.database {
            true => Vec::new(),
            false => read_fasta(
                Program::Psiblast,
                Role::Subject,
                &std::fs::read(&subject).unwrap(),
            )
            .unwrap(),
        };
        let inputs = match case.database {
            true => Inputs::msa_database(&alignment, &subject),
            false => Inputs::msa(&alignment, &subjects).named("ignored", &subject),
        };
        let formats = ["6", "0", "7", COLUMNS];
        let outcome = run_collect(&search, inputs, &formats)
            .unwrap_or_else(|error| panic!("{context}: {error}"));
        for (report, outfmt) in outcome.reports.iter().zip(formats) {
            let (stdout, stderr) = case.cli(&[], outfmt);
            assert!(report.bytes == stdout, "{context} -outfmt {outfmt}");
            if outfmt == "6" {
                assert_eq!(
                    outcome.diagnostics, stderr,
                    "{context}: the diagnostics are the command line's"
                );
            }
        }
        // The report NCBI 2.17.0 wrote for the row of the manifest.
        if let Some(row) = case.frozen {
            let frozen = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/fixtures/db_search")
                .join(format!("{row}.out"));
            assert!(
                outcome.reports[0].bytes == std::fs::read(frozen).unwrap(),
                "{context}: NCBI's bytes"
            );
        }
        // One query, the alignment's master: query 0, with its statistics and rounds.
        assert!(!outcome.hsps.is_empty(), "{context}");
        assert!(outcome.hsps.iter().all(|hsp| hsp.q_idx == 0), "{context}");
        assert_eq!(outcome.query_stats.len(), 1, "{context}");
        assert!(outcome.query_stats[0].is_some(), "{context}");
        let rounds = outcome.hsps.iter().map(|hsp| hsp.round).max().unwrap();
        assert_eq!(outcome.rounds[0].stats.len() as u32, rounds, "{context}");
        if case.options.contains(&"-num_iterations") {
            assert!(rounds > 1, "{context}");
        }
        // One batch with the same records.
        let batches = run_batches(&search, inputs).unwrap();
        assert_eq!(batches.query_count(), 1, "{context}");
        let batches: Vec<_> = batches.map(Result::unwrap).collect();
        assert_eq!(batches.len(), 1, "{context}");
        assert_eq!(batches[0].query_indices, 0..1, "{context}");
        assert_eq!(batches[0].hsps, outcome.hsps, "{context}");
        assert_eq!(batches[0].rounds, outcome.rounds, "{context}");
    }
    // `-ignore_msa_master` and `-msa_master_idx` change the PSSM, so they change the report.
    let report = |options: &[&str]| {
        let search = validate(Program::Psiblast, options).unwrap();
        let alignment = MSA_CASES[0].file();
        let database = engine_tests("db_search/paja");
        run_collect(&search, Inputs::msa_database(&alignment, &database), &["0"])
            .unwrap()
            .reports
            .remove(0)
            .bytes
    };
    let plain = report(&[]);
    assert!(plain != report(&["-msa_master_idx", "2"]));
    assert!(plain != report(&["-ignore_msa_master"]));
}

#[test]
fn a_query_alignment_that_fails_gives_the_command_lines_message() {
    let directory = PathBuf::from(engine_tests("fixtures/msa"));
    let subjects = read_fasta(
        Program::Psiblast,
        Role::Subject,
        &std::fs::read(fixture("PajaWSV.faa")).unwrap(),
    )
    .unwrap();
    let missing = temp_path("none.aln");
    for (alignment, words) in [
        // A file that is none of the formats, a master index past the rows, a missing file.
        (directory.join("ps6_f_unknown.aln"), &[][..]),
        (
            directory.join("ps6_nc_db_0.aln"),
            &["-msa_master_idx", "27"][..],
        ),
        (missing, &[][..]),
    ] {
        let search = validate(Program::Psiblast, words).unwrap();
        let error = run_collect(&search, Inputs::msa(&alignment, &subjects), &["6"]).unwrap_err();
        // The engine's error is the command line's standard error, byte for byte (its last
        // line feed included, as `run_local_blastx`'s errors of the ranges are).
        assert_eq!(
            error.message(),
            msa_cli_error(&alignment, words),
            "{alignment:?} {words:?}: {error}"
        );
    }
    // The alignment is psiblast's: another program refuses it, as it refuses a PSSM it cannot take.
    let alignment = directory.join("ps6_b_db_0.aln");
    for program in [
        Program::Blastp,
        Program::Blastn,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
    ] {
        let search = validate(program, &[]).unwrap();
        let error = run_collect(&search, Inputs::msa(&alignment, &[]), &["6"]).unwrap_err();
        assert!(
            matches!(error, Error::Argv(_))
                && error
                    .to_string()
                    .contains(&format!("is searched by psiblast, not by {program}")),
            "{program}: {error}"
        );
    }
    // The master options need the alignment, as `-in_msa` is their option on the command line.
    let search = validate(Program::Psiblast, &["-msa_master_idx", "2"]).unwrap();
    let error = run_collect(&search, Inputs::new(&subjects, &subjects), &["6"]).unwrap_err();
    assert!(matches!(error, Error::Argv(_)), "{error:?}");
    let error = validate(Program::Psiblast, &["-in_msa", "m.aln"]).unwrap_err();
    assert!(error.to_string().contains("(Inputs::msa)"), "{error}");
}

/// Each round's `Gapped` Karlin-Altschul values (lambda, K, H) and effective search space in
/// psiblast's pairwise report of one query, round 1 first.
fn round_footers(report: &str) -> Vec<([f64; 3], i64)> {
    let lines: Vec<&str> = report.lines().collect();
    let mut footers = Vec::new();
    for (at, line) in lines.iter().enumerate() {
        if *line == "Gapped" {
            let values: Vec<f64> = lines[at + 2]
                .split_whitespace()
                .take(3)
                .map(|value| value.parse().unwrap())
                .collect();
            let space = lines[at + 4..]
                .iter()
                .find_map(|line| line.strip_prefix("Effective search space used: "))
                .unwrap()
                .parse()
                .unwrap();
            footers.push(([values[0], values[1], values[2]], space));
        }
    }
    footers
}

/// Whether `value` prints as `printed` with NCBI's three significant digits.
fn prints_as(value: f64, printed: f64) -> bool {
    (value - printed).abs() <= 0.0051 * printed.abs()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1474-1476
// Line RG item Q5: psiblast's rounds in the library: the records carry their round, the rounds of
// a query hold each round's statistics (those its pairwise report prints) and its convergence, and
// round 1 is the search of `-num_iterations 1`.
#[test]
fn psiblast_rounds_carry_their_round_and_its_statistics() {
    let one_round = &CASES[ROUNDS_CASE - 1];
    let rounds_case = &CASES[ROUNDS_CASE];
    let query_bytes = std::fs::read(fixture(rounds_case.query)).unwrap();
    let subject_bytes = std::fs::read(fixture(rounds_case.subject)).unwrap();
    let searches = [
        (
            "subject",
            search_case(one_round, &query_bytes, &subject_bytes, &["0", "7"]),
            search_case(rounds_case, &query_bytes, &subject_bytes, &["0", "7"]),
        ),
        {
            let [one, rounds] = [&DATABASE_CASES[7], &DATABASE_CASES[8]].map(|case| {
                assert_eq!(case.program, Program::Psiblast);
                let (_, records, search) = case.read();
                let db = engine_tests(case.db);
                run_collect(&search, Inputs::database(&records, &db), &["0", "7"]).unwrap()
            });
            ("database", one, rounds)
        },
    ];
    for (context, one, outcome) in searches {
        // One query of two rounds: round 1 is the one-round search.
        assert_eq!(outcome.rounds.len(), 1, "{context}");
        let rounds = &outcome.rounds[0];
        assert_eq!(rounds.stats.len(), 2, "{context}");
        assert!(rounds.converged, "{context}");
        assert!(!one.rounds[0].converged, "{context}");
        assert_eq!(one.rounds[0].stats, [one.query_stats[0]], "{context}");
        assert_eq!(outcome.query_stats, one.query_stats, "{context}");
        assert_eq!(rounds.stats[0], outcome.query_stats[0], "{context}");
        let first: Vec<HspRecord> = outcome
            .hsps
            .iter()
            .filter(|hsp| hsp.round == 1)
            .cloned()
            .collect();
        assert!(first == one.hsps, "{context}: round 1");
        let second = outcome.hsps.len() - first.len();
        assert!(second > 0, "{context}: round 2");
        // Round 2 follows round 1; each round ranks its own HSPs.
        for (index, hsp) in outcome.hsps.iter().enumerate() {
            assert_eq!(hsp.index, index, "{context}");
            let (round, rank) = if index < first.len() {
                (1, index)
            } else {
                (2, index - first.len())
            };
            assert_eq!((hsp.round, hsp.rank), (round, rank), "{context}");
        }
        // The statistics of each round are those that its pairwise report prints.
        let pairwise = String::from_utf8(outcome.reports[0].bytes.clone()).unwrap();
        assert!(pairwise.contains("\nSearch has CONVERGED!\n"), "{context}");
        let footers = round_footers(&pairwise);
        assert_eq!(footers.len(), 2, "{context}");
        for (stats, (printed, space)) in rounds.stats.iter().zip(&footers) {
            let stats = stats.unwrap();
            assert_eq!(stats.eff_space, *space, "{context}");
            for (value, printed) in [stats.lambda, stats.kappa, stats.entropy]
                .iter()
                .zip(printed)
            {
                assert!(prints_as(*value, *printed), "{context}: {value} {printed}");
            }
        }
        assert_ne!(
            rounds.stats[0], rounds.stats[1],
            "{context}: a PSSM's own values"
        );
        // Every row of outfmt 7 lies in its round's part of the report.
        let commented = &outcome.reports[1];
        let text = String::from_utf8(commented.bytes.clone()).unwrap();
        for hsp in &outcome.hsps {
            let row = commented.spans[hsp.index].clone().unwrap();
            let heading = text[..row.start].rfind("# Iteration: ").unwrap();
            let round = text[heading..].lines().next().unwrap();
            assert_eq!(round, format!("# Iteration: {}", hsp.round), "{context}");
        }
    }
}

// Line RG item Q5: the rounds of a query after a record that `-query_loc` skips are the second
// record's, in the whole search and in its batches.
#[test]
fn psiblast_rounds_after_a_skipped_record_are_the_next_records() {
    let case = &DATABASE_CASES[9];
    let (_, records, search) = case.read();
    let db = engine_tests(case.db);
    let inputs = Inputs::database(&records, &db);
    let outcome = run_collect(&search, inputs, &["7"]).unwrap();
    assert_eq!(outcome.rounds.len(), 2);
    assert_eq!(outcome.query_stats[0], None);
    assert_eq!(outcome.rounds[0].stats, [None]);
    assert!(!outcome.rounds[0].converged);
    assert_eq!(outcome.rounds[1].stats.len(), 2);
    assert_eq!(outcome.rounds[1].stats[0], outcome.query_stats[1]);
    assert!(outcome.hsps.iter().all(|hsp| hsp.q_idx == 1));
    assert!(outcome.hsps.iter().any(|hsp| hsp.round == 2));
    let text = String::from_utf8(outcome.reports[0].bytes.clone()).unwrap();
    for hsp in &outcome.hsps {
        let row = outcome.reports[0].spans[hsp.index].clone().unwrap();
        let heading = text[..row.start].rfind("# Iteration: ").unwrap();
        let round = text[heading..].lines().next().unwrap();
        assert_eq!(round, format!("# Iteration: {}", hsp.round));
    }
    let (mut hsps, mut rounds) = (Vec::new(), Vec::new());
    for batch in run_batches(&search, inputs).unwrap() {
        let batch = batch.unwrap();
        hsps.extend(batch.hsps);
        rounds.extend(batch.rounds);
    }
    assert!(hsps == outcome.hsps, "the batches' records");
    assert_eq!(rounds, outcome.rounds, "the batches' rounds");
}

/// The variable that makes [`psiblast_held_and_table_call_without_prefetch`] run: the directory of
/// its files, in the child process that the test of a held report and a table starts with
/// `PRE_FETCH_SEQS_LIMIT=0`.
const HELD_AND_TABLE_CHILD: &str = "LOSAT_TEST_HELD_AND_TABLE_CHILD";

// Line PS, PS15b-5 (review r6-2, B1): a library call of psiblast that writes an XML2 or JSON
// report and a table stands for NCBI's run of each format. Where the batches' prefetch is off
// (`PRE_FETCH_SEQS_LIMIT=0`), query 1 shows X (`gb|UU000001.1|`) and query 2 shows U
// (`gb|UU000001|`, which X's id matches weakly; U comes first in the database, so that the
// lookup of its id gives U itself), with `-num_iterations 2`: NCBI's JSON run holds
// query 1's report until query 2's first result and loads its `Hit` of X there, in query 2's
// scope, so query 2's PSSM read of U takes X's letters; its table's run loaded X at its row in
// query 1's scope, which the formatter empties after each query, and loads U at its row, so that
// read takes U's letters. One search cannot make both PSSMs: the call searches the two formats
// apart, each as its run alone, so the call is what each format's command line gives. The table
// alone writes; the JSON report alone refuses U and X, whose ids NCBI takes for one sequence,
// and the call fails with that refusal, the error of its first format that refuses alone. Where
// U's id is `gb|VV000001|`, which nothing else matches, the call writes what the command line
// writes for each format. The variable is set in a child process (`HELD_AND_TABLE_CHILD`), not in
// this one, whose other tests run at once.
#[test]
fn a_psiblast_call_of_a_held_report_and_a_table_answers_as_each_format_alone() {
    let directory = TempPath::keep_on_failure(temp_path("held_and_table"));
    std::fs::create_dir_all(&directory).unwrap();
    run_in_child(
        "psiblast_held_and_table_call_without_prefetch",
        &[
            ("PRE_FETCH_SEQS_LIMIT", "0"),
            (HELD_AND_TABLE_CHILD, directory.path().to_str().unwrap()),
        ],
    );
}

/// The run of the test above in its child process; without [`HELD_AND_TABLE_CHILD`] it does
/// nothing.
#[test]
fn psiblast_held_and_table_call_without_prefetch() {
    let Some(directory) = std::env::var_os(HELD_AND_TABLE_CHILD).map(PathBuf::from) else {
        return;
    };
    const X: &str = "MAQYAAPRWGETVDKFVAPQPQMIMECHKMTWHTPDSQDYWATMYTYTRIDCNSQCHFETEWNHHQYYKRIIRFVSHEWGIMQHYAAKMMLDCTDIYTTGGQPLIIQTRACYEGHRLGKIPQLMDLIQPFACIDVYESESRNEWIRAMMRDKCMMHCFFY";
    const U: &str = "MVASTVSPWIRYVPALAQIQYETSQQFLVSSECCVEALMVWRHGFQYTYKQKSRIPYHMDVQTTCCSPQGAEQVSVMYDSFQWGNCNPHHITYTAWMICNMGSYIMSNESGNCLCKLMDEQYESDAQTATQEPVHNGTKMHKMAVLALKMQGRIPRKTLI";
    let query = directory.join("q.faa");
    let records = format!(">q1 X's letters\n{X}\n>q2 U's letters\n{U}\n");
    std::fs::write(&query, &records).unwrap();
    let records = read_fasta(Program::Psiblast, Role::Query, records.as_bytes()).unwrap();
    let options = ["-num_iterations", "2", "-evalue", "1e-10"];
    let search = validate(Program::Psiblast, &options).unwrap();
    for (u_id, refused) in [("gb|UU000001|", true), ("gb|VV000001|", false)] {
        let db = directory.join(if refused { "weak" } else { "apart" });
        let db = db.to_str().unwrap();
        let fasta = format!(">{u_id} U\n{U}\n>gb|UU000001.1| X\n{X}\n");
        let argv = [
            "-dbtype",
            "prot",
            "-parse_seqids",
            "-title",
            "held",
            "-out",
            db,
        ];
        let (mut log, mut warnings) = (Vec::new(), Vec::new());
        run_makeblastdb(&argv, &mut fasta.as_bytes(), &mut log, &mut warnings)
            .unwrap_or_else(|error| panic!("{u_id}: {error}"));
        let inputs = Inputs::database(&records, db).named(query.to_str().unwrap(), db);
        let result = run_collect(&search, inputs, &["15", "6"]);
        if refused {
            let message = result.expect_err("the refusal").to_string();
            let alone = run_collect(&search, inputs, &["15"])
                .expect_err("outfmt 15 alone refuses")
                .to_string();
            assert_eq!(message, alone, "the call's error is outfmt 15's alone");
            assert!(
                message.starts_with(
                    "database sequences 1 and 0 follow each other in the hits of query 2 and have \
                     Seq-align ids that NCBI BLAST+ takes for one sequence"
                ),
                "{message}"
            );
            run_collect(&search, inputs, &["6"]).expect("outfmt 6 alone writes");
            continue;
        }
        let outcome = result.unwrap_or_else(|error| panic!("{u_id}: {error}"));
        for (format, report) in ["15", "6"].into_iter().zip(&outcome.reports) {
            let cli = command(env!("CARGO_BIN_EXE_losat"))
                .args(["psiblast", "-db", db, "-query"])
                .arg(&query)
                .args(options)
                .args(["-outfmt", format])
                .output()
                .unwrap();
            assert!(cli.status.success(), "outfmt {format}: {cli:?}");
            assert!(!cli.stdout.is_empty(), "outfmt {format}");
            assert_eq!(
                String::from_utf8_lossy(&report.bytes),
                String::from_utf8_lossy(&cli.stdout),
                "outfmt {format}"
            );
        }
    }
}

// Line PS, PS-DLTX-N3: a library call of psiblast with -parse_deflines whose query
// `gb|AB999999.1|ABNAME|pdb|1AB1|A` also holds the Seq-align id of database sequence 1
// (`pdb|1AB1|A`, whose Bioseq load in the database throws: the id's handle changes the chain)
// writes outfmt 15 and 6. NCBI's run of outfmt 15 alone makes the JSON report's `Hit` of that
// sequence at its epilog, after the formatter emptied the scope: the load there throws and the
// `Hit` is the catch's (`{"id": "pdb|1AB1|A"}`, its length only); its run of outfmt 6 writes the
// found query's row. One search cannot make both answers (the call was refused before any byte
// until #2221 and line RG-XT X7-2h unit U1b): the call searches the two formats apart, each as its
// run alone (`api::alone`), and writes for each format, in either order, the bytes of a call of
// that format alone, which are those of LOSAT's command line of that format alone: the test
// compares the call with those bytes, not with NCBI's (whose outfmt 15 differs in the program's
// version line).
#[test]
fn a_psiblast_call_of_outfmt_15_and_6_writes_each_format_alone_where_a_found_query_load_throws() {
    const LETTERS: &str = "MNQDKEFGQDAYVPTEFFDNGDCRSWSFHGWHTYDTLKGWIYECMPHEKRKEWAFLNAWHTLTYKTGHRSHCDRYCIFFGHAFPIPGMSHMPFCPPGGGEPSARQTIANFNVYKSIVFYCHWMSWCPCTTDYASASPAGTCQHWDCVKFEKCIREVYFLPHTSYAPWDVQRFFFKWDSSMCHMYAMEWMPDMVDDLRKNKQQNGHDCRFVFRALTTEVPM";
    let fasta = format!(">gb|AB999999.1|ABNAME|pdb|1AB1|A query title\n{LETTERS}\n");
    let search = validate(Program::Psiblast, &["-parse_deflines"]).unwrap();
    let (records, none) = read_inputs(&search, fasta.as_bytes(), b"").unwrap();
    assert!(none.is_empty());
    let db = engine_tests("db_search/pdbchain/pdbdual");
    let inputs = || Inputs::database(&records, &db);
    let directory = TempPath::keep_on_failure(temp_path("pdb_load_15_6"));
    std::fs::create_dir_all(&directory).unwrap();
    let query = directory.join("q.faa");
    std::fs::write(&query, &fasta).unwrap();
    for formats in [["15", "6"], ["6", "15"]] {
        let outcome = run_collect(&search, inputs(), &formats)
            .unwrap_or_else(|error| panic!("{formats:?}: {error}"));
        assert_eq!(outcome.reports.len(), formats.len(), "{formats:?}");
        for (&format, report) in formats.iter().zip(&outcome.reports) {
            let alone = run_collect(&search, inputs(), &[format]).unwrap();
            assert!(!alone.reports[0].bytes.is_empty(), "{format}");
            assert!(
                report.bytes == alone.reports[0].bytes,
                "{formats:?}: format {format} of the call differs from the call with that format \
                 alone"
            );
            if format == "15" {
                let json = String::from_utf8_lossy(&report.bytes);
                assert!(json.contains("\"id\": \"pdb|1AB1|A\""), "{json}");
            }
            let cli = command(env!("CARGO_BIN_EXE_losat"))
                .args(["psiblast", "-parse_deflines", "-db", db.as_str(), "-query"])
                .arg(&query)
                .args(["-outfmt", format])
                .output()
                .unwrap();
            assert!(cli.status.success(), "outfmt {format}: {cli:?}");
            assert!(!cli.stdout.is_empty(), "outfmt {format}");
            assert_eq!(
                String::from_utf8_lossy(&report.bytes),
                String::from_utf8_lossy(&cli.stdout),
                "{formats:?}: outfmt {format}"
            );
        }
    }
}

#[test]
fn a_database_record_is_the_database_ordinal_id_in_every_batch() {
    for case in DATABASE_CASES {
        let context = format!("{} {}", case.program, case.db);
        let (_, records, search) = case.read();
        // Enough letters for two query batches of every program but BLASTN (whose batches follow
        // the extensions): each batch names the sequences of its own hit lists.
        let letters: usize = records.iter().map(|record| record.seq().len()).sum();
        let repeated: Vec<FastaRecord> = (0..=40_000 / letters.max(1))
            .flat_map(|copy| {
                records.iter().enumerate().map(move |(index, record)| {
                    FastaRecord::new(
                        format!("Query_{}", copy * 1000 + index + 1),
                        record.title(),
                        record.seq(),
                    )
                })
            })
            .take(if case.program == Program::Blastn {
                8
            } else {
                usize::MAX
            })
            .collect();
        let db = engine_tests(case.db);
        let inputs = Inputs::database(&repeated, &db);
        let whole = run_collect(&search, inputs, &["6"]).unwrap();
        let batches = run_batches(&search, inputs).unwrap();
        assert_eq!(batches.query_count(), repeated.len(), "{context}");
        let (mut hsps, mut stats, mut rounds, mut diagnostics, mut count) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new(), 0);
        for batch in batches {
            let batch = batch.unwrap_or_else(|error| panic!("{context}: {error}"));
            hsps.extend(batch.hsps);
            stats.extend(batch.query_stats);
            rounds.extend(batch.rounds);
            diagnostics.extend(batch.diagnostics);
            count += 1;
        }
        assert!(
            count >= 2 || case.program == Program::Blastn,
            "{context}: {count} batches"
        );
        assert!(hsps == whole.hsps, "{context}: the records");
        assert_eq!(stats, whole.query_stats, "{context}: the statistics");
        assert_eq!(rounds, whole.rounds, "{context}: the rounds");
        assert_eq!(diagnostics, whole.diagnostics, "{context}: the diagnostics");
    }
}

#[test]
fn a_database_fails_as_on_the_command_line() {
    // The database does not open: NCBI's error, as the command line writes it.
    let case = &DATABASE_CASES[0];
    let (_, records, search) = case.read();
    let missing = engine_tests("seqdb/db/no_such_database");
    let error = run_collect(&search, Inputs::database(&records, &missing), &["6"]).unwrap_err();
    assert!(matches!(error, Error::Search(_)), "{error}");
    let output = command(env!("CARGO_BIN_EXE_losat"))
        .args(["blastn", "-query"])
        .arg(engine_tests(case.query))
        .arg("-db")
        .arg(&missing)
        .output()
        .unwrap();
    assert_eq!(
        error.message(),
        output.stderr,
        "the message of a database that does not open"
    );
    // The batches meet it in their first search.
    let mut batches = run_batches(&search, Inputs::database(&records, &missing)).unwrap();
    assert!(matches!(batches.next(), Some(Err(Error::Search(_)))));
    assert!(batches.next().is_none());
    // Each kind of subject has its options: `validate` holds an argv for either, and the search
    // of the inputs gives the parser's message.
    let only_database = validate(Program::Blastn, &["-taxids", "9606"]).unwrap();
    let error = run_collect(&only_database, Inputs::new(&records, &records), &["6"]).unwrap_err();
    assert!(matches!(error, Error::Argv(_)), "{error}");
    assert!(error.to_string().contains("-taxids"), "{error}");
    let only_subject = validate(Program::Blastn, &["-subject_loc", "1-10"]).unwrap();
    let inputs = Inputs::database(&records, &missing);
    let error = run_collect(&only_subject, inputs, &["6"]).unwrap_err();
    assert!(matches!(error, Error::Argv(_)), "{error}");
    assert!(error.to_string().contains("-subject_loc"), "{error}");
    // Queries without a record are NCBI's warning, after the database opened.
    let db = engine_tests(case.db);
    let outcome = run_collect(&search, Inputs::database(&[], &db), &["6"]).unwrap();
    assert_eq!(outcome.diagnostics, b"Warning: [blastn] Query is Empty!\n");
    assert!(outcome.reports[0].bytes.is_empty());
}

/// A psiblast call whose XML2 or JSON report and another format take one search (line RG item
/// X7-2c, `prefetch_call`): the query `lcl|kco1` is a database sequence's id (`kb12c/kcp`,
/// `-parse_deflines`, the inputs of the frozen row `db.x72c.ps.own_lcl.p2d.f15`), so NCBI's scope
/// finds that query for the reported sequence and BLAST XML shows it, but the XML2 and JSON reports
/// are made after NCBI drops the query and show the database's sequence: the two cannot both be
/// exact in one search. The library can request several formats in one call (the command line
/// writes one stream per call, so no row reaches this): each format that the call's search cannot
/// serve is its run alone (line RG-XT X7-2h unit U1b, `api::alone`; the call was refused until
/// then), so every format of these calls is that of a call of it alone.
#[test]
fn a_psiblast_call_with_xml2_and_another_format_writes_each_format_alone_for_a_found_query() {
    let query = engine_tests("db_search/kb12c/qpp_own_lcl_2.faa");
    let db = engine_tests("db_search/kb12c/kcp");
    let search = validate(Program::Psiblast, &["-evalue", "1e-10", "-parse_deflines"]).unwrap();
    let bytes = std::fs::read(query).unwrap();
    let (records, none) = read_inputs(&search, &bytes, b"").unwrap();
    assert!(none.is_empty());
    let inputs = || Inputs::database(&records, &db);
    // The XML2 or JSON report alone, BLAST XML alone: written.
    for formats in [&["15"][..], &["16"], &["5"]] {
        let outcome = run_collect(&search, inputs(), formats).unwrap();
        assert!(!outcome.reports[0].bytes.is_empty(), "{formats:?}");
    }
    // The table with the XML2 or JSON report, in either order, and the XML2 or JSON report with
    // BLAST XML, which shows the query that NCBI's scope finds for the sequence: written, and each
    // format's bytes are those of the call with that format alone (the pairwise report is refused
    // by the dropped hits' own check, `refuse_dropped_hits`).
    for formats in [
        ["15", "6"],
        ["6", "15"],
        ["16", "11"],
        ["11", "16"],
        ["15", "7"],
        ["7", "15"],
        ["15", "5"],
        ["5", "15"],
        ["16", "5"],
    ] {
        let outcome = run_collect(&search, inputs(), &formats).unwrap();
        assert_eq!(outcome.reports.len(), formats.len(), "{formats:?}");
        for (format, report) in formats.iter().zip(&outcome.reports) {
            assert_eq!(report.outfmt, *format, "{formats:?}");
            let alone = run_collect(&search, inputs(), &[*format]).unwrap();
            let alone = &alone.reports[0].bytes;
            assert!(!alone.is_empty(), "{format}");
            if report.bytes != *alone {
                let (call, one) = (
                    String::from_utf8_lossy(&report.bytes),
                    String::from_utf8_lossy(alone),
                );
                let line = call.lines().zip(one.lines()).position(|(a, b)| a != b);
                let (a, b) = line.map_or((None, None), |at| {
                    (call.lines().nth(at), one.lines().nth(at))
                });
                panic!(
                    "{formats:?}: format {format} of the call differs from the call with that \
                     format alone; first differing line {line:?}\n  call: {a:?}\n  alone: {b:?}"
                );
            }
        }
    }
}

/// The variable that runs [`blocks_hand_over_child`] and [`blocks_hand_over_writer_child`] in their
/// child processes, with their program and `-outfmt` ([`hand_over_case`]).
const HAND_OVER_CHILD: &str = "LOSAT_TEST_HAND_OVER_CHILD";

/// A `-query` file, its `-db` names and the options with which a psiblast block alone refuses and the
/// search of all queries writes `outfmt` (`BATCH_SIZE=1`, `PRE_FETCH_SEQS_LIMIT=2`, blocks of 1),
/// the databases in `directory` where the case makes them. Outfmt 5: a lookup that is cut at two
/// sequences (input M3 of review 13 of #2201). The others: definition lines of one record, which a
/// query outside the block loads (input M1, `RefusedByBlocks` of `blastp_prelim_blocks.rs`). blastp,
/// whose inputs these were, looks no id up since #2709: its blocks write them.
fn refused_by_blocks(outfmt: &str, directory: &Path) -> (String, String, &'static [&'static str]) {
    if outfmt == "5" {
        let db = ["psort_h2", "psort_hr"];
        let db = db.map(|name| engine_tests(&format!("db_search/ids/{name}")));
        let query = engine_tests("db_search/ids/psort_qb.faa");
        return (query, db.join(" "), &["-evalue", "1e-3"]);
    }
    const FOUND: &str = "MAQYAAPRWGETVDKFVAPQPQMIMECHKMTWHTPDSQDYWATMYTYTRIDCNSQCHFETEWNHHQYYKRIIRFVSHEWGIMQHYAAKMMLDCTDIYTTGGQPLIIQTRACYEGHRLGKIPQLMDLIQPFACIDVYESESRNEWIRAMMRDKCMMHCFFY";
    const OTHER: &str = "MVASTVSPWIRYVPALAQIQYETSQQFLVSSECCVEALMVWRHGFQYTYKQKSRIPYHMDVQTTCCSPQGAEQVSVMYDSFQWGNCNPHHITYTAWMICNMGSYIMSNESGNCLCKLMDEQ";
    let subject = |at: usize, letters: usize| {
        let (before, after) = OTHER[at..at + 40].split_at(20);
        format!("{before}{}{after}", &FOUND[..letters])
    };
    let databases = [
        format!(
            ">gb|JHT00001.1| a\x01gb|JHT00001.2| b\n{}\n>gb|JHT00001| c\n{}\n",
            subject(0, 120),
            subject(40, 90)
        ),
        format!(">gb|JHT00001.2| d\n{}\n", subject(80, 60)),
    ];
    let names = [directory.join("m1a"), directory.join("m1b")];
    let names = names.map(|name| name.to_str().unwrap().to_owned());
    for (name, fasta) in names.iter().zip(&databases) {
        let argv = [
            "-dbtype",
            "prot",
            "-parse_seqids",
            "-title",
            "m1",
            "-out",
            name,
        ];
        let (mut log, mut warnings) = (Vec::new(), Vec::new());
        run_makeblastdb(&argv, &mut fasta.as_bytes(), &mut log, &mut warnings)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
    }
    let query = directory.join("query.faa");
    let queries = ["psq0", "gb|JHT00001.9|", "psq1"].map(|id| format!(">{id} q\n{FOUND}\n"));
    std::fs::write(&query, queries.concat()).unwrap();
    (
        query.to_str().unwrap().to_owned(),
        names.join(" "),
        &["-evalue", "1e-3", "-parse_deflines"],
    )
}

/// The record of `LOSAT_X_REACH` in `reach` shows a call's search in blocks and, where it is
/// `handed_over`, the search of all queries after it (else not): without it a test of the hand-over
/// would show nothing.
fn assert_blocks_ran(reach: &Path, handed_over: bool, case: &str) {
    let sides: String = take_files(reach)
        .into_iter()
        .map(|(_, bytes)| String::from_utf8(bytes).unwrap())
        .collect();
    let row = format!("LOSAT_X_BPQBLOCK\t1\t{}\t", u8::from(handed_over));
    assert!(
        sides.contains(&row),
        "{case}: wanted handed over {handed_over}: {sides}"
    );
}

/// A psiblast block that LOSAT refuses hands the call over to the search of all queries
/// (`blast_engine/x_hand_over.rs`): a call's files get the bytes of the command line's search of all
/// queries, each once. psiblast has no such input in outfmt 13 to 16, and blastp none at all
/// (`a_block_that_refuses_hands_the_run_over_to_the_search_of_all_queries` of
/// `blastp_prelim_blocks.rs`): its blocks write the same inputs, each byte once too.
#[test]
fn a_call_that_its_blocks_hand_over_writes_each_byte_once() {
    for (program, outfmt) in [
        ("psiblast", "0"),
        ("psiblast", "5"),
        ("psiblast", "7 std qcovs"),
        ("blastp", "0"),
        ("blastp", "5"),
        ("blastp", "13"),
        ("blastp", "15"),
    ] {
        hand_over_in_child("blocks_hand_over_child", program, outfmt);
    }
}

/// The same for a call with one writer, which the blocks write through a journal of its bytes
/// (`x_hand_over::XWritten`), with which the bytes of the search of all queries are compared. A call
/// with several outputs is not searched in blocks (`x_query_block_plan`).
#[test]
fn a_call_with_a_writer_that_its_blocks_hand_over_writes_each_byte_once() {
    for (program, outfmt) in [
        ("psiblast", "0"),
        ("psiblast", "5"),
        ("psiblast", "1"),
        ("blastp", "0"),
        ("blastp", "5"),
        ("blastp", "15"),
        ("blastp", "1"),
    ] {
        hand_over_in_child("blocks_hand_over_writer_child", program, outfmt);
    }
}

/// Runs the child test `test` for `program` and `outfmt`; its call must be handed over in psiblast
/// and not in blastp.
fn hand_over_in_child(test: &str, program: &str, outfmt: &str) {
    let reach = temp_path("handoverreach");
    let case = format!("{program} {outfmt}");
    run_in_child(
        test,
        &[
            ("PRE_FETCH_SEQS_LIMIT", "2"),
            ("BATCH_SIZE", "1"),
            ("LOSAT_X_BPQBLOCK", "1"),
            ("LOSAT_X_REACH", reach.to_str().unwrap()),
            (HAND_OVER_CHILD, &case),
        ],
    );
    assert_blocks_ran(&reach, program == "psiblast", &case);
}

/// The program and the `-outfmt` of [`HAND_OVER_CHILD`]; `None` without it.
fn hand_over_case() -> Option<(Program, String)> {
    let case = std::env::var(HAND_OVER_CHILD).ok()?;
    let (program, outfmt) = case.split_once(' ').expect("the program and its -outfmt");
    Some((Program::parse(program).unwrap(), outfmt.to_owned()))
}

/// The run of the first test above in its child process; without [`HAND_OVER_CHILD`] it does
/// nothing.
#[test]
fn blocks_hand_over_child() {
    let Some((program, outfmt)) = hand_over_case() else {
        return;
    };
    let (inputs_directory, directory) = (temp_path("handoverinput"), temp_path("handover"));
    std::fs::create_dir_all(&inputs_directory).unwrap();
    std::fs::create_dir_all(&directory).unwrap();
    let (query, db, options) = refused_by_blocks(&outfmt, &inputs_directory);
    let search = validate(program, options).unwrap();
    let (records, _) = read_inputs(&search, &std::fs::read(&query).unwrap(), &[]).unwrap();
    let inputs = Inputs::database(&records, &db).named(&query, "ignored");
    let out = directory.join("report.out");
    let mut diagnostics = Vec::new();
    run_to_file(&search, inputs, &outfmt, &out, &mut diagnostics).unwrap();
    losat::write_reach_report();
    let files = take_files(&directory);
    let output = command(env!("CARGO_BIN_EXE_losat"))
        .arg(program.name())
        .args(["-query", query.as_str(), "-db", db.as_str()])
        .args(options)
        .args(["-outfmt", outfmt.as_str(), "-out"])
        .arg(&out)
        .env("LOSAT_X_BPQBLOCK", "0")
        .output()
        .expect("run the command line");
    assert!(output.status.success(), "{output:?}");
    assert!(
        files == take_files(&directory),
        "{program} outfmt {outfmt}: files"
    );
    assert_eq!(
        diagnostics, output.stderr,
        "{program} outfmt {outfmt}: the posts"
    );
    let _ = std::fs::remove_dir_all(&inputs_directory);
}

/// The run of the second test above in its child process; without [`HAND_OVER_CHILD`] it does
/// nothing.
#[test]
fn blocks_hand_over_writer_child() {
    let Some((program, outfmt)) = hand_over_case() else {
        return;
    };
    let directory = temp_path("handoverinput");
    std::fs::create_dir_all(&directory).unwrap();
    let (query, db, options) = refused_by_blocks(&outfmt, &directory);
    let search = validate(program, options).unwrap();
    let (records, _) = read_inputs(&search, &std::fs::read(&query).unwrap(), &[]).unwrap();
    let inputs = Inputs::database(&records, &db).named(&query, "ignored");
    let mut written = Vec::new();
    let mut diagnostics = Vec::new();
    run(
        &search,
        inputs,
        &mut [(outfmt.as_str(), &mut written)],
        &mut diagnostics,
    )
    .unwrap();
    losat::write_reach_report();
    let output = command(env!("CARGO_BIN_EXE_losat"))
        .arg(program.name())
        .args(["-query", query.as_str(), "-db", db.as_str()])
        .args(options)
        .args(["-outfmt", outfmt.as_str()])
        .env("LOSAT_X_BPQBLOCK", "0")
        .output()
        .expect("run the command line");
    assert!(output.status.success(), "{output:?}");
    assert!(
        written == output.stdout,
        "{program} outfmt {outfmt}: the writer"
    );
    assert_eq!(
        diagnostics, output.stderr,
        "{program} outfmt {outfmt}: the posts"
    );
    let _ = std::fs::remove_dir_all(&directory);
}

/// The variable that runs [`psiblast_split_call_whose_lookup_throws`] in the child process of
/// [`a_psiblast_call_of_two_hit_list_sizes_fails_a_throw_as_its_formats_alone`].
const SPLIT_THROW_CHILD: &str = "LOSAT_TEST_SPLIT_THROW_CHILD";

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2894-2973
// A PSIBLAST call (BLASTP shows each hit as its own record since #2709, looks no id up, and throws
// nowhere here: NCBI 2.17.0 with other ids and both databases in version 4, 2027-01-01; in version 5
// `lda`, which has no accession table, stops NCBI whatever the ids are) of outfmt 0 and
// 6 with `-num_descriptions 3`, whose hit list sizes differ (250 and 500), searches the two formats apart (`api::run`, one search a hit list size). With
// `PRE_FETCH_SEQS_LIMIT=1` and `BATCH_SIZE=1` (each query a batch), queries np900 (multidb ldp's
// `ref|NP_000900.1|`) then ldo_g on `lda ldp`: outfmt 6 alone reads its first batch's reported
// sequences one by one, and the lookup of `ref|NP_000002.1|` beside lda, which has no accession
// table, throws there, which LOSAT refuses (outfmt 0 alone fails too, at that batch's prefetch,
// with another error). Each search answers that lookup as its own formats' runs alone, and of the
// errors with which its searches fail (each its format's alone error), the call fails with that of
// its first format in list order: [0, 6] with outfmt 0's, although with the count options the
// search of the formats above 4 goes first (`api::run`'s `search_groups`), whose error the call
// holds while the later search's format may come before it; [6, 0] with outfmt 6's. The child also
// runs the rows of the same kind for psiblast (also with the archive at rounds after the table),
// for BLASTN (where outfmt 0 alone fails at the `-db` sums check before the search), and for every
// program the rows of one search of both formats (`-num_descriptions 500`: the search takes the
// formats above 4 first), whose call fails with the same format's error, and in which outfmt 0,
// refused at the sums check, writes no byte, as alone (line PSIR's search-order-error-pick,
// 2026-12-26: until then such a call gave outfmt 6's error in both orders, and the report of
// outfmt 0 held its prolog).
#[test]
fn a_psiblast_call_of_two_hit_list_sizes_fails_a_throw_as_its_formats_alone() {
    run_in_child(
        "psiblast_split_call_whose_lookup_throws",
        &[
            ("PRE_FETCH_SEQS_LIMIT", "1"),
            ("BATCH_SIZE", "1"),
            (SPLIT_THROW_CHILD, "1"),
        ],
    );
}

/// The run of the test above in its child process; without [`SPLIT_THROW_CHILD`] it does nothing.
#[test]
fn psiblast_split_call_whose_lookup_throws() {
    if std::env::var_os(SPLIT_THROW_CHILD).is_none() {
        return;
    }
    let letters = |file: &str, id: &str| -> String {
        let text = std::fs::read_to_string(engine_tests(&format!("db_search/multidb/{file}")))
            .expect(file);
        let record = text.split('>').find(|record| record.starts_with(id));
        record.expect(id).lines().skip(1).collect()
    };
    let fasta = format!(
        ">np900\n{}\n>ldo_g\n{}\n",
        letters("ldp.fa", "ref|NP_000900.1| "),
        letters("ldo_short.faa", "ldo_g ")
    );
    let records = read_fasta(Program::Psiblast, Role::Query, fasta.as_bytes()).unwrap();
    let db = ["lda", "ldp"].map(|name| engine_tests(&format!("db_search/multidb/{name}")));
    let db = db.join(" ");
    let search = validate(Program::Psiblast, &["-num_descriptions", "3"]).unwrap();
    let inputs = Inputs::database(&records, &db);
    for formats in [["0", "6"], ["6", "0"]] {
        let alone: Vec<Option<String>> = formats
            .iter()
            .map(|format| {
                (run_collect(&search, inputs, &[*format]).err()).map(|error| error.to_string())
            })
            .collect();
        let table = formats.iter().position(|&format| format == "6").unwrap();
        assert!(
            (alone[table].as_deref())
                .is_some_and(|error| error.contains("reads the reported sequences one by one")),
            "outfmt 6 alone: {:?}",
            alone[table]
        );
        assert!(alone[1 - table].is_some(), "outfmt 0 alone fails");
        let first = alone.into_iter().flatten().next();
        let error = run_collect(&search, inputs, &formats).expect_err("the call fails");
        assert_eq!(
            Some(error.to_string()),
            first,
            "{formats:?}: the error of the first format that fails alone"
        );
        // The same of the call that writes its reports as it goes (`run`).
        let mut writers: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
        let mut reports: Vec<(&str, &mut (dyn std::io::Write + Send))> = formats
            .iter()
            .zip(writers.iter_mut())
            .map(|(outfmt, writer)| (*outfmt, writer as &mut (dyn std::io::Write + Send)))
            .collect();
        let error =
            run(&search, inputs, &mut reports, &mut Vec::new()).expect_err("the call fails");
        assert_eq!(Some(error.to_string()), first, "{formats:?}: run");
    }
    // psiblast's outfmt 15 cuts each round's lists before its PSSM, so a call of 6, 15 and 0
    // searches [6, 0], then [15] (`search_groups`): of the formats that fail alone, the call takes
    // the error of the first in its order, as above, and writes each format as it alone where none
    // does.
    let records = read_fasta(Program::Psiblast, Role::Query, fasta.as_bytes()).unwrap();
    let inputs = Inputs::database(&records, &db);
    let search = validate(Program::Psiblast, &[]).unwrap();
    for formats in [["6", "15", "0"], ["0", "15", "6"]] {
        let alone: Vec<Result<Vec<u8>, String>> = formats
            .iter()
            .map(|format| match run_collect(&search, inputs, &[*format]) {
                Ok(outcome) => Ok(outcome.reports[0].bytes.clone()),
                Err(error) => Err(error.to_string()),
            })
            .collect();
        let refused: Vec<Option<&String>> =
            alone.iter().map(|alone| alone.as_ref().err()).collect();
        eprintln!("psiblast {formats:?}, each alone refused: {refused:?}");
        let call = run_collect(&search, inputs, &formats);
        match refused.into_iter().flatten().next() {
            Some(first) => assert_eq!(
                call.err().map(|error| error.to_string()).as_ref(),
                Some(first),
                "psiblast {formats:?}: the error of the first format that fails alone"
            ),
            None => {
                let outcome = call.expect("no format fails alone");
                for (report, alone) in outcome.reports.iter().zip(alone) {
                    assert!(
                        report.bytes == alone.unwrap(),
                        "psiblast {formats:?}: {}",
                        report.outfmt
                    );
                }
            }
        }
    }
    // The rows below are gathered before the test fails, so that one run shows them all.
    let mut wrong = Vec::new();
    let psiblast = |options: &[&str]| validate(Program::Psiblast, options).unwrap();
    // psiblast with `-num_descriptions 3`: the table's search goes first and fails with an error
    // that is not outfmt 0's alone; in [0, 6] the call holds it and runs the pairwise search after
    // it, whose format comes first in the list, and gives outfmt 0's alone error.
    let counted = psiblast(&["-num_descriptions", "3"]);
    for formats in [&["0", "6"][..], &["6", "0"]] {
        split_row(&mut wrong, "psiblast nd3", &counted, inputs, formats);
    }
    // The same with the archive after the table at rounds (`-num_iterations 2`), which joins the
    // table's search (`joined_archives`): that search fails with outfmt 6's error, which the call
    // holds through the archive's step of `call_steps` (its end, or its own search where the shared
    // one stopped) to the pairwise search, as above. The archive alone writes.
    let rounds = psiblast(&["-num_descriptions", "3", "-num_iterations", "2"]);
    let formats = &["0", "6", "11"];
    split_row(&mut wrong, "psiblast nd3 it2", &rounds, inputs, formats);
    // BLASTN: against `l5e18 l5e18 ldan ldpn` outfmt 0 alone fails at the check of
    // the `-db` list's sums (`common::database::check_formats_report_sums`), and outfmt 6 alone at
    // the lookup that throws beside ldan; with `-num_descriptions 3` the table's search goes first,
    // and the call gives the alone error of the first format of the list.
    let nucleotides = format!(
        ">nm900\n{}\n>ldo_g\n{}\n",
        letters("ldpn.fa", "ref|NM_000900.1| "),
        letters("ldo_short.fna", "ldo_g ")
    );
    let records = read_fasta(Program::Blastn, Role::Query, nucleotides.as_bytes()).unwrap();
    let sums = engine_tests("db_search/dbcounts/l5e18");
    let ldn = ["ldan", "ldpn"].map(|name| engine_tests(&format!("db_search/multidb/{name}")));
    let ldn = ldn.join(" ");
    let sums_ldn = format!("{sums} {sums} {ldn}");
    let inputs = Inputs::database(&records, &sums_ldn);
    let search = validate(Program::Blastn, &["-num_descriptions", "3"]).unwrap();
    for formats in [&["0", "6"][..], &["6", "0"]] {
        split_row(&mut wrong, "blastn nd3", &search, inputs, formats);
    }
    // One search of every format, those above 4 first (`-num_descriptions 500`: each format's hit
    // list size is 500), of each program: against the lists of the rows above, and with the sums
    // that outfmt 0 refuses before the search (`db`: the protein list of the first rows). Outfmt 0
    // and 6 alone write alike on the lists of BLASTN, BLASTP, BLASTX and TBLASTX without the sums,
    // which is no row: these show each hit's own record and look none up.
    let sums_ld = format!("{sums} {sums} {db}");
    for (name, program, nucleotide_query, lists) in [
        ("blastp", Program::Blastp, false, &[&sums_ld][..]),
        ("psiblast", Program::Psiblast, false, &[&db, &sums_ld][..]),
        ("blastn", Program::Blastn, true, &[&sums_ldn][..]),
        ("blastx", Program::Blastx, true, &[&sums_ld][..]),
        ("tblastn", Program::Tblastn, false, &[&ldn, &sums_ldn][..]),
        ("tblastx", Program::Tblastx, true, &[&sums_ldn][..]),
    ] {
        let search = validate(program, &["-num_descriptions", "500"]).unwrap();
        let query = match nucleotide_query {
            true => &nucleotides,
            false => &fasta,
        };
        let records = read_fasta(program, Role::Query, query.as_bytes()).unwrap();
        for list in lists {
            let name = format!("{name} nd500 {}", list.contains("l5e18"));
            let inputs = Inputs::database(&records, list);
            for formats in [&["0", "6"][..], &["6", "0"], &["0", "6", "11"]] {
                split_row(&mut wrong, &name, &search, inputs, formats);
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A row of [`psiblast_split_call_whose_lookup_throws`]: outfmt 0 of `formats` alone fails, with an
/// error that outfmt 6 alone does not give, and the call fails, through `run_collect` and `run`,
/// with the alone error of the first of `formats` that fails alone; what the failed call wrote of
/// each format is a start of what that format alone writes (nothing where it writes nothing). What
/// is wrong goes into `wrong`; each row's errors go to standard error.
fn split_row(
    wrong: &mut Vec<String>,
    name: &str,
    search: &losat::api::Search,
    inputs: Inputs<'_>,
    formats: &[&str],
) {
    let write = |formats: &[&str]| -> (Vec<Vec<u8>>, Option<String>) {
        let mut writers: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
        let mut reports: Vec<(&str, &mut (dyn std::io::Write + Send))> = formats
            .iter()
            .zip(writers.iter_mut())
            .map(|(outfmt, writer)| (*outfmt, writer as &mut (dyn std::io::Write + Send)))
            .collect();
        let failed = run(search, inputs, &mut reports, &mut Vec::new()).err();
        (writers, failed.map(|error| error.to_string()))
    };
    let alone: Vec<(Vec<u8>, Option<String>)> = formats
        .iter()
        .map(|format| {
            let (mut writers, error) = write(&[*format]);
            (writers.remove(0), error)
        })
        .collect();
    let errors: Vec<&Option<String>> = alone.iter().map(|(_, error)| error).collect();
    let collected = (run_collect(search, inputs, formats).err()).map(|error| error.to_string());
    let (reports, written) = write(formats);
    eprintln!("{name} {formats:?}: alone {errors:?}; run_collect {collected:?}; run {written:?}");
    let mut check = |ok: bool, what: &str| {
        if !ok {
            wrong.push(format!("{name} {formats:?}: {what}"));
        }
    };
    let of = |outfmt: &str| {
        let at = formats.iter().position(|&format| format == outfmt);
        errors[at.expect("the row's format")]
    };
    check(of("0").is_some(), "outfmt 0 alone fails");
    check(of("0") != of("6"), "outfmt 6 alone ends otherwise");
    let expected = errors.iter().copied().flatten().next();
    check(
        collected.as_ref() == expected,
        "run_collect gives the alone error of the first format that fails alone",
    );
    check(
        written.as_ref() == expected,
        "run gives the alone error of the first format that fails alone",
    );
    for ((format, report), (bytes, _)) in formats.iter().zip(&reports).zip(&alone) {
        let what = format!(
            "outfmt {format}: {} bytes, a start of its alone {}",
            report.len(),
            bytes.len()
        );
        check(bytes.starts_with(report), &what);
    }
}

/// A psiblast call of two queries that writes XML2 or JSON with BLAST XML from one search (line RG
/// item X7-2c, review 31 C2-1): BLAST XML gives the call the run's scope, but the XML2 and JSON
/// report of the first query is made after NCBI drops it, in the scope of the second query's batch
/// alone (`QueryScopes::of_query_batch`), which does not hold the first query's id: each format is
/// written as the call of that format alone (the run's scope refused every such call).
#[test]
fn a_psiblast_call_of_two_queries_with_xml2_and_blast_xml_writes_each_format_alone() {
    let db = engine_tests("db_search/kb12c/kcp");
    let search = validate(Program::Psiblast, &["-evalue", "1e-10", "-parse_deflines"]).unwrap();
    // kco1's letters, which the database holds under lcl|kco1, for two queries of other ids.
    let letters =
        "IIDAPFHHTHSNGIATEDHTRFSMYGPTLCGWYGTGMADTNAVNGFYEMRWEYFTAICSWIFGCVIWQKHWYSMNVFRNN\
                   PWGLCQVKQKRDRLAPRSSIYEGMHIADMHPLAIMIKMAW";
    let text = format!(">lcl|q1 first\n{letters}\n>lcl|q2 second\n{letters}\n");
    let (records, none) = read_inputs(&search, text.as_bytes(), b"").unwrap();
    assert!(none.is_empty());
    for formats in [["5", "15"], ["15", "5"], ["5", "16"]] {
        let outcome = run_collect(&search, Inputs::database(&records, &db), &formats)
            .unwrap_or_else(|error| panic!("{formats:?}: {error}"));
        assert_eq!(outcome.reports.len(), formats.len(), "{formats:?}");
        for (format, report) in formats.iter().zip(&outcome.reports) {
            let alone = run_collect(&search, Inputs::database(&records, &db), &[*format]).unwrap();
            assert!(!alone.reports[0].bytes.is_empty(), "{format}");
            assert!(
                report.bytes == alone.reports[0].bytes,
                "{formats:?}: format {format} of the call differs from the call with that format alone"
            );
        }
    }
}

/// `run_makeblastdb` takes the masking options of the command line (`-mask_data`, `-mask_id`,
/// `-mask_desc`): the database it writes has the mask column of the command line's, read back
/// by `blastdbcmd` through the library and through the binary alike.
#[test]
fn a_masked_database_made_through_the_library_equals_the_command_lines() {
    let seqdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb");
    let fasta = seqdb.join("mask_nucl.fna");
    let masks = seqdb.join("mask_writer/dust.asnt");
    let (fasta, masks) = (fasta.to_str().unwrap(), masks.to_str().unwrap());
    // Removed when the test passes, kept when it fails (the databases to compare).
    let directory = TempPath::keep_on_failure(temp_path("masked"));
    std::fs::create_dir_all(&directory).unwrap();
    let library = directory.join("library");
    let binary = directory.join("binary");
    let words = |name: &Path| -> Vec<String> {
        [
            "-in",
            fasta,
            "-dbtype",
            "nucl",
            "-title",
            "masked",
            "-out",
            name.to_str().unwrap(),
            "-mask_data",
            masks,
            "-mask_id",
            "dust1",
            "-mask_desc",
            "the masks of dustmasker",
        ]
        .map(str::to_string)
        .to_vec()
    };
    let argv = words(&library);
    let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
    let (mut log, mut warnings) = (Vec::new(), Vec::new());
    run_makeblastdb(&argv, &mut std::io::empty(), &mut log, &mut warnings).unwrap();
    assert!(
        String::from_utf8_lossy(&log).contains(&format!("Mask file: {masks}\n")),
        "{}",
        String::from_utf8_lossy(&log)
    );
    assert!(warnings.is_empty());
    let cli = command(env!("CARGO_BIN_EXE_losat"))
        .arg("makeblastdb")
        .args(words(&binary))
        .output()
        .unwrap();
    assert!(
        cli.status.success(),
        "{}",
        String::from_utf8_lossy(&cli.stderr)
    );
    assert!(cli.stderr.is_empty());
    // The algorithm of `-mask_id` is the first free id from 100 on.
    for name in [&library, &binary] {
        let name = name.to_str().unwrap();
        let words = ["-db", name, "-entry", "all", "-outfmt", "%o %m100"];
        let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
        run_blastdbcmd(&words, &mut std::io::empty(), &mut output, &mut diagnostics).unwrap();
        let text = String::from_utf8_lossy(&output).into_owned();
        assert!(text.starts_with("0 199-281;\n"), "{text}");
        assert!(diagnostics.is_empty());
        let cli = command(env!("CARGO_BIN_EXE_losat"))
            .arg("blastdbcmd")
            .args(words)
            .output()
            .unwrap();
        assert_eq!(output, cli.stdout);
    }
    // The dependencies of the options are the parser's.
    let error = run_makeblastdb(
        &["-dbtype", "nucl", "-mask_id", "x"],
        &mut std::io::empty(),
        &mut std::io::sink(),
        &mut std::io::sink(),
    )
    .unwrap_err();
    assert!(matches!(error, Error::Argv(_)), "{error}");
    assert!(error.to_string().contains("mask_data"), "{error}");
}

#[test]
fn a_database_made_through_the_library_is_read_and_searched_through_it() {
    let directory = temp_path("made");
    std::fs::create_dir_all(&directory).unwrap();
    let name = directory.join("made");
    let name = name.to_str().unwrap();
    let fasta = format!(">one a protein\n{PROTEIN}\n>two the same protein\n{PROTEIN}A\n");
    // From FASTA in memory: the command line's standard input.
    let (mut log, mut warnings) = (Vec::new(), Vec::new());
    run_makeblastdb(
        &["-dbtype", "prot", "-title", "made", "-out", name],
        &mut fasta.as_bytes(),
        &mut log,
        &mut warnings,
    )
    .unwrap();
    assert!(
        String::from_utf8_lossy(&log).contains("added 2 sequences"),
        "{}",
        String::from_utf8_lossy(&log)
    );
    assert!(warnings.is_empty());
    // The command line reads what the library wrote, and the two read it alike; a batch file
    // `-` is the caller's reader, the command line's standard input (of a database with
    // accessions: an ordinal id names no sequence of a version 5 database, as in NCBI).
    let accessions = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/blastdbcmd/db/p5");
    let accessions = accessions.to_str().unwrap();
    for (words, input) in [
        (vec!["-db", name, "-info"], ""),
        (
            vec!["-db", name, "-entry", "all", "-outfmt", "%o %l %t"],
            "",
        ),
        (
            vec!["-db", accessions, "-entry_batch", "-", "-outfmt", "%o %a"],
            "P99999.2\n",
        ),
    ] {
        let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
        run_blastdbcmd(&words, &mut input.as_bytes(), &mut output, &mut diagnostics).unwrap();
        let cli = run_with_stdin(
            command(env!("CARGO_BIN_EXE_losat"))
                .arg("blastdbcmd")
                .args(&words),
            input,
        );
        assert!(cli.status.success(), "{words:?}");
        assert!(!output.is_empty(), "{words:?}");
        assert_eq!(output, cli.stdout, "{words:?}");
        assert_eq!(diagnostics, cli.stderr, "{words:?}");
    }
    // A search of it names its sequences by their ordinal ids.
    let search = validate(Program::Blastp, &["-max_hsps", "1"]).unwrap();
    let query = read_fasta(Program::Blastp, Role::Query, fasta.as_bytes()).unwrap();
    let outcome = run_collect(&search, Inputs::database(&query, name), &["6"]).unwrap();
    let mut pairs: Vec<(usize, usize, usize)> = outcome
        .hsps
        .iter()
        .map(|hsp| (hsp.q_idx, hsp.s_idx, hsp.subject_length))
        .collect();
    pairs.sort_unstable();
    let long = PROTEIN.len();
    assert_eq!(
        pairs,
        [
            (0, 0, long),
            (0, 1, long + 1),
            (1, 0, long),
            (1, 1, long + 1)
        ]
    );
    // A failure's message is what the command line writes to standard error.
    let missing = directory.join("none");
    let missing = missing.to_str().unwrap();
    let words = ["-db", missing, "-info"];
    let mut diagnostics = Vec::new();
    let error = run_blastdbcmd(
        &words,
        &mut std::io::empty(),
        &mut std::io::sink(),
        &mut diagnostics,
    )
    .unwrap_err();
    let cli = command(env!("CARGO_BIN_EXE_losat"))
        .arg("blastdbcmd")
        .args(words)
        .output()
        .unwrap();
    assert!(!cli.status.success());
    assert_eq!(diagnostics, cli.stderr);
    assert!(matches!(error, Error::Search(_)), "{error}");
    assert_eq!(error.message(), cli.stderr.trim_ascii_end(), "{error}");
    // An argv that the parser refuses is the parser's message.
    let error = run_makeblastdb(
        &["-dbtype", "neither"],
        &mut std::io::empty(),
        &mut std::io::sink(),
        &mut std::io::sink(),
    )
    .unwrap_err();
    assert!(matches!(error, Error::Argv(_)), "{error}");
    std::fs::remove_dir_all(&directory).unwrap();
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/blastdb_format/seq_formatter.cpp:254-258
/// A tool's error is the bytes that the command line writes to standard error, also a byte that
/// is not UTF-8: blastdbcmd reads `%é` as the specifier `%` and the first byte of `é` (C3), a
/// `char` that NCBI's stream writes alone into its error.
#[test]
fn a_tool_error_holds_the_bytes_that_the_command_line_writes() {
    let db = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/prot_v5");
    let words = [
        "-db",
        db.to_str().unwrap(),
        "-entry",
        "all",
        "-outfmt",
        "%é",
    ];
    let mut diagnostics = Vec::new();
    let error = run_blastdbcmd(
        &words,
        &mut std::io::empty(),
        &mut std::io::sink(),
        &mut diagnostics,
    )
    .unwrap_err();
    let cli = command(env!("CARGO_BIN_EXE_losat"))
        .arg("blastdbcmd")
        .args(words)
        .output()
        .unwrap();
    assert!(!cli.status.success());
    assert_eq!(diagnostics, cli.stderr);
    let written = cli.stderr.strip_suffix(b"\n").unwrap();
    assert!(
        written.ends_with(b"Unrecognized format specification: '%\xC3'"),
        "{:?}",
        String::from_utf8_lossy(written)
    );
    assert!(matches!(error, Error::Search(_)), "{error:?}");
    assert_eq!(error.message(), written, "{error:?}");
    assert_eq!(error.to_string(), String::from_utf8_lossy(written));
}

#[test]
fn the_api_owns_the_inputs_and_the_outputs() {
    for owned in API_OWNED {
        let flag = format!("-{owned}");
        // `-in_pssm` is psiblast's and tblastn's (`Inputs::pssm`); blastp's parser knows no such
        // option.
        let program = match *owned {
            "in_pssm" => Program::Psiblast,
            _ => Program::Blastp,
        };
        let error = validate(program, &[&flag, "x"]).unwrap_err();
        assert!(matches!(error, Error::Argv(_)), "{flag}: {error}");
        assert!(error.to_string().starts_with(&flag), "{flag}: {error}");
        for &program in Program::ALL {
            assert!(
                describe(program)
                    .parameters
                    .iter()
                    .all(|parameter| parameter.flag != flag),
                "{program} describes {flag}"
            );
        }
    }
    // An option the command line rejects is the command line's message; a program the command
    // line has and the API has not is named.
    let error = validate(Program::Tblastx, &["-evalue"]).unwrap_err();
    assert!(matches!(error, Error::Argv(_)), "{error}");
    let error = Program::parse("makeblastdb").unwrap_err();
    assert!(error.to_string().contains("run_makeblastdb"), "{error}");
    let error = Program::parse("dustmasker").unwrap_err();
    assert!(error.to_string().contains("run_dustmasker"), "{error}");
}

/// The output of `command` run with `input` as its standard input.
fn run_with_stdin(command: &mut Command, input: &str) -> std::process::Output {
    use std::io::Write as _;
    let mut child = command
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}

// `tests/masker_fixtures.rs` runs every row of the NCBI fixture through the library too
// (`examples/library_command_line`); this is the API's own contract: the caller's reader is the
// standard input, and a failure's message is what the command line writes to standard error.
#[test]
fn dustmasker_masks_sequences_in_memory_as_the_command_line_does() {
    let fasta =
        ">one low complexity\nACGTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTACGTAGCTAGCATCGACT\n";
    for words in [vec![], vec!["-in", "-", "-outfmt", "fasta"]] {
        let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
        run_dustmasker(&words, &mut fasta.as_bytes(), &mut output, &mut diagnostics).unwrap();
        let cli = run_with_stdin(
            command(env!("CARGO_BIN_EXE_losat"))
                .arg("dustmasker")
                .args(&words),
            fasta,
        );
        assert!(cli.status.success(), "{words:?}");
        assert!(!output.is_empty(), "{words:?}");
        assert_eq!(output, cli.stdout, "{words:?}");
        assert_eq!(diagnostics, cli.stderr, "{words:?}");
    }
    // A failure (an `-in` that does not open: NCBI's argument report, exit status 1 there).
    let words = ["-in", "no/such/file.fa"];
    let mut diagnostics = Vec::new();
    let error = run_dustmasker(
        &words,
        &mut std::io::empty(),
        &mut std::io::sink(),
        &mut diagnostics,
    )
    .unwrap_err();
    let cli = run_with_stdin(
        command(env!("CARGO_BIN_EXE_losat"))
            .arg("dustmasker")
            .args(words),
        "",
    );
    assert!(!cli.status.success());
    assert_eq!(diagnostics, cli.stderr);
    assert!(matches!(error, Error::Search(_)), "{error}");
    assert_eq!(error.message(), cli.stderr.trim_ascii_end(), "{error}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:209-214 (the subjects'
// `GetAllSeqs` turns the reader's `eNoDefline` into its own input error, with the NUL of `ends`);
// the queries keep the reader's error. `read_inputs` ends with the command line's message for the
// programs of either reader of the command line (BLASTX reads its files with its own).
#[test]
fn read_inputs_without_a_first_defline_end_with_the_command_line_message() {
    for (program, query, subject) in [
        (Program::Blastn, "ACGTACGTAC", "ACGTACGTAC"),
        (Program::Blastx, "ACGTACGTAC", "MKLVEFMKLV"),
    ] {
        let search = validate(program, &["-parse_deflines"]).unwrap();
        let clean_query = format!(">q1\n{query}\n");
        let clean_subject = format!(">s1\n{subject}\n");
        let bad_subject = format!(";c\n{subject}\n>s2\n{subject}\n");
        let bad_query = format!(";c\n\n{query}\n");
        let message = |error: Error| match error {
            Error::Input(message) => String::from_utf8(message.into()).expect("a UTF-8 message"),
            other => panic!("{program:?}: not an input error: {other}"),
        };
        let error =
            read_inputs(&search, clean_query.as_bytes(), bad_subject.as_bytes()).unwrap_err();
        assert_eq!(
            message(error),
            "LOSAT query/options error: Query input doesn't start with a defline or comment, \
             line 2\0\nPlease refer to the LOSAT user manual.",
            "{program:?}"
        );
        // The subjects are read first: a bad query and a bad subject end with the subjects' error.
        let error = read_inputs(&search, bad_query.as_bytes(), bad_subject.as_bytes()).unwrap_err();
        assert_eq!(
            message(error),
            "LOSAT query/options error: Query input doesn't start with a defline or comment, \
             line 2\0\nPlease refer to the LOSAT user manual.",
            "{program:?}"
        );
        let error =
            read_inputs(&search, bad_query.as_bytes(), clean_subject.as_bytes()).unwrap_err();
        // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
        assert_eq!(
            message(error),
            losat::wording::losat_text(
                "LOSAT query error: CFastaReader: Input doesn't start with a defline or comment \
                 around line 3"
            ),
            "{program:?}"
        );
    }
}

// Line LIB E1 (2026-11-21): the message of each producer of `Error` against the command line's
// standard error for the same failure, run in the same test and compared byte for byte by the
// rules of `Error` (NCBI's message with its newlines; LOSAT's refusal without `Error: ` and the
// newline; the parser's text; a reader's or a tool's text without its last newlines).

/// The small records of `tests/fasta/outfmt11` that a program searches in the tests of failures.
fn small_inputs(program: Program) -> (PathBuf, PathBuf) {
    let (query, subject) = match program {
        Program::Blastp | Program::Psiblast | Program::Deltablast => {
            ("arch_bp_q.faa", "arch_bp_s.faa")
        }
        Program::Blastx => ("arch_bx_q.fna", "arch_bx_s.faa"),
        Program::Tblastn => ("arch_tbn_q.faa", "arch_tbn_s.fna"),
        _ => ("arch_tbx_q.fna", "arch_tbx_s.fna"),
    };
    (
        fixture(&format!("outfmt11/{query}")),
        fixture(&format!("outfmt11/{subject}")),
    )
}

/// `losat <program> <words>` (`command`'s environment).
fn cli_output(program: &str, words: &[&str]) -> std::process::Output {
    command(env!("CARGO_BIN_EXE_losat"))
        .arg(program)
        .args(words)
        .output()
        .expect("run the command line")
}

/// The rule of `Error` by which the standard error of the command line `cli` is the library's
/// `diagnostics` (what the search wrote before the failure) and then the message of `error`:
/// NCBI's message as it is (`"ncbi"`), LOSAT's refusal after `Error: ` and before a newline
/// (`"losat"`), or the reader's error of a file that does not open (`read_input_file`: an
/// `Error::Input` of NCBI's `Command line argument error: `) without its last newlines
/// (`"reader"`); `None` when none gives it, or when the command line `cli` ended with another exit
/// status than the error's (the negative signal where one ended it: SIGABRT of `std::terminate`).
pub(crate) fn failure_rule(
    cli: &std::process::Output,
    diagnostics: &[u8],
    error: &Error,
) -> Option<&'static str> {
    if ended(&cli.status) != Some(error.exit_status()) {
        return None;
    }
    let tail = cli.stderr.strip_prefix(diagnostics)?;
    if tail == error.message() {
        Some("ncbi")
    } else if tail == [b"Error: ", error.message(), b"\n"].concat() {
        Some("losat")
    } else if matches!(error, Error::Input(_))
        && error
            .message()
            .starts_with(b"Command line argument error: ")
        && without_last_newlines(tail) == error.message()
    {
        Some("reader")
    } else {
        None
    }
}

/// The exit status of a command line's run, or the negative number of the signal that ended it
/// (`Error::exit_status`).
fn ended(status: &std::process::ExitStatus) -> Option<i32> {
    #[cfg(unix)]
    let signal = std::os::unix::process::ExitStatusExt::signal(status).map(|signal| -signal);
    #[cfg(not(unix))]
    let signal = None;
    status.code().or(signal)
}

/// `bytes` without its last newlines (the command line's text of a reader's or a tool's error).
fn without_last_newlines(bytes: &[u8]) -> &[u8] {
    let end = bytes
        .iter()
        .rposition(|&byte| byte != b'\n')
        .map_or(0, |at| at + 1);
    &bytes[..end]
}

/// The library's search of the files `query` and `subject` with `options`, as
/// `examples/library_command_line` makes it (`read_input_file`, `read_inputs`, `run`): the result,
/// the report of `outfmt` and the diagnostics.
fn search_of_files(
    program: Program,
    options: &[&str],
    query: &Path,
    subject: &Path,
    outfmt: &str,
) -> (Result<(), Error>, Vec<u8>, Vec<u8>) {
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    let (query_name, subject_name) = (query.to_str().unwrap(), subject.to_str().unwrap());
    let result = validate(program, options).and_then(|search| {
        let query_bytes = read_input_file(Role::Query, query)?;
        let subject_bytes = read_input_file(Role::Subject, subject)?;
        let (queries, subjects) = read_inputs(&search, &query_bytes, &subject_bytes)?;
        let inputs = Inputs::new(&queries, &subjects).named(query_name, subject_name);
        run(
            &search,
            inputs,
            &mut [(outfmt, &mut report)],
            &mut diagnostics,
        )
    });
    (result, report, diagnostics)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:118-119
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:252-255
/// `run_to_file` to a file whose writes fail (`/dev/full`, through a link in a directory of the
/// test, where outfmt 13 and 14 write their side files) ends as the command line's `-out` (line
/// LIB E1, fix 1; line RG item T6a, the command line's stream), in every program and every outfmt:
/// the call succeeds where the command line exits 0, with the posts that it writes in the
/// diagnostics; where the command line exits 6, the message is NCBI's text of that end (the
/// failed region's posts, `BLAST failed to write output` and its newline, and for outfmt 11 the
/// error archive's write fault after it); where it aborts, `std::terminate`'s text. The warning
/// of `-max_target_seqs 1`, which the command line writes before the failure, is in the
/// diagnostics and not in the message.
#[cfg(target_os = "linux")]
#[test]
fn a_report_that_cannot_be_written_fails_as_the_command_lines_out() {
    if !Path::new("/dev/full").exists() {
        return;
    }
    let directory = TempPath::new(temp_path("full"));
    std::fs::create_dir_all(&directory).unwrap();
    let full = directory.join("full");
    std::os::unix::fs::symlink("/dev/full", &full).unwrap();
    let full_name = full.to_str().unwrap();
    for program in subject_programs() {
        let (query, subject) = small_inputs(program);
        let (query_name, subject_name) = (query.to_str().unwrap(), subject.to_str().unwrap());
        let options = search_options(program, &["-max_target_seqs", "1"]);
        let search = validate(program, &options).unwrap();
        let query_bytes = std::fs::read(&query).unwrap();
        let subject_bytes = std::fs::read(&subject).unwrap();
        let (queries, subjects) = read_inputs(&search, &query_bytes, &subject_bytes).unwrap();
        for number in 0..=18 {
            let outfmt = number.to_string();
            let context = format!("{program} -outfmt {outfmt}");
            let cli = cli_output(
                program.name(),
                &[
                    &options[..],
                    &["-query", query_name, "-subject", subject_name],
                    &["-outfmt", outfmt.as_str(), "-out", full_name],
                ]
                .concat(),
            );
            let mut diagnostics = Vec::new();
            let inputs = Inputs::new(&queries, &subjects).named(query_name, subject_name);
            let result = run_to_file(&search, inputs, &outfmt, &full, &mut diagnostics);
            let stderr = String::from_utf8_lossy(&cli.stderr);
            let error = match result {
                Ok(()) => {
                    assert_eq!(cli.status.code(), Some(0), "{context}: {stderr}");
                    assert_eq!(diagnostics, cli.stderr, "{context}");
                    continue;
                }
                Err(error) => error,
            };
            assert_ne!(cli.status.code(), Some(0), "{context}: {error:?}");
            assert!(
                failure_rule(&cli, &diagnostics, &error).is_some(),
                "{context}: the command line's {:?} {stderr:?}, the library's {:?} and {error:?}",
                cli.status.code(),
                String::from_utf8_lossy(&diagnostics),
            );
            if number == 0 {
                assert!(
                    String::from_utf8_lossy(&diagnostics)
                        .contains("Examining 5 or more matches is recommended"),
                    "{context}: {stderr}"
                );
                assert_eq!(cli.status.code(), Some(6), "{context}: {stderr}");
                assert_eq!(
                    error.message(),
                    b"BLAST failed to write output\n",
                    "{context}: {error:?}"
                );
            }
            if cli.status.code() == Some(6) {
                // The posts of the failed region, NCBI's `BLAST failed to write output`, and for
                // outfmt 11 the write fault of the error archive written on the failed stream.
                const FAILED: &[u8] = b"BLAST failed to write output\n";
                let message = error.message();
                let end = message
                    .windows(FAILED.len())
                    .position(|window| window == FAILED)
                    .map(|at| at + FAILED.len());
                assert!(
                    end.is_some_and(|end| end == message.len()
                        || (number == 11 && message[end..].starts_with(b"Error: (802.5) "))),
                    "{context}: {error:?}"
                );
            }
        }
    }
}

/// An organism report (outfmt 18) longer than the `-out` file's buffer, which writes at the
/// insertion that reaches its 8,191st byte (`cli::NcbiReportBuffer`; here the query's title of
/// 9,600 bytes), fails where that write fails, as the command line's `-out`: NCBI's `BLAST failed
/// to write output` and its newline, exit status 6 there (line LIB E1, review N5). A short report,
/// held to the end, passes on both sides
/// (`a_report_that_cannot_be_written_fails_as_the_command_lines_out`).
#[cfg(target_os = "linux")]
#[test]
fn a_long_organism_report_that_cannot_be_written_fails_as_the_command_lines_out() {
    if !Path::new("/dev/full").exists() {
        return;
    }
    let directory = TempPath::new(temp_path("full18"));
    std::fs::create_dir_all(&directory).unwrap();
    let full = directory.join("full");
    std::os::unix::fs::symlink("/dev/full", &full).unwrap();
    let (query, subject) = small_inputs(Program::Blastp);
    let records = std::fs::read_to_string(&query).unwrap();
    let titled = directory.join("titled.faa");
    let title = format!(" {}\n", "abcdefg ".repeat(1200).trim_end());
    std::fs::write(&titled, records.replacen('\n', &title, 1)).unwrap();
    let (query_name, subject_name) = (titled.to_str().unwrap(), subject.to_str().unwrap());
    let cli = cli_output(
        "blastp",
        &[
            "-query",
            query_name,
            "-subject",
            subject_name,
            "-outfmt",
            "18",
            "-out",
            full.to_str().unwrap(),
        ],
    );
    assert_eq!(cli.status.code(), Some(6), "{cli:?}");
    assert!(
        cli.stderr.ends_with(b"BLAST failed to write output\n"),
        "{cli:?}"
    );
    let search = validate(Program::Blastp, &[]).unwrap();
    let query_bytes = std::fs::read(&titled).unwrap();
    let subject_bytes = std::fs::read(&subject).unwrap();
    let (queries, subjects) = read_inputs(&search, &query_bytes, &subject_bytes).unwrap();
    let inputs = Inputs::new(&queries, &subjects).named(query_name, subject_name);
    let mut diagnostics = Vec::new();
    let error = run_to_file(&search, inputs, "18", &full, &mut diagnostics).unwrap_err();
    assert_eq!(
        (error.message(), failure_rule(&cli, &diagnostics, &error)),
        (&b"BLAST failed to write output\n"[..], Some("ncbi")),
        "{error:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/util/line_reader.cpp:100-104
/// A directory named as the query or the subject is read as the command line reads it (line LIB
/// E1, fix 2): it opens and its first read fails, which ends the input, so it holds no record
/// (`read_input_file`: blastp's query of a directory is NCBI's `Query is Empty!`); a directory
/// named `.gz`, `.bz2` or `.zst` is refused as not of that format, as the command line refuses
/// it. On Windows a directory does not open, whatever its name (NCBI's `ifstream` there opens
/// none, and the open comes before the format): it is a file that is not accessible. Every
/// program, both sides, against the command line in the same test.
#[test]
fn a_directory_input_is_read_as_the_command_line_reads_it() {
    let directory = TempPath::new(temp_path("directories"));
    let names = ["records", "records.gz", "records.bz2", "records.zst"];
    for name in names {
        std::fs::create_dir_all(directory.join(name)).unwrap();
    }
    for program in subject_programs() {
        let (query, subject) = small_inputs(program);
        let options = search_options(program, &[]);
        for name in names {
            let named = directory.join(name);
            for (query, subject) in [(&named, &subject), (&query, &named)] {
                let (query_name, subject_name) =
                    (query.to_str().unwrap(), subject.to_str().unwrap());
                let context = format!("{program} -query {query_name} -subject {subject_name}");
                let cli = cli_output(
                    program.name(),
                    &[
                        &options[..],
                        &["-query", query_name, "-subject", subject_name],
                        &["-outfmt", "6"],
                    ]
                    .concat(),
                );
                let (result, report, diagnostics) =
                    search_of_files(program, &options, query, subject, "6");
                let stderr = String::from_utf8_lossy(&cli.stderr);
                match result {
                    Ok(()) => {
                        assert_eq!(cli.status.code(), Some(0), "{context}: {stderr}");
                        assert_eq!(report, cli.stdout, "{context}");
                        assert_eq!(diagnostics, cli.stderr, "{context}");
                    }
                    Err(error) => {
                        assert_ne!(cli.status.code(), Some(0), "{context}: {error:?}");
                        assert!(cli.stdout.is_empty() && report.is_empty(), "{context}");
                        assert!(
                            failure_rule(&cli, &diagnostics, &error).is_some(),
                            "{context}: the command line's {stderr:?}, the library's {:?} and \
                             {error:?}",
                            String::from_utf8_lossy(&diagnostics),
                        );
                        if name != "records" {
                            assert!(matches!(error, Error::Input(_)), "{context}: {error:?}");
                        }
                    }
                }
                if cfg!(windows) {
                    let not_accessible = format!(
                        "Command line argument error: Argument \"{}\". File is not \
                         accessible:  `{}'\n",
                        if query == &named { "query" } else { "subject" },
                        named.display()
                    );
                    assert_eq!(
                        (cli.status.code(), stderr.as_ref()),
                        (Some(1), not_accessible.as_str()),
                        "{context}"
                    );
                } else if program == Program::Blastp && name == "records" && query == &named {
                    assert_eq!(
                        (cli.status.code(), cli.stderr.as_slice()),
                        (Some(0), b"Warning: [blastp] Query is Empty!\n".as_slice()),
                        "{context}"
                    );
                }
            }
        }
    }
}

/// `run_makeblastdb`'s argv that its parser refuses is a tool's error of the parser's kind (line
/// LIB E1, fix 4): the command line's standard error goes to the diagnostics, and the message is
/// that text without its last newlines, also where the caller's diagnostics writer fails.
/// `examples/library_command_line` writes that text once and ends with the error's exit status, as
/// the command line does.
#[test]
fn makeblastdbs_refused_argv_is_a_tools_error() {
    /// A diagnostics writer that takes nothing.
    struct Failing;
    impl std::io::Write for Failing {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(std::io::Error::other("closed"))
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let example = example_binary("library_command_line");
    for words in [
        &["-nosuch"][..],
        &["-dbtype", "foo", "-in", "x"],
        &["-in", "x"],
    ] {
        let mut diagnostics = Vec::new();
        let error = run_makeblastdb(
            words,
            &mut std::io::empty(),
            &mut std::io::sink(),
            &mut diagnostics,
        )
        .unwrap_err();
        let cli = cli_output("makeblastdb", words);
        assert_eq!(cli.status.code(), Some(1), "{words:?}");
        assert_eq!(error.exit_status(), 1, "{words:?}");
        assert!(matches!(error, Error::Argv(_)), "{words:?}: {error:?}");
        assert_eq!(diagnostics, cli.stderr, "{words:?}");
        assert!(cli.stderr.ends_with(b"\n"), "{words:?}");
        assert_eq!(
            error.message(),
            without_last_newlines(&cli.stderr),
            "{words:?}"
        );
        let failing = run_makeblastdb(
            words,
            &mut std::io::empty(),
            &mut std::io::sink(),
            &mut Failing,
        )
        .unwrap_err();
        assert_eq!(failing, error, "{words:?}: a failing writer");
        let library = command(example.to_str().unwrap())
            .arg("makeblastdb")
            .args(words)
            .output()
            .expect("run the example");
        assert_eq!(
            (library.status.code(), library.stdout, library.stderr),
            (Some(1), cli.stdout, cli.stderr),
            "{words:?}: the example"
        );
    }
}

/// A tool's run through the library is no process that SIGPIPE ends (line RG item T8c, reviews
/// N1): a diagnostics writer that returns `BrokenPipe` gives the run's own result, the error that
/// a `Vec` writer gives, where the command line's process with a closed standard error ends with
/// exit status 0 at its first post. makeblastdb's posts (`Posts`) go on past it too: a warning of
/// a sequence leaves the whole database, as with a `Vec` writer.
#[test]
fn a_closed_pipe_at_the_diagnostics_keeps_a_library_runs_result() {
    /// A diagnostics writer whose reader has closed.
    struct Closed;
    impl std::io::Write for Closed {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(std::io::ErrorKind::BrokenPipe.into())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Err(std::io::ErrorKind::BrokenPipe.into())
        }
    }
    type Tool = fn(
        &[&str],
        &mut dyn std::io::Read,
        &mut dyn std::io::Write,
        &mut dyn std::io::Write,
    ) -> Result<(), Error>;
    let absent = temp_path("closed_pipe_absent");
    let missing = absent.join("x");
    let missing = missing.to_str().unwrap();
    let work = TempPath::new(temp_path("closed_pipe_work"));
    std::fs::create_dir_all(work.path()).unwrap();
    let not_fasta = work.join("not_fasta.txt");
    std::fs::write(&not_fasta, "garbage\n").unwrap();
    let not_fasta = not_fasta.to_str().unwrap();
    let db = work.join("db");
    let db = db.to_str().unwrap();
    let runs: [(&str, Tool, Vec<&str>); 11] = [
        ("blastdbcmd", run_blastdbcmd, vec!["-db", missing, "-info"]),
        (
            "dustmasker",
            run_dustmasker,
            vec!["-in", missing, "-infmt", "blastdb"],
        ),
        (
            "segmasker",
            run_segmasker,
            vec!["-in", missing, "-infmt", "blastdb"],
        ),
        (
            "windowmasker",
            run_windowmasker,
            vec!["-ustat", missing, "-in", missing],
        ),
        ("makembindex", run_makembindex, vec!["-input", missing]),
        ("rpsbproc", run_rpsbproc, vec!["-i", missing, "-d", missing]),
        (
            "makeprofiledb",
            run_makeprofiledb,
            vec!["-in", missing, "-out", db],
        ),
        (
            "blastdb_aliastool",
            run_blastdb_aliastool,
            vec![
                "-db", "x", "-dbtype", "prot", "-gilist", missing, "-out", db,
            ],
        ),
        // Its report goes to the output; a report file that cannot be made is an argument error.
        (
            "blastdbcheck",
            run_blastdbcheck,
            vec!["-db", "x", "-logfile", missing],
        ),
        (
            "makeblastdb",
            run_makeblastdb,
            vec!["-in", missing, "-dbtype", "prot", "-out", db],
        ),
        (
            "convert2blastmask",
            run_convert2blastmask,
            vec![
                "-in",
                not_fasta,
                "-masking_algorithm",
                "dust",
                "-masking_options",
                "x",
            ],
        ),
    ];
    for (name, tool, words) in runs {
        let mut diagnostics = Vec::new();
        let open = tool(
            &words,
            &mut std::io::empty(),
            &mut std::io::sink(),
            &mut diagnostics,
        );
        let error = open.expect_err(name);
        assert!(!diagnostics.is_empty(), "{name}");
        let closed = tool(
            &words,
            &mut std::io::empty(),
            &mut std::io::sink(),
            &mut Closed,
        );
        assert_eq!(closed, Err(error), "{name}: a closed pipe");
    }
    let warned = work.join("warned.fa");
    std::fs::write(&warned, ">q1 one\nMK1V2LAAG\n>q2 two\nMKVL\n").unwrap();
    let warned = warned.to_str().unwrap();
    let built = |diagnostics: &mut dyn std::io::Write, name: &str| {
        let out = work.join(name);
        let out = out.to_str().unwrap();
        let words = ["-in", warned, "-dbtype", "prot", "-out", out];
        let result = run_makeblastdb(
            &words,
            &mut std::io::empty(),
            &mut std::io::sink(),
            diagnostics,
        );
        let mut files: Vec<String> = std::fs::read_dir(work.path())
            .unwrap()
            .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
            .filter_map(|file| file.strip_prefix(&format!("{name}.")).map(str::to_owned))
            .collect();
        files.sort();
        (result, files)
    };
    let mut diagnostics = Vec::new();
    let open = built(&mut diagnostics, "open");
    assert!(!diagnostics.is_empty(), "makeblastdb's warning");
    assert_eq!(open.0, Ok(()), "makeblastdb's warning");
    assert!(open.1.iter().any(|file| file == "psq"), "{:?}", open.1);
    assert_eq!(
        built(&mut Closed, "closed"),
        open,
        "makeblastdb's warning: a closed pipe"
    );
}

/// A library tool's version or help that cannot be written on `output` (a writer that fails, one
/// whose reader has closed it) ends the call with the error of a failed write, "BLAST failed to
/// write output" (no `Error::Argv`), as the command line ends with exit status 6 (line RG's
/// RGCUT-1, Owner 2026-12-04 Q-RGCUT=A; Q-RGT-PIPE=A; line RG-T item W2f), where the call
/// returned `Ok(())`. makeblastdb prints its versions itself (`api::tools::makeblastdb_started`).
#[test]
fn a_tools_version_or_help_that_cannot_be_written_is_a_failed_write() {
    /// An output writer whose writes and flushes fail with `kind`.
    struct Failing(std::io::ErrorKind);
    impl std::io::Write for Failing {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(self.0.into())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Err(self.0.into())
        }
    }
    type Tool = fn(
        &[&str],
        &mut dyn std::io::Read,
        &mut dyn std::io::Write,
        &mut dyn std::io::Write,
    ) -> Result<(), Error>;
    let tools: [(&str, Tool); 12] = [
        ("makeblastdb", run_makeblastdb),
        ("blastdbcmd", run_blastdbcmd),
        ("dustmasker", run_dustmasker),
        ("segmasker", run_segmasker),
        ("windowmasker", run_windowmasker),
        ("convert2blastmask", run_convert2blastmask),
        ("makembindex", run_makembindex),
        ("makeprofiledb", run_makeprofiledb),
        ("blastdb_aliastool", run_blastdb_aliastool),
        ("blastdbcheck", run_blastdbcheck),
        ("blast_formatter", losat::api::run_blast_formatter),
        ("rpsbproc", run_rpsbproc),
    ];
    for (name, tool) in tools {
        for word in ["-version", "-version-full", "-help", "-h"] {
            let mut written = Vec::new();
            let ok = tool(
                &[word],
                &mut std::io::empty(),
                &mut written,
                &mut Vec::new(),
            );
            assert_eq!(ok, Ok(()), "{name} {word}: a writable output");
            assert!(!written.is_empty(), "{name} {word}: a writable output");
            for kind in [std::io::ErrorKind::Other, std::io::ErrorKind::BrokenPipe] {
                let case = format!("{name} {word} ({kind:?})");
                let mut diagnostics = Vec::new();
                let error = tool(
                    &[word],
                    &mut std::io::empty(),
                    &mut Failing(kind),
                    &mut diagnostics,
                )
                .expect_err(&case);
                assert!(!matches!(error, Error::Argv(_)), "{case}: {error:?}");
                assert_eq!(
                    error.message(),
                    b"BLAST failed to write output".as_slice(),
                    "{case}"
                );
                assert_eq!(
                    String::from_utf8_lossy(&diagnostics),
                    "BLAST failed to write output\n",
                    "{case}"
                );
            }
        }
    }
}

/// A message of NCBI's is its bytes with its newline (`Error`'s first rule): the engine's error
/// of a `-query_loc` that ends before it starts (exit status 3), and the formatter's of an
/// `-outfmt` out of range (an `Error::Argv`, exit status 255).
#[test]
fn an_ncbi_message_keeps_its_newline() {
    let (query, subject) = small_inputs(Program::Blastp);
    let (query_name, subject_name) = (query.to_str().unwrap(), subject.to_str().unwrap());
    for (options, outfmt, status) in [(&["-query_loc", "5-3"][..], "6", 3), (&[], "99", 255)] {
        let context = format!("{options:?} -outfmt {outfmt}");
        let mut words = vec![
            "-query",
            query_name,
            "-subject",
            subject_name,
            "-outfmt",
            outfmt,
        ];
        words.extend_from_slice(options);
        let cli = cli_output("blastp", &words);
        let (result, _, diagnostics) =
            search_of_files(Program::Blastp, options, &query, &subject, outfmt);
        let error = result.unwrap_err();
        assert_eq!(cli.status.code(), Some(status), "{context}");
        assert_eq!(error.exit_status(), status, "{context}: {error:?}");
        assert!(error.message().ends_with(b"\n"), "{context}: {error:?}");
        assert_eq!(
            [diagnostics.as_slice(), error.message()].concat(),
            cli.stderr,
            "{context}"
        );
        let kind_is_argv = matches!(error, Error::Argv(_));
        assert_eq!(kind_is_argv, outfmt == "99", "{context}: {error:?}");
    }
}

/// LOSAT's own refusal is its text without the `Error: ` and the newline that the command line
/// writes around it (`Error`'s second rule): two query records with one name, with and without an
/// accession, under `-parse_deflines` (a repeat of one Seq-id is searched as NCBI searches it,
/// line RG-KB item 7d).
#[test]
fn a_losat_refusal_is_its_text_without_error_and_the_newline() {
    let records = TempPath::new(temp_path("same_ids.faa"));
    std::fs::write(
        &records,
        ">gb|AAA00007.1|NAMEA a\nMKVLAAGIVG\n>gb||NAMEA b\nMKVLAAGIVG\n",
    )
    .unwrap();
    let (_, subject) = small_inputs(Program::Blastp);
    let words = [
        "-query",
        records.to_str().unwrap(),
        "-subject",
        subject.to_str().unwrap(),
        "-parse_deflines",
        "-outfmt",
        "6",
    ];
    let cli = cli_output("blastp", &words);
    let (result, _, diagnostics) = search_of_files(
        Program::Blastp,
        &["-parse_deflines"],
        &records,
        &subject,
        "6",
    );
    let error = result.unwrap_err();
    assert_eq!((cli.status.code(), error.exit_status()), (Some(1), 1));
    assert!(matches!(error, Error::Search(_)), "{error:?}");
    assert!(diagnostics.is_empty());
    assert_eq!(
        cli.stderr,
        [b"Error: ".as_slice(), error.message(), b"\n"].concat(),
        "{error:?}"
    );
}

/// NCBI's reader's report is the command line's standard error without its last newline
/// (`Error`'s third rule; line RG item K4i-2b): a value that the option does not convert and an
/// option that the program does not have, both NCBI's usage and posts with status 1.
#[test]
fn the_readers_report_is_the_command_lines_text() {
    for words in [&["-evalue", "abc"][..], &["-nosuch"]] {
        let error = validate(Program::Blastp, words).unwrap_err();
        let cli = cli_output("blastp", words);
        assert_eq!(cli.status.code(), Some(1), "{words:?}");
        assert_eq!(error.exit_status(), 1, "{words:?}");
        assert!(matches!(error, Error::Argv(_)), "{words:?}: {error:?}");
        assert_eq!(cli.stderr, [error.message(), b"\n"].concat(), "{words:?}");
        assert!(
            cli.stderr
                .ends_with(b"\nError:  Unknown argument: \"nosuch\"\n")
                || cli
                    .stderr
                    .ends_with(b"Argument cannot be converted:  `abc'\n"),
            "{words:?}: {}",
            String::from_utf8_lossy(&cli.stderr)
        );
    }
}

/// A reader's error is the command line's text without its last newline (`Error`'s fourth rule):
/// a NUL in a query record; and LOSAT's refusal of a file named `.gz` that is not gzip data is
/// also without the command line's `Error: `.
#[test]
fn an_input_error_is_the_command_lines_text_without_its_last_newline() {
    let (_, subject) = small_inputs(Program::Blastp);
    let nul = TempPath::new(temp_path("nul.faa"));
    std::fs::write(&nul, b">q\nMK\0V\n").unwrap();
    let junk = TempPath::new(temp_path("junk.faa.gz"));
    std::fs::write(
        &junk,
        b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03garbagegarbagegarbage",
    )
    .unwrap();
    for (query, prefix) in [(&nul, ""), (&junk, "Error: ")] {
        let words = [
            "-query",
            query.to_str().unwrap(),
            "-subject",
            subject.to_str().unwrap(),
            "-outfmt",
            "6",
        ];
        let cli = cli_output("blastp", &words);
        let (result, _, diagnostics) = search_of_files(Program::Blastp, &[], query, &subject, "6");
        let error = result.unwrap_err();
        assert_eq!(cli.status.code(), Some(1), "{query:?}");
        assert_eq!(error.exit_status(), 1, "{query:?}");
        assert!(matches!(error, Error::Input(_)), "{query:?}: {error:?}");
        assert!(diagnostics.is_empty(), "{query:?}");
        assert_eq!(
            cli.stderr,
            [prefix.as_bytes(), error.message(), b"\n"].concat(),
            "{query:?}: {error:?}"
        );
    }
}

/// NCBI's application start that ends the program (a `-conffile` that does not exist: exit status
/// 255) is the start's text without its last newline.
#[test]
fn a_start_that_ends_the_program_is_its_text_without_the_last_newline() {
    let (query, subject) = small_inputs(Program::Blastp);
    let missing = temp_path("missing.ini");
    let options = ["-conffile", missing.to_str().unwrap()];
    let mut words = vec![
        "-query",
        query.to_str().unwrap(),
        "-subject",
        subject.to_str().unwrap(),
        "-outfmt",
        "6",
    ];
    words.extend(options);
    let cli = cli_output("blastp", &words);
    let (result, _, diagnostics) =
        search_of_files(Program::Blastp, &options, &query, &subject, "6");
    let error = result.unwrap_err();
    assert_eq!((cli.status.code(), error.exit_status()), (Some(255), 255));
    assert!(matches!(error, Error::Search(_)), "{error:?}");
    assert!(diagnostics.is_empty());
    assert_eq!(cli.stderr, [error.message(), b"\n"].concat(), "{error:?}");
}

/// `Error::exit_status` is the command line's exit status where the kind and the message alone do
/// not tell it: a start that a malformed `-conffile` ends (2), a database that is not there (2), and
/// `-max_target_seqs 0`'s range (1), of a whole call and of the iterator of the batches; the help
/// that `validate` gives as an error (0, a run that does not fail); a refusal that only the library
/// makes (1).
#[test]
fn the_exit_status_of_an_error_is_the_command_lines() {
    let (query, subject) = small_inputs(Program::Blastp);
    let (query_name, subject_name) = (query.to_str().unwrap(), subject.to_str().unwrap());
    let malformed = TempPath::new(temp_path("malformed.ini"));
    std::fs::write(&malformed, "[x\n").unwrap();
    let missing = temp_path("no_such_db");
    let records = |path: &Path, role| {
        let bytes = std::fs::read(path).unwrap();
        losat::api::read_fasta(Program::Blastp, role, &bytes).unwrap()
    };
    let (queries, subjects) = (
        records(&query, losat::api::Role::Query),
        records(&subject, losat::api::Role::Subject),
    );
    let of_subjects = Inputs::new(&queries, &subjects);
    let of_database = Inputs::database(&queries, missing.to_str().unwrap());
    let subject_words = ["-subject", subject_name];
    let database_words = ["-db", missing.to_str().unwrap()];
    for (side, inputs, options, status) in [
        (
            subject_words,
            of_subjects,
            &["-conffile", malformed.to_str().unwrap()][..],
            2,
        ),
        (database_words, of_database, &[], 2),
        (subject_words, of_subjects, &["-max_target_seqs", "0"], 1),
    ] {
        let mut words = vec!["-query", query_name, "-outfmt", "6"];
        words.extend(side);
        words.extend(options);
        let cli = cli_output("blastp", &words);
        assert_eq!(cli.status.code(), Some(status), "{words:?}: {cli:?}");
        // The parser refuses the last one's value, which the others' calls meet later.
        let errors = match validate(Program::Blastp, options) {
            Err(error) => vec![error],
            Ok(search) => vec![
                losat::api::run_collect(&search, inputs, &["6"]).unwrap_err(),
                match losat::api::run_batches(&search, inputs) {
                    Err(error) => error,
                    Ok(mut batches) => batches.next().unwrap().unwrap_err(),
                },
            ],
        };
        for error in errors {
            assert_eq!(error.exit_status(), status, "{words:?}: {error:?}");
        }
    }
    let help = validate(Program::Blastp, &["-h"]).unwrap_err();
    assert_eq!(help.exit_status(), 0);
    assert_eq!(cli_output("blastp", &["-h"]).status.code(), Some(0));
    let refused = validate(Program::Blastp, &["-outfmt", "6"]).unwrap_err();
    assert_eq!(refused.exit_status(), 1);
}

/// A tool's error has the tool's exit status: `blastdbcmd` of a database that is not there (2) and
/// of an id that the database does not hold (1).
#[test]
fn the_exit_status_of_a_tools_error_is_the_command_lines() {
    let db = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/prot_v5");
    let missing = temp_path("no_such_db");
    for (db, status) in [(&missing, 2), (&db, 1)] {
        let words = ["-db", db.to_str().unwrap(), "-entry", "no_such_id"];
        let error = run_blastdbcmd(
            &words,
            &mut std::io::empty(),
            &mut std::io::sink(),
            &mut std::io::sink(),
        )
        .unwrap_err();
        let cli = cli_output("blastdbcmd", &words);
        assert_eq!(cli.status.code(), Some(status), "{words:?}: {cli:?}");
        assert_eq!(error.exit_status(), status, "{words:?}: {error:?}");
    }
}

/// A tool of the library (`losat::api::run_<tool>`).
type ToolCall = fn(
    &[&str],
    &mut dyn std::io::Read,
    &mut dyn std::io::Write,
    &mut dyn std::io::Write,
) -> Result<(), Error>;

// One rule for a help word in the library's tools (line RG item K4i-2b round 2, R-M1): each writes
// the help that the command line prints to its output and returns `Ok`, as the command line exits
// with status 0, makeblastdb included (it returned the help as `Error::Argv` before NCBI's reader
// read its arguments). A search has no output for it: `validate` gives the help as `Error::Argv`.
#[test]
fn a_help_word_is_the_tools_output_and_the_searchs_error() {
    let tools: [(&str, ToolCall); 11] = [
        ("makeblastdb", run_makeblastdb),
        ("blastdbcmd", run_blastdbcmd),
        ("dustmasker", run_dustmasker),
        ("segmasker", run_segmasker),
        ("windowmasker", run_windowmasker),
        ("convert2blastmask", run_convert2blastmask),
        ("makembindex", run_makembindex),
        ("makeprofiledb", run_makeprofiledb),
        ("blastdb_aliastool", run_blastdb_aliastool),
        ("blastdbcheck", run_blastdbcheck),
        ("rpsbproc", run_rpsbproc),
    ];
    for (name, tool) in tools {
        for word in ["-h", "-help"] {
            let cli = command(env!("CARGO_BIN_EXE_losat"))
                .args([name, word])
                .stdin(std::process::Stdio::null())
                .output()
                .unwrap();
            assert_eq!(cli.status.code(), Some(0), "{name} {word}");
            assert!(!cli.stdout.is_empty(), "{name} {word}");
            let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
            tool(
                &[word],
                &mut std::io::empty(),
                &mut output,
                &mut diagnostics,
            )
            .unwrap();
            assert_eq!(
                (output, diagnostics),
                (cli.stdout, cli.stderr),
                "{name} {word}"
            );
        }
    }
    for word in ["-h", "-help"] {
        let cli = command(env!("CARGO_BIN_EXE_losat"))
            .args(["blastp", word])
            .stdin(std::process::Stdio::null())
            .output()
            .unwrap();
        assert_eq!(cli.status.code(), Some(0), "blastp {word}");
        match validate(Program::Blastp, &[word]) {
            Err(Error::Argv(help)) => assert_eq!(help[..], cli.stdout, "blastp {word}"),
            other => panic!("blastp {word}: {other:?}"),
        }
    }
}

// A post of the configuration load (NCBI's warning on a malformed `-conffile`) that the file of
// `-logfile` does not take: a help or a dry run after it ends as a failed write, on the command
// line and in the library, a tool of `ncbi_app` and makeblastdb alike (line RG's RGCUT-1, Owner
// 2026-12-04 Q-RGCUT=A: a failed run never ends well).
#[cfg(target_os = "linux")]
#[test]
fn a_run_after_a_post_that_the_logfile_does_not_take_is_a_failed_write() {
    let malformed =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/rpsbproc/conf/bom2.ini");
    let start = ["-conffile", malformed.to_str().unwrap(), "-logfile"];
    let runs: [(&str, ToolCall, &[&str]); 4] = [
        ("dustmasker", run_dustmasker, &["-help"]),
        ("dustmasker", run_dustmasker, &["-dryrun"]),
        ("makeblastdb", run_makeblastdb, &["-help"]),
        (
            "makeblastdb",
            run_makeblastdb,
            &["-dryrun", "-in", "x.fa", "-dbtype", "nucl"],
        ),
    ];
    let failure = "BLAST failed to write output";
    for (name, tool, words) in runs {
        for (log, status) in [("/dev/null", 0), ("/dev/full", 6)] {
            let case = format!("{name} {words:?} -logfile {log}");
            let words = [words, &start, &[log]].concat();
            let cli = cli_output(name, &words);
            assert_eq!(cli.status.code(), Some(status), "{case}");
            let text = match status {
                0 => String::new(),
                _ => format!("{failure}\n"),
            };
            assert_eq!(String::from_utf8_lossy(&cli.stderr), text, "{case}");
            let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
            let result = tool(&words, &mut std::io::empty(), &mut output, &mut diagnostics);
            let expected = match status {
                0 => Ok(()),
                _ => Err(Error::Search(failure.into())),
            };
            assert_eq!(result, expected, "{case}");
            assert_eq!((output, diagnostics), (cli.stdout, cli.stderr), "{case}");
        }
    }
}

/// The files of `dir` by name, the build's date in them replaced
/// (`makeprofiledb_fixtures::masked`).
fn profile_database_files(dir: &Path) -> Vec<(String, Vec<u8>)> {
    let mut files: Vec<(String, Vec<u8>)> = std::fs::read_dir(dir)
        .unwrap()
        .map(|entry| {
            let entry = entry.unwrap();
            let name = entry.file_name().into_string().unwrap();
            let bytes = std::fs::read(entry.path()).unwrap();
            let bytes = crate::makeprofiledb_fixtures::masked(&name, &bytes).unwrap_or(bytes);
            (name, bytes)
        })
        .collect();
    files.sort();
    files
}

/// Writes the list of the profiles `c1.smp`, `c2.smp` and `c3.smp` of the makeprofiledb fixtures
/// into the folder `dir`, by their full paths; the list's path.
fn profile_list(dir: &Path) -> String {
    let profiles = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/makeprofiledb/in");
    let list: String = ["c1.smp", "c2.smp", "c3.smp"]
        .iter()
        .map(|name| format!("{}\n", profiles.join(name).display()))
        .collect();
    let path = dir.join("profiles.lst");
    std::fs::write(&path, list).unwrap();
    path.into_os_string().into_string().unwrap()
}

/// Two calls of `run_makeprofiledb` at the same time, one of each kind of database, both named
/// `db` in a folder of their own: each writes the command line's files and texts.
#[test]
fn makeprofiledb_runs_twice_at_the_same_time() {
    let work = TempPath::new(temp_path("profiles_at_once"));
    std::fs::create_dir_all(work.path()).unwrap();
    let list = profile_list(work.path());
    let words = |kind: &str, dir: &Path| -> Vec<String> {
        std::fs::create_dir_all(dir).unwrap();
        let out = dir.join("db").into_os_string().into_string().unwrap();
        ["-dbtype", kind, "-in", &list, "-title", "t", "-out", &out]
            .map(str::to_owned)
            .to_vec()
    };
    let kinds = ["rps", "delta"];
    let expected = kinds.map(|kind| {
        let dir = work.join(format!("cli_{kind}"));
        let cli = command(env!("CARGO_BIN_EXE_losat"))
            .arg("makeprofiledb")
            .args(words(kind, &dir))
            .stdin(std::process::Stdio::null())
            .output()
            .unwrap();
        assert_eq!(cli.status.code(), Some(0), "{kind}: {cli:?}");
        let files = profile_database_files(&dir);
        assert!(files.len() > 5, "{kind}: {}", files.len());
        (cli.stdout, cli.stderr, files)
    });
    for round in 0..5 {
        let start = std::sync::Barrier::new(kinds.len());
        std::thread::scope(|scope| {
            for (kind, expected) in kinds.iter().zip(&expected) {
                let dir = work.join(format!("library_{kind}_{round}"));
                let words = words(kind, &dir);
                let start = &start;
                scope.spawn(move || {
                    let words: Vec<&str> = words.iter().map(String::as_str).collect();
                    let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
                    start.wait();
                    run_makeprofiledb(&words, &mut std::io::empty(), &mut output, &mut diagnostics)
                        .unwrap();
                    assert!(
                        (output, diagnostics, profile_database_files(&dir)) == *expected,
                        "{kind}, round {round}: not the command line's files and texts"
                    );
                });
            }
        });
    }
}

/// An output that fails, or whose pipe is closed, in a call of the database tools: the call
/// returns the error of a failed write and ends no process, and the next call of the same words
/// gives what the call before it gave (nothing of the failed call is left). In a child process
/// (`FAILED_OUTPUT_CHILD`): no database passes blastdbcheck where no taxonomy database is found.
#[test]
fn a_database_tools_failed_output_is_an_error_of_that_call_alone() {
    let taxonomy =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blastdbcheck/files/tax/good");
    run_in_child(
        "a_database_tools_failed_output_child",
        &[
            ("BLASTDB", taxonomy.to_str().unwrap()),
            (FAILED_OUTPUT_CHILD, "1"),
        ],
    );
}

/// Marks the child process of the test above.
const FAILED_OUTPUT_CHILD: &str = "LOSAT_TEST_FAILED_OUTPUT_CHILD";

/// The run of the test above in its child process; without [`FAILED_OUTPUT_CHILD`] it does
/// nothing.
#[test]
fn a_database_tools_failed_output_child() {
    if std::env::var_os(FAILED_OUTPUT_CHILD).is_none() {
        return;
    }
    struct Failing(std::io::ErrorKind);
    impl std::io::Write for Failing {
        fn write(&mut self, _: &[u8]) -> std::io::Result<usize> {
            Err(self.0.into())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Err(self.0.into())
        }
    }
    let work = TempPath::new(temp_path("failed_output"));
    std::fs::create_dir_all(work.path()).unwrap();
    let list = profile_list(work.path());
    let folder = work.join("profiles");
    std::fs::create_dir_all(&folder).unwrap();
    let out = folder.join("db");
    let inputs = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blastdb_aliastool/in");
    let (ids, proteins) = (inputs.join("ids.bsl"), inputs.join("p4"));
    let runs: [(&str, ToolCall, Vec<&str>); 3] = [
        (
            // Over a database of the name: "Deleted existing BLAST database ...".
            "makeprofiledb",
            run_makeprofiledb,
            vec!["-in", &list, "-out", out.to_str().unwrap()],
        ),
        (
            "blastdb_aliastool",
            run_blastdb_aliastool,
            vec!["-seqid_file_info", ids.to_str().unwrap()],
        ),
        (
            "blastdbcheck",
            run_blastdbcheck,
            vec!["-db", proteins.to_str().unwrap(), "-full"],
        ),
    ];
    for (name, tool, words) in runs {
        let run = || {
            let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
            let result = tool(&words, &mut std::io::empty(), &mut output, &mut diagnostics);
            assert_eq!(result, Ok(()), "{name}");
            (output, diagnostics, profile_database_files(&folder))
        };
        if name == "makeprofiledb" {
            run();
        }
        let before = run();
        assert!(!before.0.is_empty(), "{name}: no output to fail");
        for kind in [std::io::ErrorKind::Other, std::io::ErrorKind::BrokenPipe] {
            let mut diagnostics = Vec::new();
            let error = tool(
                &words,
                &mut std::io::empty(),
                &mut Failing(kind),
                &mut diagnostics,
            )
            .expect_err(name);
            assert_eq!(
                error.to_string(),
                "BLAST failed to write output",
                "{name} ({kind:?})"
            );
            assert_eq!(
                String::from_utf8_lossy(&diagnostics),
                "BLAST failed to write output\n",
                "{name} ({kind:?})"
            );
            let after = run();
            assert!(
                (&after.1, &after.2) == (&before.1, &before.2),
                "{name}: the diagnostics and files of the call after {kind:?}"
            );
            // makeprofiledb stops at the closed pipe with the old database deleted, as the
            // command line does, so the call after it finds none to delete.
            let output = if name == "makeprofiledb" {
                run().0
            } else {
                after.0
            };
            assert!(output == before.0, "{name}: the output after {kind:?}");
        }
    }
}

/// A Smith-Waterman alignment of `-use_sw_tback` whose query row starts with 95 gaps (f101, 190
/// letters of nest from its 96th, against nest; line RG item X4b-gap): the records' length, gap
/// openings and gaps are the table's, which count only the columns in the query row's range
/// (190, 0, 0), for `-subject` (BLASTX and TBLASTN map the HSP, BLASTP keeps its end gaps) and
/// for `-db` (where every HSP keeps them), each report the command line's.
#[test]
fn a_query_row_that_starts_with_gaps_counts_as_the_table() {
    let options: &[&str] = &["-use_sw_tback"];
    let check = |context: &str, outcome: &Outcome, cli: Vec<u8>| {
        let table = &outcome.reports[0].bytes;
        assert!(*table == cli, "{context}: the report");
        let rows = rows(table);
        assert_eq!(rows.len(), outcome.hsps.len(), "{context}");
        for (hsp, row) in outcome.hsps.iter().zip(rows) {
            check_columns(context, hsp, &table[row]);
        }
        assert!(
            outcome
                .hsps
                .iter()
                .any(|hsp| (hsp.length, hsp.gap_open, hsp.gaps) == (190, 0, 0)),
            "{context}: the alignment of f101"
        );
    };
    for (program, query, subject) in [
        (Program::Blastp, "swgap/f101.faa", "rps/nest.faa"),
        (Program::Blastx, "swgap/f101.fna", "rps/nest.faa"),
        (Program::Tblastn, "swgap/f101.faa", "rps/nest_p.fna"),
    ] {
        let case = Case {
            program,
            query,
            subject,
            options,
            formats: &[COLUMNS],
        };
        let context = format!("{program} -subject");
        let (query, subject) = (fixture(query), fixture(subject));
        let outcome = api(&case, &query, &subject, &[]);
        check(&context, &outcome, cli(&case, &query, &subject, COLUMNS).0);
    }
    for (program, query, db) in [
        (
            Program::Blastp,
            "fasta/swgap/f101.faa",
            "db_search/swgap/nestaa",
        ),
        (
            Program::Blastx,
            "fasta/swgap/f101.fna",
            "db_search/swgap/nestaa",
        ),
        (
            Program::Tblastn,
            "fasta/swgap/f101.faa",
            "db_search/swgap/nestp",
        ),
    ] {
        let case = DatabaseCase {
            program,
            query,
            db,
            options,
        };
        let context = format!("{program} -db");
        let (_, records, search) = case.read();
        let (db, query_name) = (engine_tests(db), engine_tests(query));
        let inputs = Inputs::database(&records, &db).named(&query_name, "ignored");
        let outcome = run_collect(&search, inputs, &[COLUMNS]).unwrap();
        check(&context, &outcome, case.cli(COLUMNS));
    }
}

/// Line RG-XT item X7-6, fix round F2 of #1991 (review R-c2, F2): the queries and the subjects of
/// two `read_inputs` calls, one of each, carry no mark of a find (neither reading had records of
/// the other role), and their search is refused where the subjects find a query as a record with
/// other contents, in the words of `read_inputs`' refusal of one reading of both (before: the
/// reports showed the subject's own record where NCBI shows the query), where the search meets
/// the query (`Error::Search`, line RG-XT item lib-refusal-order-fmt). Subjects of another
/// reading that find no query, and a query of a subject's defline and letters (one record with
/// it, as in one reading), are the command line's reports. BLASTN, BLASTP, BLASTX and TBLASTX refuse
/// no such query: `two_readings_are_as_one_where_hits_are_their_own_records`.
#[test]
fn records_of_two_readings_are_refused_where_the_subjects_find_a_query() {
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/x76")
            .join(name)
    };
    let options: &'static [&'static str] = &["-evalue", "1e-10", "-parse_deflines"];
    let (program, query) = (Program::Psiblast, "qpp_own_lcl_2.faa");
    let (id, formats) = ("lcl|kco1", ["6", "0"]);
    let case = Case {
        program,
        query: "",
        subject: "",
        options,
        formats: &[],
    };
    let (query_path, subject_path) = (fixture(query), fixture("kcp.fa"));
    let (query_bytes, subject_bytes) = (
        std::fs::read(&query_path).unwrap(),
        std::fs::read(&subject_path).unwrap(),
    );
    let search = validate(program, options).unwrap();
    let names = (query_path.to_str().unwrap(), subject_path.to_str().unwrap());
    let refused = read_inputs(&search, &query_bytes, &subject_bytes).unwrap_err();
    let (queries, _) = read_inputs(&search, &query_bytes, b"").unwrap();
    let (_, subjects) = read_inputs(&search, b"", &subject_bytes).unwrap();
    let two = Inputs::new(&queries, &subjects).named(names.0, names.1);
    let error = match run_collect(&search, two, &formats) {
        Ok(outcome) => panic!(
            "{program}: no refusal of {id}; the reports:\n{}",
            String::from_utf8_lossy(&outcome.reports[0].bytes)
        ),
        Err(error) => error,
    };
    assert!(matches!(error, Error::Search(_)), "{program}: {error}");
    assert_eq!(error.to_string(), refused.to_string(), "{program}");
    let words = format!("a query and a subject record have the Seq-id {id} under");
    assert!(error.to_string().contains(&words), "{program}: {error}");
    assert_eq!(batches_error(&search, two), Some(error), "{program}");
    // Subjects of another reading with other ids: the command line's reports.
    let records: Vec<String> = std::str::from_utf8(&subject_bytes)
        .unwrap()
        .split('>')
        .skip(1)
        .map(|record| format!(">{record}"))
        .collect();
    let holds_id = |record: &String| record.lines().next().unwrap().contains(&id[4..]);
    let others: String = records
        .iter()
        .filter(|record| !holds_id(record))
        .cloned()
        .collect();
    let others_path = temp_path("x76_two_others.fa");
    std::fs::write(&others_path, &others).unwrap();
    let (_, other_subjects) = read_inputs(&search, b"", others.as_bytes()).unwrap();
    let distinct =
        Inputs::new(&queries, &other_subjects).named(names.0, others_path.to_str().unwrap());
    let outcome = run_collect(&search, distinct, &["6"])
        .unwrap_or_else(|error| panic!("{program} others: {error}"));
    let (bytes, _) = cli(&case, &query_path, &others_path, "6");
    assert!(
        outcome.reports[0].bytes == bytes,
        "{program} others\n--- api\n{}\n--- cli\n{}",
        String::from_utf8_lossy(&outcome.reports[0].bytes),
        String::from_utf8_lossy(&bytes)
    );
    assert!(!outcome.hsps.is_empty(), "{program} others");
    let _ = std::fs::remove_file(&others_path);
    // A query of the subject's own defline and letters: one record with it, the command line's
    // reports.
    let same: String = records
        .iter()
        .filter(|record| holds_id(record))
        .cloned()
        .collect();
    let same_path = temp_path("x76_two_same.faa");
    std::fs::write(&same_path, &same).unwrap();
    let (same_queries, _) = read_inputs(&search, same.as_bytes(), b"").unwrap();
    let one = Inputs::new(&same_queries, &subjects).named(same_path.to_str().unwrap(), names.1);
    for outfmt in formats {
        let outcome = run_collect(&search, one, &[outfmt])
            .unwrap_or_else(|error| panic!("{program} same -outfmt {outfmt}: {error}"));
        let (bytes, _) = cli(&case, &same_path, &subject_path, outfmt);
        assert!(
            outcome.reports[0].bytes == bytes,
            "{program} same -outfmt {outfmt}\n--- api\n{}\n--- cli\n{}",
            String::from_utf8_lossy(&outcome.reports[0].bytes),
            String::from_utf8_lossy(&bytes)
        );
        assert!(!outcome.hsps.is_empty(), "{program} same -outfmt {outfmt}");
    }
    let _ = std::fs::remove_file(&same_path);
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
/// BLASTN, BLASTP, BLASTX and TBLASTX show each hit as the record that it is aligned to (line RG-ID),
/// so a query whose Seq-id a subject record has with other contents (`lcl|kcd8`, `lcl|kco1`) is searched
/// whatever reading gave the records: one `read_inputs` call, two of them (the queries, the
/// subjects) or the fields of `read_input_records` give the command line's report in every format,
/// with the subject's own title where a format has it, and its hits in `run_batches`.
#[test]
fn two_readings_are_as_one_where_hits_are_their_own_records() {
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/x76")
            .join(name)
    };
    let options: &'static [&'static str] = &["-evalue", "1e-10", "-parse_deflines"];
    for (program, query, subject, title) in [
        (
            Program::Blastp,
            "qpp_own_lcl_2.faa",
            "kcp.fa",
            "kc12c own_lcl subject",
        ),
        (
            Program::Blastn,
            "qnn_own_lcl_2.fna",
            "kcn.fa",
            "kc12c own_lcl subject",
        ),
        (
            Program::Blastx,
            "qpn_disp_1.fna",
            "kcp.fa",
            "kc12c disp subject",
        ),
        (
            Program::Tblastx,
            "qnn_own_lcl_2.fna",
            "kcn.fa",
            "kc12c own_lcl subject",
        ),
    ] {
        let case = Case {
            program,
            query: "",
            subject: "",
            options,
            formats: &[],
        };
        let (query_path, subject_path) = (fixture(query), fixture(subject));
        let (query_bytes, subject_bytes) = (
            std::fs::read(&query_path).unwrap(),
            std::fs::read(&subject_path).unwrap(),
        );
        let search = validate(program, options).unwrap();
        let names = (query_path.to_str().unwrap(), subject_path.to_str().unwrap());
        let one = read_inputs(&search, &query_bytes, &subject_bytes)
            .unwrap_or_else(|error| panic!("{program}: {error}"));
        let (queries, _) = read_inputs(&search, &query_bytes, b"").unwrap();
        let (_, subjects) = read_inputs(&search, b"", &subject_bytes).unwrap();
        let fields = read_input_records(&search, &query_bytes, &subject_bytes).unwrap();
        for outfmt in ["0", "1", "5", "6", "11", "15"] {
            let (bytes, _) = cli(&case, &query_path, &subject_path, outfmt);
            if outfmt != "6" {
                let report = String::from_utf8_lossy(&bytes);
                assert!(
                    report.contains(title),
                    "{program} -outfmt {outfmt}\n{report}"
                );
            }
            for (reading, inputs) in [
                ("one reading", Inputs::new(&one.0, &one.1)),
                ("two readings", Inputs::new(&queries, &subjects)),
                ("the fields", Inputs::new(&fields.query, &fields.subject)),
            ] {
                let context = format!("{program}, {reading}, -outfmt {outfmt}");
                let inputs = inputs.named(names.0, names.1);
                let outcome = run_collect(&search, inputs, &[outfmt])
                    .unwrap_or_else(|error| panic!("{context}: {error}"));
                assert!(
                    outcome.reports[0].bytes == bytes,
                    "{context}\n--- api\n{}\n--- cli\n{}",
                    String::from_utf8_lossy(&outcome.reports[0].bytes),
                    String::from_utf8_lossy(&bytes)
                );
                assert!(!outcome.hsps.is_empty(), "{context}");
                if outfmt == "6" {
                    assert_eq!(batches_error(&search, inputs), None, "{context}");
                }
            }
        }
    }
}

/// The error that ends the batches of `run_batches` of `inputs`: the call's, or that of the batch
/// that fails; none where every batch is searched.
fn batches_error(search: &losat::api::Search, inputs: Inputs<'_>) -> Option<Error> {
    match run_batches(search, inputs) {
        Err(error) => Some(error),
        Ok(mut batches) => batches.find_map(Result::err),
    }
}

/// Line RG-XT item lib-refusal-order-fmt: the refusal of a query of records of two readings (one
/// `read_inputs` of the queries, one of the subjects) that a subject record finds as a record with
/// other contents (`records_of_two_readings_are_refused_where_the_subjects_find_a_query`) comes
/// where the search meets a reader's error on that query, after the checks of the options and of
/// the formats, which NCBI's application makes before it reads the first query (`SetOptions`,
/// blastx_app.cpp:134, before the first query batch): a format or an option value that the command
/// line refuses is the call's error, as in a call of one reading of the records
/// (`read_input_records`) and on LOSAT's command line (before: the refusal of the query; dev
/// d3f21b4132 and NCBI BLAST+ 2.17.0 probed 2026-12-23 by line RG-XT: NCBI refuses `blastx
/// -outfmt 17` of such records with SAM's error, LOSAT's command line too). BLASTN, BLASTP, BLASTX
/// and TBLASTX, which refuse no such query, give the same errors.
#[test]
fn a_query_that_two_readings_refuse_comes_after_the_formats_and_the_options() {
    let fixture = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/x76")
            .join(name)
    };
    let found = "a query and a subject record have the Seq-id";
    let refused_formats = ["17", "19", "21", "6 delim=; qseqid sallseqid"];
    for (program, query, subject) in [
        (Program::Blastx, "qpn_disp_1.fna", "kcp.fa"),
        (Program::Tblastn, "qnp_disp_1.faa", "kcn.fa"),
        (Program::Blastp, "qpp_own_lcl_2.faa", "kcp.fa"),
        (Program::Psiblast, "qpp_own_lcl_2.faa", "kcp.fa"),
        (Program::Tblastx, "qnn_own_lcl_2.fna", "kcn.fa"),
        (Program::Blastn, "qnn_own_lcl_2.fna", "kcn.fa"),
    ] {
        let (query_path, subject_path) = (fixture(query), fixture(subject));
        let (query_bytes, subject_bytes) = (
            std::fs::read(&query_path).unwrap(),
            std::fs::read(&subject_path).unwrap(),
        );
        let names = (query_path.to_str().unwrap(), subject_path.to_str().unwrap());
        let plain = ["-evalue", "1e-10", "-parse_deflines"];
        // BLASTN writes SAM, and its filtering option is `-dust`, which the argv's reader reads.
        let mut calls: Vec<(Vec<&str>, &str)> = refused_formats
            .iter()
            .filter(|&&outfmt| !(program == Program::Blastn && outfmt == "17"))
            .map(|&outfmt| (plain.to_vec(), outfmt))
            .collect();
        if program != Program::Blastn {
            calls.push(([&plain[..], &["-seg", "1x"]].concat(), "6"));
        }
        for (options, outfmt) in calls {
            let context = format!("{program} {options:?} -outfmt {outfmt}");
            let search =
                validate(program, &options).unwrap_or_else(|error| panic!("{context}: {error}"));
            // One reading of the records, which resolves the find: the refusal of the format or of
            // the option.
            let records = read_input_records(&search, &query_bytes, &subject_bytes).unwrap();
            let one =
                match run_collect(&search, records.inputs().named(names.0, names.1), &[outfmt]) {
                    Ok(_) => panic!("{context}: one reading searched"),
                    Err(error) => error,
                };
            assert!(!one.to_string().contains(found), "{context}: {one}");
            // Two readings: the same error, not the refusal of the query.
            let (queries, _) = read_inputs(&search, &query_bytes, b"").unwrap();
            let (_, subjects) = read_inputs(&search, b"", &subject_bytes).unwrap();
            let two = Inputs::new(&queries, &subjects).named(names.0, names.1);
            let error = match run_collect(&search, two, &[outfmt]) {
                Ok(_) => panic!("{context}: two readings searched"),
                Err(error) => error,
            };
            assert_eq!(error, one, "{context}");
            // `run_batches`, whose batches write the tabular format: the option's error.
            if outfmt == "6" {
                assert_eq!(batches_error(&search, two), Some(one.clone()), "{context}");
            }
            // LOSAT's command line refuses the format or the option alike.
            let output = command(env!("CARGO_BIN_EXE_losat"))
                .arg(program.name())
                .arg("-query")
                .arg(&query_path)
                .arg("-subject")
                .arg(&subject_path)
                .args(&options)
                .args(["-outfmt", outfmt])
                .output()
                .expect("run the command line");
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert!(!output.status.success(), "{context}: {stderr}");
            assert!(
                stderr.contains(one.to_string().trim_end()),
                "{context}\n--- command line\n{stderr}\n--- library\n{one}"
            );
        }
    }
}

/// Line RG-XT item X7-6e: a query read with a `>?` gap line and a subject of its defline whose
/// letters hold the gap's run are one record under `-parse_deflines`, as NCBI's reader makes one
/// raw Bioseq of both (rows `pd.self.gap.*`, NCBI's bytes): one reading of them (`read_inputs`)
/// writes the command line's reports (before: it refused the query, whose mark took the gap apart
/// from its run).
#[test]
fn a_query_with_a_gap_and_the_subject_of_its_run_are_one_record() {
    let fasta = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fasta/outfmt0")
            .join(name)
    };
    let options: &'static [&'static str] = &["-parse_deflines"];
    for (program, query, subject, formats) in [
        (
            Program::Blastp,
            "pd_self_gap_p.faa",
            "pd_self_gap_ps.faa",
            &["0", "6"][..],
        ),
        (
            Program::Tblastx,
            "pd_self_gap_n.fna",
            "pd_self_gap_ns.fna",
            &["1", "6"][..],
        ),
    ] {
        let case = Case {
            program,
            query: "",
            subject: "",
            options,
            formats: &[],
        };
        let (query_path, subject_path) = (fasta(query), fasta(subject));
        let search = validate(program, options).unwrap();
        let (queries, subjects) = read_inputs(
            &search,
            &std::fs::read(&query_path).unwrap(),
            &std::fs::read(&subject_path).unwrap(),
        )
        .unwrap_or_else(|error| panic!("{program}: {error}"));
        let inputs = Inputs::new(&queries, &subjects)
            .named(query_path.to_str().unwrap(), subject_path.to_str().unwrap());
        for outfmt in formats {
            let outcome = run_collect(&search, inputs, &[outfmt])
                .unwrap_or_else(|error| panic!("{program} -outfmt {outfmt}: {error}"));
            let (bytes, _) = cli(&case, &query_path, &subject_path, outfmt);
            assert!(
                outcome.reports[0].bytes == bytes,
                "{program} -outfmt {outfmt}\n--- api\n{}\n--- cli\n{}",
                String::from_utf8_lossy(&outcome.reports[0].bytes),
                String::from_utf8_lossy(&bytes)
            );
            assert!(!outcome.hsps.is_empty(), "{program} -outfmt {outfmt}");
        }
    }
}

/// The rows of the `-sorthits` tables of an outfmt 0 report, by query (one entry per `Query=`):
/// the first word of the title, then Max Score, Total Score, Query cover, E value and Max Ident,
/// as BLAST+ writes them (web/adapter/src/run_subject_scores_tests.rs reads them the same way).
fn table_rows(report: &str) -> Vec<Vec<[String; 6]>> {
    let mut queries: Vec<Vec<[String; 6]>> = Vec::new();
    let mut table = false;
    let mut report = report.lines();
    while let Some(line) = report.next() {
        if line.starts_with("Query= ") {
            queries.push(Vec::new());
        } else if line.starts_with("Sequences producing significant alignments:") {
            assert!(line.trim_end().ends_with("Ident"), "{line}");
            assert_eq!(report.next(), Some(""));
            table = true;
        } else if table && line.is_empty() {
            table = false;
        } else if table {
            // The last two words with `%` are the cover and the identity; the title may hold
            // more words, also with `%`.
            let words: Vec<&str> = line.split_whitespace().collect();
            let identity = words.iter().rposition(|word| word.ends_with('%')).unwrap();
            let cover = words[..identity]
                .iter()
                .rposition(|word| word.ends_with('%'))
                .unwrap();
            queries.last_mut().unwrap().push(
                [
                    words[0],
                    words[cover - 2],
                    words[cover - 1],
                    words[cover],
                    words[cover + 1],
                    words[identity],
                ]
                .map(str::to_string),
            );
        }
    }
    queries
}

/// The cells of `row` as BLAST+'s `-sorthits` table writes them: Max Score, Total Score, Query
/// cover, E value, and Max Ident, which is the identity as a whole number.
fn table_cells(row: &TableRow) -> [String; 5] {
    let text = row.text();
    [
        text.max_score,
        text.total_score,
        text.query_cover,
        text.e_value,
        format!("{}%", (0.5 + row.percent_identity) as i64),
    ]
}

/// The first word of each title of the FASTA file `path`, in the order of its records.
fn first_words(path: &Path) -> Vec<String> {
    String::from_utf8(std::fs::read(path).expect("the FASTA file"))
        .unwrap()
        .lines()
        .filter_map(|line| line.strip_prefix('>'))
        .map(|title| title.split_whitespace().next().unwrap_or("").to_string())
        .collect()
}

/// The search of `case` with the options `extra` after its own and `formats`, asking for the
/// rows of the description table (`Inputs::subject_rows`) where `asked`.
fn search_rows(case: &Case, extra: &[&str], formats: &[&str], asked: bool) -> Outcome {
    let query_bytes = std::fs::read(fixture(case.query)).expect("query fixture");
    let subject_bytes = std::fs::read(fixture(case.subject)).expect("subject fixture");
    let queries = read_fasta(case.program, Role::Query, &query_bytes).expect("query records");
    let subjects =
        read_fasta(case.program, Role::Subject, &subject_bytes).expect("subject records");
    let options: Vec<&str> = case
        .options
        .iter()
        .copied()
        .chain(extra.iter().copied())
        .collect();
    let search = validate(case.program, &options).expect("the options of the case");
    let inputs = Inputs::new(&queries, &subjects).subject_rows(asked);
    run_collect(&search, inputs, formats)
        .unwrap_or_else(|error| panic!("{} {options:?}: {error}", case.program))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1560
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4247-4316
/// The values of each subject (`Outcome::subject_row`) are the cells of its row in the description
/// table that the command line writes with `-outfmt 0 -sorthits 0` for the same search, in each of
/// the five programs: every subject has its row, and every row of the table is a subject's.
#[test]
fn a_subjects_row_is_that_of_the_description_table() {
    // Not the case of `-num_alignments 1`, whose hit list of outfmt 6 is shorter than the table.
    for at in [0, 2, 3, 4, 5] {
        let case = &CASES[at];
        let context = format!("{} {:?}", case.program, case.options);
        let (query, subject) = (fixture(case.query), fixture(case.subject));
        let titles = first_words(&subject);
        let outcome = search_rows(case, &["-sorthits", "0"], &["0"], true);
        let (report, _) = cli_with(case, &query, &subject, &["-sorthits", "0"], "0");
        let tables = table_rows(std::str::from_utf8(&report).unwrap());
        assert_eq!(tables.len(), outcome.query_stats.len(), "{context}");
        let mut compared = 0;
        for (hits, mut table) in outcome.queries().zip(tables) {
            // The table's order of equal E-values may differ from the hit list's: compare the
            // rows of each query as sets of the title's first word and the cells.
            let mut ours: Vec<[String; 6]> = hits
                .subjects()
                .map(|subject| {
                    let row = outcome.subject_row(&subject).unwrap_or_else(|| {
                        panic!("{context}: subject {} has no row", subject.s_idx)
                    });
                    let [max, total, cover, e_value, identity] = table_cells(row);
                    [
                        titles[subject.s_idx].clone(),
                        max,
                        total,
                        cover,
                        e_value,
                        identity,
                    ]
                })
                .collect();
            ours.sort();
            table.sort();
            assert_eq!(ours, table, "{context}: query {}", hits.q_idx);
            compared += ours.len();
        }
        assert!(compared > 0, "{context}: no rows");
    }
}

/// The copies of one record in the volumes of a database that NCBI's table shows in one row (the
/// rows `db.id.join.*` of LOSAT/tests/db_search_manifest, NCBI's tables
/// `tests/fixtures/db_search/db.id.join.*.sh0.0.out`) are subjects of their own in the library,
/// each with that row's values, and a copy that the table shows alone has the values of its own
/// row: in the five programs, as web/adapter/src/run_subject_scores_tests.rs checks stream 15
/// (`the_copies_of_a_record_have_the_values_of_their_row`), against the description table that
/// the command line writes with `-outfmt 0 -sorthits 0` for the same search.
#[test]
fn the_copies_of_a_record_in_one_row_each_have_its_values() {
    let (nucleotides, proteins) = ("db_search/ids/njoin_abc", "db_search/ids/pjoin_abc");
    let (nucleotide, protein) = ("db_search/ids/njoin_q.fna", "db_search/ids/pjoin_q.faa");
    for (program, db, query) in [
        (Program::Blastn, nucleotides, nucleotide),
        (Program::Blastp, proteins, protein),
        (Program::Blastx, proteins, nucleotide),
        (Program::Tblastn, nucleotides, protein),
        (Program::Tblastx, nucleotides, nucleotide),
    ] {
        let case = DatabaseCase {
            program,
            query,
            db,
            options: &["-sorthits", "0"],
        };
        let context = format!("{} {} {}", case.program, case.db, case.query);
        let (_, records, search) = case.read();
        let db = engine_tests(case.db);
        let outcome = run_collect(
            &search,
            Inputs::database(&records, &db).subject_rows(true),
            &["6"],
        )
        .unwrap_or_else(|error| panic!("{context}: {error}"));
        let tables = table_rows(std::str::from_utf8(&case.cli("0")).unwrap());
        assert_eq!(tables.len(), 1, "{context}");
        // The copies of one row follow each other in the hit list, with the same id: the id, the
        // row and the number of its copies.
        let mut joined: Vec<(String, TableRow, usize)> = Vec::new();
        let mut subjects = 0usize;
        for subject in outcome.queries().flat_map(|query| query.subjects()) {
            let row = *outcome
                .subject_row(&subject)
                .unwrap_or_else(|| panic!("{context}: subject {} has no row", subject.s_idx));
            let id = subject.hsps[0].subject_id.to_string_lossy().into_owned();
            let copy = joined
                .last()
                .is_some_and(|(last, last_row, _)| *last == id && *last_row == row);
            if copy {
                joined.last_mut().unwrap().2 += 1;
            } else {
                joined.push((id, row, 1));
            }
            subjects += 1;
        }
        let ours: Vec<[String; 6]> = joined
            .iter()
            .map(|(id, row, _)| {
                let [max, total, cover, e_value, identity] = table_cells(row);
                [id.clone(), max, total, cover, e_value, identity]
            })
            .collect();
        assert_eq!(ours, tables[0], "{context}");
        // The databases hold JHA00001 three times, one of them before its twin JHA00006, and
        // JHA00003 twice, in two pieces of the query (tests/db_search/README.md, `db.id.join.*`).
        let mut copies: Vec<(&str, usize)> = joined
            .iter()
            .filter(|(_, _, copies)| *copies > 1)
            .map(|(id, _, copies)| (id.as_str(), *copies))
            .collect();
        copies.sort_unstable();
        assert_eq!(copies, [("JHA00001.1", 2), ("JHA00003.1", 2)], "{context}");
        assert_eq!(subjects, ours.len() + 2, "{context}");
    }
}

/// BLASTX searches a database for one batch of queries after the other (10,002 letters each, the
/// command line's batches, `run_batches`) in one `run_collect`: the subjects of a later batch have
/// the rows of their own HSPs, under the run's numbering of the subjects, as
/// web/adapter/src/run_subject_scores_tests.rs checks stream 15
/// (`the_values_of_a_later_batch_of_queries_name_the_runs_subjects`), and each query's rows are
/// those of the description table of the run's own `-outfmt 0 -sorthits 0` report.
#[test]
fn the_rows_of_a_later_batch_of_queries_are_those_of_its_subjects() {
    let bytes = std::fs::read(engine_tests("db_search/bslice_q.fna")).unwrap();
    let second = 1 + bytes[1..].iter().position(|byte| *byte == b'>').unwrap();
    // The two queries fill the first batch; the second batch searches the second query again.
    let bytes = [&bytes[..], &bytes[second..]].concat();
    let search = validate(Program::Blastx, &["-sorthits", "0"]).unwrap();
    let (records, none) = read_inputs(&search, &bytes, b"").unwrap();
    assert!(none.is_empty());
    assert_eq!(records.len(), 3);
    let db = engine_tests("db_search/bslice");
    let outcome = run_collect(
        &search,
        Inputs::database(&records, &db).subject_rows(true),
        &["0"],
    )
    .unwrap();
    let tables = table_rows(std::str::from_utf8(&outcome.reports[0].bytes).unwrap());
    assert_eq!(tables.len(), 3);
    let mut found: Vec<Vec<(usize, TableRow)>> = Vec::new();
    for (hits, mut table) in outcome.queries().zip(tables) {
        let context = format!("query {}", hits.q_idx);
        let subjects: Vec<_> = hits.subjects().collect();
        // The table's order of equal E-values may differ from the hit list's: compare the rows
        // of each query as sets of the subject's id and the cells.
        let mut ours: Vec<[String; 6]> = subjects
            .iter()
            .map(|subject| {
                let row = outcome
                    .subject_row(subject)
                    .unwrap_or_else(|| panic!("{context}: subject {} has no row", subject.s_idx));
                let [max, total, cover, e_value, identity] = table_cells(row);
                [
                    subject.hsps[0].subject_id.to_string_lossy().into_owned(),
                    max,
                    total,
                    cover,
                    e_value,
                    identity,
                ]
            })
            .collect();
        ours.sort();
        table.sort();
        assert!(!ours.is_empty(), "{context}");
        assert_eq!(ours, table, "{context}");
        found.push(
            subjects
                .iter()
                .map(|subject| (subject.s_idx, *outcome.subject_row(subject).unwrap()))
                .collect(),
        );
    }
    // The second query, searched again in the second batch, has the same subjects there, by the
    // run's numbers, with the same rows; the first query's first subject is another.
    assert_eq!(found[1], found[2]);
    assert_ne!(found[0][0].0, found[2][0].0, "the first subjects");
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4261-4309
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1525-1541
/// Each round of psiblast's search has the values of its own hit list (psiblast's table has no
/// such columns), as NCBI's `GetSeqAlignSetCalcParams` makes them of the round's HSP records of
/// the subject: the highest and the total bit score; the E-value and the identity of the first HSP
/// of the highest bit score above 0, in the order of the hit list (psiblast sorts nothing by
/// `-sorthits` or `-sorthsps`); and the cover of the query ranges of the HSPs together, in percent
/// of the query's length, plus 0.5 and cut to a whole number, 99 above 100. The subjects of a
/// later round have rows too.
#[test]
fn each_round_of_psiblast_has_the_values_of_its_hit_list() {
    let case = &CASES[ROUNDS_CASE];
    // No `-query_loc`: `HspRecord::query_length` is the length of the query record.
    assert!(!case.options.contains(&"-query_loc"));
    let outcome = search_rows(case, &[], &["6"], true);
    let mut later = 0;
    for query in outcome.queries() {
        for subject in query.subjects() {
            let context = format!("{} {} {}", subject.q_idx, subject.s_idx, subject.round);
            let row = outcome
                .subject_row(&subject)
                .unwrap_or_else(|| panic!("{context}: no row"));
            let bits = subject.hsps.iter().map(|hsp| hsp.bit_score);
            let max = bits.clone().fold(0.0, f64::max);
            let total: f64 = bits.sum();
            assert_eq!((row.max_score, row.total_score), (max, total), "{context}");
            // The HSP that the row shows: each HSP that raises the highest bit score from 0.
            let mut shown: Option<&HspRecord> = None;
            for hsp in subject.hsps {
                if hsp.bit_score > shown.map_or(0.0, |shown| shown.bit_score) {
                    shown = Some(hsp);
                }
            }
            let shown = shown.unwrap_or_else(|| panic!("{context}: no HSP above 0 bits"));
            let identity = if shown.num_ident == shown.length {
                100.0
            } else {
                100.0 * shown.num_ident as f64 / shown.length as f64
            };
            assert_eq!(
                (row.e_value, row.percent_identity),
                (shown.e_value, identity),
                "{context}"
            );
            // The letters of the query that the HSPs cover together.
            let mut ranges: Vec<(usize, usize)> = subject
                .hsps
                .iter()
                .map(|hsp| (hsp.q_start.min(hsp.q_end), hsp.q_start.max(hsp.q_end)))
                .collect();
            ranges.sort_unstable();
            let mut covered = 0;
            let mut merged: Option<(usize, usize)> = None;
            for (from, to) in ranges {
                merged = match merged {
                    Some((first, last)) if from <= last => Some((first, last.max(to))),
                    Some((first, last)) => {
                        covered += last - first + 1;
                        Some((from, to))
                    }
                    None => Some((from, to)),
                };
            }
            if let Some((first, last)) = merged {
                covered += last - first + 1;
            }
            let length = subject.hsps[0].query_length;
            let percent = (0.5 + (100 * covered) as f64 / length as f64) as i64;
            let cover = if percent > 100 { 99 } else { percent };
            assert_eq!(
                row.query_cover,
                Some(cover),
                "{context}: {covered} of {length}"
            );
            if subject.round > 1 {
                later += 1;
            }
        }
    }
    assert!(later > 0, "no subject of a later round");
}

/// A subject whose read throws in NCBI's table (BLASTX's ungapped HSP of no length) has no row
/// (web/adapter/src/run_subject_scores_tests.rs: `a_subject_whose_row_is_refused_has_nulls`).
#[test]
fn a_subject_that_the_table_has_no_row_for_has_none() {
    let options = [
        "-ungapped",
        "-window_size",
        "0",
        "-comp_based_stats",
        "0",
        "-seg",
        "no",
        "-word_size",
        "5",
        "-threshold",
        "2",
        "-evalue",
        "1e5",
    ];
    let search = validate(Program::Blastx, &options).unwrap();
    let bytes = std::fs::read(engine_tests("fasta/outfmt0/x2g_f0616_q.fna")).unwrap();
    let (records, _) = read_inputs(&search, &bytes, b"").unwrap();
    let db = engine_tests("db_search/x2g_f0616");
    let outcome = run_collect(
        &search,
        Inputs::database(&records, &db).subject_rows(true),
        &["6"],
    )
    .unwrap();
    let subjects: Vec<_> = outcome
        .queries()
        .flat_map(|query| query.subjects())
        .collect();
    assert_eq!(subjects.len(), 1);
    assert!(!subjects[0].hsps.is_empty());
    assert_eq!(outcome.subject_row(&subjects[0]), None);
}

/// A call that does not ask for the rows (`Inputs::subject_rows`) gets none.
#[test]
fn a_call_that_does_not_ask_gets_no_rows() {
    let outcome = search_rows(&CASES[0], &[], &["6"], false);
    let subjects: Vec<_> = outcome
        .queries()
        .flat_map(|query| query.subjects())
        .collect();
    assert!(!subjects.is_empty());
    assert!(subjects
        .iter()
        .all(|subject| outcome.subject_row(subject).is_none()));
}

/// The batches of a search (`run_batches`) have the rows of the whole search (`run_collect`), also
/// those of psiblast's rounds.
#[test]
fn the_batches_have_the_rows_of_the_whole_search() {
    for case in [&CASES[0], &CASES[ROUNDS_CASE]] {
        let context = format!("{} {:?}", case.program, case.options);
        let query_bytes = std::fs::read(fixture(case.query)).expect("query fixture");
        let subject_bytes = std::fs::read(fixture(case.subject)).expect("subject fixture");
        let queries = read_fasta(case.program, Role::Query, &query_bytes).unwrap();
        let subjects = read_fasta(case.program, Role::Subject, &subject_bytes).unwrap();
        let search = validate(case.program, case.options).unwrap();
        let inputs = Inputs::new(&queries, &subjects).subject_rows(true);
        let whole = run_collect(&search, inputs, &["6"]).unwrap();
        let rows: Vec<(usize, usize, u32, Option<TableRow>)> = whole
            .queries()
            .flat_map(|query| query.subjects())
            .map(|subject| {
                (
                    subject.q_idx,
                    subject.s_idx,
                    subject.round,
                    whole.subject_row(&subject).copied(),
                )
            })
            .collect();
        assert!(
            !rows.is_empty() && rows.iter().all(|(_, _, _, row)| row.is_some()),
            "{context}"
        );
        let mut batched = Vec::new();
        for batch in run_batches(&search, inputs).unwrap() {
            let batch = batch.unwrap_or_else(|error| panic!("{context}: {error}"));
            batched.extend(
                batch
                    .queries()
                    .flat_map(|query| query.subjects())
                    .map(|subject| {
                        (
                            subject.q_idx,
                            subject.s_idx,
                            subject.round,
                            batch.subject_row(&subject).copied(),
                        )
                    }),
            );
        }
        assert_eq!(batched, rows, "{context}");
    }
}

/// A query's view (`QueryHits`, and those of its rounds) is equal in the whole search
/// (`run_collect`) and in its batch (`run_batches`) where the call asks for the rows, and so are
/// the rows of its subjects (`Outcome::subject_row`, `Batch::subject_row`), which each result
/// looks up for its own views only. BLASTX's queries fill two batches
/// (`the_rows_of_a_later_batch_of_queries_are_those_of_its_subjects`); psiblast's batches hold
/// one query each, with its rounds (`the_pssm_files_are_the_command_lines`).
#[test]
fn a_query_is_equal_in_the_whole_search_and_in_its_batch() {
    let bytes = std::fs::read(engine_tests("db_search/bslice_q.fna")).unwrap();
    let second = 1 + bytes[1..].iter().position(|byte| *byte == b'>').unwrap();
    // The two queries fill the first batch; the second batch searches the second query again.
    let bytes = [&bytes[..], &bytes[second..]].concat();
    let search = validate(Program::Blastx, &[]).unwrap();
    let (blastx, none) = read_inputs(&search, &bytes, b"").unwrap();
    assert!(none.is_empty());
    let bslice = engine_tests("db_search/bslice");
    let blastx = (search, Inputs::database(&blastx, &bslice));
    let read = |name: &str, role: Role| {
        read_fasta(
            Program::Psiblast,
            role,
            &std::fs::read(fixture(name)).unwrap(),
        )
        .unwrap()
    };
    let queries = read("psiblast/q4c_tk_pol.faa", Role::Query);
    let subjects = read("PajaWSV.faa", Role::Subject);
    assert_eq!(queries.len(), 2);
    let psiblast = (
        validate(Program::Psiblast, &["-num_iterations", "2"]).unwrap(),
        Inputs::new(&queries, &subjects),
    );
    for (search, inputs) in [&blastx, &psiblast] {
        let context = search.program().to_string();
        let inputs = inputs.subject_rows(true);
        let whole = run_collect(search, inputs, &["6"])
            .unwrap_or_else(|error| panic!("{context}: {error}"));
        let (mut batches, mut with_rows) = (0, 0);
        for batch in run_batches(search, inputs).unwrap() {
            let batch = batch.unwrap_or_else(|error| panic!("{context}: {error}"));
            batches += 1;
            let mut rows = false;
            for query in batch.queries() {
                let context = format!("{context}: query {}", query.q_idx);
                let whole_query = whole.query(query.q_idx).unwrap();
                assert_eq!(query, whole_query, "{context}");
                assert_eq!(
                    query.rounds().collect::<Vec<_>>(),
                    whole_query.rounds().collect::<Vec<_>>(),
                    "{context}: the rounds"
                );
                for (subject, whole_subject) in query.subjects().zip(whole_query.subjects()) {
                    let row = batch.subject_row(&subject);
                    assert_eq!(row, whole.subject_row(&whole_subject), "{context}: the row");
                    // A result looks up the rows of its own views only.
                    assert_eq!(whole.subject_row(&subject), None, "{context}");
                    assert_eq!(batch.subject_row(&whole_subject), None, "{context}");
                    rows |= row.is_some();
                }
            }
            with_rows += usize::from(rows);
        }
        assert!(batches >= 2, "{context}: {batches} batches");
        assert!(with_rows >= 2, "{context}: {with_rows} batches with rows");
    }
}

/// The subjects of a query after a record that `-query_loc` skips have their rows, those of the
/// search of that query alone, in every round: the engine numbers the searched queries, the
/// records those of the inputs (`HspRecord::q_idx`).
#[test]
fn the_rows_after_a_skipped_query_are_those_of_the_searched_one() {
    let options = ["-num_iterations", "2", "-query_loc", "20-300"];
    let search = validate(Program::Psiblast, &options).unwrap();
    let bytes = std::fs::read(engine_tests("fasta/psiblast/q4a_skip.faa")).unwrap();
    let (queries, _) = read_inputs(&search, &bytes, b"").unwrap();
    let db = engine_tests("db_search/paja");
    let rows_of = |queries: &[FastaRecord], q_idx: usize| {
        let inputs = Inputs::database(queries, &db).subject_rows(true);
        let outcome = run_collect(&search, inputs, &["6"]).unwrap();
        assert!(outcome.hsps.iter().all(|hsp| hsp.q_idx == q_idx));
        let query = outcome.query(q_idx).unwrap();
        query
            .subjects()
            .map(|subject| {
                let row = *outcome.subject_row(&subject).expect("the subject's row");
                (subject.s_idx, subject.round, row)
            })
            .collect::<Vec<_>>()
    };
    let rows = rows_of(&queries, 1);
    assert!(rows.iter().any(|(_, round, _)| *round == 2), "{rows:?}");
    assert_eq!(rows, rows_of(&queries[1..2], 0));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2118-2128
/// psiblast's PHI-BLAST round (`Inputs::phi_pattern`) has a description table per pattern
/// occurrence: a subject comes once for each occurrence that found it (`QueryHits::subjects`), with
/// the values of that occurrence's table, whose Score and E Value are those that outfmt 0 of the
/// same search writes, in its order. The first query has two occurrences whose lists differ (the
/// case of the rows `db.phi.*`); in the second case (`db.ak.ps.phi.ds55.long.mts1.0`, whose
/// report is NCBI's) each of the 35 occurrences of a query finds one subject, the same one, so that
/// nothing but the occurrence parts their HSPs. In the third case (`db.phi.e1.10f`) a record
/// without letters heads the batch of the next query, whose hits the reports name by that record:
/// each of its subjects has its row there, without a Query Cover, and the subjects of the queries
/// after it have theirs with one. The batches have the same rows.
#[test]
fn a_phi_blast_rounds_subjects_have_the_rows_of_their_occurrence() {
    let cases = [
        (
            "fasta/psiblast/tk.faa",
            "db_search/paja",
            "ploop.pat",
            &[][..],
        ),
        (
            "db_search/aliaskeys/q_hba_long.faa",
            "db_search/taxfilter/tfp",
            "gkvg.pat",
            &["-max_target_seqs", "1"][..],
        ),
        (
            "fasta/psiblast/ps8_e1_q3.faa",
            "db_search/paja",
            "c2c.pat",
            &[][..],
        ),
    ];
    for (at, (query, db, pattern, options)) in cases.into_iter().enumerate() {
        let search = validate(Program::Psiblast, options).unwrap();
        let bytes = std::fs::read(engine_tests(query)).unwrap();
        let (queries, _) = read_inputs(&search, &bytes, b"").unwrap();
        let pattern = std::fs::read(engine_tests(&format!("fixtures/phi/{pattern}"))).unwrap();
        let db = engine_tests(db);
        let inputs = Inputs::database(&queries, &db)
            .phi_pattern(&pattern)
            .subject_rows(true);
        let outcome = run_collect(&search, inputs, &["0"]).unwrap();
        let subjects: Vec<_> = outcome
            .queries()
            .flat_map(|query| query.subjects())
            .collect();
        // Each subject's HSPs are of one occurrence, and its row is made of them alone.
        let mut rows = Vec::new();
        for subject in &subjects {
            let occurrence = subject.hsps[0].occurrence;
            let context = format!("{query}: subject {} of {occurrence:?}", subject.s_idx);
            assert!(occurrence.is_some(), "{context}");
            assert!(
                subject.hsps.iter().all(|hsp| hsp.occurrence == occurrence),
                "{context}"
            );
            let row = *outcome.subject_row(subject).expect(&context);
            let bits = || subject.hsps.iter().map(|hsp| hsp.bit_score);
            assert_eq!(row.max_score, bits().fold(0.0, f64::max), "{context}");
            assert_eq!(row.total_score, bits().sum::<f64>(), "{context}");
            // The round's search counts no identities.
            assert_eq!(row.percent_identity, 0.0, "{context}");
            // A query without letters has no cover.
            let empty = queries[subject.q_idx].seq().is_empty();
            assert_eq!(row.query_cover.is_none(), empty, "{context}");
            assert_eq!(row.text().query_cover == "N/A", empty, "{context}");
            rows.push((subject.q_idx, subject.s_idx, occurrence, row));
        }
        // The tables of the report, one after the other.
        let report = std::str::from_utf8(&outcome.reports[0].bytes).unwrap();
        let mut lines = report.lines();
        let mut written = Vec::new();
        while let Some(line) = lines.next() {
            if line.starts_with("Sequences producing significant alignments:") {
                assert_eq!(lines.next(), Some(""));
                for row in lines.by_ref().take_while(|line| !line.is_empty()) {
                    let words: Vec<&str> = row.split_whitespace().collect();
                    let [.., score, e_value] = words[..] else {
                        panic!("{row}")
                    };
                    written.push([score.to_string(), e_value.to_string()]);
                }
            }
        }
        let ours: Vec<[String; 2]> = rows
            .iter()
            .map(|(_, _, _, row)| {
                // A score below 10 has a space before it.
                let text = row.text();
                [text.max_score.trim_start().to_string(), text.e_value]
            })
            .collect();
        assert_eq!(ours, written, "{query}");
        // What the case is for: a subject found by two occurrences with different values, or
        // the same subject one after the other.
        let twice = |differ: bool| {
            rows.iter().enumerate().any(|(first, left)| {
                rows[first + 1..].iter().any(|right| {
                    (left.0, left.1) == (right.0, right.1) && (!differ || left.3 != right.3)
                })
            })
        };
        match at {
            0 => assert!(twice(true), "{query}: {rows:?}"),
            1 => {
                assert!(twice(false), "{query}");
                assert_eq!(rows.len(), 1 + 35, "{query}");
            }
            _ => {
                let named: std::collections::BTreeSet<usize> =
                    rows.iter().map(|(q_idx, ..)| *q_idx).collect();
                assert!(named.contains(&0) && !named.contains(&1), "{named:?}");
                assert!(named.len() > 1, "{named:?}");
            }
        }
        let mut batched = Vec::new();
        for batch in run_batches(&search, inputs).unwrap() {
            let batch = batch.unwrap();
            for subject in batch.queries().flat_map(|query| query.subjects()) {
                let row = *batch.subject_row(&subject).unwrap();
                let occurrence = subject.hsps[0].occurrence;
                batched.push((subject.q_idx, subject.s_idx, occurrence, row));
            }
        }
        assert_eq!(batched, rows, "{query}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:947-954
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:629-643
/// Query Cover is the table's, not outfmt 6's `qcovs`: a subject that covers 199 letters of a
/// query of 200 (99.5 %) is `100%` in the table and in `TableRow::query_cover`, and 99 in `qcovs`,
/// which adds 0.5 below 99 only; and with `-query_loc` the table divides by the length of the
/// query record (its `Length=` line), where `qcovs` and `HspRecord::query_length` take the range's.
#[test]
fn the_query_cover_is_the_tables_and_not_qcovs() {
    // Letters of a xorshift generator: no low-complexity region for the filter.
    let mut state = 2_463_534_242u32;
    let query: Vec<u8> = (0..200)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            b"ACGT"[(state >> 30) as usize]
        })
        .collect();
    let queries = [FastaRecord::new("Query_1", b"q", &query)];
    // The search of the query's first `letters` as the subject, with `options` after
    // `-sorthits 0`: the row's cover, the table's cell, the `qcovs` report and the HSP record's
    // `query_length`.
    let cover_of = |letters: usize, options: &[&str]| -> (Option<i64>, String, String, usize) {
        let subjects = [FastaRecord::new("Subject_1", b"s", &query[..letters])];
        let options: Vec<&str> = ["-sorthits", "0"]
            .into_iter()
            .chain(options.iter().copied())
            .collect();
        let search = validate(Program::Blastn, &options).unwrap();
        let outcome = run_collect(
            &search,
            Inputs::new(&queries, &subjects).subject_rows(true),
            &["0", "6 qcovs"],
        )
        .unwrap();
        let subjects: Vec<_> = outcome
            .queries()
            .flat_map(|query| query.subjects())
            .collect();
        assert_eq!(subjects.len(), 1, "{options:?}");
        assert_eq!(subjects[0].hsps.len(), 1, "{options:?}");
        let hsp = &subjects[0].hsps[0];
        assert_eq!((hsp.q_start, hsp.q_end), (1, letters), "{options:?}");
        let length = hsp.query_length;
        let row = outcome
            .subject_row(&subjects[0])
            .expect("the subject's row");
        let tables = table_rows(std::str::from_utf8(&outcome.reports[0].bytes).unwrap());
        assert_eq!(tables.len(), 1, "{options:?}");
        assert_eq!(tables[0].len(), 1, "{options:?}");
        let cell = tables[0][0][3].clone();
        let qcovs = String::from_utf8_lossy(&outcome.reports[1].bytes).into_owned();
        (row.query_cover, cell, qcovs, length)
    };
    // 199 of 200 letters (99.5 %): 100 in the table, 99 in `qcovs`.
    assert_eq!(
        cover_of(199, &[]),
        (Some(100), "100%".to_string(), "99\n".to_string(), 200)
    );
    // The 100 letters of the range 1-100 of the record of 200: 50 % of the record in the table,
    // 100 % of the range in `qcovs`.
    assert_eq!(
        cover_of(100, &["-query_loc", "1-100"]),
        (Some(50), "50%".to_string(), "100\n".to_string(), 100)
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:612-660
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1560
/// Subjects whose Seq-ids match are two hits, each with the cover of its own HSPs: the `-subject`
/// records `emb||LOCUSW` (letters 601-1020 of the query of 1020, 41 %) and `gb||LOCUSW` (1-600, 59 %)
/// under `-parse_deflines`, in `qcovs`, `qcovus` and `qcovhsp`, in the call's rows and in the same
/// call's `-outfmt 0` table, as in NCBI BLAST+ 2.17.0 where their ids do not match (2027-01-01).
#[test]
fn subjects_whose_ids_match_have_each_its_own_cover() {
    let search = validate(Program::Blastn, &["-parse_deflines", "-sorthits", "0"]).unwrap();
    let records = read_input_records(
        &search,
        &std::fs::read(engine_tests("db_search/x7s7/nq.fa")).unwrap(),
        &std::fs::read(engine_tests("db_search/x7s7/ns_u.fa")).unwrap(),
    )
    .unwrap();
    let outcome = run_collect(
        &search,
        records.inputs().subject_rows(true),
        &["6 qseqid sseqid qcovs qcovus qcovhsp", "0"],
    )
    .unwrap();
    assert_eq!(
        String::from_utf8_lossy(&outcome.reports[0].bytes),
        "ref|NM_000009.1|\tgb||LOCUSW\t59\t59\t59\nref|NM_000009.1|\temb||LOCUSW\t41\t41\t41\n"
    );
    // The hit list's order: gb||LOCUSW (record 1), then emb||LOCUSW (record 0).
    let subjects: Vec<_> = outcome
        .queries()
        .flat_map(|query| query.subjects())
        .collect();
    let order: Vec<usize> = subjects.iter().map(|subject| subject.s_idx).collect();
    assert_eq!(order, [1, 0]);
    let rows: Vec<TableRow> = subjects
        .iter()
        .map(|subject| *outcome.subject_row(subject).expect("the subject's row"))
        .collect();
    let covers: Vec<_> = rows.iter().map(|row| row.query_cover).collect();
    assert_eq!(covers, [Some(59), Some(41)]);
    let tables = table_rows(std::str::from_utf8(&outcome.reports[1].bytes).unwrap());
    assert_eq!(tables.len(), 1);
    assert_eq!(tables[0].len(), 2, "a row of each subject");
    for (shown, row) in tables[0].iter().zip(&rows) {
        assert_eq!(shown[1..], table_cells(row));
    }
}

/// The search of one section of tests/fixtures/db_search/joined_rows.ncbi.txt, and the
/// description table that NCBI BLAST+ 2.17.0 writes for it.
struct NcbiTable<'a> {
    /// The section's name: the kind of the pair, `.`, and the program.
    name: &'a str,
    program: Program,
    db: String,
    query: String,
    /// The command's other options.
    options: Vec<&'a str>,
    /// Each query's rows: the title's first word and the cells (`NcbiTable::cells`).
    queries: Vec<Vec<(String, Vec<String>)>>,
}

impl<'a> NcbiTable<'a> {
    fn new(section: &'a str) -> NcbiTable<'a> {
        let (name, section) = section.split_once("]\n$ ").unwrap();
        let (command, report) = section.split_once('\n').unwrap();
        let words: Vec<&str> = command.split(' ').collect();
        let program = Program::ALL
            .iter()
            .copied()
            .find(|program| program.name() == words[0])
            .unwrap();
        let path = |at: usize, option: &str| {
            assert_eq!(words[at], option, "{command}");
            engine_tests(words[at + 1].strip_prefix("tests/").unwrap())
        };
        let queries = if program == Program::Psiblast {
            // Its table has the highest score and the E-value alone.
            report
                .split("Query= ")
                .skip(1)
                .map(|query| {
                    query
                        .lines()
                        .skip(3)
                        .filter(|line| !line.is_empty())
                        .map(|line| {
                            let words: Vec<String> =
                                line.split_whitespace().map(str::to_string).collect();
                            (words[0].clone(), words[words.len() - 2..].to_vec())
                        })
                        .collect()
                })
                .collect()
        } else {
            table_rows(report)
                .into_iter()
                .map(|rows| {
                    rows.into_iter()
                        .map(|[name, cells @ ..]| (name, cells.to_vec()))
                        .collect()
                })
                .collect()
        };
        NcbiTable {
            name,
            program,
            db: path(1, "-db"),
            query: path(3, "-query"),
            options: words[5..].to_vec(),
            queries,
        }
    }

    /// The cells of `row` that the program's table has.
    fn cells(&self, row: &TableRow) -> Vec<String> {
        if self.program == Program::Psiblast {
            let text = row.text();
            vec![text.max_score, text.e_value]
        } else {
            table_cells(row).to_vec()
        }
    }

    /// Whether each hit is its own record, in a row of its own.
    fn own_records(&self) -> bool {
        matches!(
            self.program,
            Program::Blastn | Program::Blastp | Program::Blastx | Program::Tblastx
        )
    }

    /// The names (`sseqid`) of the database sequences whose HSPs are in the table's row `shown`:
    /// the bit scores of NCBI's `-outfmt 6` for them add up to the row's Total Score.
    fn sequences(&self, shown: &str) -> &'static [&'static str] {
        let (kind, _) = self.name.split_once('.').unwrap();
        if self.own_records() {
            return match shown {
                "DDD00004" => &["gb|DDD00004|"],
                "DDD00004.1" => &["gb|DDD00004.1|"],
                "AF000040.1" => &["gb|AF000040.1|"],
                "AF000040" => &["gb|AF000040|"],
                "JHT00001" => &["gb|JHT00001|"],
                "JHT00001.1" => &["gb|JHT00001.1|"],
                "JHT00001.2" => &["gb|JHT00001.2|"],
                "JHT00002.1" => &["gb|JHT00002.1|"],
                "1ABC_A" => &["pdb|1ABC|A"],
                "1ABC" => &["pdb|1ABC| "],
                _ => panic!("{}: {shown}", self.name),
            };
        }
        match (kind, shown) {
            ("joined", "AF000040.1") => &["gb|AF000040.1|", "gb|AF000040|"],
            ("joined", "DDD00004") => &["gb|DDD00004|", "gb|DDD00004.1|"],
            ("m2", "JHT00001") => &["gb|JHT00001.1|", "gb|JHT00001|"],
            ("m2" | "kb12i", "JHT00002.1") => &["gb|JHT00002.1|"],
            ("kb12i", "1ABC" | "1ABC_A") => &["Unknown", "pdb|1ABC|A"],
            // The second record's Seq-align id is gb|JHT00001|, which matches the ids of both
            // others, whose versions differ; NCBI's lookup of it finds the first record.
            ("so", "JHT00001.1") => &["gb|JHT00001.1|"; 2],
            ("hs" | "hs3", "JHT00001.1") => &["gb|JHT00001.1|", "gb|JHT00001.1|", "gb|JHT00001.2|"],
            _ => panic!("{}: {shown}", self.name),
        }
    }

    /// For three hits whose ids match in a chain, searched with `-sorthsps 3` or `4` (`hs3-3`,
    /// `hs3-4`): the first row, from 0, that holds an HSP of each, in the search's order gb|JHT00001.1|,
    /// gb|JHT00001| (which NCBI's lookup names as the first) and gb|JHT00001.2|. The scores and
    /// ranges of the HSPs in NCBI's report, whose alignments are in the table's order, say which
    /// HSP is in which row.
    fn first_rows(&self) -> Option<[usize; 3]> {
        match self.name.split_once('.').unwrap() {
            (_, "blastn" | "blastp" | "blastx" | "tblastx") => None,
            ("hs3-3", _) => Some([1, 1, 0]),
            ("hs3-4", _) => Some([0, 1, 1]),
            _ => None,
        }
    }

    /// The names of the sequences of each query's rows, each with its row's cells: in the order of
    /// the hits for those of `first_rows`, else by the rows.
    fn expected(&self) -> Vec<(usize, &'static str, Vec<String>)> {
        if let Some(rows) = self.first_rows() {
            assert_eq!(self.queries.len(), 1, "{}", self.name);
            let names = ["gb|JHT00001.1|", "gb|JHT00001.1|", "gb|JHT00001.2|"];
            return (names.into_iter().zip(rows))
                .map(|(name, row)| (0, name, self.queries[0][row].1.clone()))
                .collect();
        }
        let mut expected = Vec::new();
        for (q_idx, rows) in self.queries.iter().enumerate() {
            for (shown, cells) in rows {
                let sequences = self.sequences(shown);
                expected.extend(sequences.iter().map(|name| (q_idx, *name, cells.clone())));
            }
        }
        expected
    }

    /// Words of the refusal of the search's own `-outfmt 0`, if LOSAT refuses it.
    fn refusal(&self) -> Option<&'static str> {
        if self.own_records() {
            return None;
        }
        match self.name.split_once('.').unwrap().0 {
            // Copies of one record, or neighbours that the sort makes: one hit, as NCBI shows it.
            "so" | "m2" | "hs" => None,
            "kb12i" => Some("puts it next to database sequence"),
            _ => Some("have Seq-align ids that NCBI BLAST+ takes for one sequence"),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1104
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1546
/// The rows of the description table (`Inputs::subject_rows`) of database sequences whose
/// Seq-align ids NCBI BLAST+ takes for one sequence and that follow each other in the table's
/// order, which are one row of NCBI's table: each has that row's cells, those of NCBI BLAST+
/// 2.17.0, whether or not the sequences are copies of one record. The pairs, by the search's
/// order (`joined`, `so`), by `-sorthits 2` (`m2`), and with an id that NCBI finds no Bioseq for
/// (`kb12i`); three ids of which the first and the third do not match (`hs3`), also joined by
/// `-sorthsps 2` (`hs`), and with their HSPs in two rows by `-sorthsps 3` and `4` (`hs3-3`,
/// `hs3-4`), where a sequence that has HSPs in both has the values
/// of the first. The call is not refused, whatever tables it writes, and writes what a call that
/// does not ask writes; the
/// batches, which write outfmt 6, have the same rows (those of `kb12i` are refused by that format,
/// asked or not). A call whose own format is 0, which writes the names and the letters of the
/// sequences, writes NCBI's table where they are copies or the sort makes them neighbours; it is
/// refused as without the rows where they follow each other in the search's order and are not
/// copies, and where the sort joins an id that NCBI finds no Bioseq for. BLASTN, BLASTP, BLASTX and
/// TBLASTX have a row for each of the sequences, its own, and refuse none of these calls.
#[test]
fn the_rows_of_hits_joined_by_id_are_those_of_ncbis_table() {
    let tables = engine_tests("fixtures/db_search/joined_rows.ncbi.txt");
    let tables = std::fs::read_to_string(tables).unwrap();
    let mut differences = Vec::new();
    let sections = tables.split("\n[").skip(1).map(NcbiTable::new);
    let mut compared = 0;
    for table in sections {
        let context = table.name;
        let bytes = std::fs::read(&table.query).unwrap();
        let search = validate(table.program, &table.options).unwrap();
        let (records, _) = read_inputs(&search, &bytes, b"").unwrap();
        let call = |formats: &[&str], asked: bool| {
            let inputs = Inputs::database(&records, &table.db).subject_rows(asked);
            run_collect(&search, inputs, formats)
        };
        let written = |formats: &[&str], asked: bool| {
            call(formats, asked).unwrap_or_else(|error| panic!("{context} {formats:?}: {error}"))
        };

        // Format 6 has a line for each HSP, with the subject's name.
        let named = written(&["6 sseqid"], true);
        let names = String::from_utf8(named.reports[0].bytes.clone()).unwrap();
        let names: Vec<&str> = names.lines().collect();
        assert_eq!(names.len(), named.hsps.len(), "{context}");
        let mut expected = table.expected();
        let rows: Vec<(usize, usize, TableRow)> = named
            .queries()
            .flat_map(|query| query.subjects())
            .map(|subject| {
                let row = named.subject_row(&subject).expect(context);
                (subject.q_idx, subject.s_idx, *row)
            })
            .collect();
        let mut first = 0;
        let mut found = Vec::new();
        for (subject, (q_idx, _, row)) in named
            .queries()
            .flat_map(|query| query.subjects())
            .zip(&rows)
        {
            found.push((*q_idx, names[first], table.cells(row)));
            first += subject.hsps.len();
        }
        if table.first_rows().is_none() {
            found.sort();
            expected.sort();
        }
        if found != expected {
            differences.push(format!(
                "{context}\n  LOSAT {found:?}\n  NCBI  {expected:?}"
            ));
        }

        let mut formats = vec!["6 qseqid evalue"];
        if table.program == Program::Blastn {
            formats.extend(["11", "8"]);
        }
        for format in formats {
            let asked = written(&[format], true);
            let again: Vec<(usize, usize, TableRow)> = asked
                .queries()
                .flat_map(|query| query.subjects())
                .map(|subject| {
                    let row = asked.subject_row(&subject).expect(context);
                    (subject.q_idx, subject.s_idx, *row)
                })
                .collect();
            assert_eq!(again, rows, "{context} {format}");
            assert!(
                asked.reports[0].bytes == written(&[format], false).reports[0].bytes,
                "{context} {format}"
            );
        }
        let batches =
            |asked: bool| {
                let mut found = Vec::new();
                let inputs = Inputs::database(&records, &table.db).subject_rows(asked);
                for batch in run_batches(&search, inputs)? {
                    let batch = batch?;
                    found.extend(batch.queries().flat_map(|query| query.subjects()).map(
                        |subject| {
                            let row = batch.subject_row(&subject).copied();
                            (subject.q_idx, subject.s_idx, row)
                        },
                    ));
                }
                Ok::<_, Error>(found)
            };
        if context.starts_with("kb12i.") && !table.own_records() {
            // The batches write outfmt 6, whose `saccver` NCBI stops at for the id that it finds
            // no Bioseq for: refused, whether or not the call asks for the rows.
            let refusal = batches(false).expect_err(context);
            let message = String::from_utf8_lossy(refusal.message());
            assert!(
                message.contains("at the sacc or saccver of its row"),
                "{context}: {message}"
            );
            let asked = batches(true).expect_err(context);
            assert_eq!(asked.message(), refusal.message(), "{context}");
        } else {
            let batched = batches(true).unwrap_or_else(|error| panic!("{context}: {error}"));
            let rows: Vec<_> = rows.iter().map(|&(q, s, row)| (q, s, Some(row))).collect();
            assert_eq!(batched, rows, "{context}: run_batches");
        }

        // Outfmt 0 has NCBI's table, or is refused, in any place among the formats, and asking
        // changes nothing.
        let calls = [
            call(&["0"], false),
            call(&["0"], true),
            call(&["6 qseqid evalue", "0"], false),
            call(&["6 qseqid evalue", "0"], true),
        ];
        let Some(words) = table.refusal() else {
            for outcome in calls {
                let outcome = outcome.unwrap_or_else(|error| panic!("{context}: {error}"));
                let report = &outcome.reports.last().unwrap().bytes;
                let shown: Vec<Vec<_>> = table_rows(std::str::from_utf8(report).unwrap())
                    .into_iter()
                    .map(|rows| {
                        rows.into_iter()
                            .map(|[name, cells @ ..]| (name, cells.to_vec()))
                            .collect()
                    })
                    .collect();
                assert_eq!(shown, table.queries, "{context}");
            }
            compared += 1;
            continue;
        };
        let errors = calls.map(|outcome| outcome.expect_err(context));
        for error in &errors {
            assert!(matches!(error, Error::Search(_)), "{context}: {error:?}");
            assert_eq!(error.message(), errors[0].message(), "{context}");
        }
        let message = String::from_utf8_lossy(errors[0].message());
        assert!(message.contains(words), "{context}: {message}");
        compared += 1;
    }
    assert!(differences.is_empty(), "{}", differences.join("\n"));
    assert_eq!(compared, 41);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1104
/// The rows of three `-subject` records under `-parse_deflines` whose ids match in a chain, the
/// first and the third not. In TBLASTN `-sorthsps 3` and `4` put an HSP of the third next to one of
/// the first, where NCBI's table starts a new row: the cells are those of NCBI BLAST+ 2.17.0
/// (`-outfmt 0`, 2027-01-02). In BLASTP and BLASTX each record has its own row whatever the sort
/// (PD-LOSAT-NCBI-DEFECTS #2709 and #2707): NCBI's table with the ids `pdb|1ABC|AA`, `pdb|2XYZ|` and
/// `pdb|3UVW|BB`, which do not match (2027-01-02). The sequences are those of the `hs3` searches
/// of `the_rows_of_hits_joined_by_id_are_those_of_ncbis_table`.
#[test]
fn subject_records_that_the_hsp_sort_parts_have_the_rows_of_ncbis_table() {
    let read = |path: &str| std::fs::read_to_string(engine_tests(path)).unwrap();
    let protein = (Program::Blastp, "psort_qs.faa", "psort_hs.faa", &[][..]);
    let translated = (
        Program::Blastx,
        "nsort_q.fna",
        "psort_hs.faa",
        &["-query_loc", "1-315"][..],
    );
    let joined = (Program::Tblastn, "psort_qs.faa", "nsort_hs.fna", &[][..]);
    let own = [
        ["130", "130", "60%", "9e-45", "97%"],
        ["100", "100", "48%", "1e-32", "92%"],
        ["58.2", "58.2", "24%", "2e-16", "100%"],
    ];
    let own_translated = [
        ["130", "130", "20%", "1e-44", "97%"],
        ["100", "100", "16%", "1e-32", "92%"],
        ["58.2", "58.2", "8%", "2e-16", "100%"],
    ];
    let whole = ["130", "289", "100%", "1e-44", "97%"];
    let (first, last) = (
        ["58.2", "58.2", "24%", "2e-16", "100%"],
        ["130", "231", "100%", "1e-44", "97%"],
    );
    let (one, two) = (
        ["130", "130", "60%", "1e-44", "97%"],
        ["100", "158", "48%", "1e-32", "92%"],
    );
    for ((program, query, subjects, location), sort, expected) in [
        (protein, "0", own),
        (protein, "3", own),
        (protein, "4", own),
        (translated, "0", own_translated),
        (translated, "3", own_translated),
        (translated, "4", own_translated),
        (joined, "0", [whole; 3]),
        (joined, "3", [last, last, first]),
        (joined, "4", [one, two, two]),
    ] {
        let query = read(&format!("db_search/ids/{query}"));
        let subjects = read(&format!("db_search/ids/{subjects}"))
            .replace(">gb|JHT00001.1| record one\n", ">pdb|1ABC|AA\n")
            .replace(">gb|JHT00001| record one again\n", ">pdb|1ABC|\n")
            .replace(">gb|JHT00001.2| record one, new\n", ">pdb|1ABC|BB\n");
        assert_eq!(subjects.matches(">pdb|1ABC|").count(), 3);
        let options = [
            "-parse_deflines",
            "-evalue",
            "1e-3",
            "-sorthits",
            "0",
            "-sorthsps",
            sort,
        ];
        let options = [&options[..], location].concat();
        let search = validate(program, &options).unwrap();
        let records = read_input_records(&search, query.as_bytes(), subjects.as_bytes()).unwrap();
        let outcome =
            run_collect(&search, records.inputs().subject_rows(true), &["6 sseqid"]).unwrap();
        let rows: Vec<(usize, [String; 5])> = (outcome.queries())
            .flat_map(|query| query.subjects())
            .map(|subject| {
                let row = outcome.subject_row(&subject).expect("the subject's row");
                (subject.s_idx, table_cells(row))
            })
            .collect();
        let expected: Vec<_> = expected
            .into_iter()
            .map(|cells| cells.map(str::to_string))
            .enumerate()
            .collect();
        assert_eq!(rows, expected, "{program} -sorthsps {sort}");
    }
}

/// The rows of the description table of a database sequence for whose Seq-align id NCBI finds no
/// Bioseq (`pdb|1ABC|` of tests/db_search/kb12i `pv4`, whose lookup gives `pdb|1ABC|A` first),
/// where `-sorthits 1` keeps it apart from that other hit, whose id matches its own: the three
/// rows are those of NCBI's table (row `db.kb12i.blastp.pv4.f0s1` of tests/db_search_manifest).
/// The sort that joins the two is `kb12i` of
/// `the_rows_of_hits_joined_by_id_are_those_of_ncbis_table`.
#[test]
fn the_rows_of_an_empty_handle_that_the_sort_keeps_apart_are_its_own() {
    let case = DatabaseCase {
        program: Program::Blastp,
        query: "db_search/kb12i/pq.faa",
        db: "db_search/kb12i/pv4",
        options: &["-sorthits", "1"],
    };
    let (_, records, search) = case.read();
    let db = engine_tests(case.db);
    let outcome = run_collect(
        &search,
        Inputs::database(&records, &db).subject_rows(true),
        &["6 qseqid evalue"],
    )
    .unwrap();
    let mut rows: Vec<(String, String)> = outcome
        .queries()
        .flat_map(|query| query.subjects().collect::<Vec<_>>())
        .map(|subject| {
            let row = outcome.subject_row(&subject).unwrap().text();
            (row.total_score, row.query_cover)
        })
        .collect();
    rows.sort();
    let cells = |total: &str, cover: &str| (total.to_string(), cover.to_string());
    assert_eq!(
        rows,
        [
            cells("267", "47%"),
            cells("267", "47%"),
            cells("372", "61%")
        ]
    );
}

/// The rows of two database sequences that only `-sorthits 2` puts next to each other, and that
/// NCBI's table shows in one row: the copies of JHS00001.1 of `ids/[np]sort_ab`, and
/// `gb|JHT00001|` of `ids/[np]sort_m1`, whose id NCBI finds as `gb|JHT00001.1|`. Each of the two
/// has that row's values, those of NCBI BLAST+ 2.17.0 (rows `db.sortjoin.<program>.sh2.0` and
/// `.m1.sh2.0` of tests/db_search_manifest), in the five programs, beside a table that reads
/// nothing of the subject, an archive and a Seq-annot. BLASTN, BLASTP, BLASTX and TBLASTX have one row for
/// the copies too, but show the two records of `m1` as two hits, each with its own values (NCBI's
/// table of the same search where the three records have ids that do not match).
#[test]
fn the_sequences_that_the_sort_puts_in_one_row_each_have_its_values() {
    let sort = &["-sorthits", "2"];
    for (program, molecule, query) in [
        (Program::Blastn, "n", "db_search/ids/nsort_q.fna"),
        (Program::Blastp, "p", "db_search/ids/psort_q.faa"),
        (Program::Blastx, "p", "db_search/ids/nsort_q.fna"),
        (Program::Tblastn, "n", "db_search/ids/psort_q.faa"),
        (Program::Tblastx, "n", "db_search/ids/nsort_q.fna"),
    ] {
        for (db, row, joined) in [("ab", "", "JHS00001.1"), ("m1", ".m1", "JHT00001.1")] {
            let context = format!("{program} {db}");
            let report = format!("fixtures/db_search/db.sortjoin.{program}{row}.sh2.0.out");
            let report = std::fs::read_to_string(engine_tests(&report)).unwrap();
            let mut expected = Vec::new();
            for [name, cells @ ..] in table_rows(&report).concat() {
                // The tables of BLASTN's, BLASTP's, BLASTX's and TBLASTX's `m1` have a row for each of
                // the two.
                let own = matches!(
                    program,
                    Program::Blastn | Program::Blastp | Program::Blastx | Program::Tblastx
                ) && db == "m1";
                if name == joined && !own {
                    expected.push(cells.clone());
                }
                expected.push(cells);
            }
            expected.sort();
            let bytes = std::fs::read(engine_tests(query)).unwrap();
            let search = validate(program, sort).unwrap();
            let (records, _) = read_inputs(&search, &bytes, b"").unwrap();
            let db = engine_tests(&format!("db_search/ids/{molecule}sort_{db}"));
            for formats in [["6 qseqid evalue"], ["11"], ["8"]] {
                let inputs = Inputs::database(&records, &db).subject_rows(true);
                let outcome = run_collect(&search, inputs, &formats)
                    .unwrap_or_else(|error| panic!("{context} {formats:?}: {error}"));
                let mut rows: Vec<[String; 5]> = outcome
                    .queries()
                    .flat_map(|query| query.subjects().collect::<Vec<_>>())
                    .map(|subject| table_cells(outcome.subject_row(&subject).unwrap()))
                    .collect();
                rows.sort();
                assert_eq!(rows, expected, "{context} {formats:?}");
            }
        }
    }
}

/// The searches of one record as a query and as a subject under `-parse_deflines` in the
/// query-anchored formats, and in the pairwise format (`-outfmt 0`) of the first gap row (rows of
/// `tests/db_search_manifest`:
/// `db.of1.tx.self.ql.f1` and `.mts1.f1`, `db.of1.tx.throw.si.f1`, `.si.b1.f2` and `.il.f4`,
/// `db.of1.bn.selfrc.f1`, `db.of1.bn.selfrc.lc.f3`, `db.of1.bp.self1.f1` to `.f4`; and a record
/// with a gap line and one of its defline and letters, which NCBI's reader makes one record:
/// `tests/outfmt0_manifest.tsv` `pd.self.gap.tblastx.0`, `.1`, `.s.1` and `.s.4` (line RG-XT item
/// X7-6e), `db.of1.tx.gap.l2.f1` and `db.of1.bn.gap.f1`): the program, the query and the subject
/// files under `tests`, the options and the formats.
type OneRecordRow = (
    Program,
    &'static str,
    &'static str,
    &'static [&'static str],
    &'static [&'static str],
);
const ONE_RECORD_ROWS: &[OneRecordRow] = &[
    (
        Program::Blastp,
        "db_search/of1/selfseg3.fa",
        "db_search/of1/selfseg3.fa",
        &["-parse_deflines", "-seg", "yes"],
        &["1", "2", "3", "4"],
    ),
    (
        Program::Tblastx,
        "db_search/of1/txself.fa",
        "db_search/of1/txself.fa",
        &["-parse_deflines"],
        &["1", "4"],
    ),
    (
        Program::Tblastx,
        "db_search/of1/txself.fa",
        "db_search/of1/txself.fa",
        &["-parse_deflines", "-query_loc", "1-150"],
        &["1"],
    ),
    (
        Program::Tblastx,
        "db_search/of1/txselfq.fa",
        "db_search/of1/txselfs3.fa",
        &["-parse_deflines", "-seg", "no"],
        &["1"],
    ),
    (
        Program::Blastn,
        "db_search/of1/bselfrc.fa",
        "db_search/of1/bselfrc.fa",
        &["-task", "blastn", "-parse_deflines"],
        &["1"],
    ),
    (
        Program::Blastn,
        "db_search/of1/bselfrc.fa",
        "db_search/of1/bselfrc.fa",
        &["-task", "blastn", "-parse_deflines", "-lcase_masking"],
        &["3"],
    ),
    (
        Program::Blastp,
        "db_search/of1/self1.fa",
        "db_search/of1/self1.fa",
        &[
            "-parse_deflines",
            "-query_loc",
            "1-48",
            "-subject_loc",
            "49-223",
            "-comp_based_stats",
            "0",
        ],
        &["1", "2", "3", "4"],
    ),
    // A query with a gap line (`>?20`) and a subject of its defline with the gap written as its
    // run of `N`, the other way round, and with its gap lines in other places: one record.
    (
        Program::Tblastx,
        "fasta/outfmt0/pd_self_gap_n.fna",
        "fasta/outfmt0/pd_self_gap_ns.fna",
        &["-parse_deflines"],
        &["0", "1"],
    ),
    (
        Program::Tblastx,
        "fasta/outfmt0/pd_self_gap_ns.fna",
        "fasta/outfmt0/pd_self_gap_n.fna",
        &["-parse_deflines"],
        &["1", "4"],
    ),
    (
        Program::Tblastx,
        "db_search/of1/txrep2.fa",
        "db_search/of1/txrep2.fa",
        &[
            "-parse_deflines",
            "-query_loc",
            "1-300",
            "-subject_loc",
            "301-600",
        ],
        &["1"],
    ),
    (
        Program::Tblastx,
        "db_search/of1/txrep2b.fa",
        "db_search/of1/txrep2.fa",
        &["-parse_deflines", "-subject_loc", "301-600"],
        &["3"],
    ),
    (
        Program::Tblastx,
        "db_search/of1/txmg0.fa",
        "db_search/of1/txmg0s.fa",
        &["-parse_deflines", "-seg", "no", "-subject_loc", "154-303"],
        &["4"],
    ),
    (
        Program::Tblastx,
        "db_search/of1/txgapq.fa",
        "db_search/of1/txgapq2.fa",
        &["-parse_deflines"],
        &["1"],
    ),
    (
        Program::Blastn,
        "db_search/of1/txgapq.fa",
        "db_search/of1/txgapn.fa",
        &["-task", "blastn", "-parse_deflines"],
        &["1"],
    ),
];

/// Line RG-XT item lib-two-read-tx-anchored: one record read as a query by one `read_inputs` call
/// and as a subject by another is one record with it, as in one reading of both (before: only a
/// reading of both marked it, `BelievedIds::shared`, so the query-anchored formats wrote the
/// subject's rows apart from the query's, and wrote the section that NCBI BLAST+ aborts on): the
/// command line's reports (`ONE_RECORD_ROWS`). TBLASTX's and BLASTP's have the subject's rows apart
/// from the query's in every reading (line RG-ID E1 and E5), BLASTP's also in the section that NCBI
/// aborts on (`selfseg3.fa`).
#[test]
fn one_record_of_two_readings_is_one_record_as_in_one_reading() {
    let input = |name: &str| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join(name)
    };
    for &(program, query, subject, options, formats) in ONE_RECORD_ROWS {
        let (query_path, subject_path) = (input(query), input(subject));
        let (query_bytes, subject_bytes) = (
            std::fs::read(&query_path).unwrap(),
            std::fs::read(&subject_path).unwrap(),
        );
        let search = validate(program, options).unwrap();
        let names = (query_path.to_str().unwrap(), subject_path.to_str().unwrap());
        let (queries, _) = read_inputs(&search, &query_bytes, b"").unwrap();
        let (_, subjects) = read_inputs(&search, b"", &subject_bytes).unwrap();
        let two = Inputs::new(&queries, &subjects).named(names.0, names.1);
        let case = Case {
            program,
            query: "",
            subject: "",
            options,
            formats: &[],
        };
        for &outfmt in formats {
            let context = format!("{program} {query} {options:?} -outfmt {outfmt}");
            let (bytes, _) = cli(&case, &query_path, &subject_path, outfmt);
            let outcome = run_collect(&search, two, &[outfmt])
                .unwrap_or_else(|error| panic!("{context}: {error}"));
            assert!(
                outcome.reports[0].bytes == bytes,
                "{context}\n--- two readings\n{}\n--- cli\n{}",
                String::from_utf8_lossy(&outcome.reports[0].bytes),
                String::from_utf8_lossy(&bytes)
            );
        }
    }
}

/// Line RG-XT item lib-two-read-tx-anchored: a record read as a query by one `read_inputs` call and as
/// a subject by another is one record with it in the query-anchored reports of its batch (TBLASTX
/// `-outfmt 1`, as row `db.of1.tx.self.b1.f1`), also where the subjects have the id of a query of a later
/// batch with other contents. TBLASTX refuses no such query (its hits are their own records, line RG-ID
/// E1; before, the refusal ended the search in that batch), so every batch's report is the command
/// line's. The batches: the record and four queries of other letters fill NCBI's first query batch of
/// TBLASTX (10002 letters); the second holds a fifth one and the query `kfound`.
#[test]
fn a_record_of_two_readings_is_one_record_beside_a_query_of_a_subjects_id() {
    let directory = TempPath::keep_on_failure(temp_path("two_readings_mark_end"));
    std::fs::create_dir_all(&directory).unwrap();
    let record = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/of1/txself.fa");
    let record = std::fs::read(record).unwrap();
    // A record `name` of `length` letters of `ACGT`, the same for the same `seed`, 60 a line.
    let record_of = |name: &str, seed: u64, length: usize| -> Vec<u8> {
        let mut state = seed;
        let letters: Vec<u8> = (0..length)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[((state >> 33) % 4) as usize]
            })
            .collect();
        let mut text = format!(">{name}\n").into_bytes();
        for line in letters.chunks(60) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
        text
    };
    let mut before = record.clone();
    for (index, seed) in [3, 5, 7, 11, 19].into_iter().enumerate() {
        before.extend(record_of(
            &format!("lcl|fill{index} other letters"),
            seed,
            3000,
        ));
    }
    let subject = [record, record_of("lcl|kfound a subject", 13, 300)].concat();
    let query = [before, record_of("lcl|kfound a query", 17, 300)].concat();
    let (query_path, subject_path) = (directory.join("q.fa"), directory.join("s.fa"));
    std::fs::write(&query_path, &query).unwrap();
    std::fs::write(&subject_path, &subject).unwrap();
    let names = (query_path.to_str().unwrap(), subject_path.to_str().unwrap());
    let words = [
        "-query",
        names.0,
        "-subject",
        names.1,
        "-parse_deflines",
        "-outfmt",
        "1",
    ];
    let cli = cli_output("tblastx", &words);
    let stderr = String::from_utf8_lossy(&cli.stderr);
    assert!(cli.status.success(), "{stderr}");
    let title = b"self record with repeats on both strands";
    assert!(
        cli.stdout
            .windows(title.len())
            .any(|window| window == title),
        "the record's report in the first batch: {stderr}"
    );
    let search = validate(Program::Tblastx, &["-parse_deflines"]).unwrap();
    let (queries, _) = read_inputs(&search, &query, b"").unwrap();
    let (_, subjects) = read_inputs(&search, b"", &subject).unwrap();
    let two = Inputs::new(&queries, &subjects).named(names.0, names.1);
    let (mut written, mut diagnostics) = (Vec::new(), Vec::new());
    run(&search, two, &mut [("1", &mut written)], &mut diagnostics).unwrap();
    assert!(
        written == cli.stdout,
        "--- two readings\n{}\n--- cli\n{}",
        String::from_utf8_lossy(&written),
        String::from_utf8_lossy(&cli.stdout)
    );
}

/// A search whose queries' search messages are compared with the command line's.
struct MessageCase<'a> {
    program: Program,
    options: &'a [&'a str],
    query: &'a str,
    /// FASTA records (`-subject`), or a database (`-db`).
    subject: Result<&'a str, &'a str>,
    /// How the command line names each query record in its warnings.
    labels: &'a [&'a str],
}

/// The calls of a search of one round, by their formats; each gives the same messages.
const MESSAGE_CALLS: &[&[&str]] = &[&["6"], &["5"], &["11"], &["5", "6"], &["6", "5"]];

/// `messages` as the command line's warnings write them, one text per query and round that has
/// some: the query, and each message with a space after it.
fn message_texts(messages: &[QueryMessage]) -> Vec<(usize, String)> {
    messages
        .chunk_by(|a, b| (a.q_idx, a.round) == (b.q_idx, b.round))
        .map(|of_one| {
            let texts = of_one.iter().map(|message| format!("{} ", message.text));
            (of_one[0].q_idx, texts.collect())
        })
        .collect()
}

/// The queries' warnings in the standard error `stderr` of `losat <program>`: those that name one
/// of `labels`.
fn query_warnings(program: Program, stderr: &[u8], labels: &[&str]) -> Vec<String> {
    let starts: Vec<String> = labels
        .iter()
        .map(|label| format!("Warning: [{}] {label}: ", program.name()))
        .collect();
    String::from_utf8(stderr.to_vec())
        .unwrap()
        .lines()
        .filter(|line| starts.iter().any(|start| line.starts_with(start)))
        .map(str::to_owned)
        .collect()
}

/// The queries' messages in a structured report, without NCBI's `No hits found`, which XML2 and
/// JSON write a second time, on a line of its own, for a query of a batch that is not searched.
fn structured_messages(report: &[u8]) -> Vec<String> {
    let report = String::from_utf8(report.to_vec()).unwrap();
    report
        .lines()
        .filter_map(|line| {
            let line = line.trim_start();
            ["<Iteration_message>", "<message>", "\"message\": \""]
                .iter()
                .find_map(|start| line.strip_prefix(start))
        })
        .map(|text| {
            ["</Iteration_message>", "</message>", "\"", "\","]
                .iter()
                .find_map(|end| text.strip_suffix(end))
                .unwrap()
        })
        .filter(|&text| text != "No hits found")
        .map(|text| {
            [" \\u000ANo hits found", " &#xa;No hits found"]
                .iter()
                .find_map(|second| text.strip_suffix(second))
                .unwrap_or(text)
        })
        .map(|text| text.strip_suffix(" No hits found").unwrap_or(text))
        .map(str::to_owned)
        .collect()
}

impl MessageCase<'_> {
    /// Checks the messages of the library's calls `calls` against the command line's warnings of
    /// outfmt 6 and, where `structured`, its reports of outfmt 5, 14, 15 and 16; and the lookup
    /// of a query's and a round's messages. Returns the first call's outcome.
    fn check(&self, calls: &[&[&str]], structured: bool) -> Outcome {
        let context = format!("{} {:?}", self.program, self.options);
        let directory = temp_path("query_messages");
        std::fs::create_dir_all(&directory).unwrap();
        let query_path = directory.join("query.fa");
        std::fs::write(&query_path, self.query).unwrap();
        let subject_path = directory.join("subject.fa");
        let (records, subject, words) = match self.subject {
            Ok(records) => {
                std::fs::write(&subject_path, records).unwrap();
                (
                    records,
                    subject_path.to_str().unwrap().to_owned(),
                    "-subject",
                )
            }
            Err(database) => ("", engine_tests(database), "-db"),
        };
        let query_name = query_path.to_str().unwrap();
        let search = validate(self.program, self.options).unwrap();
        let (queries, subjects) =
            read_inputs(&search, self.query.as_bytes(), records.as_bytes()).unwrap();
        assert_eq!(queries.len(), self.labels.len(), "{context}");
        let inputs = match self.subject {
            Ok(_) => Inputs::new(&queries, &subjects).named(query_name, &subject),
            Err(_) => Inputs::database(&queries, &subject).named(query_name, "ignored"),
        };
        let cli = |outfmt: &str, extra: &[&str]| {
            let output = cli_output(
                self.program.name(),
                &[
                    &["-query", query_name, words, &subject, "-outfmt", outfmt][..],
                    self.options,
                    extra,
                ]
                .concat(),
            );
            assert!(output.status.success(), "{context} -outfmt {outfmt}");
            output
        };
        let mut first: Option<Outcome> = None;
        for formats in calls {
            let outcome = run_collect(&search, inputs, formats)
                .unwrap_or_else(|error| panic!("{context} {formats:?}: {error}"));
            match &first {
                Some(first) => assert_eq!(
                    outcome.query_messages, first.query_messages,
                    "{context} {formats:?}"
                ),
                None => first = Some(outcome),
            }
        }
        let outcome = first.unwrap();
        let texts = message_texts(&outcome.query_messages);
        // The command line's warnings of the queries, whole lines in their order.
        let stderr = cli("6", &[]).stderr;
        let warnings: Vec<String> = texts
            .iter()
            .map(|(query, text)| {
                let label = self.labels[*query];
                format!("Warning: [{}] {label}: {text}", self.program.name())
            })
            .collect();
        assert_eq!(
            warnings,
            query_warnings(self.program, &stderr, self.labels),
            "{context}: the warnings"
        );
        if structured {
            let expected: Vec<String> = texts
                .iter()
                .map(|(query, text)| {
                    let label = self.labels[*query];
                    format!("{label}:  {label}: {text}")
                })
                .collect();
            for outfmt in ["5", "15", "16"] {
                let report = cli(outfmt, &[]).stdout;
                assert_eq!(
                    expected,
                    structured_messages(&report),
                    "{context} -outfmt {outfmt}"
                );
            }
            // One file per query.
            let out = directory.join("report.xml");
            cli("14", &["-out", out.to_str().unwrap()]);
            let mut files = Vec::new();
            for at in 1.. {
                match std::fs::read(directory.join(format!("report_{at}.xml"))) {
                    Ok(bytes) => files.extend(structured_messages(&bytes)),
                    Err(_) => break,
                }
            }
            assert_eq!(expected, files, "{context} -outfmt 14");
        }
        // Each query's and each round's messages.
        for query in outcome.queries() {
            let of_query: Vec<&QueryMessage> = outcome
                .query_messages
                .iter()
                .filter(|message| message.q_idx == query.q_idx)
                .collect();
            let found: Vec<&QueryMessage> = outcome.messages_of(&query).iter().collect();
            assert_eq!(found, of_query, "{context}: query {}", query.q_idx);
            for round in query.rounds() {
                let of_round: Vec<&QueryMessage> = of_query
                    .iter()
                    .copied()
                    .filter(|message| Some(message.round) == round.round)
                    .collect();
                let found: Vec<&QueryMessage> = outcome.messages_of(&round).iter().collect();
                assert_eq!(found, of_round, "{context}: {:?}", round.round);
            }
        }
        assert!(outcome
            .query_messages
            .iter()
            .all(|message| message.severity == MessageSeverity::Warning));
        std::fs::remove_dir_all(&directory).unwrap();
        outcome
    }

    /// The batches' messages and diagnostics, one batch after the other, against those of `whole`
    /// (its first format a tabular one), and how many batches there are.
    fn check_batches(&self, whole: &Outcome) -> usize {
        let context = format!("{} {:?}", self.program, self.options);
        let search = validate(self.program, self.options).unwrap();
        let records = self.subject.unwrap_or("");
        let (queries, subjects) =
            read_inputs(&search, self.query.as_bytes(), records.as_bytes()).unwrap();
        let database = self.subject.err().map(engine_tests);
        let inputs = match &database {
            Some(database) => Inputs::database(&queries, database),
            None => Inputs::new(&queries, &subjects),
        };
        let (mut messages, mut diagnostics) = (Vec::new(), Vec::new());
        let mut count = 0;
        for batch in run_batches(&search, inputs).unwrap() {
            let batch = batch.unwrap();
            for query in batch.queries() {
                let of_whole = outcome_messages(whole, query.q_idx);
                assert_eq!(batch.messages_of(&query), of_whole, "{context}");
            }
            messages.extend(batch.query_messages);
            diagnostics.extend(batch.diagnostics);
            count += 1;
        }
        assert_eq!(messages, whole.query_messages, "{context}: the batches");
        assert_eq!(
            String::from_utf8_lossy(&diagnostics),
            String::from_utf8_lossy(&whole.diagnostics),
            "{context}: the batches' diagnostics"
        );
        count
    }
}

/// The messages of query `q_idx` of `outcome`, of all its rounds.
fn outcome_messages(outcome: &Outcome, q_idx: usize) -> &[QueryMessage] {
    outcome.messages_of(&outcome.query(q_idx).unwrap())
}

/// The queries that have messages, each with the number of them.
fn message_counts(outcome: &Outcome) -> Vec<(usize, usize)> {
    outcome
        .query_messages
        .chunk_by(|a, b| a.q_idx == b.q_idx)
        .map(|of_one| (of_one[0].q_idx, of_one.len()))
        .collect()
}

/// The subject records of a program's search in the tests of the messages.
fn message_subject(program: Program) -> String {
    format!(">s1 s\n{}\n", letters_of(program, Role::Subject))
}

/// Letters of an unknown residue or base for `program`'s query.
fn unknown_letters(program: Program, count: usize) -> String {
    match program {
        Program::Blastp | Program::Psiblast | Program::Tblastn => "X".repeat(count),
        _ => "N".repeat(count),
    }
}

/// The programs whose queries are proteins.
fn has_protein_query(program: Program) -> bool {
    matches!(
        program,
        Program::Blastp | Program::Psiblast | Program::Tblastn
    )
}

// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_types.hpp:212-249
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:257-293
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452
/// The messages of the queries (LIB-API item 6) are the texts of the command line's warnings and
/// of its structured reports, for each program: of a query without a valid letter, one without
/// letters and one whose `O` the search replaces. The statistics tell the query that was searched
/// from the one that was not. A translated query of `N` beside a valid one was not searched
/// either, and NCBI has no message for it.
#[test]
fn the_messages_of_the_queries_are_the_command_lines() {
    for program in [
        Program::Blastn,
        Program::Blastp,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
    ] {
        let letters = letters_of(program, Role::Query);
        let unknown = unknown_letters(program, 60);
        let protein = has_protein_query(program);
        let mut query = format!(">r0 a\n{letters}\n>r1 b\n{unknown}\n>r2 c\n>r3 d\n{letters}\n");
        let mut labels = vec![
            "Query_1 r0 a",
            "Query_2 r1 b",
            "Query_3 r2 c",
            "Query_4 r3 d",
        ];
        if protein {
            query.push_str(&format!(">r4 e\nO{letters}o\n"));
            labels.push("Query_5 r4 e");
        }
        let subject = message_subject(program);
        let case = MessageCase {
            program,
            options: &[],
            query: &query,
            subject: Ok(&subject),
            labels: &labels,
        };
        let outcome = case.check(MESSAGE_CALLS, true);
        let expected: &[(usize, usize)] = match program {
            Program::Blastn => &[(1, 1), (2, 1)],
            Program::Blastx | Program::Tblastx => &[(2, 1)],
            _ => &[(1, 1), (2, 1), (4, 1)],
        };
        assert_eq!(message_counts(&outcome), expected, "{program}");
        let searched: Vec<bool> = outcome.query_stats.iter().map(Option::is_some).collect();
        let expected: &[bool] = match protein {
            true => &[true, false, false, true, true],
            false => &[true, false, false, true],
        };
        assert_eq!(searched, expected, "{program}");
        if protein {
            let last = outcome.query_messages.last().unwrap();
            assert!(last.text.ends_with(" 0, 67"), "{program}: {}", last.text);
        }
        assert_eq!(case.check_batches(&outcome), 1, "{program}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:197-221
/// A translated query without a valid frame, of two letters or masked whole by SEG, has no
/// statistics; beside a valid query it has no message either, and alone in its batch it has one
/// (NCBI BLAST+ 2.17.0, probe of 2026-12-30).
#[test]
fn a_translated_query_without_a_valid_frame_has_a_message_only_in_a_batch_not_searched() {
    let repeat = "CAG".repeat(40);
    for program in [Program::Blastx, Program::Tblastx] {
        let letters = letters_of(program, Role::Query);
        let subject = message_subject(program);
        let query = format!(">r0 a\n{letters}\n>r1 b\nAC\n>r2 c\n{repeat}\n");
        let beside = MessageCase {
            program,
            options: &[],
            query: &query,
            subject: Ok(&subject),
            labels: &["Query_1 r0 a", "Query_2 r1 b", "Query_3 r2 c"],
        };
        let outcome = beside.check(MESSAGE_CALLS, true);
        assert!(outcome.query_messages.is_empty(), "{program}");
        let searched: Vec<bool> = outcome.query_stats.iter().map(Option::is_some).collect();
        assert_eq!(searched, [true, false, false], "{program}");
        for letters in ["AC", &repeat] {
            let query = format!(">r1 b\n{letters}\n");
            let alone = MessageCase {
                query: &query,
                labels: &["Query_1 r1 b"],
                ..beside
            };
            let outcome = alone.check(MESSAGE_CALLS, true);
            assert_eq!(message_counts(&outcome), [(0, 1)], "{program} {letters}");
            assert_eq!(outcome.query_stats, [None], "{program} {letters}");
        }
    }
}

/// The message of the IDENTITY matrix belongs to the queries of the first batch, and stands beside
/// a query's own.
#[test]
fn the_identity_matrix_gives_a_message_to_the_first_batch_only() {
    for (program, letters) in [(Program::Blastp, 10_000), (Program::Tblastn, 20_000)] {
        // No hits: a subject of other letters.
        let long: String = "ACDEFGHIKLMNPQRSTVWY"
            .chars()
            .cycle()
            .take(letters)
            .collect();
        let query = format!(">r0 a\n{long}O\n>r1 b\n{PROTEIN}\n>r2 c\nO{PROTEIN}\n");
        let subject = message_subject(program);
        let case = MessageCase {
            program,
            options: &["-matrix", "IDENTITY", "-evalue", "1e-10"],
            query: &query,
            subject: Ok(&subject),
            labels: &["Query_1 r0 a", "Query_2 r1 b", "Query_3 r2 c"],
        };
        let outcome = case.check(&[&["6"], &["5"], &["5", "6"], &["6", "5"]], true);
        assert_eq!(message_counts(&outcome), [(0, 2), (2, 1)], "{program}");
        assert_eq!(case.check_batches(&outcome), 2, "{program}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:458-460
/// `-query_loc`: a record that the range starts past has neither statistics nor messages; one that
/// ends where the range starts is searched without letters and has a message. The messages count
/// the records of the inputs.
#[test]
fn a_record_that_query_loc_skips_has_no_message() {
    for program in [
        Program::Blastn,
        Program::Blastp,
        Program::Blastx,
        Program::Tblastn,
        Program::Tblastx,
    ] {
        let letters = letters_of(program, Role::Query);
        let query = format!(
            ">r0 a\n{}\n>r1 b\n{letters}\n>r2 c\n{}\n",
            &letters[..10],
            &letters[..20]
        );
        let subject = message_subject(program);
        let case = MessageCase {
            program,
            options: &["-query_loc", "21-60"],
            query: &query,
            subject: Ok(&subject),
            labels: &["Query_1 r0 a", "Query_2 r1 b", "Query_3 r2 c"],
        };
        let outcome = case.check(MESSAGE_CALLS, true);
        assert_eq!(message_counts(&outcome), [(2, 1)], "{program}");
        let searched: Vec<bool> = outcome.query_stats.iter().map(Option::is_some).collect();
        assert_eq!(searched, [false, true, false], "{program}");
        assert_eq!(case.check_batches(&outcome), 1, "{program}");
    }
}

/// An id list that leaves a database without a sequence gives every query a message.
#[test]
fn a_database_emptied_by_an_id_list_gives_each_query_a_message() {
    let list = temp_path("query_messages_ids.txt");
    std::fs::write(&list, "zz\n").unwrap();
    let options = ["-seqidlist", list.to_str().unwrap()];
    for (program, db) in [
        (Program::Blastn, "db_search/bptg/na"),
        (Program::Blastp, "db_search/taxfilter/tfp"),
        (Program::Blastx, "db_search/taxfilter/tfp"),
        (Program::Psiblast, "db_search/taxfilter/tfp"),
        (Program::Tblastn, "db_search/bptg/na"),
        (Program::Tblastx, "db_search/bptg/na"),
    ] {
        let letters = letters_of(program, Role::Query);
        let query = format!(">r0 a\n{letters}\n>r1 b\n{letters}\n");
        let case = MessageCase {
            program,
            options: &options,
            query: &query,
            subject: Err(db),
            labels: &["Query_1 r0 a", "Query_2 r1 b"],
        };
        let rounds = program == Program::Psiblast;
        let calls = match rounds {
            true => &[&["6"][..], &["0"]][..],
            false => MESSAGE_CALLS,
        };
        let outcome = case.check(calls, !rounds);
        assert_eq!(message_counts(&outcome), [(0, 1), (1, 1)], "{program}");
        assert_eq!(
            outcome.query_messages[0].text, outcome.query_messages[1].text,
            "{program}"
        );
        // psiblast reads one query per batch.
        let batches = if rounds { 2 } else { 1 };
        assert_eq!(case.check_batches(&outcome), batches, "{program}");
    }
    std::fs::remove_file(&list).unwrap();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:179-207
/// A PSSM query (`-in_pssm`) has the messages of its warning: psiblast's of its set-up too, which
/// NCBI's tblastn does not write (NCBI BLAST+ 2.17.0, probe of 2026-12-30: `ps4_tk_zr` with each
/// `-comp_based_stats`); an `O` of the PSSM's query has one in tblastn.
#[test]
fn a_pssm_query_has_the_messages_of_its_warning() {
    let directory = temp_path("query_messages_pssm");
    std::fs::create_dir_all(&directory).unwrap();
    let case = |program, pssm, subject| PssmCase {
        program,
        pssm,
        subject,
        database: false,
        options: &[],
    };
    for (case, count) in [
        (
            case(
                Program::Psiblast,
                "fixtures/pssm/ps4_tk_zr.asn.gz",
                "fasta/PajaWSV.faa",
            ),
            2,
        ),
        (
            case(
                Program::Tblastn,
                "fixtures/pssm/ps4_tk_zr.asn.gz",
                "db_search/tslice.fna",
            ),
            0,
        ),
        (
            case(
                Program::Tblastn,
                "fixtures/pssm/ps4_rnd_localidO.asn.gz",
                "db_search/tslice.fna",
            ),
            1,
        ),
    ] {
        let context = format!("{} {}", case.program, case.pssm);
        let pssm = case.file(&directory);
        let subject = engine_tests(case.subject);
        let records = std::fs::read(&subject).unwrap();
        let subjects = read_fasta(case.program, Role::Subject, &records).unwrap();
        let search = validate(case.program, case.options).unwrap();
        let inputs = Inputs::pssm(&pssm, &subjects).named("ignored", &subject);
        let outcome = run_collect(&search, inputs, &["6"]).unwrap();
        assert_eq!(outcome.query_messages.len(), count, "{context}");
        let (_, stderr) = case.cli(&pssm, &[], "6");
        let stderr = String::from_utf8(stderr).unwrap();
        // The one query's warning: its label (the PSSM's id and title), then the messages.
        let texts = message_texts(&outcome.query_messages);
        match texts.as_slice() {
            [] => assert_eq!(stderr, "", "{context}"),
            [(0, text)] => assert!(
                stderr.lines().count() == 1 && stderr.ends_with(&format!(": {text}\n")),
                "{context}: {text}\n{stderr}"
            ),
            other => panic!("{context}: {other:?}"),
        }
        let again = run_collect(&search, inputs, &["0", "6"]).unwrap();
        assert_eq!(again.query_messages, outcome.query_messages, "{context}");
        let batches: Vec<_> = run_batches(&search, inputs)
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert_eq!(batches.len(), 1, "{context}");
        assert_eq!(
            batches[0].query_messages, outcome.query_messages,
            "{context}"
        );
    }
    std::fs::remove_dir_all(&directory).unwrap();
}

/// psiblast's rounds: a query has its messages again in each round, as the command line warns.
#[test]
fn each_round_of_psiblast_has_the_messages_of_its_query() {
    let bytes = std::fs::read(fixture("outfmt0/e2e_many_query.faa")).unwrap();
    let text = String::from_utf8(bytes).unwrap();
    let records: Vec<&str> = text.split_inclusive('>').collect();
    // The first record with an O for its first letter, then the record as it is.
    let record = records[1].trim_end_matches('>');
    let letters: String = record.lines().skip(1).collect();
    let query = format!(">r0 a\nO{}\n>r1 b\n{letters}\n", &letters[1..]);
    let subject = std::fs::read_to_string(fixture("outfmt0/e2e_many_subject.faa")).unwrap();
    let case = MessageCase {
        program: Program::Psiblast,
        options: &["-num_iterations", "3"],
        query: &query,
        subject: Ok(&subject),
        labels: &["Query_1 r0 a", "Query_2 r1 b"],
    };
    let outcome = case.check(&[&["6"], &["0"], &["0", "6"]], false);
    // The places of the messages that hold `words`.
    let places = |words: &str| -> Vec<(usize, u32)> {
        let of_words = outcome
            .query_messages
            .iter()
            .filter(|message| message.text.contains(words));
        of_words
            .map(|message| (message.q_idx, message.round))
            .collect()
    };
    let rounds = |query: usize, first: u32| {
        let last = outcome.rounds[query].stats.len() as u32;
        (first..=last).map(move |round| (query, round))
    };
    assert!(rounds(0, 2).count() > 0, "rounds of the first query");
    assert_eq!(
        places("One or more O characters"),
        rounds(0, 1).collect::<Vec<_>>()
    );
    // A later round searches with a PSSM, whose set-up has a message for each query.
    assert_eq!(
        places("not supported with PSSMs"),
        rounds(0, 2).chain(rounds(1, 2)).collect::<Vec<_>>()
    );
    assert_eq!(case.check_batches(&outcome), 2);
}

/// The pattern round of a `-phi_pattern` search writes a query's messages in its report and not in
/// the diagnostics; the messages are the query's all the same. The later rounds are no pattern
/// searches: they write theirs in the diagnostics.
#[test]
fn a_phi_pattern_query_has_the_messages_of_its_report() {
    let text = std::fs::read_to_string(engine_tests("db_search/aliaskeys/q_hba_long.faa")).unwrap();
    let letters: String = text
        .split('>')
        .nth(1)
        .unwrap()
        .lines()
        .skip(1)
        .collect::<String>();
    let query = format!(">r0 a\n{}O\n", &letters[..letters.len() - 1]);
    let pattern = std::fs::read(engine_tests("fixtures/phi/gkvg.pat")).unwrap();
    let db = engine_tests("db_search/taxfilter/tfp");
    let search = validate(Program::Psiblast, &[]).unwrap();
    let (queries, _) = read_inputs(&search, query.as_bytes(), b"").unwrap();
    let inputs = Inputs::database(&queries, &db).phi_pattern(&pattern);
    let outcome = run_collect(&search, inputs, &["0"]).unwrap();
    assert!(!outcome.hsps.is_empty());
    let texts = message_texts(&outcome.query_messages);
    let [(0, text)] = texts.as_slice() else {
        panic!("one query's messages: {texts:?}");
    };
    let report = String::from_utf8_lossy(&outcome.reports[0].bytes);
    let one_line = |text: &str| text.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(
        one_line(&report).contains(&one_line(text)),
        "{text}\n{report}"
    );
    assert!(!String::from_utf8_lossy(&outcome.diagnostics).contains(text.trim_end()));
    let tabular = run_collect(&search, inputs, &["6"]).unwrap();
    assert_eq!(tabular.query_messages, outcome.query_messages);
    assert!(
        one_line(&String::from_utf8_lossy(&tabular.reports[0].bytes)).contains(&one_line(text))
    );
    let search = validate(Program::Psiblast, &["-num_iterations", "2"]).unwrap();
    for formats in [&["0"][..], &["6"]] {
        let rounds = run_collect(&search, inputs, formats).unwrap();
        let (first, later): (Vec<QueryMessage>, Vec<QueryMessage>) =
            (rounds.query_messages.iter().cloned()).partition(|message| message.round == 1);
        assert_eq!(first, outcome.query_messages, "{formats:?}");
        let warnings: Vec<String> = message_texts(&later)
            .into_iter()
            .map(|(_, text)| format!("Warning: [psiblast] Query_1 r0 a: {text}"))
            .collect();
        assert_eq!(warnings.len(), 1, "{formats:?}: one later round");
        assert_eq!(
            warnings,
            query_warnings(Program::Psiblast, &rounds.diagnostics, &["Query_1 r0 a"]),
            "{formats:?}"
        );
    }
}

/// The variable that runs [`a_later_batchs_repeated_id_child`] in its child process.
const REPEATED_ID_CHILD: &str = "LOSAT_TEST_REPEATED_ID_CHILD";

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
/// `-db -parse_deflines`: a query of a later batch that has an earlier query's id is read by its
/// own record in the formats whose scope holds one query batch, and past the end of the earlier
/// record in outfmt 5, whose scope holds the run. The messages are those of the former formats'
/// search, and outfmt 5's where it is the call's only format: the warnings of the command line's
/// outfmt 6, and the messages in its outfmt 5.
#[test]
fn a_later_batchs_repeated_id_has_the_messages_of_the_records_search() {
    run_in_child(
        "a_later_batchs_repeated_id_child",
        &[("BATCH_SIZE", "60"), (REPEATED_ID_CHILD, "1")],
    );
}

/// The run of the test above in its child process; without [`REPEATED_ID_CHILD`] it does nothing.
#[test]
fn a_later_batchs_repeated_id_child() {
    if std::env::var_os(REPEATED_ID_CHILD).is_none() {
        return;
    }
    for (program, options, db) in [
        (
            Program::Blastn,
            &["-parse_deflines", "-dust", "no"][..],
            "db_search/bptg/na",
        ),
        (
            Program::Blastp,
            &["-parse_deflines"],
            "db_search/taxfilter/tfp",
        ),
        (
            Program::Blastx,
            &["-parse_deflines"],
            "db_search/taxfilter/tfp",
        ),
        (Program::Tblastn, &["-parse_deflines"], "db_search/bptg/na"),
        (Program::Tblastx, &["-parse_deflines"], "db_search/bptg/na"),
    ] {
        let letters = letters_of(program, Role::Query);
        // The first record is a batch, the others the next: a batch of the repeat alone would end
        // with NCBI's engine error in outfmt 5.
        let query = format!(
            ">q1 a\n{letters}\n>q2 c\n{}\n>q1 b\n{letters}{letters}\n",
            &letters[..30]
        );
        let query_path = temp_path("repeated_id.q");
        std::fs::write(&query_path, &query).unwrap();
        let db = engine_tests(db);
        let query_name = query_path.to_str().unwrap();
        let cli = |outfmt: &str| {
            let words = ["-query", query_name, "-db", &db, "-outfmt", outfmt];
            let output = cli_output(program.name(), &[&words[..], options].concat());
            assert!(output.status.success(), "{program} -outfmt {outfmt}");
            output
        };
        let search = validate(program, options).unwrap();
        let (queries, _) = read_inputs(&search, query.as_bytes(), b"").unwrap();
        let inputs = Inputs::database(&queries, &db).named(query_name, "ignored");
        let call = |formats: &[&str]| run_collect(&search, inputs, formats).unwrap();
        let tabular = call(&["6"]);
        assert!(tabular.query_messages.is_empty(), "{program}");
        let warnings = query_warnings(program, &cli("6").stderr, &["q1 a", "q1 b"]);
        assert!(warnings.is_empty(), "{program}: {warnings:?}");
        for formats in [["5", "6"], ["6", "5"]] {
            let both = call(&formats);
            assert_eq!(both.query_messages, tabular.query_messages, "{program}");
            assert_eq!(both.query_stats, tabular.query_stats, "{program}");
        }
        let xml = call(&["5"]);
        let texts = message_texts(&xml.query_messages);
        let [(2, text)] = texts.as_slice() else {
            panic!("{program}: the third query's messages: {texts:?}");
        };
        let shown = structured_messages(&cli("5").stdout);
        assert_eq!(shown, [format!("q1 a:  q1 a: {text}")], "{program}");
        std::fs::remove_file(&query_path).unwrap();
    }
}

/// A `-subject` search that throws in the search of its first batch (an ungapped HSP of length 0 at
/// the subject's first letter; the inputs of `cli_smoke.rs`, an O put after the query) has no
/// result of any query: the command line writes no warning of the queries, and the failure has no
/// message.
#[test]
fn a_search_that_throws_has_no_messages() {
    let query = ">q1\nNNYYFHDQPAKTWDMITVPYRPVIRQYEFCFLETFCAQWWAASFSGSHEYFIRCNKFWVP\nHTVFVADAGGSMRWCLEAWLNDSKNLECVEGDMETSDGFO\n";
    let subject = ">s1\nTLFYTYTTNWAVREVYEGEKANDINDQPATYRSVNSFCQLDGSTNFARNLMCHMTEFWCC\nYKKTSQRKEVGQQNLQVMCGPPVVKIDIWYNTEGCMIWCNFCPNPMRNCLHMHYNVSNFS\nTCLDVVKERDELPQ\n";
    let searched: &'static [&'static str] = &["-seg", "no", "-ungapped", "-comp_based_stats", "0"];
    let throws = [
        searched,
        &[
            "-window_size",
            "0",
            "-word_size",
            "3",
            "-threshold",
            "1",
            "-evalue",
            "1e5",
        ],
    ]
    .concat();
    let search = validate(Program::Blastp, searched).unwrap();
    let (queries, subjects) = read_inputs(&search, query.as_bytes(), subject.as_bytes()).unwrap();
    let inputs = Inputs::new(&queries, &subjects);
    let outcome = run_collect(&search, inputs, &["6"]).unwrap();
    assert_eq!(message_counts(&outcome), [(0, 1)], "the O of the query");
    let search = validate(Program::Blastp, &throws).unwrap();
    for formats in [&["6"][..], &["5"], &["0", "6"]] {
        let failed = run_collect_written(&search, inputs, formats).unwrap_err();
        let error = failed.error.to_string();
        let words = "Mapped alignment contains gaps and can not be converted to dense-diag";
        assert!(error.contains(words), "{formats:?}: {error}");
        assert_eq!(failed.query_messages, [], "{formats:?}");
        let diagnostics = String::from_utf8_lossy(&failed.diagnostics);
        assert!(!diagnostics.contains("O characters"), "{diagnostics}");
    }
    let mut batches = run_batches(&search, inputs).unwrap();
    assert!(batches.next().unwrap().is_err());
    assert!(batches.failed_query_messages().is_empty());
}

// NCBI reference (598d8ae6): c++/include/algo/blast/api/blast_types.hpp:295-304
/// `-parse_deflines` queries of one id: the second is read past the first's end, which its messages
/// tell, IDENTITY's between two of them (`parse_deflines_subject.rs` has NCBI's text). BLASTN's
/// search of such a query ends with NCBI's engine error instead where a filter reads the letters
/// (DUST, the default), so it is here without one.
#[test]
fn a_query_of_an_earlier_querys_id_has_the_messages_of_its_read() {
    for (program, options, count) in [
        (Program::Blastp, &["-parse_deflines"][..], 1),
        (
            Program::Blastp,
            &["-parse_deflines", "-matrix", "IDENTITY"],
            3,
        ),
        (
            Program::Tblastn,
            &["-parse_deflines", "-matrix", "IDENTITY"],
            3,
        ),
        (Program::Blastx, &["-parse_deflines"], 1),
        (Program::Tblastx, &["-parse_deflines"], 1),
        (Program::Blastn, &["-parse_deflines", "-dust", "no"], 1),
    ] {
        let letters = letters_of(program, Role::Query);
        let query = format!(">q1 a\n{letters}\n>q1 b\n{letters}{letters}\n");
        let subject = message_subject(program);
        let case = MessageCase {
            program,
            options,
            query: &query,
            subject: Ok(&subject),
            // Both are read by the first one's id.
            labels: &["q1 a", "q1 a"],
        };
        let outcome = case.check(MESSAGE_CALLS, true);
        let of_second = outcome_messages(&outcome, 1).len();
        assert_eq!(of_second, count, "{program} {options:?}");
        case.check_batches(&outcome);
    }
}

/// The messages of the queries before a failure: a record of the second batch that the reader
/// refuses ends the call and the batches, and the first batch's query, which has no valid letter,
/// keeps its message, as the command line's warning is written.
#[test]
fn a_call_that_fails_keeps_the_messages_given_before_the_error() {
    let query = format!(">r0 a\n{}\n>bad\nACGTAC%%%%\n", "X".repeat(10_000));
    let subject = message_subject(Program::Blastp);
    let search = validate(Program::Blastp, &[]).unwrap();
    let records = read_input_records(&search, query.as_bytes(), subject.as_bytes()).unwrap();
    let failed = run_collect_written(&search, records.inputs(), &["6"]).unwrap_err();
    let texts = message_texts(&failed.query_messages);
    let [(0, text)] = texts.as_slice() else {
        panic!("the first query's messages: {texts:?} {}", failed.error);
    };
    let warning = format!("Warning: [blastp] Query_1 r0 a: {text}\n");
    let diagnostics = String::from_utf8(failed.diagnostics.clone()).unwrap();
    assert!(diagnostics.contains(&warning), "{diagnostics}");
    // The command line writes the same warning before its error.
    let (query_path, subject_path) = (temp_path("failed.q"), temp_path("failed.s"));
    std::fs::write(&query_path, &query).unwrap();
    std::fs::write(&subject_path, &subject).unwrap();
    let words = [
        "-query",
        query_path.to_str().unwrap(),
        "-subject",
        subject_path.to_str().unwrap(),
        "-outfmt",
        "6",
    ];
    let output = cli_output("blastp", &words);
    assert!(!output.status.success());
    assert!(String::from_utf8(output.stderr).unwrap().contains(&warning));
    std::fs::remove_file(&query_path).unwrap();
    std::fs::remove_file(&subject_path).unwrap();
    // The batches: the first gives its messages, the step that fails had none.
    let mut batches = run_batches(&search, records.inputs()).unwrap();
    let first = batches.next().unwrap().unwrap();
    assert_eq!(first.query_messages, failed.query_messages);
    assert!(batches.next().unwrap().is_err());
    assert!(batches.failed_query_messages().is_empty());
}

#[path = "library_api/columns.rs"]
mod columns;

#[path = "library_api/batch_state.rs"]
mod batch_state;
