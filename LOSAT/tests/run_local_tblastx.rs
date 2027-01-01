//! The TBLASTX search of `losat::api` (which calls the shared entry `run_local`) writes several
//! output formats from one search. Every format must be byte-identical to the CLI run that
//! requests only that format, the warnings must equal that run's standard error, and the hit
//! records must be the final HSP list. With `-num_threads 2` the native search reduces its
//! results in a collector thread; the result must not change. (Identity of outfmt 0 and 7 with
//! NCBI is checked by docs/evidence/losat_web_e2a/check_losat.py over the frozen fixtures;
//! identity with the previous release over the regression manifests by
//! docs/evidence/losat_web_e1a/capture_outputs.py.) The entry's own contract (its observer, its
//! refusals, its errors) is checked in the crate, `LOSAT/src/api/local_blast_tests/tblastx.rs`.

use crate::support::run_local::{self, fixture_sequence, Files, TempFasta};
use crate::support::run_local_bodies::{self as bodies, cli_format};
use crate::support::{losat, LosatCommand};
use losat::api::{Outcome, Program};

/// The last three are the custom tabular reports of the shared writer (line CLI C2, PR 2).
const FORMATS: [&str; 13] = [
    "0",
    "6",
    "7",
    "8",
    "9",
    "12",
    "5",
    "15",
    "16",
    "11",
    "10 delim=| std qseq sseq sframe",
    "7 std qseq sseq btop positive ppos frames qcovs qcovhsp",
    "20 qseqid sseqid evalue sstrand",
];

/// Two queries against three subjects cut from two genomes; the first query overlaps
/// two subjects.
struct Inputs {
    query: TempFasta,
    subject: TempFasta,
}

impl Inputs {
    fn new() -> Self {
        let a = fixture_sequence("LC738884.fasta");
        let b = fixture_sequence("LC741431.fasta");
        Self {
            query: TempFasta::new(
                "tblastx_query.fna",
                &[("q_a0", &a[0..3_000]), ("q_a100k", &a[100_000..103_000])],
            ),
            subject: TempFasta::new(
                "tblastx_subject.fna",
                &[
                    ("s_a1k", &a[1_000..6_000]),
                    ("s_a99k", &a[99_000..105_000]),
                    ("s_a0", &a[0..2_000]),
                    ("s_b", &b[0..5_000]),
                ],
            ),
        }
    }

    /// The library's search of `formats` with the options `extra`, with the files' paths as the
    /// names that the reports show, as the CLI shows them.
    fn collect(&self, formats: &[&str], extra: &[&str]) -> Outcome {
        Files::new(Program::Tblastx, &self.query.0, &self.subject.0).collect(formats, extra)
    }

    /// The CLI output file and standard error of one single-format run.
    fn cli(&self, outfmt: &str, extra: &[&str]) -> (Vec<u8>, Vec<u8>) {
        cli_format("tblastx", &self.query.0, &self.subject.0, outfmt, extra)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-467
// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
#[test]
fn every_format_of_one_search_matches_the_cli_run_of_that_format() {
    let inputs = Inputs::new();
    let serial = inputs.collect(&FORMATS, &[]);
    let extras: [&[&str]; 3] = [&[], &["-num_threads", "2"], &["-max_target_seqs", "1"]];
    let searches = bodies::every_format(
        Program::Tblastx,
        "tblastx",
        &inputs.query.0,
        &inputs.subject.0,
        &FORMATS,
        &extras,
    );
    for (extra, together) in extras.iter().zip(&searches) {
        if extra.first() == Some(&"-num_threads") {
            assert!(
                together
                    .reports
                    .iter()
                    .map(|report| &report.bytes)
                    .eq(serial.reports.iter().map(|report| &report.bytes)),
                "the collector thread must not change the result"
            );
        }
    }
    let row_counts: Vec<usize> = searches.iter().map(|search| search.hsps.len()).collect();
    assert!(
        row_counts[2] < row_counts[0],
        "-max_target_seqs 1 must drop a subject of this fixture: {row_counts:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:85-91 (the query
// batch size, read where `CBlastInput` is made, before the formatter: tblastx_app.cpp:136-137)
// A value that NCBI cannot convert ends the program with its `CStringException` (`CATCH_ALL`,
// exit 255) before anything is written (env parity probe h_probe of 2026-11-12, cases
// `BATCH_SIZE.*.tblastx-*`), also before the records without a title are searched.
#[test]
fn a_batch_size_that_ncbi_cannot_convert_stops_before_anything() {
    let inputs = Inputs::new();
    for (value, line, pos) in [("abc", 861, 0), (" ", 861, 0), ("12x", 870, 2)] {
        let output = losat()
            .arg("tblastx")
            .query(&inputs.query.0)
            .subject(&inputs.subject.0)
            .args(["-outfmt", "0"])
            .env("BATCH_SIZE", value)
            .run();
        assert_eq!(output.code, Some(255), "{output:?}");
        assert!(output.stdout.is_empty(), "no prolog: {output:?}");
        assert_eq!(
            output.stderr,
            run_local::string_to_int_exception(value, line, pos)
        );
    }
    let sequence = fixture_sequence("LC738884.fasta");
    let empty_defline = TempFasta::new("tblastx_empty_defline.fna", &[("", &sequence[0..900])]);
    for (query, subject) in [
        (&empty_defline.0, &inputs.subject.0),
        (&inputs.query.0, &empty_defline.0),
    ] {
        let output = losat()
            .arg("tblastx")
            .query(query)
            .subject(subject)
            .args(["-outfmt", "6"])
            .env("BATCH_SIZE", "abc")
            .run();
        assert_eq!(output.code, Some(255), "{output:?}");
        assert_eq!(
            output.stderr,
            run_local::string_to_int_exception("abc", 861, 0)
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:54-62,
// c++/src/algo/blast/api/split_query_aux_priv.cpp:53-60 and
// c++/src/app/blast/blast_app_util.cpp:206-210,732-737: NCBI converts CHUNK_SIZE and
// OVERLAP_CHUNK_SIZE in the first batch's query splitter and PRE_FETCH_SEQS_LIMIT before the
// first batch's report with NStr::StringToInt, whose `CStringException` ends the program (exit
// 255; outfmt 6 writes nothing before it), and searches each subject on its own with
// BL2SEQ_LEGACY, which LOSAT refuses (env parity probe h_probe of 2026-11-12).
#[test]
fn environment_that_ncbi_cannot_convert_or_reports_otherwise_stops_the_run() {
    let inputs = Inputs::new();
    let run = |variable: &str, value: &str| {
        losat()
            .arg("tblastx")
            .query(&inputs.query.0)
            .subject(&inputs.subject.0)
            .args(["-outfmt", "6"])
            .env(variable, value)
            .run()
    };
    for (variable, value, line, pos) in [
        ("CHUNK_SIZE", "abc", 861, 0),
        ("OVERLAP_CHUNK_SIZE", "1e3", 870, 1),
        ("PRE_FETCH_SEQS_LIMIT", "", 861, 0),
    ] {
        let output = run(variable, value);
        assert_eq!(output.code, Some(255), "{variable}: {output:?}");
        assert!(output.stdout.is_empty(), "{variable}: {output:?}");
        assert_eq!(
            output.stderr,
            run_local::string_to_int_exception(value, line, pos),
            "{variable}"
        );
    }
    let output = run("BL2SEQ_LEGACY", "0");
    let stderr = &output.stderr;
    assert_eq!(output.code, Some(1), "{output:?}");
    assert!(
        output.stdout.is_empty()
            && stderr.contains("the environment variable BL2SEQ_LEGACY")
            && stderr.contains("not supported by LOSAT's TBLASTX"),
        "{stderr}"
    );
}

// A standard output that the caller opened on /dev/null, read and write (as Python's
// subprocess.DEVNULL and Node's `stdio: 'ignore'`), is written as any file (S08 audit (c),
// round 2, N2). A standard output closed at the start becomes the same /dev/null in Rust's
// runtime (`cli::report_standard_output`).
#[cfg(unix)]
#[test]
fn a_standard_output_on_dev_null_is_written() {
    let inputs = Inputs::new();
    for outfmt in ["0", "6", "7"] {
        let null = std::fs::OpenOptions::new()
            .read(true)
            .write(true)
            .open("/dev/null")
            .expect("open /dev/null");
        let output = losat()
            .arg("tblastx")
            .query(&inputs.query.0)
            .subject(&inputs.subject.0)
            .args(["-outfmt", outfmt])
            .stdout(std::process::Stdio::from(null))
            .run();
        assert_eq!(output.code, Some(0), "outfmt {outfmt}: {output:?}");
        assert!(output.stderr.is_empty(), "outfmt {outfmt}: {output:?}");
    }
}

/// Runs the CLI with `query` and `subject` and returns its exit code, standard output and
/// standard error.
fn cli_run(
    query: &std::path::Path,
    subject: &std::path::Path,
    extra: &[&str],
    env: &[(&str, &str)],
) -> (Option<i32>, Vec<u8>, String) {
    bodies::cli_run("tblastx", query, subject, extra, env)
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:375-385
// NCBI reads the subjects before it finds the query empty (c++/src/app/blast/tblastx_app.cpp:118-132), with
// its reader: after the lines it skips, a line that is not plausible data stops the
// reading (`LOSAT query error` (NCBI's `BLAST query error`)), and a file of such lines only has no subject.
#[test]
fn subjects_are_read_before_the_query_is_found_empty() {
    let empty = TempFasta::new("tblastx_no_query.fna", &[]);
    let subject = TempFasta::new("tblastx_skipped_lines.fna", &[]);
    let run = |text: &[u8]| {
        std::fs::write(&subject.0, text).expect("write subject");
        cli_run(&empty.0, &subject.0, &["-outfmt", "6"], &[])
    };
    let (code, stdout, stderr) = run(b"\n; comment\n>s1\nACGTAC%%%%\n");
    assert_eq!(code, Some(1), "{stderr}");
    assert!(stdout.is_empty(), "{stderr}");
    // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
    assert!(
        stderr.starts_with(&*losat::wording::losat_text(
            "LOSAT query error: CFastaReader: Near line 4, there's a line that doesn't look like plausible data"
        )),
        "{stderr}"
    );
    let (code, stdout, stderr) = run(b"\n; comment\n>s1\nACGTACGTAC\n");
    assert_eq!(code, Some(0), "{stderr}");
    assert!(stdout.is_empty(), "{stderr}");
    assert_eq!(stderr, "Warning: [tblastx] Query is Empty!\n");
    let (code, stdout, stderr) = run(b"; only comment\n!x\n");
    assert_eq!(code, Some(3), "{stderr}");
    assert!(stdout.is_empty(), "{stderr}");
    assert_eq!(stderr, "LOSAT engine error: Empty sequence list\n");
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:919-935 (CFastaReader: a residue that is
// not an IUPAC nucleotide letter is removed with a warning).
// This is the command line's half: the warning for the invalid residue and the rows. The
// entry's half (NCBI's check of the hit saving options, blast_options.c:1518-1523, before
// `Query is Empty!`) is in the crate, `LOSAT/src/api/local_blast_tests/tblastx.rs`.
#[test]
fn residues_are_read_as_ncbis_reader_reads_them() {
    let inputs = Inputs::new();
    let sequence = fixture_sequence("LC738884.fasta");
    let mut with_digit = sequence[1_000..3_000].to_vec();
    with_digit[700] = b'7';
    let digit = TempFasta::new("tblastx_digit.fna", &[("digit", &with_digit)]);
    let (code, stdout, stderr) = cli_run(&digit.0, &inputs.subject.0, &["-outfmt", "6"], &[]);
    assert_eq!(code, Some(0), "{stderr}");
    assert_eq!(
        stderr,
        "FASTA-Reader: Ignoring invalid residues at position(s): On line 13: 41\n"
    );
    assert!(stdout.starts_with(b"digit\t"), "{stderr}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:773-788
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-636
// A record without residues stays in its role: a subject gets its warning before the
// search, counts in the database statistics and is never searched; a query gets its
// warning before its report, which has no hits and no valid context, and is counted.
#[test]
fn records_without_residues_are_kept_with_ncbis_warnings() {
    bodies::records_without_residues(Program::Tblastx, "tblastx", &FORMATS);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:146-152
// What ends the reading of the queries comes in the batch where NCBI reads it: a reader
// error in a later batch after the reports of the batches before (without the epilog), in
// the first batch before any report. Blank and comment lines after the last record end
// that record, and the run ends as usual.
#[test]
fn what_ends_the_query_reading_comes_with_its_batch() {
    let genome = fixture_sequence("LC738884.fasta");
    let subject = TempFasta::new("tblastx_batch_subject.fna", &[("s1", &genome[0..5_000])]);
    let query = TempFasta::new("tblastx_batch_query.fna", &[]);
    bodies::what_ends_the_query_reading(
        Program::Tblastx,
        "tblastx",
        &query.0,
        &subject.0,
        [&genome[0..600], &genome[1_000..1_600]],
        b">q3\nACGT%%%%\n",
    );
}
