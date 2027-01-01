//! The bodies of the tests that the `run_local_<program>.rs` files repeat (a search through
//! `losat::api`, held to the command line's run of the same files), and the command-line runs of
//! them. A program's file keeps its `#[test]` functions and gives a body its program and its files.

use std::path::Path;

use losat::api::{Error, Outcome, Program};

use super::run_local::{cli_out_path, fixture_sequence, subject_cli, Files, TempFasta};
use super::{losat, LosatCommand};

/// The standard error of a search that a subject set of fewer letters than sequences stops after
/// the prolog (blast_setup.c:969-980).
pub const ENGINE_ERROR: &str = "LOSAT engine error: The average subject length is too short\n";

/// The warnings of the subjects `b` and `c` (records 2 and 3) of `program`'s search that have no
/// letters.
pub fn empty_subjects_warning(program: &str) -> String {
    format!(
        "Warning: [{program}] Subject_2 b: Subject sequence contains no data\n\
         Warning: [{program}] Subject_3 c: Subject sequence contains no data\n"
    )
}

/// The SAM document `document` of `program` without the CL tag of its @PG line: the bytes from the
/// `\tCL:` that follows `\n@PG\tID:0\tVN:LOSAT <version>` up to, not including, the first following
/// `\tPN:<program>\n`; a document without the tag stays as it is (the rule of
/// `db_search_fixtures.py strip_sam_cl`).
pub fn without_sam_cl(document: &[u8], program: &str) -> Vec<u8> {
    let find = |haystack: &[u8], needle: &[u8], from: usize| {
        haystack[from..]
            .windows(needle.len())
            .position(|window| window == needle)
            .map(|at| at + from)
    };
    let head: &[u8] = concat!("\n@PG\tID:0\tVN:LOSAT ", env!("CARGO_PKG_VERSION")).as_bytes();
    let Some(at) = find(document, &[head, b"\tCL:"].concat(), 0) else {
        return document.to_vec();
    };
    let start = at + head.len();
    let Some(end) = find(document, format!("\tPN:{program}\n").as_bytes(), start + 4) else {
        return document.to_vec();
    };
    [&document[..start], &document[end..]].concat()
}

/// The CLI output file and standard error of one single-format run of `program`, as written.
#[track_caller]
pub fn cli_raw(
    program: &str,
    query: &Path,
    subject: &Path,
    outfmt: &str,
    extra: &[&str],
) -> (Vec<u8>, Vec<u8>) {
    let out = cli_out_path(query, outfmt);
    let output = losat()
        .arg(program)
        .query(query)
        .subject(subject)
        .args(extra)
        .arg("-outfmt")
        .arg(outfmt)
        .arg("-out")
        .arg(&out)
        .output()
        .expect("run LOSAT CLI");
    assert!(output.status.success(), "CLI failed: {output:?}");
    let bytes = std::fs::read(&out).expect("CLI output");
    let _ = std::fs::remove_file(&out);
    (bytes, output.stderr)
}

/// [`cli_raw`] with a SAM document's CL tag removed (`without_sam_cl`): a SAM document of the CLI
/// shows its command line in the @PG line, which `run_local` has not, so the one rule of the SAM
/// rows removes the tag.
#[track_caller]
pub fn cli_format(
    program: &str,
    query: &Path,
    subject: &Path,
    outfmt: &str,
    extra: &[&str],
) -> (Vec<u8>, Vec<u8>) {
    let (bytes, stderr) = cli_raw(program, query, subject, outfmt, extra);
    let bytes = if outfmt.split_whitespace().next() == Some("17") {
        without_sam_cl(&bytes, program)
    } else {
        bytes
    };
    (bytes, stderr)
}

/// One CLI run of `program` with `extra` and the variables `env`: the exit code, standard output
/// and standard error.
pub fn cli_run(
    program: &str,
    query: &Path,
    subject: &Path,
    extra: &[&str],
    env: &[(&str, &str)],
) -> (Option<i32>, Vec<u8>, String) {
    let run = losat()
        .arg(program)
        .query(query)
        .subject(subject)
        .args(extra)
        .vars(env)
        .run();
    (run.code, run.stdout, run.stderr)
}

/// One search of all `formats` against each of them alone and against the CLI run of each format,
/// for each of the options `extras`: the reports, one hit record per outfmt 6 row, and the
/// warnings, which are the single-format CLI run's. Returns the search of all formats per option.
#[track_caller]
pub fn every_format(
    program: Program,
    name: &str,
    query: &Path,
    subject: &Path,
    formats: &[&str],
    extras: &[&[&str]],
) -> Vec<Outcome> {
    let files = Files::new(program, query, subject);
    let tabular = formats
        .iter()
        .position(|outfmt| *outfmt == "6")
        .expect("outfmt 6 among the formats");
    let mut searches = Vec::new();
    for extra in extras {
        let together = files.collect(formats, extra);
        let rows = together.reports[tabular].spans.iter().flatten().count();
        assert_eq!(
            together.hsps.len(),
            rows,
            "{name}: one hit record per outfmt 6 row {extra:?}"
        );
        assert!(
            !together.hsps.is_empty(),
            "{name} {extra:?}: the fixture must produce hits"
        );
        for (index, outfmt) in formats.iter().enumerate() {
            let alone = files.collect(&[outfmt], extra);
            assert!(
                together.reports[index].bytes == alone.reports[0].bytes,
                "{name}: run_collect outfmt {outfmt} {extra:?}"
            );
            let (cli_output, cli_stderr) = cli_format(name, query, subject, outfmt, extra);
            assert!(
                together.reports[index].bytes == cli_output,
                "{name}: CLI outfmt {outfmt} {extra:?}"
            );
            assert_eq!(
                together.diagnostics,
                cli_stderr,
                "{name}: warnings of {} formats equal those of the single-format CLI run {extra:?}",
                formats.len()
            );
        }
        searches.push(together);
    }
    searches
}

/// The tabular reports with a field list or a delimiter, and outfmt 10 and 20 (`tabular`), of one
/// search for each of the options `extras`: each equals its run alone, the run of `api::run` (the
/// CLI's call, which has neither hit records nor an observer) and the CLI run of that format.
#[track_caller]
pub fn custom_tabular(
    program: Program,
    name: &str,
    query: &Path,
    subject: &Path,
    tabular: &[&str],
    extras: &[&[&str]],
) {
    let files = Files::new(program, query, subject);
    for extra in extras {
        let together = files.collect(tabular, extra);
        // The CLI's call has neither hit records nor an observer: `run` makes that call.
        let written = files.write(tabular, extra);
        written.result.as_ref().expect("run");
        for (index, outfmt) in tabular.iter().enumerate() {
            assert!(
                !together.reports[index].bytes.is_empty(),
                "{name}: outfmt {outfmt:?}"
            );
            let alone = files.collect(&[outfmt], extra);
            assert!(
                together.reports[index].bytes == alone.reports[0].bytes,
                "{name}: run_collect outfmt {outfmt:?} {extra:?}"
            );
            let (cli_output, cli_stderr) = cli_format(name, query, subject, outfmt, extra);
            assert!(
                written.outputs[index] == cli_output,
                "{name}: run outfmt {outfmt:?} {extra:?}"
            );
            assert_eq!(
                written.diagnostics, cli_stderr,
                "{name}: run {outfmt:?} {extra:?}"
            );
            assert!(
                together.reports[index].bytes == cli_output,
                "{name}: CLI outfmt {outfmt:?} {extra:?}"
            );
            assert_eq!(
                together.diagnostics, cli_stderr,
                "{name}: {outfmt:?} {extra:?}"
            );
        }
    }
}

/// Queries and subjects of a nucleotide genome with a record without letters in the middle of each:
/// it stays in its role. A subject gets its warning before the search, counts in the database
/// statistics and never hits; a query gets its warning before its report, which has no hits, and is
/// counted. `formats` start with outfmt 0, 6 and 7.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1431-1452
/// The warnings go with the first format (outfmt 0 here); outfmt 5, 8, 9, 11, 12, 15, 16 and 17
/// write no query result warnings, so their CLI runs equal the library's run with that format
/// alone (outfmt 15 and 16 return the same way, `x_PrintStructuredReport`).
#[track_caller]
pub fn records_without_residues(program: Program, name: &str, formats: &[&str]) {
    let genome = fixture_sequence("LC738884.fasta");
    let query = TempFasta::new(
        &format!("{name}_empty_records_query.fna"),
        &[
            ("q1", &genome[0..2_000]),
            ("q2 empty two", b""),
            ("q3", &genome[10_000..12_000]),
        ],
    );
    let subject = TempFasta::new(
        &format!("{name}_empty_records_subject.fna"),
        &[
            ("s1", &genome[0..5_000]),
            ("s2 no letters", b""),
            ("s3", &genome[9_000..13_000]),
        ],
    );
    let files = Files::new(program, &query.0, &subject.0);
    let run = files.collect(formats, &[]);
    let subject_warning =
        format!("Warning: [{name}] Subject_2 s2 no letters: Subject sequence contains no data\n");
    assert_eq!(
        String::from_utf8_lossy(&run.diagnostics),
        format!(
            "{subject_warning}Warning: [{name}] Query_2 q2 empty two: Sequence contains no data \n"
        )
    );
    let pairwise = String::from_utf8_lossy(&run.reports[0].bytes);
    assert!(
        pairwise.contains("3 sequences; 9,000 total letters"),
        "{name}: {pairwise}"
    );
    assert!(
        pairwise.contains("Query= q2 empty two\n\nLength=0\n\n\n***** No hits found *****\n"),
        "{name}: {pairwise}"
    );
    let tabular = String::from_utf8_lossy(&run.reports[1].bytes);
    assert!(
        tabular.lines().any(|row| row.starts_with("q1\ts1\t")),
        "{name}: {tabular}"
    );
    assert!(
        tabular.lines().any(|row| row.starts_with("q3\ts3\t")),
        "{name}: {tabular}"
    );
    assert!(
        !tabular.contains("q2") && !tabular.contains("s2"),
        "{name}: {tabular}"
    );
    let commented = String::from_utf8_lossy(&run.reports[2].bytes);
    assert!(
        commented.contains("# Query: q2 empty two\n# Database: ")
            && commented.contains("# BLAST processed 3 queries\n"),
        "{name}: {commented}"
    );
    for (index, outfmt) in formats.iter().enumerate() {
        let (cli_output, cli_stderr) = cli_format(name, &query.0, &subject.0, outfmt, &[]);
        assert!(
            run.reports[index].bytes == cli_output,
            "{name}: outfmt {outfmt}"
        );
        if matches!(
            *outfmt,
            "5" | "8" | "9" | "11" | "12" | "15" | "16" | "17" | "17 SQ SR"
        ) {
            let alone = files.collect(&[outfmt], &[]);
            assert_eq!(String::from_utf8_lossy(&alone.diagnostics), subject_warning);
            assert_eq!(alone.diagnostics, cli_stderr, "{name}: outfmt {outfmt}");
        } else {
            assert_eq!(run.diagnostics, cli_stderr, "{name}: outfmt {outfmt}");
        }
    }
}

/// What ends the reading of the queries comes in the batch where NCBI reads it: a reader error in a
/// later batch after the reports of the batches before (without the epilog), in the first batch
/// before any report; the library reads all queries before it searches, so for the first-batch
/// error and for blank and comment lines after the last record its run is held to the CLI's
/// standard error and output. The queries are the records `q1` and `q2` of `sequences`, then `bad`
/// (a record the reader refuses), or blank and comment lines. The batches are the CLI's
/// (`BATCH_SIZE`, the length of the first sequence): the late error and the reports before it are
/// checked on the binary alone. `query` is written by the body.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:146-152
#[track_caller]
pub fn what_ends_the_query_reading(
    program: Program,
    name: &str,
    query: &Path,
    subject: &Path,
    sequences: [&[u8]; 2],
    bad: &[u8],
) {
    let text = [&b">q1\n"[..], sequences[0], b"\n>q2\n", sequences[1], b"\n"].concat();
    let batch = sequences[0].len().to_string();
    let mut refused = text.clone();
    refused.extend_from_slice(bad);
    std::fs::write(query, &refused).expect("write query");
    let (code, stdout, stderr) = cli_run(
        name,
        query,
        subject,
        &["-outfmt", "7"],
        &[("BATCH_SIZE", &batch)],
    );
    assert_eq!(code, Some(1), "{name}: {stderr}");
    let report = String::from_utf8_lossy(&stdout);
    assert!(
        report.contains("# Query: q1\n")
            && report.contains("# Query: q2\n")
            && !report.contains("# BLAST processed"),
        "{name}: {report}"
    );
    // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
    assert!(
        stderr.starts_with(&*losat::wording::losat_text(
            "LOSAT query error: CFastaReader: "
        )),
        "{name}: {stderr}"
    );
    let (code, stdout, stderr) = cli_run(name, query, subject, &["-outfmt", "7"], &[]);
    assert_eq!(code, Some(1), "{name}: {stderr}");
    assert!(stdout.is_empty(), "{name}: {stderr}");
    // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
    assert!(
        stderr.starts_with(&*losat::wording::losat_text(
            "LOSAT query error: CFastaReader: "
        )),
        "{name}: {stderr}"
    );
    let files = Files::new(program, query, subject);
    let error = files
        .try_collect(&["7"], &[])
        .expect_err("the reader fails");
    assert!(matches!(error, Error::Input(_)), "{name}: {error:?}");
    assert!(
        error.message().starts_with(&losat::wording::losat_bytes(
            b"LOSAT query error: CFastaReader: "
        )) && stderr.as_bytes().starts_with(error.message()),
        "{name}: {error}"
    );
    // Blank and comment lines after the last record end that record, and the run ends as usual.
    let mut blank = text;
    blank.extend_from_slice(b"\n; comment\n\n");
    std::fs::write(query, &blank).expect("write query");
    let (code, stdout, stderr) = cli_run(
        name,
        query,
        subject,
        &["-outfmt", "7"],
        &[("BATCH_SIZE", &batch)],
    );
    assert_eq!(code, Some(0), "{name}: {stderr}");
    assert!(String::from_utf8_lossy(&stdout).ends_with("# BLAST processed 2 queries\n"));
    let library = files.collect(&["7"], &[]);
    assert!(
        library.reports[0].bytes == stdout,
        "{name}: run_collect outfmt 7"
    );
    assert_eq!(library.diagnostics, stderr.as_bytes(), "{name}");
}

/// Without the Gumbel block a set of subjects whose average is below one letter (`a`, then two
/// without letters: `subject`) fails the setup of a batch with NCBI's engine error (exit 3) after
/// the start of the outfmt 0 report, and after the report of a first batch that NCBI does not
/// search (`first_batch`: an invalid query first, named `invalid.0`, of `invalid.1` letters, and
/// `BATCH_SIZE=1`): `program`'s runs with `args` and the variables `env`, outfmt 0, 6 and 7.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-980 and
/// c++/src/algo/blast/core/blast_message.c:215-217
#[track_caller]
pub fn engine_error_at_the_setup(
    program: &str,
    query: &Path,
    subject: &Path,
    invalid: (&str, usize),
    args: &[&str],
    env: &[(&str, &str)],
    first_batch: bool,
) {
    let (title, length) = invalid;
    let version = env!("CARGO_PKG_VERSION");
    let upper = program.to_uppercase();
    let path = subject.display().to_string();
    let subjects_warning = empty_subjects_warning(program);
    // The prolog's database line wraps a long path as NCBI's does, so only its end is compared.
    let prolog_end = "           3 sequences; 1 total letters\n\n";
    for outfmt in ["0", "6", "7"] {
        let args: Vec<&str> = args.iter().copied().chain(["-outfmt", outfmt]).collect();
        let (code, stdout, stderr) = subject_cli(program, query, subject, &args, env);
        assert_eq!(code, Some(3), "{program} {args:?} {env:?}: {stderr}");
        let invalid = if first_batch {
            format!(
                "Warning: [{program}] Query_1 {title}: Could not calculate ungapped Karlin-Altschul \
                 parameters due to an invalid query sequence or its translation. Please verify the \
                 query sequence(s) and/or filtering options \n"
            )
        } else {
            String::new()
        };
        assert_eq!(
            stderr,
            format!("{subjects_warning}{invalid}{ENGINE_ERROR}"),
            "{program} {args:?} {env:?}"
        );
        match (outfmt, first_batch) {
            ("0", false) => assert!(
                stdout.starts_with(&format!("{upper} (LOSAT {version})\n"))
                    && stdout.contains("Database: User specified sequence set (Input:")
                    && stdout.ends_with(prolog_end),
                "{program}: {stdout}"
            ),
            ("0", true) => assert!(
                stdout.starts_with(&format!("{upper} (LOSAT {version})\n"))
                    && stdout.contains("Database: User specified sequence set (Input:")
                    && stdout.ends_with(&format!(
                        "{prolog_end}\n\nQuery= {title}\n\nLength={length}\n\n\n***** No hits found *****\n\n\n\nLambda      K        H\n   -1.00    -1.00    -1.00 \n\nGapped\nLambda      K        H\n   -1.00    -1.00    -1.00 \n\nEffective search space used: 0\n"
                    )),
                "{program}: {stdout}"
            ),
            ("7", true) => assert_eq!(
                stdout,
                format!(
                    "# {upper} (LOSAT {version})\n# Query: {title}\n# Database: User specified sequence set (Input: {path})\n"
                )
            ),
            _ => assert!(stdout.is_empty(), "{program} {args:?} {env:?}: {stdout}"),
        }
    }
}
