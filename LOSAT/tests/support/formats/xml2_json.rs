//! BLAST XML2 and JSON (outfmt 16 and 15): the bodies of the tests in `outfmt16_<program>.rs`.
//! A file keeps its `#[test]` functions and gives the body here its program, its fixture names and
//! the texts in which the programs differ; what a program does that the others do not stays in
//! its file. The bytes of NCBI BLAST+ 2.17.0 are in `tests/fixtures/outfmt16` (run in that
//! directory) and `tests/fixtures/db_search`.

use std::fs;
use std::path::PathBuf;

use crate::support::formats::{
    self, fasta_bytes, refused_for_punctuation, run_in, run_with_stdin, PUNCTUATION, THREADS,
};
use crate::support::reports::{in_losat_words, short_btd::expected_short_btd};
use crate::support::{crate_dir, fixture, scratch, test_file};

/// The two formats of this family: JSON (15) and XML2 (16).
pub const FORMATS: [&str; 2] = ["15", "16"];

/// The subject of a frozen case: a `-subject` file or a `-db`.
pub const MODES: [&str; 2] = ["sub", "db"];

/// The thread counts as options, for a run that names them (`-num_threads N`).
pub const THREAD_OPTIONS: &[&[&str]] = &[
    &["-num_threads", "1"],
    &["-num_threads", "4"],
    &["-num_threads", "8"],
    &["-num_threads", "16"],
];

/// One run without a thread count.
pub const NO_OPTIONS: &[&[&str]] = &[&[]];

/// What the programs of the family differ in when the frozen cases of `tests/fixtures/outfmt16`
/// are run: `<program> -query QUERY (-subject SUBJECT | -db DB) OPTIONS -num_threads N -outfmt F`.
pub struct Program {
    /// `blastn`.
    pub name: &'static str,
    /// The `-subject` file of the frozen cases (in `tests/fixtures/outfmt16`).
    pub subject: &'static str,
    /// The `-db` of the frozen cases (the name is part of the bytes).
    pub db: &'static str,
    /// The options between the subject and `-num_threads` of the runs of [`Program::args`].
    pub options: &'static [&'static str],
}

impl Program {
    /// The command line of the frozen case `mode` (`sub` or `db`).
    pub fn args<'a>(
        &'a self,
        query: &'a str,
        mode: &str,
        threads: &'a str,
        format: &'a str,
    ) -> Vec<&'a str> {
        let mut args = vec![self.name, "-query", query];
        args.extend(if mode == "sub" {
            ["-subject", self.subject]
        } else {
            ["-db", self.db]
        });
        args.extend(self.options.iter().copied());
        args.extend(["-num_threads", threads, "-outfmt", format]);
        args
    }
}

/// `tests/fixtures/outfmt16`.
pub fn fixtures() -> PathBuf {
    fixture("outfmt16")
}

/// The frozen file `name` of `tests/fixtures/outfmt16` as text, in LOSAT's words.
#[track_caller]
pub fn frozen_text(name: &str) -> String {
    String::from_utf8(in_losat_words(&fixtures().join(name))).expect("UTF-8 in, UTF-8 out")
}

/// The first sequence of `snucl.fna` (`sn1`) on one line.
pub fn first_snucl_sequence() -> Vec<u8> {
    let text = fs::read_to_string(fixtures().join("snucl.fna")).unwrap();
    text.lines()
        .skip(1)
        .take_while(|line| !line.starts_with('>'))
        .flat_map(|line| line.bytes())
        .collect()
}

/// What NCBI BLAST+ 2.17.0 wrote for `<program> -query QUERY (-subject | -db) EXTRA -outfmt N
/// -num_threads 1` in `tests/fixtures/outfmt16` (`<stem>_{sub,db}_{15,16}.out`, and `.err` when
/// stderr was not empty), with `variables` and the exit status `rc`: LOSAT at one, four, eight
/// and sixteen threads writes the same stdout, stderr and exit status.
#[track_caller]
pub fn equals_frozen(
    program: &Program,
    stem: &str,
    query: &str,
    extra: &[&str],
    variables: &[(&str, &str)],
    rc: i32,
) {
    let dir = fixtures();
    for format in FORMATS {
        for mode in MODES {
            let name = format!("{stem}_{mode}_{format}");
            for threads in THREADS {
                let mut args = program.args(query, mode, threads, format);
                args.extend(extra);
                let output = run_in(&dir, &args, variables);
                let case = format!("{} {name} threads {threads}", program.name);
                formats::equals_frozen(&output, &dir, &name, rc, &case);
            }
        }
    }
}

/// A run of `query` with `BATCH_SIZE=100`, in which the third query's batch fails to read: `-db`
/// has written the reports of the two queries before it; `-subject` the first one's only (the
/// second is held back and lost), and neither has an epilog. The frozen cases `<stem>_*`
/// (stdout, stderr and the exit status 1 at every thread count, stderr starting with
/// `error_start`); the document of a failed run is the same in a `-out` file (its start is
/// written with the first report, or by the error path when no report was written).
#[track_caller]
pub fn failed_batch(program: &Program, stem: &str, query: &str, error_start: &str) {
    let dir = fixtures();
    for format in FORMATS {
        for mode in MODES {
            let name = format!("{stem}_{mode}_{format}");
            let expected = frozen_text(&format!("{name}.out"));
            for threads in THREADS {
                let output = run_in(
                    &dir,
                    &program.args(query, mode, threads, format),
                    &[("BATCH_SIZE", "100")],
                );
                let case = format!("{} {name} threads {threads}", program.name);
                formats::equals_frozen(&output, &dir, &name, 1, &case);
                // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert!(
                    stderr.starts_with(&*losat::wording::losat_text(error_start)),
                    "{case}: {stderr}"
                );
            }
            let sink = scratch(&format!("outfmt16_{}_failed_out", program.name));
            let out = sink.join("report.out");
            let mut args = program.args(query, mode, "1", format);
            args.extend(["-out", out.to_str().unwrap()]);
            let output = run_in(&dir, &args, &[("BATCH_SIZE", "100")]);
            let case = format!("{} {name} -out", program.name);
            assert_eq!(output.status.code(), Some(1), "{case}");
            assert!(output.stdout.is_empty(), "{case}");
            assert_eq!(
                String::from_utf8_lossy(&fs::read(&out).unwrap()),
                expected,
                "{case}"
            );
        }
    }
}

/// A first batch that fails to read (the whole file is one batch, `<stem>_*`): NCBI has written
/// the prolog (`PrintProlog` comes before the first batch is read) and nothing else, in both
/// modes at every thread count (stderr starting with `error_start`, exit status 1) and with
/// `-out`.
#[track_caller]
pub fn first_batch_fails_to_read(program: &Program, stem: &str, query: &str, error_start: &str) {
    let dir = fixtures();
    for format in FORMATS {
        for mode in MODES {
            let name = format!("{stem}_{mode}_{format}");
            let expected = frozen_text(&format!("{name}.out"));
            for threads in THREADS {
                let output = run_in(&dir, &program.args(query, mode, threads, format), &[]);
                let case = format!("{} {name} threads {threads}", program.name);
                formats::equals_frozen(&output, &dir, &name, 1, &case);
                // NCBI's text in LOSAT's words (`losat::wording::losat_text`).
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert!(
                    stderr.starts_with(&*losat::wording::losat_text(error_start)),
                    "{case}: {stderr}"
                );
            }
            let sink = scratch(&format!("outfmt16_{}_firstbad_out", program.name));
            let out = sink.join("report.out");
            let mut args = program.args(query, mode, "1", format);
            args.extend(["-out", out.to_str().unwrap()]);
            let output = run_in(&dir, &args, &[]);
            let case = format!("{} {name} -out", program.name);
            assert_eq!(output.status.code(), Some(1), "{case}");
            assert_eq!(
                String::from_utf8_lossy(&fs::read(&out).unwrap()),
                expected,
                "{case}"
            );
        }
    }
}

/// A run with no query formatted writes the prolog and the epilog (`PrintProlog`, `PrintEpilog`;
/// `emptypipe_<program>_*`, standard input is an empty pipe and the subject and database are
/// given by their paths); an empty query file (`empty_file`) is `Query is Empty!` and no bytes
/// (`emptyfile_<program>_*`, with the frozen standard error).
#[track_caller]
pub fn empty_query_pipe(program: &Program, empty_file: &str) {
    let dir = fixtures();
    for format in FORMATS {
        for mode in MODES {
            let expected = frozen_text(&format!("emptypipe_{}_{mode}_{format}.out", program.name));
            for threads in THREADS {
                let (subject, db) = (
                    dir.join(program.subject).to_str().unwrap().to_string(),
                    dir.join(program.db).to_str().unwrap().to_string(),
                );
                let mut args = vec![program.name, "-query", "-"];
                args.extend(if mode == "sub" {
                    ["-subject", subject.as_str()]
                } else {
                    ["-db", db.as_str()]
                });
                args.extend(["-num_threads", threads, "-outfmt", format]);
                let output = run_with_stdin(crate_dir(), &args, b"");
                let stderr = String::from_utf8_lossy(&output.stderr);
                let case = format!("{} {mode} {format} threads {threads}", program.name);
                assert_eq!(output.status.code(), Some(0), "{case}: {stderr}");
                assert_eq!(String::from_utf8_lossy(&output.stdout), expected, "{case}");
            }
            // an empty query file
            let work = scratch(&format!("outfmt16_{}_emptyfile", program.name));
            let empty = work.join(empty_file);
            fs::write(&empty, b"").unwrap();
            let output = run_in(
                &dir,
                &program.args(empty.to_str().unwrap(), mode, "1", format),
                &[],
            );
            let case = format!("{} {mode} {format} empty query file", program.name);
            assert_eq!(output.status.code(), Some(0), "{case}");
            assert!(
                output.stdout.is_empty(),
                "{case}: Query is Empty!: no bytes"
            );
            assert_eq!(
                String::from_utf8_lossy(&output.stderr),
                frozen_text(&format!("emptyfile_{}_{mode}_{format}.err", program.name)),
                "{case}: stderr"
            );
        }
    }
}

/// The search of a file sink: `<program> -query QUERY -subject SUBJECT OPTIONS -num_threads N
/// -outfmt F -out FILE`, whose standard output is the frozen row `row` of
/// `tests/fixtures/outfmt0` (`<row>.{15,16}.out`).
pub struct Sink {
    pub program: &'static str,
    /// The files of `tests/fasta/outfmt0`.
    pub query: &'static str,
    pub subject: &'static str,
    pub options: &'static [&'static str],
    pub row: &'static str,
}

/// A `-out` file holds the bytes of standard output for 15 and 16, in a search that succeeds (the
/// prolog comes with the first report, `Xml2Document`) at every thread count.
#[track_caller]
pub fn file_sink_holds_the_document_of_standard_output(sink: &Sink) {
    let query = test_file("fasta/outfmt0").join(sink.query);
    let subject = test_file("fasta/outfmt0").join(sink.subject);
    for format in FORMATS {
        let expected = in_losat_words(
            &test_file("fixtures/outfmt0").join(format!("{}.{format}.out", sink.row)),
        );
        for threads in THREADS {
            let work = scratch(&format!("outfmt16_{}_file_sink", sink.program));
            let out = work.join("report.out");
            let mut args = vec![
                sink.program,
                "-query",
                query.to_str().unwrap(),
                "-subject",
                subject.to_str().unwrap(),
            ];
            args.extend(sink.options.iter().copied());
            args.extend([
                "-num_threads",
                threads,
                "-outfmt",
                format,
                "-out",
                out.to_str().unwrap(),
            ]);
            let output = run_in(&work, &args, &[]);
            let case = format!("{} {format} threads {threads}", sink.program);
            assert_eq!(output.status.code(), Some(0), "{case}");
            assert!(output.stdout.is_empty(), "{case}");
            assert_eq!(
                String::from_utf8_lossy(&fs::read(&out).unwrap()),
                String::from_utf8_lossy(&expected),
                "{case}"
            );
        }
    }
}

/// The records of a refused title: the query file and the subject file are written in a directory
/// of the test, the sequences are those of the program.
pub struct Titles<'a> {
    /// `tblastn`.
    pub program: &'a str,
    pub query_file: &'a str,
    pub subject_file: &'a str,
    /// The sequence of a query.
    pub query: &'a [u8],
    /// The sequence of a subject that the query hits.
    pub subject: &'a [u8],
    /// The sequence of a subject that it does not hit.
    pub other_subject: &'a [u8],
    /// The options of the runs, between the subject and `-outfmt`: one run for each list
    /// ([`THREAD_OPTIONS`], or [`NO_OPTIONS`] for a run without `-num_threads`).
    pub options: &'a [&'a [&'a str]],
}

/// The title that NCBI BLAST+ 2.17.0 cannot make (punctuation alone: `x_CleanAndCompress` reads past
/// the end of it and NCBI crashes) is refused for 15 and 16 as for 5, before the first byte, as a
/// query's title (first or second) or the title of a subject that has a hit, once for each
/// option list of `titles`. (The titles NCBI does write are the rows `db.xb.*`, and the `-db` name
/// `tests/xml_dbname.rs`.)
#[track_caller]
pub fn title_of_punctuation_is_refused(titles: &Titles) {
    let dir = scratch(&format!("outfmt16_{}_q2", titles.program));
    let (query, subject) = (dir.join(titles.query_file), dir.join(titles.subject_file));
    let program = titles.program.to_uppercase();
    for format in FORMATS {
        for options in titles.options {
            let search = || {
                let mut args = vec![
                    titles.program,
                    "-query",
                    query.to_str().unwrap(),
                    "-subject",
                    subject.to_str().unwrap(),
                ];
                args.extend(options.iter().copied());
                args.extend(["-outfmt", format]);
                run_in(&dir, &args, &[])
            };
            let case = format!("{} outfmt {format} {}", titles.program, options.join(" "));
            // a query title, first or second
            for position in 0..2 {
                let mut records: Vec<(&[u8], &[u8])> =
                    vec![(b"q1 ok", titles.query), (b"q2 ok", titles.query)];
                records[position] = (PUNCTUATION, titles.query);
                fasta_bytes(&query, &records);
                fasta_bytes(&subject, &[(b"s1 subject", titles.subject)]);
                refused_for_punctuation(&search(), &program, "a query title", b"", &case);
            }
            // a subject title with a hit
            fasta_bytes(&query, &[(b"q1 ok", titles.query)]);
            fasta_bytes(
                &subject,
                &[
                    (b"s1 ok", titles.other_subject),
                    (PUNCTUATION, titles.subject),
                ],
            );
            refused_for_punctuation(&search(), &program, "a subject title", b"", &case);
        }
    }
}

/// The search of the prefetch test: `<program> -db DB -query QUERY OPTIONS -outfmt F
/// [-num_threads N]` in the crate's directory.
pub struct Prefetch {
    pub program: &'static str,
    pub db: &'static str,
    pub query: &'static str,
    /// The options between the query and `-outfmt`.
    pub options: &'static [&'static str],
    /// The formats of the search at every thread count: the ones that a damaged taxonomy
    /// database changes and the ones that it does not.
    pub formats: &'static [&'static str],
    /// Those of `formats` whose bytes the damaged taxonomy database does not change.
    pub unchanged: &'static [&'static str],
}

/// The taxonomy database is read by the formats that prefetch the reported subjects (0, 5, 6, 7
/// and, where the program has it, 17: the volume's lookup of each fetched subject's taxid) and by
/// 15 and 16, and by no other: a `taxdb.bti` of the search path whose record of the database's
/// taxid (9606) NCBI reads from unmapped memory (`btd_empty`, NCBI BLAST+ crashes) changes no
/// byte of the formats of `unchanged` (outfmt 8, ...) and adds no line to standard error, while
/// the other formats refuse it (rc 1, DBID DECISIONS 13 (3)) at 1, 4, 8 and 16 threads. Outfmt 0
/// keeps its prolog, the first lines of the bytes without the taxonomy database (a shorter
/// output that is their start, and no `Query=`); the others write nothing.
/// Outfmt 15 and 16 keep their prologs (the first 20 or 275 bytes without the taxonomy database,
/// up to the first report), which NCBI's `PrintProlog` writes before its first batch: the refusal
/// comes at the batch whose loads make the lookup, after the prologs (line DBID item rf-1,
/// PD-LOSAT-NCBI-DEFECTS 1.131). NCBI BLAST+ 2.17.0 on these arguments dies at that load (SIGSEGV)
/// with the prolog still in its buffer; with `BLASTDB=tests/seqdb/taxdb/good` its output begins
/// with the same 20 (outfmt 15) or 275 (outfmt 16) bytes.
#[track_caller]
pub fn taxdb_is_read_by_the_prefetching_formats_only(search: &Prefetch) {
    let engine = crate_dir();
    let damaged = "tests/seqdb/taxdb/btd_empty";
    let refusal = "unsupported database: the taxonomy record of taxid 9606";
    for &format in search.formats {
        for threads in THREADS {
            let mut args = vec![search.program, "-db", search.db, "-query", search.query];
            args.extend(search.options.iter().copied());
            args.extend(["-outfmt", format, "-num_threads", threads]);
            let without = run_in(engine, &args, &[]);
            let with = run_in(engine, &args, &[("BLASTDB", damaged)]);
            let case = format!("{} outfmt {format} threads {threads}", search.program);
            assert_eq!(without.status.code(), Some(0), "{case}");
            assert!(!without.stdout.is_empty(), "{case}");
            if search.unchanged.contains(&format) {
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
    for format in FORMATS {
        let mut args = vec![search.program, "-db", search.db, "-query", search.query];
        args.extend(search.options.iter().copied());
        args.extend(["-outfmt", format]);
        let without = run_in(engine, &args, &[]);
        let output = run_in(engine, &args, &[("BLASTDB", damaged)]);
        let case = format!("{} outfmt {format}", search.program);
        assert_eq!(without.status.code(), Some(0), "{case}");
        assert_eq!(output.status.code(), Some(1), "{case}");
        assert!(
            String::from_utf8_lossy(&output.stderr).contains(refusal),
            "{case}"
        );
        let prolog = if format == "15" { 20 } else { 275 };
        assert_eq!(
            output.stdout,
            without.stdout[..prolog],
            "{case}: the prolog"
        );
    }
}

/// The rows of a manifest `tests/db_search_manifest/<manifest>` of a program.
pub struct Rows {
    pub program: &'static str,
    pub manifest: &'static str,
    /// The rows whose id starts so.
    pub prefix: &'static str,
    /// Whether the rows that name no variable run too (the others are covered elsewhere).
    pub without_variables: bool,
    /// Whether a token of a row's extra arguments that is not `NAME=VALUE` is an option of the
    /// search (placed before `-outfmt`); otherwise the token is an error of the manifest.
    pub options_in_extra: bool,
    pub min_rows: usize,
    /// At least this many of the rows have a reader warning (`.warn.` in the id).
    pub min_warn_rows: usize,
}

/// The rows `prefix*` of the manifest (outfmt 15 and 16 with a taxonomy database in `BLASTDB`; the
/// rows with `warn` in their name also have a query file with a reader warning, and some a
/// `BATCH_SIZE`), at one, four, eight and sixteen threads: the bytes of NCBI BLAST+ 2.17.0
/// (`<program> -num_threads 1`) for stdout, stderr and the exit status; the rows of kind
/// `losat-rejection` write nothing and name their reason. Every row with a `NAME=VALUE` token
/// (`BLASTDB`, `BATCH_SIZE`, `CHUNK_SIZE`) runs with it in the environment, as the harness does.
#[track_caller]
pub fn taxdb_rows_match_the_frozen_bytes(rows: &Rows) {
    let engine = crate_dir();
    let manifest = fs::read_to_string(test_file("db_search_manifest").join(rows.manifest)).unwrap();
    let (mut ran, mut warn_rows) = (0, 0);
    for line in manifest
        .lines()
        .filter(|line| line.starts_with(rows.prefix))
    {
        let cells: Vec<&str> = line.split('\t').collect();
        // A row of outfmt 13 or 14 (the `files` column) writes files next to `-out`:
        // `tests/outfmt13_14_files.rs` and the harness check it.
        if cells.get(12) == Some(&"xinclude") {
            continue;
        }
        let (id, kind, db, query, extra, outfmt, rc, covers) = (
            cells[0], cells[2], cells[3], cells[4], cells[5], cells[6], cells[7], cells[11],
        );
        let mut variables: Vec<(&str, &str)> = Vec::new();
        let mut options: Vec<&str> = Vec::new();
        for token in extra.split_whitespace() {
            match token.split_once('=') {
                Some((name, value)) => {
                    assert!(
                        ["BLASTDB", "BATCH_SIZE", "CHUNK_SIZE"].contains(&name),
                        "{id}: {token}"
                    );
                    variables.push((name, value));
                }
                None => {
                    assert!(
                        rows.options_in_extra,
                        "{id}: the extra argument {token:?} is not NAME=VALUE"
                    );
                    options.push(token);
                }
            }
        }
        if variables.is_empty() && !rows.without_variables {
            continue;
        }
        for threads in THREADS {
            let mut args = vec![rows.program, "-db", db, "-query", query];
            args.extend(&options);
            args.extend(["-outfmt", outfmt, "-num_threads", threads]);
            let output = run_in(engine, &args, &variables);
            let rc: i32 = rc.parse().unwrap();
            assert_eq!(output.status.code(), Some(rc), "{id} threads {threads}");
            if kind == "losat-rejection" {
                let expect = covers.split("expect: ").nth(1).unwrap();
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert!(output.stdout.is_empty(), "{id}: nothing is written");
                assert!(stderr.contains(expect), "{id}: {stderr}");
                continue;
            }
            let frozen = test_file("fixtures/db_search");
            let out = in_losat_words(&frozen.join(format!("{id}.out")));
            // NCBI's bytes in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
            let err = formats::frozen_or_empty(&frozen.join(format!("{id}.err")));
            assert!(
                output.stdout == out,
                "{id} threads {threads}: stdout differs"
            );
            assert_eq!(
                String::from_utf8_lossy(&output.stderr),
                String::from_utf8_lossy(&expected_short_btd(&err, &output.stderr)),
                "{id} threads {threads}: stderr"
            );
        }
        ran += 1;
        warn_rows += id.contains(".warn.") as usize;
    }
    assert!(ran >= rows.min_rows, "{ran} rows");
    assert!(
        warn_rows >= rows.min_warn_rows,
        "{warn_rows} rows with a reader warning"
    );
}
