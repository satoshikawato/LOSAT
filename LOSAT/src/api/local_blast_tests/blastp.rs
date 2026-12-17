//! The shared BLASTP entry `run_local` in process: what the entry itself does, not what the
//! command line writes. The tests that compare the entry's reports with the `losat` binary go
//! through `losat::api` (`LOSAT/tests/run_local_blastp.rs`, `LOSAT/tests/blastp_row_windows.rs`).

use std::path::{Path, PathBuf};

use super::support::{
    assert_observer_ranges, assert_tabular_ranges, field, read_records, reader_records,
    run_formats, run_formats_with, temp_path, Run, TempFasta,
};
use crate::algorithm::blastp::BlastpArgs;
use crate::api::local_blast::{run_local_blastp, FormatOutput, OutputSink, ReportOutputs};
use crate::blastinput::fasta_reader::{FastaRecord, ReaderConfig};
use crate::cli::{try_parse_from, Cli, Commands};

#[path = "../../../tests/lib_child_support/mod.rs"]
mod lib_child_support;

const CUSTOM: &str =
    "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qseq sseq btop";
const FORMATS: [&str; 11] = ["0", "6", "7", CUSTOM, "8", "9", "12", "5", "15", "16", "11"];

/// A temporary FASTA file holding the first `count` records of a fixture, byte for byte.
fn fixture_prefix(name: &str, count: usize) -> PathBuf {
    let source = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name);
    let text = std::fs::read_to_string(source).expect("fixture FASTA");
    let mut records = 0;
    let mut kept = String::new();
    for line in text.split_inclusive('\n') {
        if line.starts_with('>') {
            records += 1;
            if records > count {
                break;
            }
        }
        kept.push_str(line);
    }
    let path = temp_path(&format!("{count}_{name}"));
    std::fs::write(&path, kept).expect("write fixture prefix");
    path
}

fn blastp_args(query: &Path, subject: &Path, extra: &[&str]) -> BlastpArgs {
    let mut argv = vec![
        "losat".to_string(),
        "blastp".to_string(),
        "-query".to_string(),
        query.display().to_string(),
        "-subject".to_string(),
        subject.display().to_string(),
    ];
    argv.extend(extra.iter().map(|arg| arg.to_string()));
    let cli: Cli = try_parse_from(argv).expect("blastp argv");
    match cli.command {
        Commands::Blastp(args) => args,
        _ => unreachable!("blastp subcommand"),
    }
}

struct Inputs {
    query: PathBuf,
    subject: PathBuf,
}

impl Inputs {
    fn new(records: usize) -> Self {
        Self {
            query: fixture_prefix("SicyWSV.faa", records),
            subject: fixture_prefix("PajaWSV.faa", records),
        }
    }
}

impl Drop for Inputs {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.query);
        let _ = std::fs::remove_file(&self.subject);
    }
}

/// The query records of a FASTA file as NCBI's reader reads them for BLASTP.
fn queries(path: &Path) -> Vec<FastaRecord> {
    reader_records(
        path,
        ReaderConfig::query("BLASTP", true, true).with_defline(true),
    )
}

/// The subject records of a FASTA file as NCBI's reader reads them for BLASTP.
fn subjects(path: &Path) -> Vec<FastaRecord> {
    reader_records(
        path,
        ReaderConfig::subject("BLASTP", true, true).with_defline(true),
    )
}

fn run(inputs: &Inputs, formats: &[&str], extra: &[&str], observe: bool) -> Run {
    let queries = queries(&inputs.query);
    let subjects = subjects(&inputs.subject);
    run_formats(formats, observe, |outputs| {
        let args = blastp_args(&inputs.query, &inputs.subject, extra);
        run_local_blastp(
            args,
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            "",
            "",
            outputs,
        )
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1970-1973
#[test]
fn observer_ranges_are_exact_rows_and_sections_of_the_same_hsp() {
    let inputs = Inputs::new(8);
    for extra in [&[][..], &["-max_target_seqs", "1"][..]] {
        let result = run(&inputs, &FORMATS, extra, true);
        assert_observer_ranges(&result, [0, 1, 2], &format!("blastp {extra:?}"));

        // The custom list: rows in hit-list order that tile the output, with the same
        // coordinates as the default row of the same index.
        let (custom, rows) = (&result.outputs[3], &result.ranges[3]);
        assert_eq!(rows.len(), result.hits.len(), "custom rows {extra:?}");
        let mut position = 0;
        for (expected_index, &(hsp, start, end)) in rows.iter().enumerate() {
            assert_eq!(hsp, expected_index);
            assert_eq!(start, position);
            let row = &custom[start..end];
            assert_eq!(row.iter().filter(|&&byte| byte == b'\n').count(), 1);
            let (_, s6, e6) = result.ranges[1][hsp];
            let row6 = &result.outputs[1][s6..e6];
            assert_eq!(
                [4, 5, 6, 7].map(|index| field(row, index)),
                [6, 7, 8, 9].map(|index| field(row6, index)),
                "custom HSP {hsp} {extra:?}"
            );
            position = end;
        }
        assert_eq!(position, custom.len());
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2800-2803
#[test]
fn unsupported_formats_fail_before_searching() {
    let inputs = Inputs::new(1);
    let queries = queries(&inputs.query);
    let subjects = subjects(&inputs.subject);
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2845-2851 and c++/src/objtools/align_format/tabular.cpp:70-99: a custom specification of
    // outfmt 0 and a token that is not a field name are ignored ("0 qseqid", "6 nosuchfield"
    // run as "0" and "6"); SAM (17) is NCBI's error for blastp (blast_args.cpp:2876-2879; LOSAT's
    // BLASTP writes every other format of NCBI's blastp since line RG T3a), and a delimiter that a
    // field uses between its entries is NCBI's error (blast_args.cpp:2753-2792).
    for outfmt in ["17", "6 delim=; qseqid staxids", "abc"] {
        let (mut valid, mut invalid, mut diagnostics) = (Vec::new(), Vec::new(), Vec::new());
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: vec![
                FormatOutput {
                    outfmt: b"6",
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(&mut valid),
                },
                FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(&mut invalid),
                },
            ],
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        let args = blastp_args(&inputs.query, &inputs.subject, &[]);
        let result = run_local_blastp(
            args,
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            "",
            "",
            &mut outputs,
        );
        drop(outputs);
        assert!(result.is_err(), "outfmt {outfmt:?} must be rejected");
        assert!(
            valid.is_empty() && invalid.is_empty(),
            "nothing is written when a requested format is invalid"
        );
    }
}

// A library call reads a format value as given, as NCBI reads `-outfmt`: the words after outfmt 0
// to 4 are dropped (blast_args.cpp:2845-2851 keeps a field list for the tables only), so each
// writes the report of its number alone, as the command line does (`FormatChoice::normalized`;
// NCBI 2.17.0, line RG F/d36 review 1b S1: `"0 std"`, `"0 delim=@"`, `"00 qseqid"`,
// `"1 qseqid"` are outfmt 0 and 1, rc 0).
#[test]
fn the_words_after_a_pairwise_format_are_dropped() {
    let inputs = Inputs::new(1);
    let queries = queries(&inputs.query);
    let subjects = subjects(&inputs.subject);
    let report_of = |outfmt: &str| {
        let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: vec![FormatOutput {
                outfmt: outfmt.as_bytes(),
                refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                sink: OutputSink::Writer(&mut report),
            }],
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        let args = blastp_args(&inputs.query, &inputs.subject, &[]);
        run_local_blastp(
            args,
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            "",
            "",
            &mut outputs,
        )
        .expect(outfmt);
        drop(outputs);
        (report, diagnostics)
    };
    for (outfmt, bare) in [
        ("0 qseqid", "0"),
        ("0 std", "0"),
        ("0 delim=@", "0"),
        ("00 qseqid", "0"),
        ("1 qseqid", "1"),
        ("2 std", "2"),
        ("3 delim=,", "3"),
        (" 4 qseqid sseqid ", "4"),
    ] {
        let report = report_of(outfmt);
        assert!(
            report
                .0
                .starts_with(format!("BLASTP (LOSAT {})", env!("CARGO_PKG_VERSION")).as_bytes()),
            "{outfmt:?}"
        );
        assert_eq!(report, report_of(bare), "{outfmt:?}");
    }
}

// NCBI derives the hit list size per output format (c++/src/algo/blast/blastinput/blast_args.cpp:2894-2973): with
// `-num_descriptions 3` it is 250 for outfmt 0 and 500 for outfmt 6. One run searches once,
// so formats that need different hit list sizes are refused before anything is written
// (`blastinput/report_counts.rs`), while formats of one hit list size still share a run.
#[test]
fn formats_needing_different_hit_list_sizes_are_refused() {
    let inputs = Inputs::new(8);
    let queries = queries(&inputs.query);
    let subjects = subjects(&inputs.subject);
    let attempt = |formats: &[&str], extra: &[&str]| {
        let mut sinks: Vec<Vec<u8>> = formats.iter().map(|_| Vec::new()).collect();
        let mut diagnostics = Vec::new();
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: formats
                .iter()
                .zip(sinks.iter_mut())
                .map(|(outfmt, sink)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(sink),
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        let result = run_local_blastp(
            blastp_args(&inputs.query, &inputs.subject, extra),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            "",
            "",
            &mut outputs,
        );
        drop(outputs);
        (result, sinks, diagnostics)
    };
    for (formats, extra) in [
        (&["0", "6"][..], &["-num_descriptions", "3"][..]),
        (&["6", "0"][..], &["-num_descriptions", "3"][..]),
        (&["0", "6"][..], &["-num_alignments", "3"][..]),
        (
            &["0", "6", "7"][..],
            &["-num_descriptions", "3", "-num_alignments", "2"][..],
        ),
    ] {
        let (result, sinks, _) = attempt(formats, extra);
        let error = format!("{:#}", result.expect_err("different hit list sizes"));
        assert!(
            error.contains("need different hit list sizes"),
            "{formats:?} {extra:?}: {error}"
        );
        // The option warnings of the first format may precede the refusal (BLASTP's
        // `check_options`, as the CLI writes a warning before an options error), so the
        // diagnostics are not checked; no report bytes are written.
        assert!(
            sinks.iter().all(Vec::is_empty),
            "{formats:?} {extra:?}: nothing is written"
        );
    }
    // The same formats without these options, or with one hit list size, run together.
    for extra in [&[][..], &["-max_target_seqs", "3"][..]] {
        let (result, sinks, _) = attempt(&["0", "6"], extra);
        result.unwrap_or_else(|error| panic!("{extra:?}: {error:#}"));
        assert!(
            !sinks[0].is_empty(),
            "{extra:?}: outfmt 0 writes its header"
        );
    }
}

/// The first `count` protein sequences of a fixture, from `start` residues on.
fn protein_sequences(name: &str, count: usize) -> Vec<Vec<u8>> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name);
    read_records(&path)
        .into_iter()
        .take(count)
        .map(|record| record.seq().to_vec())
        .collect()
}

/// `run_local` with one writer per format: the outputs, the diagnostics and the result.
fn run_local_outputs(
    query: &Path,
    subject: &Path,
    formats: &[&str],
) -> (Vec<Vec<u8>>, Vec<u8>, anyhow::Result<()>) {
    let queries = queries(query);
    let subjects = subjects(subject);
    let mut sinks: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
    let mut diagnostics = Vec::new();
    let result = {
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: formats
                .iter()
                .zip(sinks.iter_mut())
                .map(|(outfmt, sink)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(sink),
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        run_local_blastp(
            blastp_args(query, subject, &[]),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            "",
            "",
            &mut outputs,
        )
    };
    (sinks, diagnostics, result)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:649-652
// A batch of queries without residues only stops NCBI after the prolog, with one message
// per query (oracle `blastp.rec_empty_all.q.*`). This half checks the entry's own error (NCBI's
// error with exit code 3 and its message), the prolog it wrote and that no other report has a
// byte; the command line's exit status, standard output and standard error of the same run, and
// the stop after the reports of the batches before (BATCH_SIZE), are checked against the binary in
// `LOSAT/tests/run_local_blastp.rs`.
#[test]
fn a_batch_of_queries_without_residues_stops() {
    let s = protein_sequences("PajaWSV.faa", 2);
    let subject = TempFasta::new(
        "blastp_no_data_subject.faa",
        &[("s1", &s[0]), ("s2", &s[1])],
    );
    let query = TempFasta::new("blastp_no_data_query.faa", &[("q1", b""), ("q2", b"")]);
    let (outputs, diagnostics, result) = run_local_outputs(&query.0, &subject.0, &["0", "6"]);
    let error = result.expect_err("the batch fails");
    let native = error
        .downcast_ref::<crate::cli::NativeError>()
        .unwrap_or_else(|| panic!("NCBI's error: {error:#}"));
    assert_eq!(native.exit, 3);
    assert_eq!(
        native.message,
        b"LOSAT engine error: Warning: Sequence contains no data Warning: Sequence contains no data \n"
    );
    assert!(diagnostics.is_empty());
    let prolog = String::from_utf8_lossy(&outputs[0]);
    assert!(
        prolog.starts_with(&format!("BLASTP (LOSAT {})\n", env!("CARGO_PKG_VERSION")))
            && prolog.ends_with(" total letters\n\n"),
        "{prolog}"
    );
    assert!(outputs[1].is_empty());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411
// The rendered rows of blastp's final hits made a window of queries at a time
// (`src/algorithm/blastp/blast_engine/query_rows.rs`): outfmt 0, BLAST XML and the tabular fields
// that show the alignment write the bytes of the rows made for every query up front.
//
// The rows of every query are made up front only for the caller's hit records and for a format
// observer of outfmt 0; every other call makes them per window (`query_rows::row_windows`, one
// thread's window budget of 1 MiB of estimated report, two threads' 2 MiB). The input holds
// 15 queries, 12 of which each hit 180 subjects of about 450 letters, about 5 MB of estimated
// report, so a search makes four windows at one thread and two at two threads; three more queries
// (the letters reversed) have no hits, one of them the last. This half is the entry's own contract,
// in process: the same `run_local_blastp` call with the hit records (rows up front), with
// neither hit records nor observer, with the observer alone, and with the observer without
// outfmt 0 write the same bytes. The CLI run of each format against these bytes, through
// `losat::api`, and the CLI's search in blocks of one query batch each against its search of all
// queries, are checked in `LOSAT/tests/blastp_row_windows.rs`.
// Two queries hold a low-complexity run that SEG masks (`-seg yes`: the lowercase query rows of
// outfmt 0), and some subjects hold lower-case letters (`-lcase_masking`: the lowercase subject
// rows).
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn rows_made_per_window_write_the_bytes_of_rows_made_up_front() {
    let inputs = WindowInputs::new();
    let queries = reader_records(&inputs.query.0, ReaderConfig::query("BLASTP", true, true));
    let subjects = reader_records(
        &inputs.subject.0,
        ReaderConfig::subject("BLASTP", true, true),
    );
    for threads in [1, 2] {
        let args = || {
            let options = window_options(threads);
            let options: Vec<&str> = options.iter().map(String::as_str).collect();
            blastp_args(&inputs.query.0, &inputs.subject.0, &options)
        };
        let run = |observe: bool, hits: bool| {
            run_formats_with(&WINDOW_FORMATS, observe, hits, |outputs| {
                run_local_blastp(
                    args(),
                    &queries,
                    &crate::api::QueryEnd::Input,
                    &subjects,
                    "",
                    "",
                    outputs,
                )
            })
        };
        let up_front = run(false, true);
        // The windows: the estimated report is more than twice the budget, so the rows come in
        // two windows or more.
        let mut by_query = vec![Vec::new(); queries.len()];
        for hit in &up_front.hits {
            by_query[hit.hit.q_idx as usize].push(hit.hit.length);
        }
        let estimate: usize = by_query
            .into_iter()
            .map(|lengths| query_estimate(lengths.into_iter()))
            .sum();
        assert!(
            estimate > 2 * window_budget(threads),
            "n{threads}: estimated report {estimate} B makes one window"
        );
        let text = String::from_utf8_lossy(&up_front.outputs[0]).into_owned();
        assert!(
            text.contains("Query= query14 copy 14"),
            "n{threads}: outfmt 0 reaches the last query"
        );
        assert_eq!(
            text.matches("***** No hits found *****").count(),
            NO_HITS.len(),
            "n{threads}: the queries without hits"
        );
        // The letters of the alignment rows that start with `label`.
        let row_letters = |label: &str| -> Vec<String> {
            text.lines()
                .filter(|line| line.starts_with(label))
                .filter_map(|line| line.split_whitespace().nth(2).map(str::to_string))
                .collect()
        };
        assert!(
            row_letters("Query ")
                .iter()
                .any(|row| row.contains("qqqqq")),
            "n{threads}: a SEG mask shows in a query row"
        );
        assert!(
            row_letters("Sbjct ")
                .iter()
                .any(|row| row.bytes().any(|byte| byte.is_ascii_lowercase())),
            "n{threads}: a lower-case subject run shows in a subject row"
        );
        for (name, other) in [
            ("windows", run(false, false)),
            ("observer", run(true, false)),
        ] {
            for (index, outfmt) in WINDOW_FORMATS.iter().enumerate() {
                assert!(
                    other.outputs[index] == up_front.outputs[index],
                    "n{threads} {name}: outfmt {outfmt:?} differs from the rows made up front"
                );
            }
            assert_eq!(other.diagnostics, up_front.diagnostics, "n{threads} {name}");
        }
        // An observer without outfmt 0: the rows of the other formats per window, the observer's
        // HSP numbers over the whole report.
        let observed = run_formats_with(&WINDOW_FORMATS[1..], true, false, |outputs| {
            run_local_blastp(
                args(),
                &queries,
                &crate::api::QueryEnd::Input,
                &subjects,
                "",
                "",
                outputs,
            )
        });
        for (index, outfmt) in WINDOW_FORMATS[1..].iter().enumerate() {
            assert!(
                observed.outputs[index] == up_front.outputs[index + 1],
                "n{threads} observer without outfmt 0: outfmt {outfmt:?} differs"
            );
        }
    }
}

const WINDOW_FORMATS: [&str; 5] = ["0", "5", CUSTOM, "6", "16"];

/// The window budget of `x_pairwise_par::window_bytes` at `threads` threads.
fn window_budget(threads: usize) -> usize {
    (1 << 20) * threads
}

/// The estimate of the report of one query's HSPs of lengths `lengths` at the default line
/// length, which the windows' search uses (`x_pairwise_par::query_estimate_of`).
fn query_estimate(lengths: impl Iterator<Item = usize>) -> usize {
    crate::report::x_pairwise_par::query_estimate_of(
        lengths,
        crate::report::pairwise::DEFAULT_LINE_LENGTH,
    )
}

/// `sequence` with the letter at `position` replaced by `letter`.
fn with_letter(sequence: &[u8], position: usize, letter: u8) -> Vec<u8> {
    let mut changed = sequence.to_vec();
    changed[position % sequence.len()] = letter;
    changed
}

/// The query and subject files of the windows' search.
struct WindowInputs {
    query: TempFasta,
    subject: TempFasta,
}

impl WindowInputs {
    fn new() -> Self {
        // BDT63507.1 of the fixtures, 449 letters.
        let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/PajaWSV.faa");
        let base = read_records(&fixture)
            .into_iter()
            .find(|record| record.title.starts_with(b"BDT63507.1"))
            .expect("BDT63507.1 in PajaWSV.faa")
            .seq()
            .to_vec();
        assert_eq!(base.len(), 449);
        let subjects: Vec<(String, Vec<u8>)> = (0..180)
            .map(|k| {
                let mut letters = with_letter(&base, 7 * k + 3, b'W');
                // Every fifth subject holds a lower-case run (`-lcase_masking`).
                if k % 5 == 0 {
                    for letter in &mut letters[100..120] {
                        *letter = letter.to_ascii_lowercase();
                    }
                }
                (format!("subj{k}"), letters)
            })
            .collect();
        let queries: Vec<(String, Vec<u8>)> = (0..15)
            .map(|k| {
                let mut letters = with_letter(&base, 11 * k + 5, b'C');
                // Two queries hold a run that SEG masks (`-seg yes`).
                if k == 4 || k == 9 {
                    letters[200..230].fill(b'Q');
                }
                // Three queries without hits (`NO_HITS`).
                if NO_HITS.contains(&k) {
                    letters.reverse();
                }
                (format!("query{k} copy {k}"), letters)
            })
            .collect();
        let file = |name: &str, records: &[(String, Vec<u8>)]| {
            TempFasta::new(
                name,
                &records
                    .iter()
                    .map(|(id, letters)| (id.as_str(), letters.as_slice()))
                    .collect::<Vec<_>>(),
            )
        };
        WindowInputs {
            query: file("rowwin_query.faa", &queries),
            subject: file("rowwin_subject.faa", &subjects),
        }
    }
}

/// The queries whose letters are reversed: no hits at `-evalue 1e-10`.
const NO_HITS: [usize; 3] = [3, 8, 14];

/// The options of every run besides the input files and the format.
fn window_options(threads: usize) -> Vec<String> {
    [
        "-seg",
        "yes",
        "-lcase_masking",
        "-evalue",
        "1e-10",
        "-num_threads",
        &threads.to_string(),
    ]
    .iter()
    .map(|option| option.to_string())
    .collect()
}

/// The queries of the test below: the 89 SicyWSV proteins three times (192,207 letters), so
/// that the blastp search in blocks (`LOSAT_X_BPQBLOCK`, on by default with blocks of 50,000
/// letters, closed at a batch end of 10,000 letters) would make four blocks, and the subjects.
/// The switch and `BATCH_SIZE` must be unset: the test reads them and changes nothing.
fn block_inputs() -> (TempFasta, PathBuf) {
    assert!(
        std::env::var_os("LOSAT_X_BPQBLOCK").is_none() && std::env::var_os("BATCH_SIZE").is_none(),
        "the tests assume the default block size and batch size"
    );
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta");
    let records = read_records(&fixture.join("SicyWSV.faa"));
    let named: Vec<(String, Vec<u8>)> = (0..3)
        .flat_map(|copy| {
            records
                .iter()
                .enumerate()
                .map(move |(index, record)| (format!("c{copy}q{index}"), record.seq().to_vec()))
        })
        .collect();
    let letters: usize = named.iter().map(|(_, seq)| seq.len()).sum();
    // A block closes at the first batch end that reaches 50,000 letters, so it holds at most
    // 50,000 plus one batch (10,000 letters, and a query that passes the end) and three closed
    // blocks need less than 3 * 60,000 letters.
    assert!(letters >= 3 * 60_000, "{letters} letters make three blocks");
    let records: Vec<(&str, &[u8])> = named
        .iter()
        .map(|(id, seq)| (id.as_str(), seq.as_slice()))
        .collect();
    (
        TempFasta::new("blocks_query.faa", &records),
        fixture.join("PajaWSV.faa"),
    )
}

// No NCBI counterpart: the block search of blastp (`x_query_blocks.rs`) declines a call whose
// observer comes without the hit records (`x_query_block_plan`), because each block would number
// its HSPs again from 0. Over queries that would make four blocks, the observer's ranges of
// outfmt 0, 6 and 7 count the HSPs over the whole search and tile the outputs, and the outputs
// are those of the call with writers alone.
#[test]
fn an_observer_without_hit_records_numbers_the_hsps_over_the_whole_search() {
    let (query, subject) = block_inputs();
    let (queries, subjects) = (queries(&query.0), subjects(&subject));
    let formats = ["0", "6", "7"];
    let call = |observe: bool| {
        run_formats_with(&formats, observe, false, |outputs| {
            let args = blastp_args(&query.0, &subject, &["-evalue", "0.001"]);
            run_local_blastp(
                args,
                &queries,
                &crate::api::QueryEnd::Input,
                &subjects,
                "",
                "",
                outputs,
            )
        })
    };
    let (observed, plain) = (call(true), call(false));
    assert!(observed.hits.is_empty());
    let rows = assert_tabular_ranges(&observed, 1, Some(2), "observer without records");
    assert!(rows > 0, "the fixture must produce hits");
    let sections = &observed.ranges[0];
    assert_eq!(sections.len(), rows, "outfmt 0 sections");
    let mut end = 0;
    for (expected, &(hsp, start, section_end)) in sections.iter().enumerate() {
        assert_eq!(hsp, expected, "outfmt 0 sections in HSP index order");
        assert!(start >= end, "section {hsp} in write order");
        assert!(
            observed.outputs[0][start..].starts_with(b" Score ="),
            "section {hsp}"
        );
        end = section_end;
    }
    assert!(
        observed.outputs == plain.outputs,
        "the observer changes no output"
    );
}

// No NCBI counterpart (NCBI has one output per run): the block search of blastp declines a call of
// several outputs of which one is not a writer of the caller (`OutputSink::File`, `Stdout`;
// `x_query_block_plan`). The search of all queries writes each output's whole report in turn and
// creates its file where it first writes it; the block search opens every output once and writes
// them block by block. Over queries that make several blocks, two outputs to one file leave the
// two reports one after the other (one handle of the file, `KeptFile`; the blocks would write
// each block's parts in turn), and an output whose file cannot be created stops the call after the
// first output's whole report (the blocks would stop after the first block's part of it).
#[test]
fn several_file_outputs_are_written_one_after_the_other() {
    let (query, subject) = block_inputs();
    let (queries, subjects) = (queries(&query.0), subjects(&subject));
    let args = || blastp_args(&query.0, &subject, &["-evalue", "0.001"]);
    let whole = run_formats(&["6", "7"], false, |outputs| {
        run_local_blastp(
            args(),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            "",
            "",
            outputs,
        )
    });
    assert!(
        !whole.outputs[0].is_empty(),
        "the fixture must produce hits"
    );
    let call = |first: &Path, second: &Path| {
        let mut diagnostics = Vec::new();
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: vec![
                FormatOutput {
                    outfmt: b"6",
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::File(first),
                },
                FormatOutput {
                    outfmt: b"7",
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::File(second),
                },
            ],
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        run_local_blastp(
            args(),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            "",
            "",
            &mut outputs,
        )
    };

    // `TempFasta` removes the files when dropped, also when an assertion fails.
    let shared = TempFasta(temp_path("blocks_shared_out.txt"));
    call(&shared.0, &shared.0).expect("run_local");
    let written = std::fs::read(&shared.0).expect("the file");
    let both = whole.outputs.concat();
    assert!(
        written == both,
        "two outputs to one file leave the reports one after the other: {} bytes, not {}",
        written.len(),
        both.len()
    );

    let first = TempFasta(temp_path("blocks_first_out.txt"));
    let missing = temp_path("blocks_no_such_dir").join("out7.txt");
    call(&first.0, &missing).expect_err("the second output's file cannot be created");
    let written = std::fs::read(&first.0).expect("the first file");
    assert!(
        written == whole.outputs[0],
        "the first report is whole when the second output fails: {} bytes, not {}",
        written.len(),
        whole.outputs[0].len()
    );
}

// No NCBI counterpart: the hit records of the blastp search in blocks (`x_query_blocks.rs`; Web
// ABI v2 emits their subject lengths and titles) are those of the search of all queries. The
// call with all writers, the hit records and an observer takes the blocks over queries that make
// four of them; the reference is the same search in a shape the block search declines but that
// still gives the records: outfmt 6 to a writer and outfmt 7 to a file that `run_local` creates
// (`x_query_block_plan`). The records, compared as `Debug` text, and the outfmt 6 and 7 bytes
// must be equal.
#[test]
fn the_hit_records_of_the_block_search_are_those_of_the_search_of_all_queries() {
    use std::sync::{Arc, Mutex};

    use crate::report::PairwiseHit;

    let (query, subject) = block_inputs();
    let (queries, subjects) = (queries(&query.0), subjects(&subject));
    let args = || blastp_args(&query.0, &subject, &["-evalue", "0.001"]);
    let blocked = run_formats_with(&["6", "7"], true, true, |outputs| {
        run_local_blastp(
            args(),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            "",
            "",
            outputs,
        )
    });
    assert!(!blocked.hits.is_empty(), "the fixture must produce hits");

    let file = temp_path("blocks_records_out7.txt");
    let (mut rows, mut diagnostics) = (Vec::new(), Vec::new());
    let collected = Arc::new(Mutex::new(Vec::new()));
    let sink = collected.clone();
    let mut on_hits =
        move |hits: Arc<Vec<PairwiseHit>>| sink.lock().unwrap().extend_from_slice(&hits);
    {
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: vec![
                FormatOutput {
                    outfmt: b"6",
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(&mut rows),
                },
                FormatOutput {
                    outfmt: b"7",
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::File(&file),
                },
            ],
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: Some(&mut on_hits),
            observer: None,
        };
        run_local_blastp(
            args(),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            "",
            "",
            &mut outputs,
        )
        .expect("run_local");
    }
    let commented = std::fs::read(&file).expect("the file");
    let _ = std::fs::remove_file(&file);
    let unblocked = collected.lock().unwrap().clone();
    assert!(blocked.outputs[0] == rows, "outfmt 6");
    assert!(blocked.outputs[1] == commented, "outfmt 7");
    assert_eq!(blocked.diagnostics, diagnostics);
    assert_eq!(blocked.hits.len(), unblocked.len(), "number of records");
    let debug = |hits: &[PairwiseHit]| {
        hits.iter()
            .map(|hit| format!("{hit:?}\n"))
            .collect::<String>()
    };
    assert!(
        debug(&blocked.hits) == debug(&unblocked),
        "the hit records of the blocks differ from those of the search of all queries"
    );
}

// Line RG-KB item 12d (2026-11-29): with `-parse_deflines`, outfmt 0 of a query that is also a
// subject and has masks is written, each mask at the first row whose Seq-id matches its id and
// whose range meets it, as NCBI BLAST+ draws it (it was refused, line WQA's sweep, D7,
// 2026-11-19). Over queries that would make blocks, a call of outfmt 6 and 0, whether outfmt 0
// fails alone (`FormatRefusal::FailsAlone`, LOSAT Web's outfmt 0 when the argv asks for another
// format) or fails the call, writes each format as the call of that format alone does.
#[test]
fn outfmt_0_of_a_query_that_is_also_a_subject_with_masks_is_written() {
    use crate::api::local_blast::FormatRefusal;
    let (query, _) = block_inputs();
    let first = read_records(&query.0).remove(0);
    let mut letters = first.seq().to_vec();
    letters[..20].make_ascii_lowercase();
    let subject = TempFasta::new("blocks_shared_subject.faa", &[("c0q0", &letters)]);
    let extra = ["-parse_deflines", "-lcase_masking", "-evalue", "0.001"];
    let args = || blastp_args(&query.0, &subject.0, &extra);
    let command = Commands::Blastp(args());
    let crate::api::InputRecords {
        query: queries,
        subject: subjects,
        ..
    } = crate::api::input::read_search_inputs(
        crate::api::Program::Blastp,
        &command,
        Some(crate::api::input::RecordFiles::default()),
        true,
        &std::fs::read(&query.0).unwrap(),
        &std::fs::read(&subject.0).unwrap(),
    )
    .map_err(|error| error.to_string())
    .unwrap();
    assert!(queries[0]
        .believed()
        .is_some_and(|ids| ids.shared.is_some()));
    let alone = |format: &str| {
        let run = run_formats(&[format], false, |outputs| {
            run_local_blastp(
                args(),
                &queries,
                &crate::api::QueryEnd::Input,
                &subjects,
                "",
                "",
                outputs,
            )
        });
        run.outputs.into_iter().next().unwrap()
    };
    let (six_alone, zero_alone) = (alone("6"), alone("0"));
    assert!(!six_alone.is_empty(), "the fixture must produce hits");
    assert!(!zero_alone.is_empty(), "outfmt 0 is written");
    for fails_alone in [true, false] {
        let (mut six, mut zero, mut diagnostics) = (Vec::new(), Vec::new(), Vec::new());
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: vec![
                FormatOutput {
                    outfmt: b"6",
                    sink: OutputSink::Writer(&mut six),
                    refusal: FormatRefusal::FailsCall,
                },
                FormatOutput {
                    outfmt: b"0",
                    sink: OutputSink::Writer(&mut zero),
                    refusal: if fails_alone {
                        FormatRefusal::FailsAlone
                    } else {
                        FormatRefusal::FailsCall
                    },
                },
            ],
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        let result = run_local_blastp(
            args(),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            "",
            "",
            &mut outputs,
        );
        result.expect("the call");
        assert!(
            outputs.formats[1].refusal.take_refused().is_none(),
            "outfmt 0 is written"
        );
        drop(outputs);
        assert!(six == six_alone, "outfmt 6 as the call of outfmt 6 alone");
        assert!(zero == zero_alone, "outfmt 0 as the call of outfmt 0 alone");
    }
}

// Line RG-XT item X7-2h step 3: a call decides a record found as a query format by format
// (`report_prep::refuse_unreportable`, `query_bioseq::HeldRefusals`). The generated id `Query_1`
// of a query read without `-parse_deflines`, a record of the database `db_search/of1/qid`, is
// refused by outfmt 0 alone and written by outfmt 6 and 7. Where outfmt 0 fails alone
// (`FormatRefusal::FailsAlone`, LOSAT Web's setting), the call writes outfmt 6 and 7 as their
// calls alone and outfmt 0 holds the error of its call alone.
#[test]
fn a_format_that_refuses_a_generated_id_alone_leaves_the_others_as_alone() {
    use crate::api::local_blast::{run_local_database_blastp, FormatRefusal};
    use crate::blastinput::ncbi_environment::ApplicationSettings;
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let query = manifest.join("tests/db_search/of1/qid_q1.fa");
    let records = reader_records(&query, ReaderConfig::query("BLASTP", true, true));
    let [query_name, database] =
        [&query, &manifest.join("tests/db_search/of1/qid")].map(|path| path.display().to_string());
    // The call of `formats` (outfmt, whether it fails alone): its result, each format's bytes
    // and the error of each format that failed alone.
    let search = |formats: &[(&str, bool)]| {
        let argv = ["losat", "blastp", "-query", &query_name, "-db", &database];
        let Commands::Blastp(args) = try_parse_from(argv).expect("argv").command else {
            unreachable!("blastp's arguments")
        };
        let mut sinks: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
        let mut diagnostics = Vec::new();
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: formats
                .iter()
                .zip(sinks.iter_mut())
                .map(|(&(outfmt, fails_alone), sink)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    refusal: if fails_alone {
                        FormatRefusal::FailsAlone
                    } else {
                        FormatRefusal::FailsCall
                    },
                    sink: OutputSink::Writer(sink),
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        let result = run_local_database_blastp(
            args,
            &records,
            &crate::api::QueryEnd::Input,
            ApplicationSettings::default(),
            &mut outputs,
        );
        let refused: Vec<Option<String>> = outputs
            .formats
            .iter_mut()
            .map(|format| format.refusal.take_refused().map(|error| error.to_string()))
            .collect();
        drop(outputs);
        (result.map_err(|error| error.to_string()), sinks, refused)
    };
    let (six, seven) = (search(&[("6", false)]), search(&[("7", false)]));
    assert!(six.0.is_ok() && !six.1[0].is_empty(), "outfmt 6 alone");
    assert!(seven.0.is_ok() && !seven.1[0].is_empty(), "outfmt 7 alone");
    let zero = search(&[("0", false)])
        .0
        .expect_err("outfmt 0 alone refuses");
    let (result, sinks, refused) = search(&[("6", false), ("0", true), ("7", false)]);
    assert_eq!(result, Ok(()), "the call");
    assert_eq!(
        refused,
        [None, Some(zero), None],
        "the formats that failed alone"
    );
    assert!(
        sinks[0] == six.1[0],
        "outfmt 6 as the call of outfmt 6 alone"
    );
    assert!(
        sinks[2] == seven.1[0],
        "outfmt 7 as the call of outfmt 7 alone"
    );
}

/// A search of BLASTP's engine with psiblast's command line `argv` that writes the formats
/// `formats` in one call, each to its own writer: the call's result and each format's bytes.
fn search_formats(argv: &[&str], formats: &[&str]) -> (anyhow::Result<()>, Vec<Vec<u8>>) {
    let value = |option: &str| {
        let at = argv.iter().position(|word| *word == option).expect(option);
        Path::new(argv[at + 1])
    };
    let Commands::Psiblast(args) = try_parse_from(argv).expect("argv").command else {
        unreachable!("psiblast's arguments")
    };
    // The records with their ids, as the command line's `-parse_deflines` reads them.
    let read = |option, config: ReaderConfig| {
        reader_records(value(option), config.with_parse_deflines(true))
    };
    let mut sinks: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
    let mut diagnostics = Vec::new();
    let result = run_local_blastp(
        args.into_blastp_args().expect("psiblast args"),
        &read("-query", ReaderConfig::query("BLASTP", true, true)),
        &crate::api::QueryEnd::Input,
        &read("-subject", ReaderConfig::subject("BLASTP", true, true)),
        "",
        "",
        &mut ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: formats
                .iter()
                .zip(sinks.iter_mut())
                .map(|(outfmt, sink)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(sink),
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        },
    );
    (result, sinks)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// Each format of a library call is checked by its own command line's batches
// (`report_prep::FormatReads`): psiblast's outfmt 8 never prefetches, so its run's PSSM reads the
// records one by one and the read of emb||LOCUSZ finds gb||LOCUSZ (row db.x7.s7.ps.ge8.reject),
// also after outfmt 6 or 0, whose run prefetches; the call of outfmt 6 and 0 prefetches and writes.
// The call of outfmt 6 and 8 was checked by outfmt 6's batches and wrote outfmt 8 from the PSSM
// of the prefetched records (line DBID item s7wk-pscut, fix round 1d; probes
// `blastdb-ids-20261021/R/ad74/s7dl/fix1d3/p/`, lib.*.pd.f6f8 and f0f8).
#[test]
fn a_later_format_is_checked_by_its_own_runs_prefetch() {
    let run = |formats: &[&str]| {
        search_formats(
            &[
                "losat",
                "psiblast",
                "-query",
                "tests/db_search/x7s7/q_ge.fa",
                "-subject",
                "tests/db_search/x7s7/s_ur.fa",
                "-parse_deflines",
                "-num_iterations",
                "2",
            ],
            formats,
        )
    };
    let six = "6 qseqid sseqid";
    for formats in [[six, "8"], ["0", "8"], ["8", six]] {
        let error = run(&formats)
            .0
            .expect_err("a run of outfmt 8 refuses")
            .to_string();
        assert!(
            error.contains("finds one for the other"),
            "{formats:?}: {error}"
        );
    }
    let (result, sinks) = run(&[six, "0"]);
    result.expect("outfmt 6 and 0 prefetch");
    assert!(sinks.iter().all(|sink| !sink.is_empty()));
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:256-309
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:420-450
// Each format of a library call holds what its own command line's run read in the earlier calls
// (`db_subject::FormatRecordHits`): outfmt 6's prefetch loads all of qe's hits, gb||LOCUSZ too,
// where outfmt 8's run reads only the subjects of qe's PSSM (emb||LOCUSZ); the PSSM of qrg then
// reads gb||LOCUSZ, which finds emb||LOCUSZ, and takes its letters (NCBI's outfmt 8 alone writes
// other scores in qrg's round 2 than with `PRE_FETCH_SEQS_LIMIT=2147483647`; probe
// `blastdb-ids-20261021/R/ad75/s7dl/s1/`). The run kept the first format's records for every
// format, and outfmt 8 after outfmt 6 found gb||LOCUSZ held and wrote those scores (line DBID
// item s7wk-pscut, combined review S1).
#[test]
fn a_later_format_holds_what_its_own_run_read_for_the_earlier_queries() {
    let run = |formats: &[&str]| {
        search_formats(
            &[
                "losat",
                "psiblast",
                "-query",
                "tests/db_search/x7s7/q_w.fa",
                "-subject",
                "tests/db_search/x7s7/s_ur.fa",
                "-parse_deflines",
                "-num_iterations",
                "2",
            ],
            formats,
        )
    };
    let six = "6 qseqid sseqid";
    for formats in [&["8"][..], &[six, "8"], &["8", six]] {
        let error = run(formats)
            .0
            .expect_err("the PSSM of qrg reads gb||LOCUSZ, which finds emb||LOCUSZ")
            .to_string();
        assert!(
            error.contains("finds one for the other"),
            "{formats:?}: {error}"
        );
    }
    let (result, sinks) = run(&[six]);
    result.expect("outfmt 6 prefetches");
    assert!(!sinks[0].is_empty());
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:264-288
// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:408-414
// psiblast's round 2 with `-subject` writes NCBI's engine error as its archive, which lists no
// record, and the run ends with exit 3 (`report_write::psi_archive_fails`). Probes x.ps.i2.B.p0,
// p1 and pd and x.ps.i2.C.* (`blastdb-ids-20261021/R/ad77/s7dl/p/`, `run_x.sh`, NCBI BLAST+
// 2.17.0: round 1's archive, then the error archive): LOSAT refused round 2's call, whose records
// round 1 had read before its archive looked them up (line DBID s7dl fix 7). `pir||ABCD` first
// (B), whose archive lists it for `pir|ABCD|`, and `pir|ABCD|` first (A).
#[test]
fn a_later_rounds_archive_of_subjects_is_the_engine_error_unchecked() {
    for subject in [
        "tests/db_search/x7s7/s_pb.fa",
        "tests/db_search/x7s7/s_pa.fa",
    ] {
        let (result, sinks) = search_formats(
            &[
                "losat",
                "psiblast",
                "-query",
                "tests/db_search/x7s7/q_pf.fa",
                "-subject",
                subject,
                "-parse_deflines",
                "-evalue",
                "10",
                "-num_iterations",
                "2",
            ],
            &["11"],
        );
        let error = result
            .expect_err("round 2's archive is the engine error")
            .to_string();
        assert!(
            error.contains("Empty reference") && !error.contains("looks them up"),
            "{subject}: {error}"
        );
        assert!(!sinks[0].is_empty(), "{subject}: round 1's archive");
    }
}

/// psiblast's or deltablast's command line `argv` run as the command line runs it, its report
/// written to a file of its own (`-out`) and removed: the run's error, with its causes.
fn command_line_error(argv: &[&str]) -> Option<String> {
    let out = temp_path("out");
    let mut argv = argv.to_vec();
    argv.extend(["-out", out.to_str().expect("a UTF-8 path")]);
    let settings = crate::blastinput::ncbi_environment::ApplicationSettings::default();
    let result = match try_parse_from(argv).expect("argv").command {
        Commands::Psiblast(args) => crate::algorithm::psiblast::run(args, settings),
        Commands::Deltablast(args) => crate::algorithm::deltablast::run(args, settings),
        _ => unreachable!("psiblast's or deltablast's arguments"),
    };
    let _ = std::fs::remove_file(&out);
    result.err().map(|error| format!("{error:#}"))
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:264-288
// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:408-414
// psiblast's search of an `-in_msa` PSSM with `-subject`: its archive of round 1 is NCBI's engine
// error, which lists no record, so the records whose listing `archive_listed` refuses
// (`gb|LOCUSV.1|`, `tpg|LOCUSV.2|`, `gb|LOCUSV|`) are not checked (`report_write::
// psi_archive_fails`): NCBI BLAST+ 2.17.0 exits 3 with `Empty reference for CSearchDatabase`
// (line DBID s7dl review 5, S1, cells m.ps.inp.vo.f11 of `-in_pssm`,
// `blastdb-ids-20261021/R/ad80/s7dlrv5/work/p/`, and msa_vo of `-in_msa`, `R/ad81/s7dl/fix8/p/`).
#[test]
fn a_pssm_searchs_archive_of_subjects_is_the_engine_error_unchecked() {
    let error = command_line_error(&[
        "losat",
        "psiblast",
        "-in_msa",
        "tests/fixtures/msa/ps6_b_db_0.aln",
        "-subject",
        "tests/db_search/x7s7/s_vo.fa",
        "-parse_deflines",
        "-outfmt",
        "11",
    ])
    .expect("the archive is the engine error");
    assert!(
        error.contains("Empty reference") && !error.contains("subject record"),
        "{error}"
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:360-362
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:490-497
// deltablast's round 1 writes its batch's archive, of its queries, not the engine error of a PSSM
// search, though round 1's arguments carry the CDD PSSM (`report_write::delta_batch_archive`): its
// records are checked. NCBI BLAST+ 2.17.0 lists `tpg|LOCUSV.2|` in the place of `gb|LOCUSV|`,
// which `archive_listed` refuses as an unsure choice (line DBID s7dl review 5, B1, cell
// w.dl.i1.vo.f11, `blastdb-ids-20261021/R/ad80/s7dlrv5/work/p/`; LOSAT had listed `gb|LOCUSV|` as
// itself).
#[test]
fn deltablasts_round_1_archive_of_subjects_is_checked() {
    let error = command_line_error(&[
        "losat",
        "deltablast",
        "-query",
        "tests/db_search/x7s7/q_l.fa",
        "-subject",
        "tests/db_search/x7s7/s_vo.fa",
        "-parse_deflines",
        "-rpsdb",
        "tests/db_search/delta/deltatest",
        "-outfmt",
        "11",
    ])
    .expect("the records are refused");
    assert!(
        error.contains("gb|LOCUSV|") && error.contains("may find several subject records"),
        "{error}"
    );
}

/// A library call of BLASTP's engine with the command line `argv` (blastp's or psiblast's, with
/// `-subject` or `-db`; paths under `tests/` are the crate's) that writes the formats `formats`
/// (outfmt, whether it fails alone: `FormatRefusal::FailsAlone`, else `FailsCall`), each to its
/// own writer: the call's result, each format's bytes, the error of each format that failed
/// alone and the call's posts (`ReportOutputs::diagnostics`). The records are read as the library's call reads them (`api::input::read_search_inputs`,
/// whose ids under `-parse_deflines` the search keeps: `api::input::set_id_scope`).
fn search_refusing(argv: &[&str], formats: &[(&str, bool)]) -> Refusing {
    search_receiving(argv, formats, false).0
}

/// What [`search_refusing`] gives: the call's result, each format's bytes, the error of each
/// format that failed alone and the call's posts.
type Refusing = (
    Result<(), String>,
    Vec<Vec<u8>>,
    Vec<Option<String>>,
    Vec<u8>,
);

/// [`search_refusing`], whose caller takes the later formats' query warnings where `receives`
/// (`ReportOutputs::later_warnings`, as LOSAT Web does): also each format's receiver.
fn search_receiving(
    argv: &[&str],
    formats: &[(&str, bool)],
    receives: bool,
) -> (Refusing, Vec<Vec<u8>>) {
    use crate::api::local_blast::{run_local_database_blastp, FormatRefusal};
    use crate::blastinput::ncbi_environment::ApplicationSettings;
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let argv: Vec<String> = argv
        .iter()
        .map(|word| match word.starts_with("tests/") {
            true => manifest.join(word).display().to_string(),
            false => (*word).to_owned(),
        })
        .collect();
    let file = |option: &str| match argv.iter().position(|word| word == option) {
        Some(at) => std::fs::read(&argv[at + 1]).expect(option),
        None => Vec::new(),
    };
    let mut command = try_parse_from(&argv).expect("argv").command;
    let program = match command {
        Commands::Blastp(_) => crate::api::Program::Blastp,
        _ => crate::api::Program::Psiblast,
    };
    let crate::api::InputRecords {
        query,
        query_end,
        subject,
        id_scope,
    } = crate::api::input::read_search_inputs(
        program,
        &command,
        None,
        true,
        &file("-query"),
        &file("-subject"),
    )
    .expect("records");
    crate::api::input::set_id_scope(&mut command, id_scope.as_ref());
    let args = match command {
        Commands::Blastp(args) => args,
        Commands::Psiblast(args) => args.into_blastp_args().expect("psiblast args"),
        _ => unreachable!("blastp's or psiblast's arguments"),
    };
    let mut sinks: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
    let mut diagnostics: Vec<u8> = Vec::new();
    let mut later: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
    let mut outputs = ReportOutputs {
        other_outfmts: &[],
        html_posts: None,
        formats: formats
            .iter()
            .zip(sinks.iter_mut())
            .map(|(&(outfmt, fails_alone), sink)| FormatOutput {
                outfmt: outfmt.as_bytes(),
                refusal: if fails_alone {
                    FormatRefusal::FailsAlone
                } else {
                    FormatRefusal::FailsCall
                },
                sink: OutputSink::Writer(sink),
            })
            .collect(),
        diagnostics: &mut diagnostics,
        later_warnings: receives.then_some(&mut later[..]),
        hits: None,
        observer: None,
    };
    let result = match argv.iter().any(|word| word == "-subject") {
        true => run_local_blastp(args, &query, &query_end, &subject, "", "", &mut outputs),
        false => run_local_database_blastp(
            args,
            &query,
            &query_end,
            ApplicationSettings::default(),
            &mut outputs,
        ),
    };
    let refused: Vec<Option<String>> = outputs
        .formats
        .iter_mut()
        .map(|format| format.refusal.take_refused().map(|error| error.to_string()))
        .collect();
    drop(outputs);
    (
        (
            result.map_err(|error| error.to_string()),
            sinks,
            refused,
            diagnostics,
        ),
        later,
    )
}

/// Each format of `formats` (outfmt, whether its command line alone refuses) of the command line
/// `argv` is judged in one library call as its command line alone (line RG item X7-2h, lead
/// answers L8 and Q1): the formats marked refuse alone and the others write; the call where the
/// marked formats fail alone (`FailsAlone`, the Web's) holds their alone errors and writes the
/// others' alone bytes; the call where every format fails the call (`FailsCall`, the library's)
/// fails with the first marked format's alone error.
fn assert_formats_as_alone(argv: &[&str], formats: &[(&str, bool)]) {
    let alone: Vec<Result<Vec<u8>, String>> = formats
        .iter()
        .map(|&(outfmt, _)| {
            let (result, mut sinks, ..) = search_refusing(argv, &[(outfmt, false)]);
            result.map(|()| sinks.remove(0))
        })
        .collect();
    for (&(outfmt, refuses), alone) in formats.iter().zip(&alone) {
        assert_eq!(
            alone.as_ref().err().is_some(),
            refuses,
            "outfmt {outfmt} alone: {:?}",
            alone.as_ref().err()
        );
    }
    let alone_errors: Vec<Option<String>> = alone
        .iter()
        .map(|alone| alone.as_ref().err().cloned())
        .collect();
    let (result, sinks, refused, _) = search_refusing(argv, formats);
    assert_eq!(result, Ok(()), "the call");
    assert_eq!(refused, alone_errors, "the formats that failed alone");
    for ((&(outfmt, _), sink), alone) in formats.iter().zip(&sinks).zip(&alone) {
        if let Ok(bytes) = alone {
            assert!(
                sink == bytes,
                "outfmt {outfmt} as the call of outfmt {outfmt} alone"
            );
        }
    }
    let fails_call: Vec<(&str, bool)> =
        formats.iter().map(|&(outfmt, _)| (outfmt, false)).collect();
    assert_eq!(
        search_refusing(argv, &fails_call).0.err(),
        alone_errors.into_iter().flatten().next(),
        "the call that fails with the first refused format's alone error"
    );
}

// The merge of NCBI BLAST+'s query-anchored section of an `-ungapped` search that shows an HSP of
// length 0 (`empty_alignments::refuse_merge_frees`; NCBI BLAST+ 2.17.0 crashed on outfmt 1 and
// wrote outfmt 6 and 0 alone) is a refusal of the query-anchored formats' writers: the other
// formats of the call write as their command lines alone (line RG item X7-2h step 5b, lead answer
// L8; until then the call failed in every format).
#[test]
fn a_query_anchored_format_that_refuses_a_merge_alone_leaves_the_others_as_alone() {
    let argv = [
        "losat",
        "blastp",
        "-query",
        "tests/fasta/outfmt0/len0_l0015_q.faa",
        "-subject",
        "tests/fasta/outfmt0/len0_l0015_s.faa",
        "-window_size",
        "0",
        "-word_size",
        "7",
        "-threshold",
        "9",
        "-matrix",
        "PAM30",
        "-evalue",
        "1e5",
        "-seg",
        "yes",
        "-ungapped",
        "-comp_based_stats",
        "0",
    ];
    assert_formats_as_alone(&argv, &[("1", true), ("6", false), ("0", false)]);
}

// A query whose own record is a reported subject under `-parse_deflines` (a `-subject` record, or
// a database sequence that the query's scope finds as the query), whose query-anchored section
// NCBI BLAST+ 2.17.0 aborts on (`pairwise::blastp_section_aborts`; it aborted on outfmt 1 to 4
// and wrote outfmt 6, 0 and 18 alone), is a refusal of the query-anchored formats' writers: the
// other formats of the call write as their command lines alone, in blastp and psiblast (line RG
// item X7-2h step 5b, lead answer L8; until then the call failed in every format).
#[test]
fn a_query_anchored_format_that_refuses_a_querys_own_section_alone_leaves_the_others_as_alone() {
    for program in ["blastp", "psiblast"] {
        let query = [
            "losat",
            program,
            "-query",
            "tests/db_search/of1/selfseg3.fa",
        ];
        let options = ["-parse_deflines", "-seg", "yes"];
        let subject = [
            &query[..],
            &["-subject", "tests/db_search/of1/selfseg3.fa"],
            &options,
        ]
        .concat();
        assert_formats_as_alone(
            &subject,
            &[("6", false), ("1", true), ("0", false), ("3", true)],
        );
        let database = [
            &query[..],
            &["-db", "tests/db_search/of1/selfseg3"],
            &options,
        ]
        .concat();
        // psiblast's organism report keeps the uncut hit lists, which its other formats cut
        // after the round's PSSM, so the library searches it apart (`api::run::search_groups`)
        // and one search of the engine never holds it with them.
        let organism_report: &[(&str, bool)] = match program {
            "blastp" => &[("18", false)],
            _ => &[],
        };
        assert_formats_as_alone(
            &database,
            &[&[("6", false), ("2", true), ("0", false)], organism_report].concat(),
        );
    }
}

/// A database search's command line of `program` on `database` (its volumes, under the crate's
/// `tests/db_search/multidb`) with `qp1` and the options `options`.
fn multidb_argv<'a>(program: &'a str, database: &'a str, options: &[&'a str]) -> Vec<&'a str> {
    let query = "tests/db_search/multidb/pq_1.faa";
    [
        &["losat", program, "-query", query, "-db", database][..],
        options,
    ]
    .concat()
}

/// The letters of the record of `tests/db_search/multidb/<file>` whose definition line starts with
/// `id`.
fn multidb_letters(file: &str, id: &str) -> Vec<u8> {
    db_search_letters(&format!("multidb/{file}"), id)
}

/// The letters of the record of `tests/db_search/<file>` whose definition line starts with `id`.
fn db_search_letters(file: &str, id: &str) -> Vec<u8> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/db_search")
        .join(file);
    let text = std::fs::read_to_string(path).expect(file);
    let record = text
        .split('>')
        .find(|record| record.starts_with(id))
        .expect(id);
    record.lines().skip(1).flat_map(str::bytes).collect()
}

/// The volumes `names` of `tests/db_search/multidb` as one `-db` value.
fn multidb_volumes(names: &[&str]) -> String {
    let names: Vec<String> = names.iter().map(|name| format!("multidb/{name}")).collect();
    db_search_volumes(&names.iter().map(String::as_str).collect::<Vec<_>>())
}

/// The volumes `names` (paths under `tests/db_search`) as one `-db` value.
fn db_search_volumes(names: &[&str]) -> String {
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let volumes: Vec<String> = names
        .iter()
        .map(|name| directory.join(name).display().to_string())
        .collect();
    volumes.join(" ")
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
// Each format of a library call loads its subjects as its own command line's batches do: outfmt 8
// never prefetches, outfmt 6, 0 and 5 do, and gi|5201|ref|NP_100001.1| of xpP, loaded one by one,
// answers vpP's ref|NP_100001| weakly, where the prefetch gives each its own sequence (NCBI
// BLAST+ 2.17.0 and each format alone; line RG item X7-2h PR 2 step b2). The call took the first
// format's batches for every format: after outfmt 8 the others wrote xpP's record for vpP's.
#[test]
fn each_format_loads_its_subjects_as_its_own_runs_batches() {
    let database = multidb_volumes(&["xpP", "vpP"]);
    let argv = multidb_argv("blastp", &database, &[]);
    for formats in [["8", "6"], ["8", "0"], ["8", "5"], ["6", "8"], ["0", "8"]] {
        assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// A format whose batches prefetch by the other answer than the call's first format's
// (`db_subject::FormatAnswer::by_other`) fails with the error of its run alone where its batches'
// prefetch stops, and only it: outfmt 8 never prefetches, and its run of ldo_qc.faa on `lda ldp`
// goes on, where the prefetch of outfmt 6, and of a table that reads nothing of the subject, stops
// at the lookup of `ref|NP_000002.1|` in a list with a database that has no accession table (NCBI
// BLAST+ 2.17.0 alone, blastp and psiblast: `BLAST Database error: DB contains no accession
// info.`, exit status 2).
// Under `FailsAlone` that format fails alone with that error and writes nothing, and outfmt 8
// writes its alone bytes; under `FailsCall` the call fails with that error, the error of the
// refused format of lowest position (line RG item X7-2h PR 2 step b2, lead decision L19 (1) and
// ad-RG-XT-78). The other batches' stop failed the call in every format; then the later format
// failed with LOSAT's refusal of that stop, and the table wrote its rows.
#[test]
fn a_format_whose_own_batches_stop_fails_alone_where_the_first_format_goes_on() {
    let database = multidb_volumes(&["lda", "ldp"]);
    let query = "tests/db_search/multidb/ldo_qc.faa";
    // psiblast, whose prefetch reads its whole traceback hit lists, the same (lead item
    // L2-STOPTEXT of ad-RG-XT-78: the call gave LOSAT's refusal of the stop).
    for program in ["blastp", "psiblast"] {
        let argv = ["losat", program, "-query", query, "-db", database.as_str()];
        assert_later_format_fails_as_alone(&argv, program);
        if program == "blastp" {
            assert_archive_beside_later_stop(&argv, program);
        }
    }
}

/// [`a_format_whose_own_batches_stop_fails_alone_where_the_first_format_goes_on`]'s checks of the
/// call `argv` (ldo_qc.faa on `lda ldp`): outfmt 8 goes on with its alone bytes, and outfmt 6
/// fails with the error of its run alone, `DB contains no accession info.`, alone under
/// `FailsAlone` and the call's under `FailsCall`.
fn assert_later_format_fails_as_alone(argv: &[&str], what: &str) {
    let (eight, eight_alone, ..) = search_refusing(argv, &[("8", false)]);
    assert_eq!(eight, Ok(()), "{what}: outfmt 8 alone");
    for later in ["6 qseqid evalue", "6"] {
        let alone = search_refusing(argv, &[(later, false)])
            .0
            .expect_err("the later format alone stops at its prefetch");
        assert_eq!(
            alone.trim_end(),
            "LOSAT database error: DB contains no accession info.",
            "{what}: outfmt {later} alone"
        );
        let (result, sinks, refused, _) = search_refusing(argv, &[("8", true), (later, true)]);
        assert_eq!(
            result,
            Ok(()),
            "{what}, {later}: the call where formats fail alone"
        );
        assert!(
            sinks[0] == eight_alone[0],
            "{what}, {later}: outfmt 8 as alone"
        );
        assert_eq!(refused[0], None, "{what}, {later}: outfmt 8 goes on");
        assert_eq!(
            refused[1].as_ref(),
            Some(&alone),
            "{what}, {later}: its alone error"
        );
        assert!(
            sinks[1].is_empty(),
            "{what}, {later}: the refused format writes nothing"
        );
        assert_eq!(
            search_refusing(argv, &[("8", false), (later, false)]).0,
            Err(alone),
            "{what}, {later}: the call where formats fail the call"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// A format whose batches prefetch by the other answer than the call's first format's, and whose run
// alone writes texts before its stop that the call models for its first format only, fails with
// the error of its run alone, as where it writes none
// (`a_format_whose_own_batches_stop_fails_alone_where_the_first_format_goes_on`): ldo_qc.faa on
// `lda ldp` with `taxdb.bti` on the search path (`BLASTDB=tests/seqdb/taxdb/good`), blastp, and
// psiblast, whose prefetch reads its whole traceback hit lists (NCBI BLAST+ 2.17.0 alone, each:
// `BLAST Database error: DB contains no accession info.`, exit status 2). The call gave LOSAT's
// refusal "in a call whose first format reads no subject before its report" (line RG item X7-2h
// PR 2 step b2, lead item L2-STOPTEXT of ad-RG-XT-78).
#[test]
fn a_format_whose_batches_stop_after_texts_fails_with_its_alone_error() {
    let test = "a_format_whose_batches_stop_after_texts_fails_with_its_alone_error";
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/good");
    let taxdb = taxdb.display().to_string();
    if !lib_child_support::in_child(module_path!(), test, &[("BLASTDB", taxdb.as_str())]) {
        return;
    }
    let database = multidb_volumes(&["lda", "ldp"]);
    let query = "tests/db_search/multidb/ldo_qc.faa";
    for program in ["blastp", "psiblast"] {
        let argv = ["losat", program, "-query", query, "-db", database.as_str()];
        assert_later_format_fails_as_alone(&argv, program);
        if program == "blastp" {
            assert_archive_beside_later_stop(&argv, program);
        }
    }
}

/// The checks of the call `argv` (ldo_qc.faa on `lda ldp`, blastp, whose archive never
/// prefetches) of an archive (outfmt 11) before outfmt 6, whose run alone stops at its batches'
/// prefetch: the archive writes its alone bytes and outfmt 6 fails alone with the error of its
/// run alone under `FailsAlone` (the positions of the call's formats hold the archive's); under
/// `FailsCall` the call fails with that error, and the archive is the error archive of that
/// error (`ReportOutputs::finish_archive`), as the command line's of outfmt 6's error, whatever
/// the call models of that run's texts before its stop (line RG item X7-2h PR 2, HANDOVER19 Left
/// 3).
fn assert_archive_beside_later_stop(argv: &[&str], what: &str) {
    let (archive, archive_alone, ..) = search_refusing(argv, &[("11", false)]);
    assert_eq!(archive, Ok(()), "{what}: outfmt 11 alone");
    let alone = search_refusing(argv, &[("6", false)])
        .0
        .expect_err("outfmt 6 alone stops at its prefetch");
    let (result, sinks, refused, _) = search_refusing(argv, &[("11", true), ("6", true)]);
    assert_eq!(result, Ok(()), "{what}: the call where formats fail alone");
    assert!(sinks[0] == archive_alone[0], "{what}: the archive as alone");
    assert_eq!(
        refused,
        [None, Some(alone.clone())],
        "{what}: outfmt 6 fails alone with its alone error"
    );
    assert!(
        sinks[1].is_empty(),
        "{what}: the refused format writes nothing"
    );
    let (result, sinks, ..) = search_refusing(argv, &[("11", false), ("6", false)]);
    assert_eq!(
        result,
        Err(alone),
        "{what}: the call where formats fail the call"
    );
    let error = b"DB contains no accession info.";
    assert!(
        sinks[0].windows(error.len()).any(|bytes| bytes == error),
        "{what}: the error archive of the call's error: {}",
        String::from_utf8_lossy(&sinks[0])
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:767-790
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:259-277
// A format whose batches prefetch by the other answer than the call's first format's
// (`db_subject::FormatAnswer::by_other`) and whose run alone ends at its first batch's prefetch,
// at a load whose taxonomy lookup reads a record of an empty `taxdb.btd`
// (`database::TaxonomyRefusal`, where NCBI crashes: `database::batch_loads_error`), fails as that
// run: mix2_q.faa on `lda`, `-evalue 1e-10`, `BLASTDB=tests/seqdb/taxdb/btd_empty`; outfmt 8 and
// 11 never prefetch and write as alone, outfmt 6, 7, 0 and 5 alone fail at that load. Under
// `FailsAlone` the later format fails alone with that error, under `FailsCall` the call fails
// with it (line RG item X7-2h PR 2 step S0b, lead ruling Q4 of ad-RG-XT-83: the stop of the
// other answer's batches is also its own taxonomy loads' refusal). The call wrote the later
// format's report (ws probe pq of PORT restart 1, 2026-12-17). A table whose rows read the
// taxonomy database (`sscinames`) failed as alone already: its rows' lookups refuse.
#[test]
fn a_format_whose_own_taxonomy_loads_refuse_fails_as_its_run_alone() {
    let test = "a_format_whose_own_taxonomy_loads_refuse_fails_as_its_run_alone";
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/btd_empty");
    let taxdb = taxdb.display().to_string();
    if !lib_child_support::in_child(module_path!(), test, &[("BLASTDB", taxdb.as_str())]) {
        return;
    }
    let database = multidb_volumes(&["lda"]);
    let argv = [
        "losat",
        "blastp",
        "-db",
        database.as_str(),
        "-query",
        "tests/db_search/multidb/mix2_q.faa",
        "-evalue",
        "1e-10",
    ];
    for first in ["8", "11"] {
        for later in ["6", "7", "0", "5", "6 qseqid sseqid evalue sscinames"] {
            assert_formats_as_alone(&argv, &[(first, false), (later, true)]);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:716-772
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288
// A later format whose batches prefetch by the other answer than the call's first format's gets
// the taxonomy database's texts of its own prefetch's loads, which its run alone posts and the
// first format's run does not (`ReportOutputs::later_warnings`): mix2_q.faa on `lda`, `-evalue
// 1e-10`, `BLASTDB=tests/seqdb/taxdb/bad_magic`; outfmt 6, 7 and 0 alone post `Error: [blastp]
// Error: Tax database file has wrong magic number.` and write their reports, outfmt 8 and 11
// post nothing (line RG item X7-2h PR 2 step S0b, lead ruling Q6 of ad-RG-XT-83). The call gave
// none of them (ws probe pq of PORT restart 1, 2026-12-17).
#[test]
fn a_later_format_whose_own_prefetch_writes_texts_gets_them_as_its_run_alone() {
    let test = "a_later_format_whose_own_prefetch_writes_texts_gets_them_as_its_run_alone";
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/bad_magic");
    let taxdb = taxdb.display().to_string();
    if !lib_child_support::in_child(module_path!(), test, &[("BLASTDB", taxdb.as_str())]) {
        return;
    }
    let database = multidb_volumes(&["lda"]);
    let argv = [
        "losat",
        "blastp",
        "-db",
        database.as_str(),
        "-query",
        "tests/db_search/multidb/mix2_q.faa",
        "-evalue",
        "1e-10",
    ];
    for first in ["8", "11"] {
        let (first_alone, ..) = search_receiving(&argv, &[(first, false)], true);
        assert_eq!(first_alone.0, Ok(()), "outfmt {first} alone");
        for later in ["6", "7", "0"] {
            let (later_alone, _) = search_receiving(&argv, &[(later, false)], true);
            assert_eq!(later_alone.0, Ok(()), "outfmt {later} alone");
            let text = String::from_utf8_lossy(&later_alone.3);
            assert!(
                text.contains("Tax database file has wrong magic number."),
                "outfmt {later} alone posts the text: {text}"
            );
            let ((result, sinks, refused, diagnostics), received) =
                search_receiving(&argv, &[(first, true), (later, true)], true);
            assert_eq!(result, Ok(()), "[{first}, {later}]: the call");
            assert_eq!(refused, [None, None], "[{first}, {later}]: no refusal");
            assert!(
                sinks[0] == first_alone.1[0] && sinks[1] == later_alone.1[0],
                "[{first}, {later}]: each format as alone"
            );
            assert_eq!(
                String::from_utf8_lossy(&diagnostics),
                String::from_utf8_lossy(&first_alone.3),
                "[{first}, {later}]: the first format's posts"
            );
            assert_eq!(
                String::from_utf8_lossy(&received[1]),
                text,
                "[{first}, {later}]: the later format's own posts"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:716-772
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:259-277
// Each format of a call whose first format (outfmt 8 or 11) prefetches nothing writes or fails as
// its run alone over the taxonomy databases whose loads write texts, throw or write nothing,
// where the formats after it prefetch with their own taxonomy loads (line RG item X7-2h PR 2 step
// S0b, lead ruling Q4 of ad-RG-XT-83): mix2_q.faa on `lda`, `-evalue 1e-10`, `BLASTDB` = each of
// `tests/seqdb/taxdb/{good, bad_magic, no_btd, btd_truncated, tabs0, offsets_swapped, no_bti}`
// (each in a child process), outfmt 6, 7, 0, 5 and a table of `sscinames` after it; which
// format refuses is that of its run alone (ws probe pq of PORT restart 1, 2026-12-17: every
// such call wrote each format as alone before step S0b, which keeps it).
#[test]
fn each_format_after_one_that_prefetches_nothing_writes_as_alone_on_every_taxonomy_database() {
    let test =
        "each_format_after_one_that_prefetches_nothing_writes_as_alone_on_every_taxonomy_database";
    let taxdbs = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb");
    for pass in [
        "good",
        "bad_magic",
        "no_btd",
        "btd_truncated",
        "tabs0",
        "offsets_swapped",
        "no_bti",
    ] {
        let taxdb = taxdbs.join(pass).display().to_string();
        // The child runs the pass of its `BLASTDB` only.
        if lib_child_support::in_child(module_path!(), test, &[("BLASTDB", taxdb.as_str())]) {
            let database = multidb_volumes(&["lda"]);
            let argv = [
                "losat",
                "blastp",
                "-db",
                database.as_str(),
                "-query",
                "tests/db_search/multidb/mix2_q.faa",
                "-evalue",
                "1e-10",
            ];
            let refuses_alone =
                |outfmt: &str| search_refusing(&argv, &[(outfmt, false)]).0.is_err();
            let checked = std::panic::catch_unwind(|| {
                for first in ["8", "11"] {
                    for later in ["6", "7", "0", "5", "6 qseqid sseqid evalue sscinames"] {
                        assert_formats_as_alone(
                            &argv,
                            &[(first, refuses_alone(first)), (later, refuses_alone(later))],
                        );
                    }
                }
            });
            // The child's pass is its `BLASTDB`, not this iteration's.
            let blastdb = std::env::var("BLASTDB").unwrap_or_default();
            assert!(
                checked.is_ok(),
                "BLASTDB={blastdb}: a format not as alone (above)"
            );
            return;
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:767-788
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-396
// A later format whose batches prefetch by the other answer than the call's first format's gets
// NCBI's warning of its own prefetch that fails at a subject whose lookup throws on its id, which
// its run alone posts also without `taxdb.bti` and the first format's run, which prefetches
// nothing, does not: `tests/db_search/idlist/pw` (gnl|PIG|abc, gnl|ti|xyz, gnl|BL_ORD_ID|zz) with
// idlist/pwq.faa, `-evalue 1e-10`, `BLASTDB=tests/seqdb/taxdb/no_bti`; the tables of rows
// db.pfo.bp.thr.6s and .6t alone post `Warning: [blastp] Error pre-fetching sequence data` and
// write their rows, outfmt 8 and 11 post nothing (line RG item X7-2h PR 2 step S0b, HANDOVER_PORT
// 'STOP (lead hand-over, PORT-S0b5)' Left 2: the run alone of the other answer is made where its
// prefetch fails too, not only where its taxonomy loads can post).
#[test]
fn a_later_format_whose_own_prefetch_fails_gets_its_warning_as_its_run_alone_without_taxdb_bti() {
    let test =
        "a_later_format_whose_own_prefetch_fails_gets_its_warning_as_its_run_alone_without_taxdb_bti";
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/no_bti");
    let taxdb = taxdb.display().to_string();
    if !lib_child_support::in_child(module_path!(), test, &[("BLASTDB", taxdb.as_str())]) {
        return;
    }
    let database = db_search_volumes(&["idlist/pw"]);
    let argv = [
        "losat",
        "blastp",
        "-db",
        database.as_str(),
        "-query",
        "tests/db_search/idlist/pwq.faa",
        "-evalue",
        "1e-10",
    ];
    for first in ["8", "11"] {
        let (first_alone, ..) = search_receiving(&argv, &[(first, false)], true);
        assert_eq!(first_alone.0, Ok(()), "outfmt {first} alone");
        for later in [
            "6 qseqid sseqid evalue bitscore",
            "6 qseqid sseqid stitle slen",
        ] {
            let (later_alone, _) = search_receiving(&argv, &[(later, false)], true);
            assert_eq!(later_alone.0, Ok(()), "outfmt {later} alone");
            let text = String::from_utf8_lossy(&later_alone.3);
            assert!(
                text.contains("Error pre-fetching sequence data"),
                "outfmt {later} alone posts the warning: {text}"
            );
            let ((result, sinks, refused, diagnostics), received) =
                search_receiving(&argv, &[(first, true), (later, true)], true);
            assert_eq!(result, Ok(()), "[{first}, {later}]: the call");
            assert_eq!(refused, [None, None], "[{first}, {later}]: no refusal");
            assert!(
                sinks[0] == first_alone.1[0] && sinks[1] == later_alone.1[0],
                "[{first}, {later}]: each format as alone"
            );
            assert_eq!(
                String::from_utf8_lossy(&diagnostics),
                String::from_utf8_lossy(&first_alone.3),
                "[{first}, {later}]: the first format's posts"
            );
            assert_eq!(
                String::from_utf8_lossy(&received[1]),
                text,
                "[{first}, {later}]: the later format's own posts"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:767-788
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:259-277
// Later formats of a call whose first format (outfmt 8 or 11) prefetches nothing, and whose runs
// alone decide apart at a taxonomy load that throws, each write or fail as their runs alone: the
// table `6 qseqid evalue` alone catches the throw at its prefetch and writes its rows, outfmt 0
// alone is refused (mix2_q.faa on `lda`, `-evalue 1e-10`, `BLASTDB` = a copy of
// `tests/seqdb/taxdb/good` whose `taxdb.btd` does not open, mode 000). The call modelled one run
// alone for both, by the rule of all the call's formats, and refused the table (review RV-PORTS0
// B1; line RG item X7-2h PR 2 fix round 1). The same two formats without outfmt 8 or 11 first, in
// either order, prefetch in the call's own run, whose first format's run alone decides apart from
// the call's other format's (fix round 1, lead ruling of ad-RG-XT-87 at step F1a). A user that
// reads every file (root) opens the copy: the test then checks nothing.
#[cfg(unix)]
#[test]
fn later_formats_whose_runs_alone_decide_apart_at_a_load_that_throws_write_or_fail_as_alone() {
    use std::os::unix::fs::PermissionsExt;
    let test =
        "later_formats_whose_runs_alone_decide_apart_at_a_load_that_throws_write_or_fail_as_alone";
    // Made again (and unused) in the child, which reads the parent's from `BLASTDB`.
    let taxdb = crate::utils::test_dir::TempDir::unique("btd000");
    let good = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/good");
    for file in ["taxdb.btd", "taxdb.bti"] {
        std::fs::copy(good.join(file), taxdb.join(file)).expect(file);
    }
    let btd = taxdb.join("taxdb.btd");
    std::fs::set_permissions(&btd, std::fs::Permissions::from_mode(0o000)).expect("mode 000");
    if std::fs::File::open(&btd).is_ok() {
        return;
    }
    let blastdb = taxdb.display().to_string();
    if !lib_child_support::in_child(module_path!(), test, &[("BLASTDB", blastdb.as_str())]) {
        return;
    }
    let database = multidb_volumes(&["lda"]);
    let argv = [
        "losat",
        "blastp",
        "-db",
        database.as_str(),
        "-query",
        "tests/db_search/multidb/mix2_q.faa",
        "-evalue",
        "1e-10",
    ];
    let refuses_alone = |outfmt: &str| search_refusing(&argv, &[(outfmt, false)]).0.is_err();
    let table = "6 qseqid evalue";
    assert!(!refuses_alone(table), "the table alone writes");
    assert!(refuses_alone("0"), "outfmt 0 alone is refused");
    for first in [None, Some("8"), Some("11")] {
        let first = first.map(|first| (first, refuses_alone(first)));
        for later in [[(table, false), ("0", true)], [("0", true), (table, false)]] {
            let formats: Vec<(&str, bool)> = first.into_iter().chain(later).collect();
            assert_formats_as_alone(&argv, &formats);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:767-788
// A later format whose batches prefetch by the other answer than the call's first format's
// (outfmt 8 or 11, which prefetches nothing) writes and posts as its run alone over several
// batches on a taxonomy database with the offset error, whose run alone resets its scope after
// each batch (`ResetScopeHistory`; outfmt 6, 7 and 0) or keeps it (outfmt 5): `BATCH_SIZE=1`, a
// query's letters twice (each a batch), `-evalue 1e-10`, `BLASTDB` = each of the `offset*`
// variants of `tests/seqdb/taxdb` (each in a child process): mix2_q.faa's first query, both
// hitting `lda`'s one sequence (taxid 9606), and `gi|7` of `tm_cache_gi` (twelve copies of one
// protein, taxids 99990 and 150, each hit): more than ten sequences, whose loads NCBI's data
// source does not all keep across a reset (`keeps_every_load`). The call's model of that run never
// reset its scope and took the first format's (review RV-PORTS0 M2; line RG item X7-2h PR 2 fix
// round 1).
#[test]
fn a_later_formats_own_prefetches_keep_or_reset_their_scope_as_its_run_alone() {
    let test = "a_later_formats_own_prefetches_keep_or_reset_their_scope_as_its_run_alone";
    let taxdbs = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb");
    for pass in [
        "offset_last_past_end",
        "offset_last_at_end",
        "offset_mid_past_end",
        "offset_next_past_end",
        "offsets_equal",
        "offsets_swapped",
    ] {
        let taxdb = taxdbs.join(pass).display().to_string();
        let vars = [("BLASTDB", taxdb.as_str()), ("BATCH_SIZE", "1")];
        // The child runs the pass of its `BLASTDB` only.
        if lib_child_support::in_child(module_path!(), test, &vars) {
            let twice = |name: &str, letters: &[u8]| {
                let query = TempFasta::new(name, &[("q1", letters), ("q2", letters)]);
                (query.0.display().to_string(), query)
            };
            let (mix2, _mix2) = twice("twice.faa", &multidb_letters("mix2_q.faa", "mix2_u"));
            let (gi, _gi) = twice(
                "twice_gi.faa",
                &db_search_letters("tm_cache_gi.faa", "gi|7"),
            );
            let (lda, cache) = (
                multidb_volumes(&["lda"]),
                db_search_volumes(&["tm_cache_gi"]),
            );
            let searches = [(mix2.as_str(), lda.as_str()), (gi.as_str(), cache.as_str())];
            let checked = std::panic::catch_unwind(|| {
                for (query, database) in searches {
                    let argv = [
                        "losat", "blastp", "-db", database, "-query", query, "-evalue", "1e-10",
                    ];
                    for first in ["8", "11"] {
                        for later in ["6", "7", "0", "5"] {
                            assert_formats_post_as_alone(&argv, &[first, later]);
                        }
                    }
                }
            });
            // The child's pass is its `BLASTDB`, not this iteration's.
            let blastdb = std::env::var("BLASTDB").unwrap_or_default();
            assert!(
                checked.is_ok(),
                "BLASTDB={blastdb}: a format not as alone (above)"
            );
            return;
        }
    }
}

/// Each format of `formats` of the command line `argv`, in one library call where each fails
/// alone (`FailsAlone`) and the later formats take their query warnings
/// (`ReportOutputs::later_warnings`), writes, fails and posts as its command line alone: the
/// call's posts are the first format's alone, each later format's receiver holds its posts alone
/// (one that has a receiver: not outfmt 5).
fn assert_formats_post_as_alone(argv: &[&str], formats: &[&str]) {
    let alone: Vec<Refusing> = formats
        .iter()
        .map(|&outfmt| search_receiving(argv, &[(outfmt, false)], true).0)
        .collect();
    let fails_alone: Vec<(&str, bool)> = formats.iter().map(|&outfmt| (outfmt, true)).collect();
    let ((result, sinks, refused, diagnostics), received) =
        search_receiving(argv, &fails_alone, true);
    assert_eq!(result, Ok(()), "{formats:?}: the call");
    let text = |bytes: &[u8]| String::from_utf8_lossy(bytes).into_owned();
    for (at, (outfmt, alone)) in formats.iter().zip(&alone).enumerate() {
        assert_eq!(
            refused[at],
            alone.0.clone().err(),
            "{formats:?}: outfmt {outfmt} refused as alone"
        );
        if alone.0.is_ok() {
            assert!(
                sinks[at] == alone.1[0],
                "{formats:?}: outfmt {outfmt} writes as alone"
            );
        }
        // A structured later format (outfmt 5) has no receiver (`FormatOutput::later_warnings`).
        if at > 0 && *outfmt != "5" {
            assert_eq!(
                text(&received[at]),
                text(&alone.3),
                "{formats:?}: outfmt {outfmt} posts as alone"
            );
        }
    }
    assert_eq!(
        text(&diagnostics),
        text(&alone[0].3),
        "{formats:?}: the first format's posts"
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// A format whose batches prefetch by the other answer than the call's first format's, and whose
// run alone posts NCBI's warning of a UTF8String header before its stop, fails with the error of
// its run alone (line RG item X7-2h PR 2, HANDOVER19 Left 1, case U): `BATCH_SIZE=1` (each query
// a batch), blastp, `-evalue 1e-10`, the queries q0 (`t5/hd_q0.faa`) then qdual (the duplicated
// record's letters of `pdbchain/q_dual2.faa`) on `pdbdual pdo4_same pds4` (all version 4): q0
// hits pds4's `gb|DUP00001.1|`, whose lookup reads pdo4_same's copy, of a UTF8String title, first
// (the warning; `SeqDb::scope_utf8_seen`), and qdual hits pdbdual's dual record, whose Bioseq's
// build throws at the second batch's prefetch (`BLAST Database error`; the fixtures' NCBI runs:
// tests/db_search/README.md, items T5d fix 3 and DBID pfoff-9). Outfmt 8 never prefetches and
// goes on.
#[test]
fn a_format_whose_batches_stop_after_a_utf8_header_warning_fails_with_its_alone_error() {
    let test = "a_format_whose_batches_stop_after_a_utf8_header_warning_fails_with_its_alone_error";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let query = TempFasta::new(
        "utf8_warning_before_stop.faa",
        &[
            ("q0", &db_search_letters("t5/hd_q0.faa", "q0")),
            (
                "qdual",
                &db_search_letters("pdbchain/q_dual2.faa", "qdual "),
            ),
        ],
    );
    let query = query.0.display().to_string();
    let database = db_search_volumes(&["pdbchain/pdbdual", "t5/pdo4_same", "t5/pds4"]);
    let argv = [
        "losat",
        "blastp",
        "-query",
        query.as_str(),
        "-db",
        database.as_str(),
        "-evalue",
        "1e-10",
    ];
    for later in ["6 qseqid evalue", "6"] {
        assert_formats_as_alone(&argv, &[("8", false), (later, true)]);
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// A format whose batches prefetch by the other answer than the call's first format's, and whose
// run alone posts NCBI's warning of a failed prefetch before its stop, fails as its run alone
// does (line RG item X7-2h PR 2, HANDOVER19 Left 1, case F): `BATCH_SIZE=1` (each query a batch),
// blastp and psiblast, `pdbchain/q_tagdualx.faa` on `pdbtagdualx`, whose first batch's prefetch
// fails at the text tag `gnl|BL_ORD_ID|x051` (the warning; `BatchPrefetch::fails_somewhere`) and
// whose second batch's prefetch stops at X (the fixture's NCBI runs: tests/db_search/README.md,
// line DBID pf9b). Outfmt 8 never prefetches and goes on.
#[test]
fn a_format_whose_batches_stop_after_a_failed_prefetch_fails_as_its_run_alone() {
    let test = "a_format_whose_batches_stop_after_a_failed_prefetch_fails_as_its_run_alone";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let query = "tests/db_search/pdbchain/q_tagdualx.faa";
    let database = db_search_volumes(&["pdbchain/pdbtagdualx"]);
    for program in ["blastp", "psiblast"] {
        let argv = ["losat", program, "-query", query, "-db", database.as_str()];
        for later in ["6 qseqid evalue", "6"] {
            assert_formats_as_alone(&argv, &[("8", false), (later, true)]);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// A format whose batches prefetch by the other answer than the call's first format's, and whose
// reports of a batch before its batches' prefetch stops refuse, refuses as its run alone does: that
// run checks the reports of the batches before its stop first (line RG item X7-2h PR 2 step b2,
// lead decision L2-ORDER of ad-RG-XT-78). psiblast, whose batch is one query (blastp's is 10000
// residues, and a library test sets no BATCH_SIZE), on `lda ldp ldd ldv`: the first 40 letters of
// qp1 (ldo_short.faa's first query) hit `gi|9000|ref|NP_000002.1|` of ldd and
// `gi|9002|ref|NP_000002.1|` of ldv, whose display id the description table of outfmt 0 looks up
// again (LOSAT's refusal of outfmt 0 alone, before its stop), and the letters of ldp's
// `ref|NP_000900.1|` hit it in the second batch, whose prefetch stops at its lookup beside lda,
// which has no accession table; outfmt 8 never prefetches and goes on. The call gave the stop's
// error instead.
#[test]
fn a_format_whose_own_batches_stop_refuses_first_where_its_reports_before_the_stop_refuse() {
    let query = TempFasta::new(
        "psiblast_stop_after_refusal.faa",
        &[
            ("ldo_s", &multidb_letters("ldo_short.faa", "ldo_s ")),
            ("np900", &multidb_letters("ldp.fa", "ref|NP_000900.1| ")),
        ],
    );
    let query = query.0.display().to_string();
    let database = multidb_volumes(&["lda", "ldp", "ldd", "ldv"]);
    let argv = [
        "losat",
        "psiblast",
        "-query",
        query.as_str(),
        "-db",
        database.as_str(),
    ];
    let (eight, eight_alone, ..) = search_refusing(&argv, &[("8", false)]);
    assert_eq!(eight, Ok(()), "outfmt 8 alone");
    let (zero, zero_alone, ..) = search_refusing(&argv, &[("0", false)]);
    let alone = zero.expect_err("outfmt 0 alone refuses its first batch's reports");
    assert!(
        alone.contains("has the display id ref|NP_000002.1|"),
        "outfmt 0 alone: {alone}"
    );
    let (result, sinks, refused, _) = search_refusing(&argv, &[("8", true), ("0", true)]);
    assert_eq!(result, Ok(()), "the call where formats fail alone");
    assert!(sinks[0] == eight_alone[0], "outfmt 8 as alone");
    assert_eq!(refused[0], None, "outfmt 8 goes on");
    assert_eq!(
        refused[1].as_ref(),
        Some(&alone),
        "outfmt 0: its alone refusal"
    );
    // Outfmt 0's prolog, written before the search, is the caller's to drop
    // (`FormatRefusal::FailsAlone`); no report follows it.
    assert!(sinks[1] == zero_alone[0], "outfmt 0: its alone prolog");
    assert!(
        !String::from_utf8_lossy(&sinks[1]).contains("Query="),
        "outfmt 0: no report"
    );
    assert_eq!(
        search_refusing(&argv, &[("8", false), ("0", false)]).0,
        Err(alone),
        "the call where formats fail the call"
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:811-813
// A format whose batches prefetch by the other answer than the call's first format's, and whose
// run alone ends at a load of a reported sequence in a batch whose prefetch is off before a later
// batch's prefetch would stop, fails with that load's error, as its run alone does (line RG item
// X7-2h PR 2 step b2, L2-ORDER-2 (a) of ad-RG-XT-78): the stop of a batch counts only where that
// format's prefetch of the batch runs. `PRE_FETCH_SEQS_LIMIT=1` and `BATCH_SIZE=1` (each query a
// batch; psiblast's batch is one query anyway), queries np900 (ldp's `ref|NP_000900.1|`) then
// ldo_g on `lda ldp`: the first batch holds more than one Seq-align, so outfmt 6 reads its reported
// sequences one by one, and the lookup of `ref|NP_000002.1|` beside lda, which has no accession
// table, throws there (NCBI BLAST+ 2.17.0 alone, blastp and psiblast: a null pointer exception,
// exit status 255, after 3 bytes; LOSAT's refusal); the second batch's prefetch would stop at the
// same lookup. Outfmt 8 never prefetches and writes its alone bytes (NCBI's, byte for byte). The
// call gave the second batch's stop error.
#[test]
fn a_format_whose_run_ends_at_a_load_before_its_batches_stop_fails_with_that_loads_error() {
    let test =
        "a_format_whose_run_ends_at_a_load_before_its_batches_stop_fails_with_that_loads_error";
    let vars = [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let query = TempFasta::new(
        "load_before_stop.faa",
        &[
            ("np900", &multidb_letters("ldp.fa", "ref|NP_000900.1| ")),
            ("ldo_g", &multidb_letters("ldo_short.faa", "ldo_g ")),
        ],
    );
    let query = query.0.display().to_string();
    let database = multidb_volumes(&["lda", "ldp"]);
    for program in ["blastp", "psiblast"] {
        let argv = [
            "losat",
            program,
            "-query",
            query.as_str(),
            "-db",
            database.as_str(),
        ];
        let alone = search_refusing(&argv, &[("6", false)])
            .0
            .expect_err("outfmt 6 alone ends at a load");
        assert!(
            alone.contains("reads the reported sequences one by one"),
            "{program}: outfmt 6 alone: {alone}"
        );
        assert_formats_as_alone(&argv, &[("8", false), ("6", true)]);
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// A format whose batches prefetch by the other answer than the call's first format's checks the
// reports of the batches before its stop over the subjects that its own run read there, not over
// those of the batches after its stop, which its run alone never reads (line RG item X7-2h PR 2
// step b2, L2-ORDER-2 (b) of ad-RG-XT-78). `PRE_FETCH_SEQS_LIMIT=1` and `BATCH_SIZE=1`, blastp,
// queries ldo_c then ldo_g on `lda ldp ldv`: outfmt 5 alone stops at the first batch's prefetch
// with LOSAT's refusal of a stop that NCBI's prefetch may not reach (NCBI BLAST+ 2.17.0 alone
// writes 7,949 bytes; one of LOSAT's refusals of its run alone); outfmt 8 never prefetches and
// writes its alone bytes (NCBI's, byte for byte). The call checked the first batch with the
// subjects that the walk read in the second, and gave LOSAT's refusal of `ref|NP_000002.1|` that
// ldv's sequence also holds.
#[test]
fn a_format_whose_batches_stop_checks_its_reports_over_its_own_runs_subjects() {
    let test = "a_format_whose_batches_stop_checks_its_reports_over_its_own_runs_subjects";
    let vars = [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let query = TempFasta::new(
        "check_over_own_subjects.faa",
        &[
            ("ldo_c", &multidb_letters("ldo_qc.faa", "ldo_c ")),
            ("ldo_g", &multidb_letters("ldo_short.faa", "ldo_g ")),
        ],
    );
    let query = query.0.display().to_string();
    let database = multidb_volumes(&["lda", "ldp", "ldv"]);
    let argv = [
        "losat",
        "blastp",
        "-query",
        query.as_str(),
        "-db",
        database.as_str(),
    ];
    let alone = search_refusing(&argv, &[("5", false)])
        .0
        .expect_err("outfmt 5 alone stops");
    assert!(
        alone.contains("but which NCBI's prefetch may not look up"),
        "outfmt 5 alone: {alone}"
    );
    assert_formats_as_alone(&argv, &[("8", false), ("5", true)]);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// A format whose batches stop before a later batch reports a subject whose stored title holds a
// byte outside ' '..'~' checks the titles of its own run's reports only, as its run alone does
// (line RG item X7-2h PR 2 step b2, L2-ORDER-2 (c) of ad-RG-XT-78). `BATCH_SIZE=1`, blastp,
// queries ldo_c then `tc_qv5` on `lda ldp tc_v5_p` (`tests/db_search/tchar/tc_v5_p`: version 5,
// the parsed id `lcl|v5w1`, a title with 0xE9): outfmt 0 alone stops at the first batch's
// prefetch, which looks an id up beside lda, which has no accession table, and never reads that
// title (NCBI BLAST+ 2.17.0 alone: "BLAST Database error: DB contains no accession info.", exit
// status 2); outfmt 8 never prefetches, reads the title in the second batch and writes, with
// NCBI's post 803.7 (NCBI's alone, exit status 0). The call checked the titles of both batches by
// the reading of every format, outfmt 0's too, and was refused whole.
#[test]
fn a_format_whose_batches_stop_checks_the_titles_of_its_own_runs_reports() {
    let test = "a_format_whose_batches_stop_checks_the_titles_of_its_own_runs_reports";
    let vars = [("BATCH_SIZE", "1")];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let tchar = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/tchar");
    let qv5 = std::fs::read_to_string(tchar.join("tc_qv5.faa")).expect("tc_qv5.faa");
    let qv5: Vec<u8> = qv5.lines().skip(1).flat_map(str::bytes).collect();
    let query = TempFasta::new(
        "titles_of_own_reports.faa",
        &[
            ("ldo_c", &multidb_letters("ldo_qc.faa", "ldo_c ")),
            ("qv5", &qv5),
        ],
    );
    let query = query.0.display().to_string();
    let database = format!(
        "{} {}",
        multidb_volumes(&["lda", "ldp"]),
        tchar.join("tc_v5_p").display()
    );
    let argv = [
        "losat",
        "blastp",
        "-query",
        query.as_str(),
        "-db",
        database.as_str(),
    ];
    let (eight, _, _, eight_posts) = search_refusing(&argv, &[("8", false)]);
    assert_eq!(eight, Ok(()), "outfmt 8 alone");
    assert_eq!(
        String::from_utf8_lossy(&eight_posts),
        String::from_utf8_lossy(
            b"Error: (803.7) [blastp] Blast-def-line-set.E.title\n\
              Bad char [0xE9] in string at byte 18\nw1 fam\xe9one\n"
        ),
        "outfmt 8 alone posts NCBI's error"
    );
    let (zero, _, _, zero_posts) = search_refusing(&argv, &[("0", false)]);
    let zero = zero.expect_err("outfmt 0 alone stops");
    assert!(
        zero.contains("DB contains no accession info."),
        "outfmt 0 alone: {zero}"
    );
    assert!(zero_posts.is_empty(), "outfmt 0 alone reads no title");
    assert_formats_as_alone(&argv, &[("8", false), ("0", true)]);
    let (_, _, _, posts) = search_refusing(&argv, &[("8", true), ("0", true)]);
    assert!(
        posts == eight_posts,
        "the call where outfmt 0 fails alone posts outfmt 8's alone posts"
    );
}

// Two tabular formats that one answer writes (one throw and both prefetching: the same columns
// with and without qcovs) where one of them refuses alone: database sequences 6 and 7 of
// pfound_v5 (gb|DDD00004| and gb|DDD00004.1|) follow each other in query 1's hits with Seq-align
// ids that the columns with qcovs count as one sequence (`refuse_joined_hits`; manifest row
// db.id.blastp.joined.qcovs.6.reject), and the columns without it write them. Each format writes
// or refuses as alone, in both orders, as the pair of two answers (outfmt 6 and 0) does (line RG
// item X7-2h, L2-ONEANSWER; until then the one-answer path of `check_call_reports` failed the
// whole call).
#[test]
fn formats_of_one_answer_write_or_refuse_as_alone() {
    for program in ["blastp", "psiblast"] {
        let argv = [
            "losat",
            program,
            "-db",
            "tests/db_search/ids/pfound_v5",
            "-query",
            "tests/db_search/ids/pfound_q4.faa",
            "-evalue",
            "1e-20",
        ];
        assert_formats_as_alone(
            &argv,
            &[("6 qseqid evalue", false), ("6 qseqid evalue qcovs", true)],
        );
        assert_formats_as_alone(
            &argv,
            &[("6 qseqid evalue qcovs", true), ("6 qseqid evalue", false)],
        );
        assert_formats_as_alone(&argv, &[("6", false), ("0", true)]);
    }
}

/// A library call of `search_refusing` with the PSSM file `file` (`-out_pssm` of `argv`) removed
/// before and after: the call's result, each format's bytes, its posts and the PSSM file it left.
fn search_ending(
    argv: &[&str],
    formats: &[(&str, bool)],
    file: Option<&Path>,
) -> (Result<(), String>, Vec<Vec<u8>>, Vec<u8>, Option<Vec<u8>>) {
    let remove = || {
        if let Some(file) = file {
            let _ = std::fs::remove_file(file);
        }
    };
    remove();
    let (result, sinks, _, posts) = search_refusing(argv, formats);
    let pssm = file.and_then(|file| std::fs::read(file).ok());
    remove();
    (result, sinks, posts, pssm)
}

/// Each format of `formats` (outfmt, whether its command line alone refuses) of the psiblast
/// command line `argv` is judged in one library call as its command line alone, past
/// `assert_formats_as_alone`, to the end of the call: the call where the marked formats fail alone
/// writes each format's alone bytes, to its refusal where it refuses (its run alone ends there),
/// and leaves the posts and the PSSM file `file` (`-out_pssm`) of the alone runs of the formats
/// that stay, or, where every format refuses, of each format's alone run (line RG item X7-2h, PR
/// 2's L2-ONEANSWER).
fn assert_formats_end_as_alone(argv: &[&str], formats: &[(&str, bool)], file: Option<&Path>) {
    assert_formats_as_alone(argv, formats);
    let alone: Vec<_> = formats
        .iter()
        .map(|&(outfmt, _)| search_ending(argv, &[(outfmt, false)], file))
        .collect();
    let (result, sinks, posts, pssm) = search_ending(argv, formats, file);
    assert_eq!(result, Ok(()), "the call");
    let stays = formats.iter().any(|&(_, refuses)| !refuses);
    for ((&(outfmt, refuses), sink), (_, alone_sinks, alone_posts, alone_pssm)) in
        formats.iter().zip(&sinks).zip(&alone)
    {
        assert_eq!(
            String::from_utf8_lossy(sink),
            String::from_utf8_lossy(&alone_sinks[0]),
            "outfmt {outfmt}: the call's bytes as its run alone's"
        );
        if stays && refuses {
            continue;
        }
        assert_eq!(
            String::from_utf8_lossy(&posts),
            String::from_utf8_lossy(alone_posts),
            "the call's posts as outfmt {outfmt}'s run alone's"
        );
        assert!(
            pssm == *alone_pssm,
            "the call's PSSM file ({:?} bytes) as outfmt {outfmt}'s run alone's ({:?} bytes)",
            pssm.as_ref().map(Vec::len),
            alone_pssm.as_ref().map(Vec::len)
        );
    }
}

/// The error of the command line `argv` alone with the format `outfmt`.
fn alone_error(argv: &[&str], outfmt: &str) -> String {
    search_refusing(argv, &[(outfmt, false)])
        .0
        .expect_err(outfmt)
}

/// psiblast on prd_ah4 (manifest row db.id.prd.ah4.reject), whose database sequences 1 and 2
/// share the Seq-align id gb|AAA00001.1|: each format with sseqid refuses alone at round 1's
/// reports, and `6 qseqid evalue bitscore` (which lists no subject id) refuses alone only with the
/// refusal of psiblast's PSSM reads, which come after round 1's reports. `options` follow the
/// query; `-out_pssm` and `file` are added.
fn prd_ah4_argv<'a>(file: &'a str, options: &[&'a str]) -> Vec<&'a str> {
    let mut argv = vec![
        "losat",
        "psiblast",
        "-db",
        "tests/db_search/ids/prd_ah4",
        "-query",
        "tests/db_search/ids/prd_q.faa",
    ];
    argv.extend_from_slice(options);
    argv.extend_from_slice(&["-out_pssm", file]);
    argv
}

const PRD_A: &str = "6 qseqid sseqid evalue";
const PRD_B: &str = "6 qseqid sseqid evalue qcovs";
const PRD_D: &str = "7 qseqid sseqid evalue";

/// The refusals that `prd_ah4_argv` names, on its command line `argv`: `6 qseqid evalue bitscore`
/// alone refuses with the refusal of psiblast's PSSM reads, `PRD_A`, `PRD_B` and `PRD_D` alone
/// with another (round 1's reports').
fn assert_prd_ah4_refusals(argv: &[&str]) {
    let pssm = alone_error(argv, "6 qseqid evalue bitscore");
    assert!(
        pssm.contains("psiblast's PSSM reads"),
        "outfmt 6 qseqid evalue bitscore alone: {pssm}"
    );
    for outfmt in [PRD_A, PRD_B, PRD_D] {
        let error = alone_error(argv, outfmt);
        assert!(!error.contains("PSSM"), "outfmt {outfmt} alone: {error}");
    }
}

// A psiblast call of one answer whose formats all fail alone at round 1's reports, where psiblast's
// PSSM reads refuse after them (prd_ah4, `prd_ah4_argv`): each format refuses as alone and the call
// goes on to no PSSM refusal, writes no PSSM file and posts nothing, as each alone run (line RG item
// X7-2h, L2-ONEANSWER: `check_call_reports`' `stays`; until then the call failed with the PSSM's
// refusal).
#[test]
fn a_one_answer_psiblast_call_whose_formats_all_fail_alone_gets_no_pssm_refusal() {
    let file = TempFasta(temp_path("prd_ah4_last.pssm"));
    let path = file.0.display().to_string();
    let argv = prd_ah4_argv(&path, &["-save_pssm_after_last_round"]);
    assert_prd_ah4_refusals(&argv);
    for formats in [[PRD_A, PRD_B], [PRD_B, PRD_A], [PRD_D, PRD_A]] {
        let formats = formats.map(|outfmt| (outfmt, true));
        assert_formats_end_as_alone(&argv, &formats, Some(file.0.as_path()));
    }
}

// A psiblast call of rounds whose formats all fail alone at round 1's reports ends there, as each
// format's run alone ends with its refusal: no round 2, no PSSM file, no post of the next PSSM's
// reads, no converged line, no epilog (line RG item X7-2h, L2-ONEANSWER; until then the call went
// on to round 2 and wrote them). prd_ah4 (`prd_ah4_argv`, where the PSSM's reads also refuse) and
// pfound_v5 (manifest row db.id.blastp.joined.qcovs.6.reject: database sequences 6 and 7 follow
// each other in query 1's hits with Seq-align ids that the columns with qcovs count as one
// sequence; no PSSM refusal).
#[test]
fn a_psiblast_call_whose_formats_all_fail_alone_ends_after_their_round() {
    let file = TempFasta(temp_path("all_refused_it2.pssm"));
    let path = file.0.display().to_string();
    let argv = prd_ah4_argv(
        path.as_str(),
        &["-num_iterations", "2", "-save_pssm_after_last_round"],
    );
    assert_prd_ah4_refusals(&argv);
    for formats in [[PRD_A, PRD_B], [PRD_B, PRD_A], [PRD_D, PRD_A]] {
        let formats = formats.map(|outfmt| (outfmt, true));
        assert_formats_end_as_alone(&argv, &formats, Some(file.0.as_path()));
    }
    let argv = [
        "losat",
        "psiblast",
        "-db",
        "tests/db_search/ids/pfound_v5",
        "-query",
        "tests/db_search/ids/pfound_q4.faa",
        "-evalue",
        "1e-20",
        "-num_iterations",
        "2",
        "-out_pssm",
        path.as_str(),
    ];
    for formats in [
        ["6 qseqid evalue qcovs", "7 qseqid evalue qcovs"],
        ["7 qseqid evalue qcovs", "6 qseqid evalue qcovs"],
    ] {
        let formats = formats.map(|outfmt| (outfmt, true));
        assert_formats_end_as_alone(&argv, &formats, Some(file.0.as_path()));
    }
}

// The call of `a_psiblast_call_whose_formats_all_fail_alone_ends_after_their_round` on pfound_v5
// whose query file ends with a record without residues: psiblast searches one query per batch, so
// that record is the batch that stops the run alone of a format that does not refuse, after query
// 1's rounds (LOSAT's refusal of a query without letters alone in its batch, `query_batch::
// psiblast_batch_error`); the run alone of each format that refuses at query 1 ends there, and so
// does the call where they all fail alone: Ok, without the stopping batch's error, posts or
// request (line RG item X7-2h, L2-ONEANSWER; until then the call failed with that error).
#[test]
fn a_psiblast_call_whose_formats_all_fail_alone_ends_before_a_later_batch_that_stops() {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut queries =
        std::fs::read(manifest.join("tests/db_search/ids/pfound_q4.faa")).expect("pfound_q4");
    queries.extend_from_slice(b">e\n");
    let query = TempFasta(temp_path("pfound_q4_empty_last.faa"));
    std::fs::write(&query.0, queries).expect("write the query file");
    let file = TempFasta(temp_path("stopping_batch.pssm"));
    let (query_path, path) = (query.0.display().to_string(), file.0.display().to_string());
    let argv = [
        "losat",
        "psiblast",
        "-db",
        "tests/db_search/ids/pfound_v5",
        "-query",
        query_path.as_str(),
        "-evalue",
        "1e-20",
        "-num_iterations",
        "2",
        "-out_pssm",
        path.as_str(),
    ];
    let (stop, sinks, ..) = search_refusing(&argv, &[("6 qseqid evalue bitscore", false)]);
    let stop = stop.expect_err("outfmt 6 qseqid evalue bitscore alone");
    assert!(
        stop.contains("a query without letters alone in its batch") && !sinks[0].is_empty(),
        "outfmt 6 qseqid evalue bitscore alone stops at the last batch after query 1's reports \
         ({} bytes): {stop}",
        sinks[0].len()
    );
    for formats in [
        ["6 qseqid evalue qcovs", "7 qseqid evalue qcovs"],
        ["7 qseqid evalue qcovs", "6 qseqid evalue qcovs"],
    ] {
        let formats = formats.map(|outfmt| (outfmt, true));
        assert_formats_end_as_alone(&argv, &formats, Some(file.0.as_path()));
    }
}

// A format that fails alone at round 1's reports of a psiblast call where another format stays
// gets none of the rounds' end: no converged line (`write_converged`), no epilog
// (`write_round_epilogs`: outfmt 7's `# BLAST processed`), as its run alone, which ends with its
// refusal; the format that stays writes, posts and leaves the PSSM file as alone (pfound_v5 of
// `a_psiblast_call_whose_formats_all_fail_alone_ends_after_their_round`; line RG item X7-2h,
// L2-ONEANSWER; until then the call wrote them into the refused formats).
#[test]
fn a_format_that_fails_alone_gets_no_round_end_of_the_formats_that_stay() {
    let file = TempFasta(temp_path("one_stays_it2.pssm"));
    let path = file.0.display().to_string();
    let argv = [
        "losat",
        "psiblast",
        "-db",
        "tests/db_search/ids/pfound_v5",
        "-query",
        "tests/db_search/ids/pfound_q4.faa",
        "-evalue",
        "1e-20",
        "-num_iterations",
        "2",
        "-out_pssm",
        path.as_str(),
    ];
    let formats = [
        ("6 qseqid evalue bitscore", false),
        ("6 qseqid evalue qcovs", true),
        ("7 qseqid evalue qcovs", true),
    ];
    assert_formats_end_as_alone(&argv, &formats, Some(file.0.as_path()));
    let mut reversed = formats;
    reversed.reverse();
    assert_formats_end_as_alone(&argv, &reversed, Some(file.0.as_path()));
}

// A database sequence whose Seq-align id NCBI BLAST+'s lookup gives another sequence of the
// database first (`tests/db_search/hr2dl`, the `xh` rows of `db.hr2.dl.*`), in a call whose
// formats NCBI ends at different places after a lookup that throws (outfmt 0 beside 6, 15 beside
// 6): each format writes as its command line alone (line RG item X7-2h, lead answer L14; kept case
// 3 of X7-2h PR 2 refused the call in every format, although each format writes alone).
#[test]
fn formats_that_end_apart_after_a_throw_write_a_holders_subject_as_alone_in_psiblast() {
    let db = "tests/db_search/hr2dl/dlpA tests/db_search/hr2dl/dlpB tests/db_search/hr2dl/dlpC";
    let argv = [
        "losat",
        "psiblast",
        "-query",
        "tests/db_search/hr2dl/qxh.faa",
        "-db",
        db,
    ];
    for outfmts in [["6", "15"], ["15", "6"], ["0", "6"], ["6", "0"]] {
        super::support::assert_database_formats_as_alone(&argv, &outfmts);
    }
}

// LOSAT Web's psiblast run of two rounds whose own format is outfmt 8 beside the Web's 0, 6, 7 and
// 11 (`tests/db_search/multidb`: `pq_1` on `xpP vpP`, a sequence of `vpP` holding the Seq-align id
// `ref|NP_100001|` of `xpP`'s): each format writes as its command line alone (line RG item X7-2h,
// lead answer L14; the call was refused in every format, although each format writes alone).
#[test]
fn a_web_psiblast_call_of_two_rounds_writes_each_format_as_alone() {
    let argv = [
        "losat",
        "psiblast",
        "-query",
        "tests/db_search/multidb/pq_1.faa",
        "-db",
        "tests/db_search/multidb/xpP tests/db_search/multidb/vpP",
        "-num_iterations",
        "2",
    ];
    super::support::assert_database_formats_as_alone(&argv, &["8", "0", "6", "7", "11"]);
}
