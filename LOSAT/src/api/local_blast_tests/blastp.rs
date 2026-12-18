//! The shared BLASTP entry `run_local` in process: what the entry itself does, not what the
//! command line writes. The tests that compare the entry's reports with the `losat` binary go
//! through `losat::api` (`LOSAT/tests/run_local_blastp.rs`, `LOSAT/tests/blastp_row_windows.rs`).

use std::path::{Path, PathBuf};

use super::support::{
    assert_all_failed_call_ends_run, assert_failed_alone_as_alone, assert_formats_as_alone,
    assert_later_batch_find_as_alone, assert_observer_ranges, assert_refused_beside_outfmt_5,
    assert_tabular_ranges, field, pdbnorm_1ab8_letters, read_records, reader_records, run_formats,
    run_formats_with, search_refusing, temp_path, with_padded_first_record, Run, TempFasta,
};
use crate::algorithm::blastp::BlastpArgs;
use crate::api::local_blast::{run_local_blastp, FormatOutput, OutputSink, ReportOutputs};
use crate::blastinput::fasta_reader::{FastaRecord, ReaderConfig};
use crate::cli::{try_parse_from, Cli, Commands};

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

// psiblast's XML2 and JSON reports of a query that NCBI drops from its scope, where the batch's
// prefetch loads a database sequence that holds the query's id (row `db.x72c.ps.f1c_m1b.f15`):
// LOSAT refuses outfmt 15 and 16 alone (`refuse_dropped_loads`: in the call of one round; with
// more rounds at the end of the query's batch, `psi_round::run_queries`), and outfmt 5 writes. In
// one call each format writes or refuses as its command line alone, in any order: the call where
// the refused formats fail alone writes outfmt 5, that of a query after the refused one too, and
// the call where every format fails the call fails with the first refused format's alone error
// (line RG item X7-2h, review RV2H-1 A3; until then that refusal failed the whole call).
#[test]
fn psiblasts_refusal_of_a_dropped_querys_loads_is_its_xml2_and_json_formats_alone() {
    let one = "tests/db_search/x72c/ab_lcl_q.faa";
    let mut records =
        std::fs::read(Path::new(env!("CARGO_MANIFEST_DIR")).join(one)).expect("the query");
    records.extend_from_slice(b"\n>lcl|zz next q\nKTPAIRLLDKAKIPYELH\n");
    let two = TempFasta(temp_path("dropped_query_then_another.fa"));
    std::fs::write(&two.0, records).expect("write the two queries");
    for query in [one, two.0.to_str().expect("a UTF-8 path")] {
        for rounds in ["1", "2"] {
            let argv = [
                "losat",
                "psiblast",
                "-db",
                "tests/db_search/x72c/m1b",
                "-query",
                query,
                "-parse_deflines",
                "-num_iterations",
                rounds,
            ];
            assert_formats_as_alone(&argv, &[("15", true), ("5", false)]);
            assert_formats_as_alone(&argv, &[("5", false), ("16", true), ("15", true)]);
        }
    }
}

// A psiblast format that failed alone is not a format beside the others, where NCBI's scope finds
// a query for a reported database sequence, whose rows outfmt 13 to 16 and outfmt 5 show apart
// (LOSAT refuses the call that writes both): the call writes or refuses the live format as its
// command line alone, whichever of the two failed (line RG item X7-2h, review RV2H-1 A3; until
// then the call failed with "-outfmt 13 to 16 with another format").
#[test]
fn a_psiblast_format_that_failed_alone_is_no_format_beside_outfmt_13_to_16() {
    // Outfmt 15 refuses the query that NCBI drops and outfmt 5 writes (row
    // `db.x72c.ps.qc_then_other.f15`).
    let argv = [
        "losat",
        "psiblast",
        "-db",
        "tests/db_search/x72c/c3p",
        "-query",
        "tests/db_search/x72c/qc_then_other.faa",
        "-parse_deflines",
    ];
    assert_formats_as_alone(&argv, &[("15", true), ("5", false)]);
    assert_formats_as_alone(&argv, &[("5", false), ("15", true)]);
    // Outfmt 5 refuses the find of a generated query id and fails alone as its command line (row
    // `db.x72c.ps.gen_maker.f15`). Outfmt 15, which its command line writes, refuses the find
    // beside outfmt 5, whose scope is the run's (as
    // `a_find_of_an_earlier_batchs_generated_query_id_beside_outfmt_5_refuses_the_other_format`).
    let argv = [
        "losat",
        "psiblast",
        "-db",
        "tests/db_search/x72c/g2",
        "-query",
        "tests/db_search/x72c/g_serp_lig.faa",
    ];
    let alone = search_refusing(&argv, &[("5", false)]).0.err();
    assert!(alone.is_some(), "outfmt 5 alone");
    for formats in [[("15", true), ("5", true)], [("5", true), ("15", true)]] {
        let (result, _, refused) = search_refusing(&argv, &formats);
        assert_eq!(result, Ok(()), "{formats:?}");
        let five = formats.iter().position(|&(outfmt, _)| outfmt == "5");
        assert_eq!(refused[five.expect("outfmt 5")], alone, "{formats:?}");
    }
}

// A psiblast call whose formats all failed alone writes no report: it does not go on to the
// prefetch of the reported database sequences, whose load a run alone of any of its formats never
// reaches (line RG item X7-2h, review RV2H-1 A3; until then the call failed with the prefetch's
// error of a database sequence whose Bioseq load throws).
#[test]
fn a_psiblast_call_whose_formats_all_failed_alone_does_not_prefetch() {
    // Outfmt 15 and outfmt 5 alone refuse the database sequence that holds a query's Seq-id in
    // the second round, and the first round reports a database sequence whose load throws (row
    // `db.pdbchain.dltx.psiblast.xb.13` with two rounds).
    let argv = [
        "losat",
        "psiblast",
        "-db",
        "tests/db_search/pdbchain/pdbdualx",
        "-query",
        "tests/db_search/pdbchain/q_dualxb.faa",
        "-parse_deflines",
        "-num_iterations",
        "2",
    ];
    assert_formats_as_alone(&argv, &[("15", true), ("5", true)]);
    assert_formats_as_alone(&argv, &[("5", true), ("15", true)]);
}

// A psiblast call whose formats all failed alone at the end of a query batch ends there, as the
// format's run alone ends with its refusal: without the reader's error of the batch that stops the
// run after it (`search_rounds`). Outfmt 15 or 16 alone refuses the query that NCBI drops from its
// scope at the end of its batch of two rounds (`refuse_dropped_loads`, row
// `db.x72c.ps.f1c_m1b.f15`, as in
// `psiblasts_refusal_of_a_dropped_querys_loads_is_its_xml2_and_json_formats_alone`), and the next
// query has no residues (`Sequence contains no data`, as row `db.phi.elast.6`) (line RG item X7-2h
// PR 1, F7h; until then the call failed with that batch's error).
#[test]
fn a_psiblast_call_whose_formats_all_failed_at_a_batch_end_ends_there() {
    let fasta = TempFasta::new(
        "dropped_query_then_empty.fa",
        &[
            ("lcl|AB000001 q ab", b"KTPAIRLLDKAKIPYELH"),
            ("elast empty last", b""),
        ],
    );
    let query = fasta.0.display().to_string();
    let argv = [
        "losat",
        "psiblast",
        "-db",
        "tests/db_search/x72c/m1b",
        "-query",
        &query,
        "-parse_deflines",
        "-num_iterations",
        "2",
    ];
    for outfmt in ["15", "16"] {
        assert_failed_alone_as_alone(&argv, outfmt, &[]);
    }
}

// A psiblast call whose formats all failed alone at the epilog ends there, as the format's run
// alone ends with its refusal: without the write failure of an `-out_ascii_pssm` file that cannot
// be opened, which ends a run whose reports are all written (`RoundFiles::end`; in one round
// `PssmFiles::end`, which BLASTP's `report_call` reaches after its formats). Outfmt 15 or 16
// alone of one query's one or two rounds against a database, with the matrix name `blosum62`,
// which NCBI's XML report data does not know, fails where the epilog makes the held report
// (`XmlMatrixFailure::SecondQueryOrEnd`), after the query's PSSM save (line RG item X7-2h PR 1,
// F7h; until then the call failed with the write failure).
#[test]
fn a_psiblast_call_whose_formats_all_failed_at_the_epilog_ends_there() {
    let missing = temp_path("all_failed_epilog_no_dir").join("p.txt");
    let missing = missing.display().to_string();
    for rounds in ["1", "2"] {
        let argv = [
            "losat",
            "psiblast",
            "-db",
            "tests/db_search/paja",
            "-query",
            "tests/fasta/psiblast/tk.faa",
            "-num_iterations",
            rounds,
            "-matrix",
            "blosum62",
            "-save_pssm_after_last_round",
            "-out_ascii_pssm",
            &missing,
        ];
        for outfmt in ["15", "16"] {
            assert_failed_alone_as_alone(&argv, outfmt, &[]);
        }
    }
}

// A psiblast call whose formats all failed alone in the reports of the queries up to a PSSM that
// stops the run (`psiblast::pssm::PssmStop`: the search again of those queries, BLASTP's `search`)
// ends as the format's run alone ends with its refusal: the PSSM file as that run left it, its
// posts, and not the stop's refusal after it. One round of qo, then qx, whose database copy
// `lcl|Query_2` NCBI's scope finds as that query, so that LOSAT refuses qx's saved PSSM (as
// `one_round_saves_the_pssm_of_the_query_before_a_found_query` of tests/psiblast_pssm_files.rs),
// with the matrix name `blosum62`, which NCBI's XML report data does not know: outfmt 5 alone
// refuses that copy (NCBI's BLAST XML takes the query for it) before qo's PSSM is saved, and
// outfmt 15 or 16 alone fails where qx's report is held (`XmlMatrixFailure::SecondQueryOrEnd`),
// after it. The call ends at `report_call`'s raise after its formats, or else at `search`'s after
// the search again (line RG item X7-2h PR 1, F7h).
#[test]
fn a_psiblast_call_whose_formats_all_failed_before_a_pssm_stop_ends_as_alone() {
    let file = temp_path("all_failed_pssm_stop.pssm");
    let path = file.display().to_string();
    let argv = [
        "losat",
        "psiblast",
        "-db",
        "tests/db_search/x7r/r4pexact2",
        "-query",
        "tests/db_search/x7r/r4qox.fa",
        "-num_iterations",
        "1",
        "-matrix",
        "blosum62",
        "-save_pssm_after_last_round",
        "-out_ascii_pssm",
        &path,
    ];
    for outfmt in ["5", "15", "16"] {
        assert_failed_alone_as_alone(&argv, outfmt, &[file.as_path()]);
    }
}

// A query of a later query batch that finds a database sequence whose id is the generated id of
// an earlier batch's query (`lcl|Query_1`, without `-parse_deflines`): NCBI BLAST+ 2.17.0 keeps
// the run's scope for outfmt 5 and one batch's for the other formats, so outfmt 5 shows that
// query for it and the others the sequence. Until each format writes with its own scope, the
// other formats refuse the find beside outfmt 5 and each format alone writes (line RG item X7-2h
// step 6a, lead answer L17).
#[test]
fn a_find_of_an_earlier_batchs_generated_query_id_beside_outfmt_5_refuses_the_other_format() {
    let fasta = with_padded_first_record("tests/db_search/x7r/two_rev.fa", b'X', 10_000);
    let query = fasta.0.display().to_string();
    let argv = [
        "losat",
        "blastp",
        "-query",
        &query,
        "-db",
        "tests/db_search/x7r/pb1",
        "-evalue",
        "0.1",
    ];
    for formats in [["5", "6"], ["0", "5"]] {
        assert_refused_beside_outfmt_5(
            &argv,
            &formats,
            "the generated id of an earlier query batch's query: NCBI BLAST+ keeps the run's \
             scope, which holds that query, only for outfmt 5, and shows the sequence itself in \
             the formats whose scope holds one batch",
        );
    }
}

// BLASTX's test of this name (review RV2H-1 F1 of line RG item X7-2h), for BLASTP: the
// first record padded past its first query batch, as `BATCH_SIZE=1` splits row
// `db.x7.bp.qid2.b1.f5.reject`.
#[test]
fn a_find_of_a_later_batchs_generated_query_id_beside_outfmt_5_leaves_each_format_as_alone() {
    assert_later_batch_find_as_alone(
        "blastp",
        ("tests/db_search/of1/qid_q2.fa", b'X', 10_000),
        &["-db", "tests/db_search/of1/qid", "-evalue", "1"],
        "6",
    );
}

/// `length` letters of a protein drawn from `seed` (a 64-bit LCG over the 20 amino acids): two
/// seeds give sequences that no search of `-evalue 1e-10` aligns.
pub(super) fn drawn_protein(seed: u64, length: usize) -> Vec<u8> {
    const AMINO_ACIDS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
    let mut state = seed;
    (0..length)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            AMINO_ACIDS[(state >> 33) as usize % AMINO_ACIDS.len()]
        })
        .collect()
}

// A query of the second query batch (`gi|77|lcl|qx`) that the first batch's query (`lcl|qa`)
// meets by the display id of its database sequence `gi|91|lcl|qx` (outfmt 0's description line),
// and that finds its own sequence `gi|77` after a sequence `lcl|qa` of the earlier batch's query,
// beside outfmt 5 (whose scope is the run's): outfmt 0 refuses the earlier batch's find (kept
// case 2 of line RG item X7-2h) and outfmt 5 writes as alone. Each walk of the call reads the
// scope's queries again from the first batch (`FoundShown::walk_again`): a walk of outfmt 0 alone
// after the call's walk, which read the second batch, does not meet `gi|77|lcl|qx` at the first
// batch, where no query of its record is held, nor keeps it as one whose Bioseq LOSAT refuses
// (review RV2H-1 A-F4 of PR #2098: outfmt 5 then refused `gi|77` and failed the call).
#[test]
fn a_later_batchs_query_met_by_a_display_id_leaves_outfmt_5_as_alone() {
    let (a, x) = (drawn_protein(11, 120), drawn_protein(29, 120));
    // `gi|77` is a weaker hit of `qx` than `lcl|qa` (ten letters changed).
    let mut weaker = x.clone();
    for at in (5..120).step_by(12) {
        weaker[at] = if weaker[at] == b'W' { b'A' } else { b'W' };
    }
    let dir = temp_path("display_find_db");
    std::fs::create_dir_all(&dir).expect("database folder");
    let records = TempFasta::new(
        "display_find_db.fa",
        &[
            ("gi|91|lcl|qx sequence of qa", &a),
            ("lcl|qa sequence of qx", &x),
            ("gi|77 weaker sequence of qx", &weaker),
        ],
    );
    let db = dir.join("db").display().to_string();
    let records_path = records.0.display().to_string();
    crate::api::run_makeblastdb(
        &[
            "-in",
            &records_path,
            "-dbtype",
            "prot",
            "-parse_seqids",
            "-out",
            &db,
        ],
        &mut std::io::empty(),
        &mut Vec::new(),
        &mut Vec::new(),
    )
    .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
    // The first query fills the first batch (10000 letters, `with_padded_first_record`).
    let padded: Vec<u8> = a.iter().copied().chain([b'X'; 10_000]).collect();
    let queries = TempFasta::new(
        "display_find_queries.fa",
        &[("lcl|qa query a", &padded), ("gi|77|lcl|qx query x", &x)],
    );
    let query = queries.0.display().to_string();
    let argv = [
        "losat",
        "blastp",
        "-query",
        &query,
        "-db",
        &db,
        "-parse_deflines",
        "-evalue",
        "1e-10",
    ];
    // Outfmt 0 refuses database sequence 1 (`lcl|qa`, found as the earlier batch's query).
    let refusal = "database sequence 1 ";
    // Outfmt 0 fails alone and outfmt 5 fails the call: the call writes outfmt 5 as alone.
    let (result, mut alone, _) = search_refusing(&argv, &[("5", false)]);
    assert_eq!(result, Ok(()), "outfmt 5 alone");
    let (result, sinks, refused) = search_refusing(&argv, &[("0", true), ("5", false)]);
    assert_eq!(
        result,
        Ok(()),
        "the call of outfmt 0 failing alone and outfmt 5"
    );
    assert!(
        refused[0]
            .as_ref()
            .is_some_and(|error| error.contains(refusal)),
        "outfmt 0: {:?}",
        refused[0]
    );
    assert_eq!(refused[1], None, "outfmt 5");
    assert!(sinks[1] == alone.remove(0), "outfmt 5 as alone");
    // Both fail alone, or both fail the call.
    assert_refused_beside_outfmt_5(&argv, &["0", "5"], refusal);
    let _ = std::fs::remove_dir_all(&dir);
}

// BLASTP: a call whose formats all failed alone ends the run (`assert_all_failed_call_ends_run`;
// line RG item X7-2h PR 1, F7h): LOSAT Web's call of outfmt 0 alone holds 0's refusal of the
// first query batch instead of the second batch's prefetch error.
#[test]
fn a_call_whose_formats_all_failed_alone_ends_the_run() {
    assert_all_failed_call_ends_run("blastp", (b'X', 10_000));
}

// BLASTP: a call whose formats all failed alone at the `-db` list's sums check ends there, before
// the search (`assert_all_failed_at_the_sums_check_ends_there`; line RG item X7-2h PR 1, docs check
// FC2H-7 3).
#[test]
fn a_call_whose_formats_all_failed_at_the_sums_check_ends_there() {
    super::support::assert_all_failed_at_the_sums_check_ends_there("blastp");
}

// BLASTP: a call whose formats all failed alone at a query batch's `-parse_deflines` check of its
// found queries (`resolve_seen_queries`) ends there, before the batch's prefetch, without the
// call's search strategy requests (`assert_all_failed_at_the_found_check_ends_there`; line RG
// item X7-2h PR 1, review RV2H-2 N1 and K2 of the audit of the `-subject` finds checks).
#[test]
fn a_call_whose_formats_all_failed_at_a_found_check_ends_before_its_prefetch() {
    super::support::assert_all_failed_at_the_found_check_ends_there("blastp");
}

// BLASTP: a call whose formats all failed alone at the `-subject` records' finds of its first query
// batch (`QueryBatches::resolve_run_finds`: the archive, outfmt 11, of a record found weakly as two
// queries, row `db.x76.blastp.several.f11.reject`) ends there, before the batch's search strategy
// request and search, after the batch's reader messages, as the format's run alone
// (`assert_all_failed_at_the_subject_finds_ends_there`; line RG item X7-2h PR 1, audit of the
// `-subject` finds checks).
#[test]
fn a_call_whose_formats_all_failed_at_the_subject_finds_ends_there() {
    super::support::assert_all_failed_at_the_subject_finds_ends_there(
        "blastp",
        "tests/db_search/x76/qpp_several.faa",
        (b'X', 10_000),
        ("11", &[]),
    );
}

// BLASTP: a call whose formats all failed alone at the check of its query batches' reported pairs
// with a `-subject` record found as a query (`check_subject_finds`, after the search: outfmt 0 of a
// record whose display id two queries hold, row `db.x76.blastp.disp_several.f0.reject`) ends
// there, before the call's prefetch and reports and without the search strategy requests that a
// call that ends well writes, as the format's run alone
// (`assert_all_failed_at_the_subject_finds_ends_there`; line RG item X7-2h PR 1, audit of the
// `-subject` finds checks).
#[test]
fn a_call_whose_formats_all_failed_at_the_reported_subject_finds_ends_there() {
    super::support::assert_all_failed_at_the_subject_finds_ends_there(
        "blastp",
        "tests/db_search/x76/qpp_disp_several.faa",
        (b'X', 10_000),
        ("0", &[]),
    );
}

/// The `-db` command line (`-show_gis`, one description and alignment) of BLASTP's search of
/// `db` for a first query of `pdbnorm`'s 1AB8 letters (`pdbnorm_1ab8_letters`, whose description
/// line `-show_gis` refuses), padded past the first query batch with 10,000 `X`, and the second
/// query `second` (the first of the second batch), with `extra` words; the query file is kept in
/// the returned `TempFasta`.
fn all_failed_blastp_argv(
    name: &str,
    db: &str,
    second: &[u8],
    extra: &[&str],
) -> (TempFasta, Vec<String>) {
    let mut first = pdbnorm_1ab8_letters();
    first.extend(std::iter::repeat_n(b'X', 10_000));
    let fasta = TempFasta::new(
        name,
        &[("q8 the letters of pdbnorm's 1AB8", &first), ("q2", second)],
    );
    let query = fasta.0.display().to_string();
    let mut argv: Vec<String> = [
        "losat",
        "blastp",
        "-db",
        db,
        "-query",
        &query,
        "-show_gis",
        "-num_descriptions",
        "1",
        "-num_alignments",
        "1",
    ]
    .iter()
    .map(|word| (*word).to_owned())
    .collect();
    argv.extend(extra.iter().map(|word| (*word).to_owned()));
    (fasta, argv)
}

// BLASTP: a call whose formats all failed alone in the reports of the batches before a batch whose
// prefetch fails (`assert_all_failed_call_ends_run`'s queries) writes the search strategy file as
// the format's run alone, which ends with its refusal: without the failed batch's request, which
// the search again of the batches before released after their reports (`NextRequest`), nor
// anything else (line RG item X7-2h PR 1, F7h, lead ruling 2026-12-17 04:53).
#[test]
fn an_all_failed_call_writes_the_search_strategy_as_alone() {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(manifest.join("tests/db_search/pdbchain/q_dualx.faa"))
        .expect("q_dualx");
    let second: Vec<u8> = text
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.trim().bytes())
        .collect();
    let strategy = temp_path("all_failed_strategy.asn");
    let strategy_path = strategy.display().to_string();
    let (_fasta, argv) = all_failed_blastp_argv(
        "all_failed_strategy.fa",
        "tests/db_search/pdbchain/pdbnorm tests/db_search/pdbchain/pdbdualx",
        &second,
        &["-export_search_strategy", &strategy_path],
    );
    let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
    assert_failed_alone_as_alone(&argv, "0", &[strategy.as_path()]);
}

// BLASTP: a call of two query batches (no batch fails) whose formats all failed alone at the
// first batch's report posts as the format's run alone, which ends with its refusal: not the
// reader messages of the second batch (a hyphen and an invalid residue in its query) (line RG
// item X7-2h PR 1, F7h, lead ruling 2026-12-17 04:53).
#[test]
fn an_all_failed_call_of_two_batches_posts_as_alone() {
    let mut second = pdbnorm_1ab8_letters()[..60].to_vec();
    second.extend_from_slice(b"-1");
    second.extend_from_slice(&pdbnorm_1ab8_letters()[60..120]);
    let (_fasta, argv) = all_failed_blastp_argv(
        "all_failed_two_batches.fa",
        "tests/db_search/pdbchain/pdbnorm",
        &second,
        &[],
    );
    let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
    assert_failed_alone_as_alone(&argv, "0", &[]);
}

// BLASTP and PSIBLAST under `-subject_loc`: a `-subject` record that NCBI's scope finds as the query
// (`lcl|kco1`, 120 letters, found as the query of 160) shows the found query's length in outfmt 0's
// heading and its letters at the Seq-align's record coordinates in every row, also where the
// interval starts past the first letter (`assert_found_subject_rows_at_records`; line WUX item
// D-59-1, 2026-12-18; rows `db.x76.blastp.sloc*`). The rows wrote the record's length (120) and
// read the found query's letters at the searched (interval) coordinates.
#[test]
fn a_subject_found_as_the_query_under_subject_loc_shows_the_query_at_record_coordinates() {
    for program in ["blastp", "psiblast"] {
        super::support::assert_found_subject_rows_at_records(
            &[
                "losat",
                program,
                "-query",
                "tests/db_search/x76/qpp_own_lcl_1.faa",
                "-subject",
                "tests/db_search/x76/sp_loc.fa",
                "-parse_deflines",
            ],
            &["1-30", "5-100", "1-120"],
            160,
        );
    }
}

// BLASTP under `-subject_loc 5-100`: `-subject`'s record `gb|KCW91004|`, which NCBI's scope finds
// weakly as the query `gb|KCW91004.1|`, keeps its Seq-align at the searched coordinates (the
// remap's mapper names the query on that row, `seqid::relation::subject_remap_kept`), so its rows
// read the found query there; the record `kcb3`, found as nothing, moves by the interval's start.
// Rows of NCBI BLAST+ 2.17.0 (line WUX item D-59-3, review 6 High-2). The kept pair's row was `5
// 100` and read the query's letters 5-100.
#[test]
fn a_weak_find_that_the_subject_remap_keeps_stays_at_the_searched_coordinates() {
    let query = "tests/db_search/x76/qpp_weak_unver_2.faa";
    let table = super::support::subject_loc_table(
        &[
            "losat",
            "blastp",
            "-query",
            query,
            "-subject",
            "tests/db_search/x76/kcp.fa",
            "-parse_deflines",
        ],
        "5-100",
        "6 qseqid sseqid sstart send nident sseq",
    );
    assert_eq!(
        super::support::sseq_as_query_slices(&table, query),
        [
            "gb|KCW91004.1|\tgb|KCW91004.1|\t1\t96\t3\tquery[0..96]",
            "gb|KCW91004.1|\tkcb3\t5\t100\t96\tquery[4..100]",
        ]
    );
}

// BLASTP under `-subject_loc 5-100`: the caller's hit records (LOSAT Web's) of the subjects
// that NCBI's scope finds weakly as the query show the table's `sstart send nident sseq`, for the
// pair `gb||KCNAMEE` / `gb|KCW91005.1|KCNAMEE` that the remap moves by the interval's start as for
// the pair `gb|KCW91004.1|` / `gb|KCW91004|` that it keeps at the searched coordinates (line WUX
// item D-59-3, review 6 open point; `assert_hit_records_as_table`). The rows made before the
// found queries are held moved the kept pair's searched coordinates back by the interval's start,
// before its first letter (an overflow; `RowBuildInputs::subject_shift`).
#[test]
fn the_hit_records_of_a_found_subject_under_subject_loc_are_the_tables_rows() {
    super::support::assert_hit_records_as_table(
        "blastp",
        &[
            "tests/db_search/x76/qpp_weak_name_1.faa",
            "tests/db_search/x76/qpp_weak_unver_2.faa",
        ],
        "tests/db_search/x76/kcp.fa",
        "5-100",
    );
}
