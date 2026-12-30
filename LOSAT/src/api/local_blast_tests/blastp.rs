//! The shared BLASTP entry `run_local` in process: what the entry itself does, not what the
//! command line writes. The tests that compare the entry's reports with the `losat` binary go
//! through `losat::api` (`LOSAT/tests/run_local_blastp.rs`, `LOSAT/tests/blastp_row_windows.rs`).

use std::path::{Path, PathBuf};

use super::support::{
    assert_all_failed_call_ends_run, assert_failed_alone_as_alone, assert_formats_as_alone,
    assert_later_batch_find_as_alone, assert_later_prefetch_leaves_found_queries_out,
    assert_later_receivers_as_alone, assert_marked_receivers_as_alone, assert_observer_ranges,
    assert_once_per_process_warning_as_alone, assert_owned_formats_as_alone,
    assert_receivers_as_alone, assert_refusals_as_alone, assert_refused_beside_outfmt_5,
    assert_tabular_ranges, db_search_volumes, field, fixture_letters, owned_refusing,
    owned_refusing_posts, pdbnorm_1ab8_letters, read_records, reader_records, run_formats,
    run_formats_with, search_called, search_owned, search_refusing, search_refusing_posts,
    temp_path, with_padded_first_record, Run, TempFasta,
};
use crate::algorithm::blastp::BlastpArgs;
use crate::api::local_blast::{run_local_blastp, FormatOutput, OutputSink, ReportOutputs};
use crate::blastinput::fasta_reader::{FastaRecord, ReaderConfig};
use crate::cli::{try_parse_from, Cli, Commands};
use crate::lib_child_support;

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

/// An observer that reads the values of the description table: what each call gave.
#[derive(Default)]
struct ScoresObserver(Vec<Vec<crate::report::subject_scores::SubjectScores>>);

impl crate::api::local_blast::FormatObserver for ScoresObserver {
    fn hsp_begin(&mut self, _format: usize, _hsp: crate::api::local_blast::HspIndex) {}
    fn hsp_end(&mut self, _format: usize, _hsp: crate::api::local_blast::HspIndex) {}
    fn subject_begin(&mut self, _format: usize, _hsp: crate::api::local_blast::HspIndex) {}
    fn subject_end(&mut self, _format: usize, _hsp: crate::api::local_blast::HspIndex) {}
    fn wants_subject_scores(&self) -> bool {
        true
    }
    fn subject_scores(&mut self, scores: Vec<crate::report::subject_scores::SubjectScores>) {
        self.0.push(scores);
    }
}

// No NCBI counterpart: the values of the description table (`FormatObserver::subject_scores`) that
// the block search hands over are those of the search of all queries: one call, with one value for
// each query and subject of the records. The reference is the same search with a BLAST archive too
// (outfmt 11), which the block search declines in a call with an observer (`x_query_block_plan`).
#[test]
fn the_table_values_of_the_block_search_are_those_of_the_search_of_all_queries() {
    let (query, subject) = block_inputs();
    let (queries, subjects) = (queries(&query.0), subjects(&subject));
    let call = |formats: &[&str]| {
        let mut observer = ScoresObserver::default();
        let mut pairs: Vec<(u32, u32)> = Vec::new();
        let mut on_hits = |hits: std::sync::Arc<Vec<crate::report::PairwiseHit>>| {
            pairs.extend(hits.iter().map(|hit| (hit.hit.q_idx, hit.hit.s_idx)));
        };
        let mut written = vec![Vec::new(); formats.len()];
        let mut diagnostics = Vec::new();
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: formats
                .iter()
                .zip(&mut written)
                .map(|(outfmt, bytes)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(bytes),
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: Some(&mut on_hits),
            observer: Some(&mut observer),
        };
        run_local_blastp(
            blastp_args(&query.0, &subject, &["-evalue", "0.001"]),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            "",
            "",
            &mut outputs,
        )
        .expect("run_local");
        drop(outputs);
        pairs.dedup();
        assert_eq!(observer.0.len(), 1, "one call for {formats:?}");
        let scores = observer.0.remove(0);
        let scored: Vec<(u32, u32)> = scores.iter().map(|s| (s.q_idx, s.s_idx)).collect();
        assert_eq!(scored, pairs, "the subjects of the records of {formats:?}");
        scores
    };
    let blocked = call(&["6"]);
    assert!(!blocked.is_empty(), "the fixture must produce hits");
    assert_eq!(blocked, call(&["6", "11"]));
}

// No NCBI counterpart (NCBI has no hit records): a call in blocks whose last batch fails after the
// reports of the batches before (decision X-98-1, `ErrorAfterBatchReports`; a `-dbsize` that only
// the last query's search space overflows NCBI's `Int8` with, `call_setup::overflow_failure`)
// hands the caller the hit records and the description table's values of the batches before it,
// as the search of all queries does from its search again of those batches: those of the blocks
// before and of the failed block's batches before the failed one (`x_search_block_again`). The
// queries of `block_inputs` (four blocks) and a last query of three copies of the longest; the
// reference is the same search with outfmt 7 to a file that `run_local` creates too, which the
// block search declines (`x_query_block_plan`). Both calls fail; the records (compared as `Debug`
// text), the values and the outfmt 6 bytes are equal.
#[test]
fn a_later_batch_failure_in_blocks_hands_the_hit_records_of_the_search_of_all_queries() {
    use crate::report::PairwiseHit;

    let (query, subject) = block_inputs();
    let longest = read_records(&query.0)
        .iter()
        .map(|record| record.seq().len())
        .max()
        .expect("queries");
    let longest_seq = read_records(&query.0)
        .into_iter()
        .find(|record| record.seq().len() == longest)
        .expect("the longest query");
    let mut text = std::fs::read(&query.0).expect("the queries");
    text.extend_from_slice(b">long three copies\n");
    for _ in 0..3 {
        text.extend_from_slice(longest_seq.seq());
    }
    text.push(b'\n');
    let failing = TempFasta(temp_path("blocks_late_query.faa"));
    std::fs::write(&failing.0, &text).expect("write the queries");
    let dbsize = ((i64::MAX as f64 / (1.5 * longest as f64)) as i64).to_string();
    let (queries, subjects) = (queries(&failing.0), subjects(&subject));
    let call = |file: Option<&Path>| {
        let mut observer = ScoresObserver::default();
        let mut records: Vec<PairwiseHit> = Vec::new();
        let mut on_hits = |hits: std::sync::Arc<Vec<PairwiseHit>>| {
            records.extend_from_slice(&hits);
        };
        let (mut rows, mut diagnostics) = (Vec::new(), Vec::new());
        let mut formats = vec![FormatOutput {
            outfmt: b"6",
            refusal: crate::api::local_blast::FormatRefusal::FailsCall,
            sink: OutputSink::Writer(&mut rows),
        }];
        if let Some(file) = file {
            formats.push(FormatOutput {
                outfmt: b"7",
                refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                sink: OutputSink::File(file),
            });
        }
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats,
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: Some(&mut on_hits),
            observer: Some(&mut observer),
        };
        let result = run_local_blastp(
            blastp_args(
                &failing.0,
                &subject,
                &["-evalue", "0.001", "-dbsize", dbsize.as_str()],
            ),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            "",
            "",
            &mut outputs,
        );
        drop(outputs);
        (result, rows, records, observer.0)
    };
    let blocked = call(None);
    let file = TempFasta(temp_path("blocks_late_out7.txt"));
    let reference = call(Some(&file.0));
    assert!(
        reference.0.is_err() && !reference.1.is_empty(),
        "the last batch fails after the reports before it"
    );
    assert!(
        !reference.2.is_empty() && reference.3.len() == 1,
        "the search of all queries hands the records and values of the batches before the failed \
         one"
    );
    assert!(
        blocked.0.is_err(),
        "the blocks fail as the search of all queries"
    );
    assert!(blocked.1 == reference.1, "outfmt 6");
    let debug = |hits: &[PairwiseHit]| {
        hits.iter()
            .map(|hit| format!("{hit:?}\n"))
            .collect::<String>()
    };
    assert_eq!(blocked.2.len(), reference.2.len(), "number of records");
    assert!(
        debug(&blocked.2) == debug(&reference.2),
        "the hit records of the blocks differ from those of the search of all queries"
    );
    assert_eq!(blocked.3, reference.3, "the description table's values");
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
    .map_err(|error| crate::api::Error::from(error).to_string())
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
    use super::support::search_database_alone;
    use crate::api::local_blast::FormatRefusal;
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let query = manifest.join("tests/db_search/of1/qid_q1.fa");
    let records = reader_records(&query, ReaderConfig::query("BLASTP", true, true));
    let [query_name, database] =
        [&query, &manifest.join("tests/db_search/of1/qid")].map(|path| path.display().to_string());
    // The call of `formats` (outfmt, whether it fails alone): its result, each format's bytes
    // and the error of each format that failed alone.
    let search = |formats: &[(&str, bool)]| {
        let argv = ["losat", "blastp", "-query", &query_name, "-db", &database];
        let command = try_parse_from(argv).expect("argv").command;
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
        let result = search_database_alone(
            command,
            &records,
            &crate::api::QueryEnd::Input,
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

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1338-1340
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1155-1172
// psiblast's options handler reads `-in_pssm` once in a run, and the BLAST archive saves each post
// of its reader as one message: a PSSM whose query title has a byte outside VisibleString (803.7)
// or the UTF8String tag (803.10) gives the archive of its run alone those messages once. Each
// format of a library call writes as its run alone, where its formats fail the call (the library's
// `FormatRefusal::FailsCall`) and where each fails alone (LOSAT Web's `FailsAlone`) (line RG-XT
// item X7-2h, LIST cause V2: LOSAT Web's calls [7, 6, 11, 0] of the rows db.ber.ps.title_c3a9 and
// title_utf8tag, [6, 7, 11, 0] of db.ps.inpssm.bin.ctrl); the call read the file again for each
// later format, and its archive held them once per format. `-in_msa`'s PSSM, made where
// `-in_pssm`'s is read, takes the same one read (its reader's warnings go to the diagnostics
// alone). Every case and mode is checked before the test fails, so that a failure names each.
#[test]
fn a_pssm_querys_reader_posts_once_in_a_call_of_several_formats() {
    let mut differ = Vec::new();
    for (query, extra, formats, posts) in [
        (
            ["-in_pssm", "tests/fixtures/pssm/ps9_ber_title_c3a9.asnb"],
            &["-evalue", "1000"][..],
            ["7", "6", "11", "0"],
            true,
        ),
        (
            ["-in_pssm", "tests/fixtures/pssm/ps9_ber_title_utf8tag.asnb"],
            &["-evalue", "1000"],
            ["7", "6", "11", "0"],
            true,
        ),
        (
            ["-in_pssm", "tests/fixtures/pssm/ps9_rnd_ctrl.asnb"],
            &[],
            ["6", "7", "11", "0"],
            true,
        ),
        (
            ["-in_msa", "tests/fixtures/msa/ps6_b_db_0.aln"],
            &[],
            ["7", "6", "11", "0"],
            false,
        ),
    ] {
        let mut argv = vec![
            "losat",
            "psiblast",
            query[0],
            query[1],
            "-db",
            "tests/db_search/paja",
            "-comp_based_stats",
            "0",
        ];
        argv.extend_from_slice(extra);
        let alone: Vec<Vec<u8>> = formats
            .iter()
            .map(|&outfmt| {
                let (result, mut sinks, _) = search_refusing(&argv, &[(outfmt, false)]);
                assert_eq!(result, Ok(()), "{}: outfmt {outfmt} alone", query[1]);
                sinks.remove(0)
            })
            .collect();
        let archive = &alone[formats.iter().position(|&outfmt| outfmt == "11").unwrap()];
        let message = b"message \"";
        assert!(
            !posts || archive.windows(message.len()).any(|bytes| bytes == message),
            "{}: the reader's post in the archive alone",
            query[1]
        );
        for fails_alone in [false, true] {
            let (result, sinks, refused) =
                search_refusing(&argv, &formats.map(|outfmt| (outfmt, fails_alone)));
            assert_eq!(result, Ok(()), "{} {formats:?}: the call", query[1]);
            assert!(
                refused.iter().all(Option::is_none),
                "{} {formats:?}: no format fails alone",
                query[1]
            );
            for ((outfmt, sink), alone) in formats.iter().zip(&sinks).zip(&alone) {
                if sink != alone {
                    differ.push(format!(
                        "{} {formats:?} fails_alone {fails_alone}: outfmt {outfmt}",
                        query[1]
                    ));
                }
            }
        }
    }
    assert!(
        differ.is_empty(),
        "formats of the call unlike their runs alone: {differ:#?}"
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
pub(super) fn db_search_letters(file: &str, id: &str) -> Vec<u8> {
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

/// The calls of [`each_format_searches_its_later_rounds_with_its_own_runs_pssm`]: outfmt 8, whose
/// run loads one by one, beside formats whose runs prefetch, in both orders.
const PSSM_SPLIT_CALLS: [[&str; 2]; 6] = [
    ["8", "6"],
    ["8", "0"],
    ["6", "8"],
    ["0", "8"],
    ["8", "6 qseqid sseqid evalue score"],
    ["6 qseqid sseqid evalue score", "8"],
];

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-299
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:411-451
// psiblast makes the next round's PSSM after the round's reports, reading each included subject by
// its Seq-align id in the scope that those reports left: in outfmt 8's run, which loads one by
// one, gi|5201|ref|NP_100001.1| of xpP answers vpP's ref|NP_100001| weakly, where the prefetch of
// outfmt 6's and 0's runs gives each its own sequence, so round 2 of qp1 on `xpP vpP` searches
// another PSSM in each (NCBI BLAST+ 2.17.0 alone, -num_iterations 2: outfmt 8's sha256 starts
// 2ce5fac680ad, outfmt 6's b1fb89d13f31). Each format of a library call searches its later rounds
// with its own run's PSSM: the round runs once per distinct PSSM, each with its formats only (line
// RG item X7-2h PR 2, lead item b2p, option B1). The call made one PSSM, of the first format's
// walk, and the second format wrote round 2 of the other PSSM.
#[test]
fn each_format_searches_its_later_rounds_with_its_own_runs_pssm() {
    let database = multidb_volumes(&["xpP", "vpP"]);
    let argv = multidb_argv("psiblast", &database, &["-num_iterations", "2"]);
    for formats in PSSM_SPLIT_CALLS {
        assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
    }
    // Two queries, each split, with outfmt 7 (its count of the rounds) on either line, and calls of
    // three formats, two of which run apart. BLAST XML beside outfmt 8 or 6 is refused before the
    // search (psiblast's outfmt 5 cuts the hit lists before each round's PSSM, a search of other
    // cuts, `api::run::search_groups`); a line's counts other than the first line's are
    // `psi_round`'s unit test `a_line_apart_keeps_its_formats_round_counts_to_the_runs_end`.
    let query = "tests/db_search/multidb/pq_11.faa";
    let argv = [
        "losat",
        "psiblast",
        "-query",
        query,
        "-db",
        &database,
        "-num_iterations",
        "2",
    ];
    for formats in [
        &["8", "7"][..],
        &["7", "8"],
        &["8", "7", "6"],
        &["6", "8", "7"],
    ] {
        let formats: Vec<(&str, bool)> = formats.iter().map(|&outfmt| (outfmt, false)).collect();
        assert_formats_as_alone(&argv, &formats);
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-299
// The records of a library call (`run_collect`: the HSPs, the rounds and the statistics) are its
// first format's run's: a format whose run reads another next PSSM searches its later rounds as a
// line apart (`psi_round::LineMask`), which records nothing, as the archive's own search beside a
// shared one records nothing (line RG item X7-2h, FIX2 of ad-RG-XT-97: with
// `LOSAT_X_PSIARCH=0` the archive's line apart gave round 2 twice to the records of
// `psiblast_archive_join`'s `organisms_weak`).
#[test]
fn a_format_searched_apart_in_later_rounds_adds_no_records_to_the_call() {
    let database = multidb_volumes(&["xpP", "vpP"]);
    let search =
        crate::api::validate(crate::api::Program::Psiblast, &["-num_iterations", "2"]).unwrap();
    let query = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/multidb/pq_1.faa");
    let bytes = std::fs::read(&query).unwrap();
    let (records, _) = crate::api::read_inputs(&search, &bytes, b"").unwrap();
    let name = query.display().to_string();
    let inputs = crate::api::Inputs::database(&records, &database).named(&name, "ignored");
    for formats in [["6", "8"], ["8", "6"]] {
        let alone = crate::api::run_collect(&search, inputs, &formats[..1]).unwrap();
        let call = crate::api::run_collect(&search, inputs, &formats).unwrap();
        assert!(
            alone.hsps.iter().any(|record| record.round == 2),
            "{formats:?}: round 2 has records"
        );
        assert_eq!(
            call.hsps, alone.hsps,
            "{formats:?}: the first format's records"
        );
        assert_eq!(call.rounds, alone.rounds, "{formats:?}: its rounds");
        assert_eq!(
            call.query_stats, alone.query_stats,
            "{formats:?}: its statistics"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452
// The later rounds of a format whose run reads another next PSSM than the call's first format are
// a line apart (`psi_round::LineMask`), whose diagnostics are dropped, as the first line posts the
// call's: a Seq-annot (outfmt 8, 9) posts no result warning of a query, so each format after it
// gives its own to its receiver (`ReportOutputs::later_warnings`, LOSAT Web's calls) in either
// line. The PSSM round's warning (`resetting to default value of standard composition-based
// statistics`) of outfmt 6, 7 and 0 was lost where the line apart took its own first format for
// the call's (line RG-XT X7-2h unit U1b, the rows `db.pfo.ps.pssm.weak.x1.8`, `.after.g2.b1.8` and
// `.held.g21.b1.8` of the release gate).
#[test]
fn a_format_searched_apart_in_later_rounds_gives_its_warnings_to_its_receiver() {
    let database = multidb_volumes(&["xpP", "vpP"]);
    let argv = multidb_argv("psiblast", &database, &["-num_iterations", "2"]);
    let posts_alone = |outfmt: &str| {
        let (result, _, _, posts) = search_refusing_posts(&argv, &[(outfmt, false)]);
        assert_eq!(result, Ok(()), "outfmt {outfmt} alone");
        String::from_utf8(posts).unwrap()
    };
    for first in ["8", "9"] {
        assert_eq!(posts_alone(first), "", "outfmt {first} alone posts nothing");
        for formats in [&[first, "6"][..], &[first, "0"], &[first, "6", "7", "0"]] {
            let formats: Vec<(&str, bool)> = (formats.iter().enumerate())
                .map(|(at, &outfmt)| (outfmt, at > 0))
                .collect();
            for owner in [false, true] {
                let mut later = vec![Vec::new(); formats.len()];
                let search = if owner { search_owned } else { search_called };
                let called = search(&argv, &formats, true, Some(&mut later), None);
                assert_eq!(called.result, Ok(()), "{formats:?}, owner {owner}");
                assert_eq!(called.posts, b"", "{formats:?}, owner {owner}");
                assert_eq!(later[0], b"", "{formats:?}, owner {owner}");
                for (&(outfmt, _), given) in formats.iter().zip(&later).skip(1) {
                    let alone = posts_alone(outfmt);
                    assert!(alone.contains("resetting to default value"), "{alone}");
                    assert_eq!(
                        String::from_utf8_lossy(given),
                        alone,
                        "outfmt {outfmt} of {formats:?}, owner {owner}"
                    );
                }
            }
        }
    }
}

/// Writes the protein database `path` of the FASTA text `fasta` with LOSAT's makeblastdb
/// (`-parse_seqids`).
fn write_protein_database(path: &Path, mut fasta: &[u8]) {
    let args = crate::writedb::makeblastdb::MakedbArgs {
        input: "-".into(),
        input_type: "fasta".to_string(),
        dbtype: "prot".to_string(),
        title: Some("made by a test".into()),
        out: Some(path.as_os_str().to_os_string()),
        blastdb_version: 5,
        max_file_sz: "1GB".into(),
        metadata_output_prefix: None,
        oid_masks: None,
        logfile: None,
        parse_seqids: true,
        hash_index: false,
        taxid: None,
        taxid_map: None,
        mask_data: None,
        mask_id: None,
        mask_desc: None,
        gi_mask: false,
        gi_mask_name: None,
        randomize: false,
    };
    let now = crate::writedb::time::LocalTime {
        year: 2026,
        month: 12,
        day: 27,
        hour: 12,
        minute: 0,
        second: 0,
        unix_seconds: 1_798_340_400,
    };
    let (mut log, mut messages) = (Vec::new(), Vec::new());
    let status = crate::writedb::makeblastdb::run_with(
        &args,
        &crate::blastinput::ncbi_environment::ApplicationSettings::default(),
        Some(&now),
        crate::writedb::Platform::host(),
        &mut fasta,
        &mut log,
        &mut messages,
    );
    assert_eq!(status, 0, "{}", String::from_utf8_lossy(&messages));
}

/// A directory of its own, `name`, with the database `z` of one record, whose title is punctuation
/// only (LOSAT refuses it in outfmt 0), and the database list `xpP vpP z`: round 2 of the query of
/// `pq_1.faa` finds the record, round 1 does not.
fn round_two_title_database(name: &str) -> (PathBuf, String) {
    let directory = temp_path(name);
    std::fs::create_dir_all(&directory).unwrap();
    let third = directory.join("z");
    write_protein_database(
        &third,
        b">ref|NP_900001.1| , ,\nCRVYTNLNLYWGQHYGCCLVAWTYLVGGPGYKIEGAAWYSLCNFLSCGWVNNKKLKPWYPNILSTMRPWDRI\
          GSPHWGRPFYCWGQGYIFMHCAIESVMSLNKKRYDDEERHAQKSDRNDLYSVRTVKANEKDGDTGFDH\n",
    );
    let database = format!(
        "{} {}",
        multidb_volumes(&["xpP", "vpP"]),
        third.to_str().unwrap()
    );
    (directory, database)
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:259-299
// Where every format of one line of a query's rounds has failed alone (`psi_round::LineMask`),
// that line ends and the formats of the other lines are written whole, the later queries too: the
// library's outfmt 8 beside an outfmt 0 that fails alone in round 2, in its line apart after 8 or
// in the call's first line before 8. The third database's one record, whose title is punctuation
// only (LOSAT refuses it in outfmt 0), is found in round 2 only. The call ended there with exit
// status 0, and outfmt 8 lost every later round and query (dev and v0.2.0 too; review RVU1CE F1 of
// line RG-XT X7-2h unit U1b).
#[test]
fn a_line_whose_formats_all_failed_leaves_the_other_lines_formats_whole() {
    let (directory, database) = round_two_title_database("round_two_title");
    // Two queries.
    let argv = [
        "losat",
        "psiblast",
        "-query",
        "tests/db_search/multidb/pq_11.faa",
        "-db",
        &database,
        "-num_iterations",
        "2",
        "-evalue",
        "1e-30",
    ];
    let error = search_refusing(&argv, &[("0", false)])
        .0
        .expect_err("outfmt 0 alone refuses the title in round 2");
    assert!(
        error.contains("database sequence 2 has a title of punctuation"),
        "{error}"
    );
    for whole in ["8", "9"] {
        for formats in [[(whole, false), ("0", true)], [("0", true), (whole, false)]] {
            assert_formats_as_alone(&argv, &formats);
            assert_owned_formats_as_alone(&argv, &formats);
        }
    }
    std::fs::remove_dir_all(&directory).unwrap();
}

// The formats' receivers in such a call, whose first line goes on with a format that stands after
// one of a line apart: outfmt 0 fails alone in round 2, outfmt 8 is searched apart from there, and
// outfmt 6 or 7 writes the first line. Its warnings of round 2 go to the call's diagnostics, and its
// receiver notes them as copies (`LaterPosts::copied`), so the lines of each format's run alone are
// the diagnostics without the copies and the format's receiver, also those of outfmt 8, which the
// call wrote whole before it (LOSAT Web's stream 3 holds each line as often as the format whose run
// writes it most).
#[test]
fn the_first_lines_format_after_one_of_a_line_apart_has_its_lines_once() {
    let (directory, database) = round_two_title_database("round_two_receivers");
    for query in ["pq_1.faa", "pq_11.faa"] {
        let query = format!("tests/db_search/multidb/{query}");
        let mut argv = vec!["losat", "psiblast", "-query", &query, "-db", &database];
        argv.extend(["-num_iterations", "2", "-evalue", "1e-30"]);
        for formats in [
            &["0", "8", "6"][..],
            &["0", "8", "7"],
            &["0", "9", "6", "7"],
            &["0", "6", "8"],
        ] {
            let marked: Vec<(&str, bool)> = formats.iter().map(|&outfmt| (outfmt, true)).collect();
            let (refused, _) = assert_marked_receivers_as_alone(&argv, &marked);
            let stops: Vec<bool> = refused.iter().map(Option::is_some).collect();
            assert!(stops[0], "{formats:?}: outfmt 0 fails alone");
            assert!(!stops[1..].contains(&true), "{formats:?}: {refused:?}");
            let mut later = vec![Vec::new(); formats.len()];
            let called = search_called(&argv, &marked, false, Some(&mut later), None);
            let writer = formats
                .iter()
                .position(|outfmt| ["6", "7"].contains(outfmt));
            let copies = called.received[writer.unwrap()].copies();
            let copies = String::from_utf8(copies.collect::<Vec<_>>().concat()).unwrap();
            assert!(
                copies.contains("resetting to default value"),
                "{query} {formats:?}: the diagnostics {:?} hold the copies {copies:?}",
                String::from_utf8_lossy(&called.posts)
            );
        }
    }
    std::fs::remove_dir_all(&directory).unwrap();
}

// A library call of psiblast of outfmt 0 beside the organism report and outfmt 8 (searched apart,
// `api::run::search_groups`) writes each format as its call alone: each search answers a lookup
// that throws as its own formats' runs alone (`blastp::report_prep::run_answers`), so outfmt 8,
// which reads none, by batches of its own that read one by one beside formats that prefetch
// (after them or first), keeps the walk of its run alone, which loads no subject in its reports.
// Its PSSM then reads each included subject as that run does; a walk that loads every subject in
// an order LOSAT does not know (`HitLoads::unordered`) made the read of `prf||NM1_X`, which
// database sequences 12 and 26 both hold, a refusal of the call (the archive's cases are
// `psiblast_archive_join`'s `held_*_18_11` and `pairwise_after_archive`).
#[test]
fn a_format_beside_the_formats_of_other_searches_keeps_its_own_run() {
    let directory =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/psiblast_held_reads/prf");
    let options = [
        "-num_iterations",
        "0",
        "-evalue",
        "1",
        "-inclusion_ethresh",
        "1e-5",
    ];
    let search = crate::api::validate(crate::api::Program::Psiblast, &options).unwrap();
    let query = directory.join("d5_qS.faa");
    let bytes = std::fs::read(&query).unwrap();
    let (records, _) = crate::api::read_inputs(&search, &bytes, b"").unwrap();
    let (name, database) = (
        query.display().to_string(),
        directory.join("aH2").display().to_string(),
    );
    let inputs = crate::api::Inputs::database(&records, &database).named(&name, "ignored");
    // Each format's bytes of a call of `formats` (`api::run`, one search per hit list size).
    let call = |formats: &[&str]| -> Result<Vec<Vec<u8>>, String> {
        let mut writers: Vec<Vec<u8>> = formats.iter().map(|_| Vec::new()).collect();
        let mut diagnostics = Vec::new();
        let mut reports: Vec<(&str, &mut (dyn std::io::Write + Send))> = (formats.iter())
            .copied()
            .zip(writers.iter_mut())
            .map(|(outfmt, writer)| (outfmt, writer as &mut (dyn std::io::Write + Send)))
            .collect();
        let result = crate::api::run(&search, inputs, &mut reports, &mut diagnostics);
        drop(reports);
        result.map(|()| writers).map_err(|error| error.to_string())
    };
    for formats in [["0", "18", "8"], ["8", "0", "18"]] {
        let reports = call(&formats).unwrap_or_else(|error| panic!("{formats:?}: {error}"));
        for (outfmt, report) in formats.iter().zip(&reports) {
            let alone = call(&[outfmt]).unwrap_or_else(|error| panic!("{outfmt} alone: {error}"));
            assert!(
                *report == alone[0],
                "{formats:?}: outfmt {outfmt} as a call of it alone"
            );
        }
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
    let (eight, eight_alone, ..) = owned_refusing(argv, &[("8", false)]);
    assert_eq!(eight, Ok(()), "{what}: outfmt 8 alone");
    for later in ["6 qseqid evalue", "6"] {
        let alone = owned_refusing(argv, &[(later, false)])
            .0
            .expect_err("the later format alone stops at its prefetch");
        assert_eq!(
            alone.trim_end(),
            "LOSAT database error: DB contains no accession info.",
            "{what}: outfmt {later} alone"
        );
        let (result, sinks, refused) = owned_refusing(argv, &[("8", true), (later, true)]);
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
            owned_refusing(argv, &[("8", false), (later, false)]).0,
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
/// `FailsCall` the call fails with that error, whatever the call models of that run's texts before
/// its stop (line RG item X7-2h PR 2, HANDOVER19 Left 3). Outfmt 6 diverges in the call's shared
/// search, which writes the archive whole, as the archive's run alone (line RG-XT X7-2h unit U1b:
/// until then the call failed in its search, and the archive was the error archive of that
/// error).
fn assert_archive_beside_later_stop(argv: &[&str], what: &str) {
    let (archive, archive_alone, ..) = owned_refusing(argv, &[("11", false)]);
    assert_eq!(archive, Ok(()), "{what}: outfmt 11 alone");
    let alone = owned_refusing(argv, &[("6", false)])
        .0
        .expect_err("outfmt 6 alone stops at its prefetch");
    let (result, sinks, refused) = owned_refusing(argv, &[("11", true), ("6", true)]);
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
    let (result, sinks, ..) = owned_refusing(argv, &[("11", false), ("6", false)]);
    assert_eq!(
        result,
        Err(alone),
        "{what}: the call where formats fail the call"
    );
    assert!(sinks[0] == archive_alone[0], "{what}: the archive as alone");
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// The call of `a_format_whose_own_batches_stop_fails_alone_where_the_first_format_goes_on` with
// outfmt 5 beside its formats, which the call searches apart from them (line RG-XT item X7-2h V1,
// `ReportOutputs::search_spans_apart`): `BATCH_SIZE=1` and `-parse_deflines`, ldo_qc.faa's query
// twice under one id, so that the second batch repeats the first's query. Outfmt 8 never
// prefetches and goes on; the runs alone of outfmt 6 and outfmt 5 stop at their first batch's
// prefetch (`DB contains no accession info.`). Where every format fails the call, the call fails
// with the error of the refused format of lowest position, also where that format's batches
// prefetch by the other answer than its search's first format's (`report_prep::other_stop_error`)
// and that search's formats fail the call at their places in it (`FormatRefusal::FailsCallAt`;
// review RVF1 NEW-1 of PR 2105: the call failed with LOSAT's refusal of that stop).
#[test]
fn a_format_whose_own_batches_stop_fails_the_call_as_alone_in_a_call_searched_apart() {
    let test = "a_format_whose_own_batches_stop_fails_the_call_as_alone_in_a_call_searched_apart";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let letters = multidb_letters("ldo_qc.faa", "ldo_c ");
    let query = TempFasta::new(
        "stop_in_a_call_searched_apart.faa",
        &[("lcl|qrep first", &letters), ("lcl|qrep again", &letters)],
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
            "-parse_deflines",
        ];
        let alone = |outfmt| owned_refusing(&argv, &[(outfmt, false)]).0;
        assert_eq!(alone("8"), Ok(()), "{program}: outfmt 8 alone");
        let stop = alone("6").expect_err("outfmt 6 alone stops at its prefetch");
        assert_eq!(
            stop.trim_end(),
            "LOSAT database error: DB contains no accession info.",
            "{program}: outfmt 6 alone"
        );
        assert_eq!(alone("5"), Err(stop.clone()), "{program}: outfmt 5 alone");
        // Outfmt 6 the first refused format, in the search of outfmt 8, and after outfmt 5.
        for formats in [["8", "6", "5"], ["8", "5", "6"]] {
            let call: Vec<(&str, bool)> = formats.iter().map(|&outfmt| (outfmt, false)).collect();
            assert_eq!(
                owned_refusing(&argv, &call).0,
                Err(stop.clone()),
                "{program} {formats:?}: the call fails with the first refused format's alone error"
            );
        }
    }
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
        assert_owned_formats_as_alone(&argv, &[("8", false), (later, true)]);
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
            assert_owned_formats_as_alone(&argv, &[("8", false), (later, true)]);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452
// Each format's receiver holds what its command line's run alone writes beside the lines that the
// run of every format writes, the texts of its reads of the subjects too: the diagnostics without
// the first format's receiver, with a later format's receiver, are the lines of that format's run
// alone, as LOSAT Web counts them (stream 3; line WQA's walk F2, open point (ii), 2026-12-24).
// blastp, q0 (`t5/hd_q0.faa`) hits pds's `gb|DUP00001.1|`, whose lookup reads pdo_same's copy, of a
// UTF8String title (the warning, at the batch's prefetch, which outfmt 6, 7, 0 and 5 make alike
// and the archive does not; rows `db.t5d.blastp.dup.same.6`, `.0`, `.11` and `.15`, NCBI BLAST+
// 2.17.0; tests/db_search/README.md, item T5d fixes 3 and 4).
#[test]
fn a_later_formats_receiver_holds_the_texts_of_its_reads_as_its_run_alone() {
    let database = db_search_volumes(&["t5/pdo_same", "t5/pds"]);
    let argv = later_reads_argv(&database);
    for formats in [["6", "0"], ["0", "6"], ["0", "7"], ["5", "6"]] {
        assert_later_receivers_as_alone(&argv, &formats);
    }
}

// The same where the first format makes no prefetch and the later one does (outfmt 8 never
// prefetches, `PrefetchFormat::reads_at`): the later format's prefetch texts come from the batch
// prefetch of its own answer, the other answer of `s_PreFetchSeqs`, which the call models apart
// from the first format's (`report_prep::other_answer_prefetch_posts`; line WQA's walk F2, open
// point (ii), piece (d)).
#[test]
fn a_later_formats_receiver_holds_its_own_prefetch_texts_beside_a_first_format_without_one() {
    let database = db_search_volumes(&["t5/pdo_same", "t5/pds"]);
    let argv = later_reads_argv(&database);
    for formats in [["8", "6"], ["8", "0"]] {
        assert_later_receivers_as_alone(&argv, &formats);
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:734-736
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:819-838
// The same where no batch prefetches (`PRE_FETCH_SEQS_LIMIT=0`, `s_PreFetchSeqs`): the later
// format's reports load the subjects one by one, and its load of pds's `gb|DUP00001.1|` posts the
// warning at the row or the description line that reads it (rows `db.t5d.blastp.dup.same.pf0.6`
// and `.0`, NCBI BLAST+ 2.17.0), which the run alone of the formats of the other answer of
// `s_PreFetchSeqs` makes apart from the call's first format, which reads nothing of the subjects
// (`report_prep::other_answer_prefetch_posts`; line WQA's walk F2, point 4 (a), 2026-12-26).
#[test]
fn a_later_formats_receiver_holds_the_texts_of_its_reports_loads_one_by_one() {
    let test = "a_later_formats_receiver_holds_the_texts_of_its_reports_loads_one_by_one";
    if !lib_child_support::in_child(module_path!(), test, &[("PRE_FETCH_SEQS_LIMIT", "0")]) {
        return;
    }
    let database = db_search_volumes(&["t5/pdo_same", "t5/pds"]);
    let argv = later_reads_argv(&database);
    for formats in [["8", "6"], ["8", "0"], ["8", "7"]] {
        assert_later_receivers_as_alone(&argv, &formats);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452
// The order of a later format's lines where its reports load the subjects one by one beside a
// first format that reads none: the query's result warning, which the report writes when it
// starts, then the texts of its loads, as in its run alone (rows `db.tm.bp.off0.6` and
// `db.tm.psi.off0.6`, NCBI BLAST+ 2.17.0; `Posts::reads_after_results`). The call's
// diagnostics hold no line, so each receiver is the whole standard error of its run alone.
#[test]
fn a_later_formats_result_warnings_come_before_the_texts_of_its_reports_loads() {
    let test = "a_later_formats_result_warnings_come_before_the_texts_of_its_reports_loads";
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/bad_magic");
    let taxdb = taxdb.display().to_string();
    let env = [("BLASTDB", taxdb.as_str()), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if !lib_child_support::in_child(module_path!(), test, &env) {
        return;
    }
    let (query, database) = ("tests/db_search/tm_psi_qw.faa", "tests/db_search/tm_psi");
    for program in ["blastp", "psiblast"] {
        let argv = ["losat", program, "-query", query, "-db", database];
        for formats in [["8", "6"], ["12", "7"], ["8", "0"]] {
            let later = assert_later_receivers_as_alone(&argv, &formats);
            let (_, _, _, alone) = search_refusing_posts(&argv, &[(formats[1], false)]);
            let own = String::from_utf8_lossy(&later[1]);
            assert_eq!(
                own,
                String::from_utf8_lossy(&alone),
                "{program} {formats:?}"
            );
            let place = |text: &str| own.find(text).expect(text);
            assert!(
                place("One or more O characters") < place("wrong magic number"),
                "{program} {formats:?}: {own}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:734-736
// The BLAST archive after a table that shows nothing of the subjects and prefetches them, at one
// query a batch: the table's prefetch of q0's batch reads pdo_none's `gb|DUP00001.1|`, of a
// UTF8String title, and posts the warning, which NCBI posts once per process; the archive's run
// alone makes no prefetch and posts it at the search's read of that sequence for q1, so the
// archive's receiver holds that line and no other (`Posts::archive_alone`, `Posts::write_own`;
// rows `db.walkf2.blastp.none.q.b1.6e` and `.11`, NCBI BLAST+ 2.17.0: one (803.10) each; line
// WQA's walk F2, probe3 A, 2026-12-26).
#[test]
fn a_later_archives_receiver_holds_the_utf8_warning_that_its_run_alone_posts() {
    let test = "a_later_archives_receiver_holds_the_utf8_warning_that_its_run_alone_posts";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let database = db_search_volumes(&["t5/pdo_none", "t5/pds"]);
    let query = "tests/db_search/t5/hd_q.faa";
    let argv = [
        "losat", "blastp", "-query", query, "-db", &database, "-evalue", "1e-5",
    ];
    let later = assert_later_receivers_as_alone(&argv, &["6 qseqid evalue bitscore", "11"]);
    let archive = String::from_utf8_lossy(&later[1]);
    assert!(
        archive.lines().count() == 1 && archive.starts_with("Warning: (803.10) [blastp] "),
        "the archive's receiver: {archive:?}"
    );
}

// NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:283-308
// psiblast's outfmt 8 after a table, two rounds a query: its run alone does not prefetch and posts
// the warning at the load of q0's PSSM, so not again at the search's read of q1's hit, where a
// run of the archive without rounds posts it (`Posts::archive_alone`'s `posted_by`; NCBI BLAST+
// 2.17.0, two runs: one (803.10) with outfmt 6, 6 of these fields, 8 and 11; review R-2426b, L2,
// 2026-12-27). A caller's receivers may be fewer than its formats (L6).
#[test]
fn a_later_format_holds_the_utf8_warning_of_its_pssms_load_once() {
    let test = "a_later_format_holds_the_utf8_warning_of_its_pssms_load_once";
    if !in_taxdb_child(test, "good") {
        return;
    }
    let database = db_search_volumes(&["t5/pdo_none", "t5/pds"]);
    let query = "tests/db_search/t5/hd_q.faa";
    let mut argv = vec!["losat", "psiblast", "-query", query, "-db", &database];
    argv.extend(["-evalue", "1e-5", "-num_iterations", "2"]);
    let formats = ["6 qseqid evalue bitscore", "8"];
    let (refused, later) = assert_receivers_as_alone(&argv, &formats);
    assert_eq!(refused, [None, None]);
    for own in &later {
        let own = String::from_utf8_lossy(own);
        assert_eq!(own.matches("(803.10)").count(), 1, "{own:?}");
    }
    let mut first = vec![Vec::new()];
    let marked = [(formats[0], false), (formats[1], true)];
    let called = search_called(&argv, &marked, false, Some(&mut first), None);
    assert_eq!(called.result, Ok(()));
    assert_eq!(first[0], later[0], "the one receiver given");
}

// NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622
// The same where the search's own read of a later batch posts the warning too: NCBI posts it once
// per process, so the run alone of outfmt 6 (or 0) after outfmt 8 posts it at the first of its
// prefetch's load of q0's batch and the search's read of q1's (pdo_none's OID 2, `gb|DUP00001.1|`
// with a UTF8String title, the same member), outfmt 8's at that read (NCBI BLAST+ 2.17.0, list
// "pdo_same pds pdo_none", BATCH_SIZE=1, -evalue 1e-5 -max_target_seqs 1: q0 then q1 one (803.10)
// in outfmt 6, 8, 0 and 11 each, both orders; q0 alone one in outfmt 6 and 0, none in 8 and 11;
// line WQA's walk F2, probe3, 2026-12-25). Those loads write a record of another database
// sequence (the holder of `gb|DUP00001.1|`, OID 0) whose header or the hit's holds a UTF8String,
// which LOSAT refuses (`ShownHolders::shown`) where the two records differ, as here: the call
// refuses each format as its run alone does (run8 of 2026-12-25). Where they hold the same line,
// both formats are written: `a_later_format_holds_a_once_per_process_warning_once`.
#[test]
fn a_later_formats_load_of_a_utf8_holder_before_a_later_batchs_read_is_refused_as_alone() {
    let test =
        "a_later_formats_load_of_a_utf8_holder_before_a_later_batchs_read_is_refused_as_alone";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let database = db_search_volumes(&["t5/pdo_same", "t5/pds", "t5/pdo_none"]);
    let (q0, q1) = (
        fixture_letters("tests/db_search/t5/hd_q0.faa"),
        fixture_letters("tests/db_search/t5/hd_q1.faa"),
    );
    for (name, records) in [
        ("blastp_later_utf8_q01.faa", [("q0", &q0), ("q1", &q1)]),
        ("blastp_later_utf8_q10.faa", [("q1", &q1), ("q0", &q0)]),
    ] {
        let records = records.map(|(id, letters)| (id, letters.as_slice()));
        let query = TempFasta::new(name, &records);
        let query = query.0.display().to_string();
        let mut argv = later_reads_argv(&database);
        argv[3] = &query;
        let refused = assert_refusals_as_alone(&argv, &["8", "6"]);
        assert!(
            refused[0].is_none()
                && (refused[1].as_deref())
                    .is_some_and(|why| why.contains("where a header holds a UTF8String")),
            "{name}: {refused:?}"
        );
        assert_refusals_as_alone(&argv, &["8", "0"]);
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
// The found query in BLASTP's prefetch of a later format's own answer (`other_call_reads`; rows
// `db.thr.blastp.py.f0`, `.f1` and, for the batch after, `db.thr.blastp.pyr.b1.f0` and `.b1.f1`,
// NCBI BLAST+ 2.17.0).
#[test]
fn a_later_formats_prefetch_does_not_fail_at_a_subject_found_as_a_query() {
    let test = "a_later_formats_prefetch_does_not_fail_at_a_subject_found_as_a_query";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let database = db_search_volumes(&["t5/ppig1"]);
    assert_later_prefetch_leaves_found_queries_out(
        "blastp",
        &database,
        "tests/db_search/t5/thr_qx.faa",
    );
}

// NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622
// The same where the two records hold the same line (pds5's `gb|DUP00005.1|` and pdo5_same's, of
// a UTF8String title), so that every format is written: NCBI posts the warning once per process,
// outfmt 6 and 0 at their prefetch of q0's batch, outfmt 8 and 11 at the search's read of
// pdo_none's for q1; with q1 first, every format at that read (rows `db.walkf2.blastp.once.q.b1.8`,
// `.6` and `.0`, NCBI BLAST+ 2.17.0: one (803.10) each; line WQA's walk F2, review of PR #2426, M1,
// 2026-12-26).
#[test]
fn a_later_format_holds_a_once_per_process_warning_once() {
    let test = "a_later_format_holds_a_once_per_process_warning_once";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let database = db_search_volumes(&["t5/pdo5_same", "t5/pds5", "t5/pdo_none"]);
    for (query, later_batch) in [("hd_q.faa", true), ("hd_q10.faa", false)] {
        let query = format!("tests/db_search/t5/{query}");
        let mut argv = later_reads_argv(&database);
        argv[3] = &query;
        assert_once_per_process_warning_as_alone(&argv, later_batch);
    }
}

// The same in batches parted by their size alone, as LOSAT Web's: a query of 10,500 letters
// between q0 and q1 fills blastp's batch of 10,000 letters.
#[test]
fn a_later_format_holds_a_once_per_process_warning_once_in_batches_by_size() {
    let database = db_search_volumes(&["t5/pdo5_same", "t5/pds5", "t5/pdo_none"]);
    let q0 = fixture_letters("tests/db_search/t5/hd_q0.faa");
    let q1 = fixture_letters("tests/db_search/t5/hd_q1.faa");
    let long = b"GA".repeat(5250);
    for (name, first, last, later_batch) in [
        ("blastp_once_q01.faa", &q0, &q1, true),
        ("blastp_once_q10.faa", &q1, &q0, false),
    ] {
        let records = [("first", first), ("long", &long), ("last", last)];
        let records = records.map(|(id, letters)| (id, letters.as_slice()));
        let query = TempFasta::new(name, &records);
        let query = query.0.display().to_string();
        let mut argv = later_reads_argv(&database);
        argv[3] = &query;
        assert_once_per_process_warning_as_alone(&argv, later_batch);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
// The run alone of the formats of the other answer of `s_PreFetchSeqs` resets its scope after each
// batch as its own formatter does (never in outfmt 5), whatever the call's first format does: at
// one query a batch, with an offset past the end of `taxdb.btd`, the later format's receiver holds
// the offset errors of its run alone (NCBI BLAST+ 2.17.0, one run per format: tm_gi21, outfmt 8
// none, 5 eleven, row `db.tm.bp.gi21.q2b1.5`; pslotscope_t5, outfmt 8 none, 0 two with the
// warning of its failed prefetch, row `db.o4b2_10.bp.pslotscope.b1.0`), and where LOSAT refuses
// the later format alone (rows `db.tm.bp.gi21.q2b1.6.reject`, `db.o4b2_10.bp.pslotscope.b1.5.reject`)
// the call refuses that format and writes outfmt 8 (line WQA's walk F2, 2026-12-26).
#[test]
fn a_later_formats_own_run_resets_its_scope_after_each_batch() {
    let test = "a_later_formats_own_run_resets_its_scope_after_each_batch";
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR"));
    let taxdb = taxdb.join("tests/seqdb/taxdb/offset_last_past_end");
    let taxdb = taxdb.display().to_string();
    let environment = [("BATCH_SIZE", "1"), ("BLASTDB", taxdb.as_str())];
    if !lib_child_support::in_child(module_path!(), test, &environment) {
        return;
    }
    for (name, query, evalue, (written, offsets), refused) in [
        ("tm_gi21", "tm_hd_q2.faa", "10", ("5", 11), "6"),
        (
            "ids/pslotscope_t5",
            "ids/pordslotscope_q.faa",
            "1e-10",
            ("0", 2),
            "5",
        ),
    ] {
        let database = db_search_volumes(&[name]);
        let query = format!("tests/db_search/{query}");
        let argv = [
            "losat", "blastp", "-query", &query, "-db", &database, "-evalue", evalue,
        ];
        let later = assert_later_receivers_as_alone(&argv, &["8", written]);
        let own = String::from_utf8_lossy(&later[1]);
        assert_eq!(
            own.matches("Offset error at end of taxdb file").count(),
            offsets,
            "{name}: outfmt {written}'s receiver: {own:?}"
        );
        let refusals = assert_refusals_as_alone(&argv, &["8", refused]);
        assert!(
            refusals[0].is_none() && refusals[1].is_some(),
            "{name}: {refusals:?}"
        );
    }
}

/// Runs the test `test` in a child process with the damaged taxonomy database `taxdb` (under
/// `tests/seqdb/taxdb`) as `BLASTDB`; whether this is that child (`lib_child_support::in_child`).
fn in_taxdb_child(test: &str, taxdb: &str) -> bool {
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb");
    let taxdb = directory.join(taxdb).display().to_string();
    lib_child_support::in_child(module_path!(), test, &[("BLASTDB", taxdb.as_str())])
}

/// psiblast of `tm_psi_q1.faa` on tm_psi with one and with two rounds, with and without the PSSM
/// file of `-out_pssm`, and with `-save_pssm_after_last_round`: each format's receiver holds the
/// taxonomy text `text` as often as its run alone writes it, and the lines beside the receivers are
/// every format's. NCBI BLAST+ 2.17.0 writes it once in each run of outfmt 6 and 0, at round 1's
/// prefetch, and of outfmt 8 and 9 at the loads of round 1's PSSM: never where one round makes
/// none, without `-save_pssm_after_last_round` (`psiblast_app.cpp:304`), whatever `-out_pssm` says.
fn assert_pssm_texts_as_alone(text: &str) {
    let file = TempFasta(temp_path("pssm_texts.pssm"));
    let path = file.0.display().to_string();
    let saved: &[&str] = &["-out_pssm", &path];
    let saved_last: &[&str] = &["-out_pssm", &path, "-save_pssm_after_last_round"];
    for (rounds, saves, makes_pssm) in [
        ("1", &[][..], false),
        ("2", &[], true),
        ("1", saved, false),
        ("2", saved, true),
        ("1", saved_last, true),
        ("2", saved_last, true),
    ] {
        let mut argv = vec![
            "losat",
            "psiblast",
            "-query",
            "tests/db_search/tm_psi_q1.faa",
            "-db",
            "tests/db_search/tm_psi",
            "-num_iterations",
            rounds,
        ];
        argv.extend_from_slice(saves);
        for formats in [["8", "6"], ["8", "0"], ["6", "8"], ["6", "0"], ["8", "9"]] {
            let (refused, later) = assert_receivers_as_alone(&argv, &formats);
            let what = format!("{rounds} rounds, {saves:?}, outfmt {formats:?}");
            assert_eq!(refused, [None, None], "{what}");
            for (outfmt, receiver) in formats.iter().zip(&later) {
                // Outfmt 8 and 9 read the subjects for a PSSM only.
                let reads = !matches!(*outfmt, "8" | "9") || makes_pssm;
                assert_eq!(
                    String::from_utf8_lossy(receiver).matches(text).count(),
                    usize::from(reads),
                    "{what}: outfmt {outfmt}'s receiver"
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:283-308
// The loads of the database sequences for psiblast's next PSSM post the text of a damaged
// taxonomy database where the format's reports loaded none before: that is a line of the runs of
// the formats of that throw answer, not of every format's (`ReportedPrefetch::add_pssm_messages`).
// `taxdb.bti` with a wrong magic number, whose text comes once per process.
#[test]
fn a_formats_receiver_holds_the_wrong_magic_text_of_its_own_pssms_loads() {
    let test = "a_formats_receiver_holds_the_wrong_magic_text_of_its_own_pssms_loads";
    if in_taxdb_child(test, "bad_magic") {
        assert_pssm_texts_as_alone("Tax database file has wrong magic number.");
    }
}

// The same with an offset past the end of `taxdb.btd`, whose text comes at each load of the
// sequence of that taxid that the scope does not hold.
#[test]
fn a_formats_receiver_holds_the_offset_text_of_its_own_pssms_loads() {
    let test = "a_formats_receiver_holds_the_offset_text_of_its_own_pssms_loads";
    if in_taxdb_child(test, "offset_last_past_end") {
        assert_pssm_texts_as_alone("Offset error at end of taxdb file");
    }
}

// Three rows of NCBI BLAST+ 2.17.0 with two rounds, after outfmt 8: outfmt 6's receiver with the
// lines of every format's run holds the text as often as the row's standard error:
// `db.x7.ps.w.ngb.lo.it2.f6` and `db.ldo.ps.q1late.it2.6` once (the second row's run stops at the
// second query's prefetch, and the call refuses outfmt 6 with that run's error), and
// `db.tm.psi.cachegi.it2.6` six times.
#[test]
fn outfmt_6_after_8_holds_the_pssm_rows_wrong_magic_text_once() {
    let test = "outfmt_6_after_8_holds_the_pssm_rows_wrong_magic_text_once";
    if !in_taxdb_child(test, "bad_magic") {
        return;
    }
    let text = "Tax database file has wrong magic number.";
    let database = db_search_volumes(&["x7w/r4ngb_lo_t"]);
    let later = assert_later_receivers_as_alone(
        &[
            "losat",
            "psiblast",
            "-query",
            "tests/db_search/x7w/q_r4ngb.fa",
            "-db",
            &database,
            "-parse_deflines",
            "-max_target_seqs",
            "1",
            "-num_iterations",
            "2",
        ],
        &["8", "6"],
    );
    assert_eq!(String::from_utf8_lossy(&later[1]).matches(text).count(), 1);
    let database = db_search_volumes(&["multidb/lda", "multidb/ldq"]);
    let (refused, later) = assert_receivers_as_alone(
        &[
            "losat",
            "psiblast",
            "-query",
            "tests/db_search/multidb/mix2_q.faa",
            "-db",
            &database,
            "-evalue",
            "1e-10",
            "-num_iterations",
            "2",
        ],
        &["8", "6"],
    );
    assert!(refused[0].is_none() && refused[1].is_some(), "{refused:?}");
    assert_eq!(String::from_utf8_lossy(&later[1]).matches(text).count(), 1);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-450
// `Failed to retrieve sequence` of a next PSSM's read is a line of the runs that make that PSSM:
// on `db.ldo.ps.q1late.it2` NCBI BLAST+ 2.17.0 writes it once with outfmt 8, 9 and 5, whose runs
// reach the second query's PSSM, and not with outfmt 6 and 0 or 13 to 16, whose runs stop at that
// query's prefetch (exit status 2). Each format's receiver holds its own, whichever format is the
// call's first. Outfmt 5 is beside 15 and 16 only: psiblast cuts the hit lists of the others at
// another place, so a call of both is refused (`BlastpApp::search_cuts`). No call begins with a
// format that stops: the stop of the first format's own prefetch ends the call, also where that
// format may fail alone (`report_prep`'s `prefetch_stop`).
#[test]
fn a_formats_receiver_holds_the_read_warnings_of_its_own_pssm() {
    let test = "a_formats_receiver_holds_the_read_warnings_of_its_own_pssm";
    if !in_taxdb_child(test, "bad_magic") {
        return;
    }
    let database = db_search_volumes(&["multidb/lda", "multidb/ldq"]);
    let argv = [
        "losat",
        "psiblast",
        "-query",
        "tests/db_search/multidb/mix2_q.faa",
        "-db",
        &database,
        "-evalue",
        "1e-10",
        "-num_iterations",
        "2",
    ];
    let warning = "Failed to retrieve sequence lcl|Query_1";
    for formats in [
        &["8", "6"][..],
        &["8", "6", "9"],
        &["9", "0", "6"],
        &["9", "0", "8"],
        &["5"],
        &["5", "15"],
        &["5", "16", "15"],
    ] {
        let marked: Vec<(&str, bool)> = formats.iter().map(|&outfmt| (outfmt, true)).collect();
        let (refused, later) = assert_marked_receivers_as_alone(&argv, &marked);
        for ((outfmt, refused), receiver) in formats.iter().zip(&refused).zip(&later) {
            let reads = matches!(*outfmt, "8" | "9" | "5");
            assert_eq!(refused.is_none(), reads, "{formats:?}: outfmt {outfmt}");
            assert_eq!(
                String::from_utf8_lossy(receiver).matches(warning).count(),
                usize::from(reads),
                "outfmt {formats:?}: outfmt {outfmt}'s receiver"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:319-321
// The PSSM of the last round that psiblast saves: the lines of its reads are each format's own too.
// (deltablast's run has one format and no receiver: `api::Program::parse` does not admit it.)
// `lcl|Query_1` is in lda and ldq: after outfmt 8's and 9's reports, whose batch does not
// prefetch, each round's PSSM reads the shorter of the two and warns, after outfmt 6's not (NCBI
// BLAST+ 2.17.0, two runs: 1, 1 and 0 lines after one round, 2, 2 and 0 after two).
#[test]
fn a_formats_receiver_holds_the_lines_of_the_saved_last_pssm() {
    let test = "a_formats_receiver_holds_the_lines_of_the_saved_last_pssm";
    if !in_taxdb_child(test, "offset_last_past_end") {
        return;
    }
    let file = TempFasta(temp_path("last_pssm.pssm"));
    let path = file.0.display().to_string();
    let multi = db_search_volumes(&["multidb/lda", "multidb/ldq"]);
    let mut written = 0;
    for (query, database, unread) in [
        ("tests/db_search/multidb/mix2_q.faa", multi.as_str(), 1),
        ("tests/db_search/tm_psi_q1.faa", "tests/db_search/tm_psi", 0),
    ] {
        for (rounds, made) in [("1", 1), ("2", 2)] {
            let mut argv = vec!["losat", "psiblast", "-query", query, "-db", database];
            argv.extend_from_slice(&["-evalue", "1e-10", "-num_iterations", rounds]);
            argv.extend_from_slice(&["-out_pssm", &path, "-save_pssm_after_last_round"]);
            for formats in [
                &[("8", false), ("6", true)][..],
                &[("8", false), ("9", true)],
                &[("8", false), ("6", true), ("9", true)],
            ] {
                eprintln!("{database} {rounds} {formats:?}");
                let (_, later) = assert_marked_receivers_as_alone(&argv, formats);
                written += usize::from(!later[1].is_empty());
                for (&(outfmt, _), receiver) in formats.iter().zip(&later) {
                    let warned = String::from_utf8_lossy(receiver)
                        .matches("Failed to retrieve sequence lcl|Query_1\n")
                        .count();
                    let expected = if outfmt == "6" { 0 } else { unread * made };
                    assert_eq!(warned, expected, "{argv:?}, {formats:?}: outfmt {outfmt}");
                }
                // The call's diagnostics hold those of the first format.
                let mut receivers = vec![Vec::new(); formats.len()];
                let posts = search_called(&argv, formats, false, Some(&mut receivers), None).posts;
                let posted = String::from_utf8_lossy(&posts)
                    .matches("Failed to retrieve sequence lcl|Query_1\n")
                    .count();
                assert_eq!(
                    posted,
                    unread * made,
                    "{argv:?}, {formats:?}: the diagnostics"
                );
            }
        }
    }
    assert!(written > 0, "a receiver holds a line");
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:283-308
// A first format that fails alone after the PSSMs are made (outfmt 2, whose section of the first
// query NCBI BLAST+ aborts on): the call's diagnostics hold the messages of the PSSMs' reads in
// the run of the first format that stays, as its receiver does. The subjects of `nz_psi` that the
// later queries hit have taxids that the damaged `taxdb.bti` is asked for: at the prefetch of
// outfmt 2 and 6, but at the loads of outfmt 8's PSSMs (NCBI BLAST+ 2.17.0, two runs: one line
// with outfmt 8 and with 6, exit status 134 with outfmt 2).
#[test]
fn the_diagnostics_hold_the_pssm_messages_of_the_first_format_that_stays() {
    let test = "the_diagnostics_hold_the_pssm_messages_of_the_first_format_that_stays";
    if !in_taxdb_child(test, "bad_magic") {
        return;
    }
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let queries = TempFasta(temp_path("stays_q.faa"));
    let refused_query = std::fs::read(directory.join("of1/selfseg3.fa")).expect("selfseg3.fa");
    let hitting = std::fs::read(directory.join("nz_psi_q.faa")).expect("nz_psi_q.faa");
    let second = (1..hitting.len())
        .find(|&at| hitting[at] == b'>')
        .expect("a second query");
    let query = queries.0.display().to_string();
    let database = db_search_volumes(&["of1/selfseg3", "nz_psi"]);
    let file = TempFasta(temp_path("stays.pssm"));
    let pssm = file.0.display().to_string();
    let argv = [
        "losat",
        "psiblast",
        "-query",
        &query,
        "-db",
        &database,
        "-parse_deflines",
        "-seg",
        "yes",
        "-evalue",
        "1e-3",
        "-out_pssm",
        &pssm,
        "-save_pssm_after_last_round",
    ];
    let count = |bytes: &[u8]| {
        String::from_utf8_lossy(bytes)
            .matches("Tax database file has wrong magic number.")
            .count()
    };
    let formats = [("2", true), ("8", false)];
    // The query whose PSSM posts the text is an earlier one, then the last: its text and the save
    // of its file come where outfmt 8 ends, which writes no epilog (review R-2426b, L5).
    for hitting in [&hitting[..], &hitting[..second]] {
        std::fs::write(&queries.0, [&refused_query, hitting].concat()).expect("the queries");
        let (refused, later) = assert_marked_receivers_as_alone(&argv, &formats);
        assert!(
            refused[0].is_some() && refused[1].is_none(),
            "{refused:?}: outfmt 2 alone fails"
        );
        assert_eq!(count(&later[1]), 1, "outfmt 8's receiver");
        let _ = std::fs::remove_file(&file.0);
        let mut receivers = vec![Vec::new(); formats.len()];
        let posts = search_called(&argv, &formats, false, Some(&mut receivers), None).posts;
        assert_eq!(
            count(&posts),
            count(&receivers[0]) + count(&receivers[1]),
            "the diagnostics hold what the receivers copy"
        );
        let saved = std::fs::read(&file.0).expect("the last query's PSSM file");
        assert!(!saved.is_empty(), "the last query's PSSM");
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-753
// A first format that fails alone, for which the batch's prefetch, which asks the damaged
// `taxdb.bti`, was made: each format's receiver holds what its own run posts, also where the first
// one that stays does not prefetch (outfmt 8). The first is outfmt 2 of a query that NCBI BLAST+
// aborts on after the text of its prefetch (exit status 134); LOSAT refuses it before it writes
// anything, so its run alone posts nothing.
#[test]
fn a_formats_receiver_holds_no_post_of_a_refused_formats_prefetch() {
    let test = "a_formats_receiver_holds_no_post_of_a_refused_formats_prefetch";
    if !in_taxdb_child(test, "bad_magic") {
        return;
    }
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let queries = TempFasta(temp_path("refused_q.faa"));
    let mut records = std::fs::read(directory.join("nz_psi_q.faa")).expect("nz_psi_q.faa");
    records.extend(std::fs::read(directory.join("of1/selfseg3.fa")).expect("selfseg3.fa"));
    std::fs::write(&queries.0, records).expect("the queries");
    let query = queries.0.display().to_string();
    let database = db_search_volumes(&["of1/selfseg3", "nz_psi"]);
    let mut failures = Vec::new();
    for program in ["blastp", "psiblast"] {
        let mut argv = vec!["losat", program, "-query", &query, "-db", &database];
        argv.extend(["-parse_deflines", "-seg", "yes", "-evalue", "1e-3"]);
        for formats in [
            &[("2", true), ("8", false)][..],
            &[("2", true), ("6", false)],
            &[("2", true), ("8", true), ("6", true)],
            &[("2", true), ("6", true), ("8", true)],
        ] {
            let checked = std::panic::catch_unwind(|| {
                let (refused, _) = assert_marked_receivers_as_alone(&argv, formats);
                assert!(refused[0].is_some(), "outfmt 2 alone fails");
            });
            if checked.is_err() {
                failures.push(format!("{program} {formats:?}"));
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

// The third row of `outfmt_6_after_8_holds_the_pssm_rows_wrong_magic_text_once`'s comment.
#[test]
fn outfmt_6_after_8_holds_the_pssm_rows_six_offset_texts() {
    let test = "outfmt_6_after_8_holds_the_pssm_rows_six_offset_texts";
    if !in_taxdb_child(test, "offset_last_past_end") {
        return;
    }
    let argv = [
        "losat",
        "psiblast",
        "-query",
        "tests/db_search/tm_cache_q.faa",
        "-db",
        "tests/db_search/tm_cache_gi",
        "-num_iterations",
        "2",
    ];
    let later = assert_later_receivers_as_alone(&argv, &["8", "6"]);
    let own = String::from_utf8_lossy(&later[1]);
    assert_eq!(own.matches("Offset error at end of taxdb file").count(), 6);
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// The loads of a later format's own run across its batches (`assert_loads_of_batches_before`; rows
// `db.walkf2.blastp.hist.*`, NCBI BLAST+ 2.17.0; line WQA's walk F2, PR #2426).
#[test]
fn a_later_formats_run_goes_on_from_its_own_loads_of_the_batches_before() {
    let test = "a_later_formats_run_goes_on_from_its_own_loads_of_the_batches_before";
    let taxdb = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/seqdb/taxdb/offset_last_past_end"
    );
    let environment = [("BATCH_SIZE", "1"), ("BLASTDB", taxdb)];
    if !lib_child_support::in_child(module_path!(), test, &environment) {
        return;
    }
    super::support::assert_loads_of_batches_before("blastp", "pv7", "faa");
}

/// blastp's command line of q0 (`t5/hd_q0.faa`) on `database` with NCBI's rows' `-evalue 1e-5
/// -max_target_seqs 1` (`a_later_formats_receiver_holds_the_texts_of_its_reads_as_its_run_alone`).
fn later_reads_argv(database: &str) -> [&str; 10] {
    [
        "losat",
        "blastp",
        "-query",
        "tests/db_search/t5/hd_q0.faa",
        "-db",
        database,
        "-evalue",
        "1e-5",
        "-max_target_seqs",
        "1",
    ]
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
    let (eight, eight_alone, ..) = owned_refusing(&argv, &[("8", false)]);
    assert_eq!(eight, Ok(()), "outfmt 8 alone");
    let (zero, zero_alone, ..) = owned_refusing(&argv, &[("0", false)]);
    let alone = zero.expect_err("outfmt 0 alone refuses its first batch's reports");
    assert!(
        alone.contains("has the display id ref|NP_000002.1|"),
        "outfmt 0 alone: {alone}"
    );
    let (result, sinks, refused) = owned_refusing(&argv, &[("8", true), ("0", true)]);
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
        owned_refusing(&argv, &[("8", false), ("0", false)]).0,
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
        let alone = owned_refusing(&argv, &[("6", false)])
            .0
            .expect_err("outfmt 6 alone ends at a load");
        assert!(
            alone.contains("reads the reported sequences one by one"),
            "{program}: outfmt 6 alone: {alone}"
        );
        assert_owned_formats_as_alone(&argv, &[("8", false), ("6", true)]);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:690-707
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqinfosrc_aux.cpp:51-70
// The Seq-align formats and the archive of a call of several formats write the subject's own ids
// where the reports of some query batches write another database sequence's record for it (line
// DBID hlb 2c-sa): NCBI's Seq-aligns hold the ids of the database sequence of the search, per OID,
// and outfmt 8, 9, 11 and 12 read no scope. `PRE_FETCH_SEQS_LIMIT=1` and `BATCH_SIZE=1`, queries
// qp1 and qp2 (`pq_12`) on `xpP vpP`: outfmt 0 writes, in qp1's batch, database sequence 1's
// record for database sequence 0 (`database::ShownRecords::scoped`), and outfmt 8 and 11 beside it
// write their alone bytes, which their command lines give (rows `db.hlb.ps.o2.q12.8`, `.11`,
// `db.hlb.bp.o2.b1.8` and `.11`, NCBI BLAST+ 2.17.0's bytes). A guard: the call did so before too,
// for its checks go by each format's own reads (merge review a, sx S1). BLASTP's BLAST XML (outfmt
// 5), whose scope NCBI's formatter keeps for the run, is written beside outfmt 0 as alone;
// PSIBLAST cuts the hit lists of the two apart (`BlastpApp::list_cut`), so they share no search.
#[test]
fn the_seq_align_formats_beside_a_split_subjects_report_write_its_own_ids() {
    let test = "the_seq_align_formats_beside_a_split_subjects_report_write_its_own_ids";
    let vars = [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let database = multidb_volumes(&["xpP", "vpP"]);
    for program in ["blastp", "psiblast"] {
        let argv = [
            "losat",
            program,
            "-query",
            "tests/db_search/multidb/pq_12.faa",
            "-db",
            database.as_str(),
        ];
        let mut calls = vec![["0", "8"], ["0", "11"], ["8", "0"]];
        if program == "blastp" {
            calls.push(["0", "5"]);
        }
        for formats in calls {
            assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
        }
    }
}

// The taxonomy-name fields and the organism report of a call of several formats write each
// batch's record where the reports of some query batches write another database sequence's record
// for a subject (line DBID hlb 2c-tax, review rvsx N6): `PRE_FETCH_SEQS_LIMIT=1`, `BATCH_SIZE=1`
// and `BLASTDB=tests/seqdb/taxdb/good`, queries qp1 and qp2 in both orders (`pq_12`, `pq_21`) on
// `xpT vpT` (taxids 10090 and 9606): blastp's outfmt 18 beside outfmt 0 or 8, and the names beside
// outfmt 0, write their alone bytes (rows `db.hlb.bp.o2t.b1q21.18`, `.b1q12.nm` and
// `db.hlb.ps.o2t.q12.nm`, NCBI BLAST+ 2.17.0's bytes). psiblast's organism report keeps the uncut
// hit lists, which its formats 0, 6 and 8 cut after the round's PSSM, so the library searches it
// apart from them (`api::run::search_groups`); the archive (outfmt 11) keeps them uncut too and
// shares its search, so psiblast asks [11, 18] (review rvsxb N-new1).
#[test]
fn the_names_and_the_organism_report_beside_a_split_subjects_report_write_its_batch_records() {
    let test =
        "the_names_and_the_organism_report_beside_a_split_subjects_report_write_its_batch_records";
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/good");
    let taxdb = taxdb.display().to_string();
    let vars = [
        ("PRE_FETCH_SEQS_LIMIT", "1"),
        ("BATCH_SIZE", "1"),
        ("BLASTDB", taxdb.as_str()),
    ];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let database = multidb_volumes(&["xpT", "vpT"]);
    for program in ["blastp", "psiblast"] {
        for query in [
            "tests/db_search/multidb/pq_12.faa",
            "tests/db_search/multidb/pq_21.faa",
        ] {
            let argv = ["losat", program, "-query", query, "-db", database.as_str()];
            let calls: &[[&str; 2]] = match program {
                "blastp" => &[["0", "18"], ["8", "18"], ["0", "6 sscinames"]],
                _ => &[["0", "6 sscinames"], ["11", "18"]],
            };
            for formats in calls {
                assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
            }
        }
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
    let alone = owned_refusing(&argv, &[("5", false)])
        .0
        .expect_err("outfmt 5 alone stops");
    assert!(
        alone.contains("but which NCBI's prefetch may not look up"),
        "outfmt 5 alone: {alone}"
    );
    assert_owned_formats_as_alone(&argv, &[("8", false), ("5", true)]);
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
    let (eight, _, _, eight_posts) = owned_refusing_posts(&argv, &[("8", false)]);
    assert_eq!(eight, Ok(()), "outfmt 8 alone");
    assert_eq!(
        String::from_utf8_lossy(&eight_posts),
        String::from_utf8_lossy(
            b"Error: (803.7) [blastp] Blast-def-line-set.E.title\n\
              Bad char [0xE9] in string at byte 18\nw1 fam\xe9one\n"
        ),
        "outfmt 8 alone posts NCBI's error"
    );
    let (zero, _, _, zero_posts) = owned_refusing_posts(&argv, &[("0", false)]);
    let zero = zero.expect_err("outfmt 0 alone stops");
    assert!(
        zero.contains("DB contains no accession info."),
        "outfmt 0 alone: {zero}"
    );
    assert!(zero_posts.is_empty(), "outfmt 0 alone reads no title");
    assert_owned_formats_as_alone(&argv, &[("8", false), ("0", true)]);
    let (_, _, _, posts) = owned_refusing_posts(&argv, &[("8", true), ("0", true)]);
    assert!(
        posts == eight_posts,
        "the call where outfmt 0 fails alone posts outfmt 8's alone posts"
    );
}

// Line DBID hlb 2c (review rv2c3 N1): a library call whose throw answers give two record sets
// (`report_prep::ReportedPrefetch::record_sets`), of a subject whose Seq-align id another database
// sequence holds in some query batches only. `PRE_FETCH_SEQS_LIMIT=1` and `BATCH_SIZE=1` (each query
// a batch), queries qp1 and qp2 in both orders on `xpP vpP` (the rows `db.hlb.ps.o2.q12.*`,
// `db.hlb.bp.o2.b1q21.*`): in qp1's batch NCBI BLAST+ 2.17.0 writes database sequence 1's record for
// database sequence 0, in qp2's its own. A table of fields that read nothing of the subject first
// (`FormatThrow::Unread`) is a throw answer that writes no record and the call's first set, so the
// table after it reads the records of a later set (`ReportedPrefetch::records_of`): its subject ids
// (`SetWrites::tabular_ids`) and its taxids (`report_call`'s view of each format's answer,
// `ListedTitles::tabular_taxonomy`). Each report is its format's alone.
#[test]
fn a_later_record_sets_tables_read_that_sets_records_of_some_batches() {
    let test = "a_later_record_sets_tables_read_that_sets_records_of_some_batches";
    let vars = [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let unread = "6 qseqid evalue bitscore";
    let tables = [
        "6",
        "6 qseqid sseqid sacc saccver stitle slen sgi sallseqid",
        "6 qseqid sseqid slen staxid staxids",
    ];
    let database = multidb_volumes(&["xpP", "vpP"]);
    for program in ["blastp", "psiblast"] {
        for query in [
            "tests/db_search/multidb/pq_12.faa",
            "tests/db_search/multidb/pq_21.faa",
        ] {
            let argv = ["losat", program, "-query", query, "-db", database.as_str()];
            for table in tables {
                assert_formats_as_alone(&argv, &[(unread, false), (table, false)]);
            }
        }
    }
}

// Line DBID hlb 2c (review rv2c3 N1): a later record set's tables refuse the holders' records that
// that set's reports of some query batches write (`SetWrites::tabular_ids` reads the scoped records
// of the set's answer, `ReportedPrefetch::records_of`), not the first set's. `xpPc` is `xpP` whose
// holder `gi|5201|ref|NP_100001.1|` also holds `lcl|Subject_9`, with the protein title `, ,`: a
// table's ids put the first word of the title in that id's place, which NCBI BLAST+ 2.17.0's
// definition line generator reads past the end of (`ParsedSubject::tabular_ids`). In qp1's batch the
// holder's record is written for database sequence 0 (`ref|NP_100001|` of `vpP`), so outfmt 6 alone
// refuses database sequence 0 before the holder's own row (database sequence 1). The unread table
// first is the call's first set, which writes no holder's record; outfmt 6 is the later set's. The
// call of both, every format failing it, fails with outfmt 6's alone error.
#[test]
fn a_later_record_sets_tables_refuse_that_sets_holders_of_some_batches() {
    let test = "a_later_record_sets_tables_refuse_that_sets_holders_of_some_batches";
    let vars = [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let unread = "6 qseqid evalue bitscore";
    let database = multidb_volumes(&["xpPc", "vpP"]);
    for program in ["blastp", "psiblast"] {
        for query in [
            "tests/db_search/multidb/pq_12.faa",
            "tests/db_search/multidb/pq_21.faa",
        ] {
            let argv = ["losat", program, "-query", query, "-db", database.as_str()];
            let (alone, _, _) = search_refusing(&argv, &[(unread, false)]);
            assert_eq!(alone, Ok(()), "{program} {query}: the unread table alone");
            let error = search_refusing(&argv, &[("6", false)])
                .0
                .expect_err("outfmt 6 alone refuses the holder's title");
            assert!(
                error.contains("database sequence 0 has a title of punctuation"),
                "{program} {query}: outfmt 6 alone: {error}"
            );
            let (call, _, _) = search_refusing(&argv, &[(unread, false), ("6", false)]);
            assert_eq!(call, Err(error), "{program} {query}: the call");
        }
    }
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
    let (result, sinks, _, posts) = search_refusing_posts(argv, formats);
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
    // The query `gb|AB600001.1|`, the Seq-id of `pdbdualx`'s record `first`, of the letters of
    // `pdbchain/q_pdb1ab1.faa`, which also find the dual record. Under `-query_loc` outfmt 15 and
    // outfmt 5 alone refuse the find of `first` at the check of the first round's reported
    // sequences, before the round's prefetch (`resolve_seen_queries`: LOSAT writes a found query
    // only for the whole query, `can_show`). Without `-query_loc` the run reaches the prefetch,
    // whose load of the dual record fails as NCBI BLAST+'s does (`oid headers do not contain
    // target gi/seq_id`, exit 2; as rows `db.pdbchain.pf9.*`). The two-round run of
    // `q_dualxb.faa`, which this test read before, now writes outfmt 5 and 13 to 16, where the
    // rounds' PSSM searches write the found query.
    let letters = fixture_letters("tests/db_search/pdbchain/q_pdb1ab1.faa");
    let fasta = TempFasta::new(
        "psiblast_all_failed_no_prefetch.fa",
        &[("gb|AB600001.1| q1", &letters)],
    );
    let query = fasta.0.display().to_string();
    let argv = [
        "losat",
        "psiblast",
        "-db",
        "tests/db_search/pdbchain/pdbdualx",
        "-query",
        &query,
        "-parse_deflines",
        "-query_loc",
        "1-200",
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

/// The reports of PSIBLAST's `-subject` search (`-parse_deflines`, `-num_descriptions` first of
/// `options`) of the records of `query` against `subject`, in their order, one a round of a query:
/// the query's title, whether it shows alignments of the subject record gb|AAQ00001|, and the
/// titles that its description lines give that record.
fn skipped_version_reports(
    query: &str,
    subject: &str,
    options: &[&str],
) -> Vec<(String, bool, Vec<String>)> {
    let mut argv = vec!["losat", "psiblast", "-query", query, "-subject", subject];
    argv.extend(["-parse_deflines", "-num_descriptions"]);
    argv.extend(options);
    let (result, sinks, _) = search_refusing(&argv, &[("0", false)]);
    result.expect("the report");
    let text = String::from_utf8_lossy(&sinks[0]).into_owned();
    let title = |line: &str| line.split_whitespace().nth(1).map(str::to_owned);
    text.split("\nQuery= ")
        .skip(1)
        .map(|report| {
            // The first line is the query's own title, which may be the accession too.
            let lines = report
                .lines()
                .skip(1)
                .filter(|line| line.starts_with("AAQ00001"))
                .filter_map(title)
                .collect();
            let query = report.lines().next().and_then(title).unwrap_or_default();
            (query, report.contains("\n>AAQ00001"), lines)
        })
        .collect()
}

// The first description line that a run writes for a `-subject` record settles the title of its
// later ones, NCBI's scope keeping what that line's lookup of the display id found: a report that
// lists the record's alignments but no line of it (`-num_descriptions`) looks nothing up. The first
// searched query has another version of the accession, the record that `-query_loc` skips in the
// second batch the version that the scope takes there (rows `db.x76.*.skip_ver.short.f0`).
#[test]
fn a_subject_line_left_out_settles_no_title_for_the_later_batches() {
    let titles = |descriptions: &str| -> Vec<(String, bool, Vec<String>)> {
        skipped_version_reports(
            "tests/db_search/x76/qpp_skip_ver_decoy.faa",
            "tests/db_search/x76/sp_skip_ver_decoy.fa",
            &[descriptions, "-query_loc", "11-120", "-evalue", "1e-5"],
        )
    };
    let report = |query: &str, lines: &[&str]| {
        let lines = lines.iter().map(|line| (*line).to_owned()).collect();
        (query.to_owned(), true, lines)
    };
    assert_eq!(
        titles("1"),
        [report("one", &[]), report("hits", &["skipped"])]
    );
    assert_eq!(
        titles("2"),
        [report("one", &["one"]), report("hits", &["one"])]
    );
}

// As `a_subject_line_left_out_settles_no_title_for_the_later_batches`, in PSIBLAST's second round,
// whose lines are of the first `-num_descriptions` HSPs, not subjects
// (`x_pairwise_par::two_part_lines`): the decoy subject has two HSPs before those of the record,
// which passes `-evalue` in both rounds, in the second alone or in none as `-evalue` falls. Two
// descriptions hold no line of it in the second round, though the list is of two subjects (row
// `db.x76.psiblast.skip_ver.round.f0`).
#[test]
fn a_subject_line_left_out_of_a_later_round_settles_no_title() {
    let mut second_round_alone = 0;
    let mut settled = 0;
    for exponent in (5..=60).step_by(5) {
        let evalue = format!("1e-{exponent}");
        let reports = skipped_version_reports(
            "tests/db_search/x76/qpp_skip_ver_round.faa",
            "tests/db_search/x76/sp_skip_ver_round.fa",
            &[
                "2",
                "-query_loc",
                "11-250",
                "-num_iterations",
                "2",
                "-evalue",
                &evalue,
            ],
        );
        let of_first = reports.iter().filter(|(query, _, _)| query == "one");
        let (mut shown, mut listed) = (false, false);
        for (_, shows, lines) in of_first {
            shown |= shows;
            listed |= !lines.is_empty();
        }
        let expected = if listed { "one" } else { "skipped" };
        let titles: Vec<&String> = reports.iter().flat_map(|(_, _, lines)| lines).collect();
        assert!(
            !titles.is_empty() && titles.iter().all(|title| *title == expected),
            "{evalue}: {reports:?}"
        );
        second_round_alone += usize::from(shown && !listed);
        settled += usize::from(listed);
    }
    assert!(second_round_alone > 0 && settled > 0);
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

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
// BLASTP with a query batch of its own for each query (rows `db.hlb.bp.o2.b1*`): a pair whose
// query's batch alone writes a holder's record for the subject is one record in the library too,
// the holder's (`FormatObserver::found_subjects`, `report_prep::HeldLetters::batch_holder`), not
// the holder's length with the title of the record in the subject's place.
#[test]
fn blastp_library_records_of_a_query_batchs_holder_are_the_holders() {
    let test = "blastp_library_records_of_a_query_batchs_holder_are_the_holders";
    let vars = [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    for query in ["pq_12.faa", "pq_21.faa"] {
        super::support::assert_library_records_are_the_tables(
            (crate::api::Program::Blastp, "blastp"),
            (
                &format!("tests/db_search/multidb/{query}"),
                "tests/db_search/multidb/xpP tests/db_search/multidb/vpP",
            ),
            ("qp1", "xtitle holder with the letters of qp1"),
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
// Two sequences of a database with one id, whose records NCBI reads from the first in every query
// batch: the library's records of both name that holder, its length and its title.
#[test]
fn blastp_library_records_of_a_holder_are_the_holders() {
    super::support::assert_library_records_are_the_tables(
        (crate::api::Program::Blastp, "blastp"),
        (
            "tests/db_search/ids/psort_q.faa",
            "tests/db_search/ids/psort_so",
        ),
        ("psq1", "record one"),
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331
#[test]
fn library_hits_of_a_found_query_have_its_length_and_title() {
    let db = |name: &str| format!("tests/db_search/{name}");
    for (program, query, database, more, shown) in [
        (
            "blastn",
            "x7r/r3nq.fa",
            "x7r/r3ncase",
            &[][..],
            (490, "nucleotide query"),
        ),
        (
            "blastp",
            "x7r/r3qx.fa",
            "x7r/r3px",
            &[],
            (150, "query with one X"),
        ),
        (
            "psiblast",
            "of1/qid_q2.fa",
            "of1/qid",
            &[],
            (150, "query protein alpha"),
        ),
        (
            "tblastx",
            "of1/txq.fa",
            "of1/txqid",
            &[],
            (571, "coding query"),
        ),
        (
            "tblastn",
            "t5/thr_qy.faa",
            "t5/npig1",
            &["-parse_deflines", "-evalue", "1e-5"],
            (120, "query"),
        ),
    ] {
        let (query, database) = (db(query), db(database));
        let mut argv = vec!["losat", program, "-query", &query, "-db", &database];
        argv.extend(more);
        // LOSAT refuses outfmt 0 for these inputs, and TBLASTN's tables that read a found query's
        // letters, such as the default one (`record_names` compares its ids).
        let outfmt = match program {
            "tblastn" => "6 qseqid evalue",
            _ => "6",
        };
        super::support::assert_a_found_querys_hits(&argv, outfmt, shown);
    }
}
