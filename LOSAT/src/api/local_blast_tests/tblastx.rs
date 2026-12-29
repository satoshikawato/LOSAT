//! The shared TBLASTX entry `run_local` in process: what the entry itself does, not what the
//! command line writes. The tests that compare the entry's reports with the `losat` binary go
//! through `losat::api` (`LOSAT/tests/run_local_tblastx.rs`).

use super::support::{
    assert_all_failed_call_ends_run, assert_formats_as_alone, assert_later_batch_find_as_alone,
    assert_later_receivers_as_alone, assert_observer_ranges, assert_tabular_ranges,
    db_search_volumes, fixture_sequence, reader_records, run_formats, Run, TempFasta,
};
use crate::algorithm::tblastx::TblastxArgs;
use crate::api::local_blast::{run_local_tblastx, FormatOutput, OutputSink, ReportOutputs};
use crate::blastinput::fasta_reader::{FastaRecord, ReaderConfig};
use crate::cli::{try_parse_from, Cli, Commands};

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

    fn args(&self, extra: &[&str]) -> TblastxArgs {
        let query = self.query.0.display().to_string();
        let subject = self.subject.0.display().to_string();
        let mut argv = vec![
            "losat", "tblastx", "-query", &query, "-subject", &subject, "-outfmt", "6",
        ];
        argv.extend_from_slice(extra);
        let cli: Cli = try_parse_from(argv).expect("tblastx argv");
        match cli.command {
            Commands::Tblastx(args) => args,
            _ => unreachable!("tblastx subcommand"),
        }
    }

    fn run(&self, formats: &[&str], extra: &[&str], observe: bool) -> Run {
        let queries = queries(&self.query.0);
        let subjects = subjects(&self.subject.0);
        run_formats(formats, observe, |outputs| {
            run_local_tblastx(
                self.args(extra),
                &queries,
                &crate::api::QueryEnd::Input,
                &subjects,
                outputs,
            )
        })
    }
}

/// The query records of a FASTA file as NCBI's reader reads them for TBLASTX.
fn queries(path: &std::path::Path) -> Vec<FastaRecord> {
    reader_records(path, ReaderConfig::query("TBLASTX", false, true))
}

/// The subject records of a FASTA file as NCBI's reader reads them for TBLASTX.
fn subjects(path: &std::path::Path) -> Vec<FastaRecord> {
    reader_records(path, ReaderConfig::subject("TBLASTX", false, true))
}
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1970-1973
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn observer_ranges_are_exact_rows_and_sections_of_the_same_hsp() {
    let inputs = Inputs::new();
    for extra in [
        &[][..],
        &["-num_threads", "2"][..],
        &["-max_target_seqs", "1"][..],
    ] {
        let result = inputs.run(&FORMATS, extra, true);
        assert_observer_ranges(&result, [0, 1, 2], &format!("tblastx {extra:?}"));
        // One row per HSP in the custom tabular report too (outfmt 10, no comment lines).
        assert_eq!(
            assert_tabular_ranges(&result, 10, None, "tblastx outfmt 10"),
            result.hits.len()
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2657-2660
#[test]
fn unsupported_formats_fail_before_searching() {
    let inputs = Inputs::new();
    let queries = queries(&inputs.query.0);
    let subjects = subjects(&inputs.subject.0);
    // A delimiter that a field separates its entries with is NCBI's error
    // (blast_args.cpp:2753-2792, `s_ValidateCustomDelim`).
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
        let result = run_local_tblastx(
            inputs.args(&[]),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            &mut outputs,
        );
        drop(outputs);
        assert!(result.is_err(), "outfmt {outfmt:?} must be rejected");
        assert!(
            valid.is_empty() && invalid.is_empty() && diagnostics.is_empty(),
            "nothing is written when a requested format is invalid"
        );
    }
}

// NCBI derives the hit list size per output format (c++/src/algo/blast/blastinput/blast_args.cpp:2894-2973): with
// `-num_descriptions 3` it is 250 for outfmt 0 and 500 for outfmt 6. One run searches once,
// so formats that need different hit list sizes are refused before anything is written
// (`blastinput/report_counts.rs`), while formats of one hit list size still share a run.
#[test]
fn formats_needing_different_hit_list_sizes_are_refused() {
    let inputs = Inputs::new();
    let queries = queries(&inputs.query.0);
    let subjects = subjects(&inputs.subject.0);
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
        let result = run_local_tblastx(
            inputs.args(extra),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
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

/// Runs `run_local` with one writer per format and returns the outputs, the diagnostics
/// and the result.
fn run_local_outputs(
    inputs: &Inputs,
    formats: &[&str],
    extra: &[&str],
) -> (Vec<Vec<u8>>, Vec<u8>, anyhow::Result<()>) {
    let queries = queries(&inputs.query.0);
    let subjects = subjects(&inputs.subject.0);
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
        run_local_tblastx(
            inputs.args(extra),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            &mut outputs,
        )
    };
    (sinks, diagnostics, result)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1312-1318
// The command line's `-word_size` is at least 2 (NCBI's argument reader); a caller of
// `run_local` that sets the field itself gets the error of NCBI's core. A word size of 0 with
// `-lcase_masking` and a lowercase subject took the reference scan, whose loop over the first
// `word_length - 1` letters wrapped and read past the subject.
#[test]
fn a_word_size_of_zero_is_ncbis_core_error() {
    let a = fixture_sequence("LC738884.fasta");
    let query = TempFasta::new("tblastx_word0_query.fna", &[("q", &a[0..3_000])]);
    let lower = a[1_000..6_000].to_ascii_lowercase();
    let subject = TempFasta::new("tblastx_word0_subject.fna", &[("s", &lower[..])]);
    let (q, s) = (
        query.0.display().to_string(),
        subject.0.display().to_string(),
    );
    let cli: Cli = try_parse_from([
        "losat",
        "tblastx",
        "-query",
        &q,
        "-subject",
        &s,
        "-outfmt",
        "6",
        "-lcase_masking",
    ])
    .expect("tblastx argv");
    let Commands::Tblastx(mut args) = cli.command else {
        unreachable!("tblastx subcommand")
    };
    args.word_size = Some(0);
    let (mut sink, mut diagnostics) = (Vec::new(), Vec::new());
    let result = {
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: vec![FormatOutput {
                outfmt: b"6",
                refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                sink: OutputSink::Writer(&mut sink),
            }],
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        run_local_tblastx(
            args,
            &queries(&query.0),
            &crate::api::QueryEnd::Input,
            &subjects(&subject.0),
            &mut outputs,
        )
    };
    let (_, message) = native_error(result);
    assert!(
        message.contains("Word-size must be greater than zero"),
        "{message}"
    );
    assert!(sink.is_empty());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1312-1325 (cited above):
// NCBI's core refuses a word size of 0 or less, and below 4 only for a nucleotide comparison,
// which TBLASTX (translated, `Blast_ProgramIsNucleotide`, blast_program.c:82-84) is not. So a
// caller of `run_local` that sets a word size of 1 (the command line's `-word_size` is at least 2)
// gets a search: through the reference scan (`-lcase_masking` and a lowercase subject), the
// default one and at two threads. A debug build checks the unchecked reads' preconditions.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn a_word_size_of_one_searches() {
    let a = fixture_sequence("LC738884.fasta");
    let query = TempFasta::new("tblastx_word1_query.fna", &[("q", &a[0..1_500])]);
    let lower = a[1_000..3_000].to_ascii_lowercase();
    let subject = TempFasta::new(
        "tblastx_word1_subject.fna",
        &[("s_lower", &lower[..]), ("s", &a[2_000..4_000])],
    );
    let (q, s) = (
        query.0.display().to_string(),
        subject.0.display().to_string(),
    );
    for extra in [&[][..], &["-lcase_masking"], &["-num_threads", "2"]] {
        let mut argv = vec![
            "losat", "tblastx", "-query", &q, "-subject", &s, "-outfmt", "6",
        ];
        argv.extend_from_slice(extra);
        let cli: Cli = try_parse_from(argv).expect("tblastx argv");
        let Commands::Tblastx(mut args) = cli.command else {
            unreachable!("tblastx subcommand")
        };
        args.word_size = Some(1);
        let (mut sink, mut diagnostics) = (Vec::new(), Vec::new());
        let result = {
            let mut outputs = ReportOutputs {
                other_outfmts: &[],
                html_posts: None,
                formats: vec![FormatOutput {
                    outfmt: b"6",
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(&mut sink),
                }],
                diagnostics: &mut diagnostics,
                later_warnings: None,
                hits: None,
                observer: None,
            };
            run_local_tblastx(
                args,
                &queries(&query.0),
                &crate::api::QueryEnd::Input,
                &subjects(&subject.0),
                &mut outputs,
            )
        };
        result.unwrap_or_else(|error| panic!("{extra:?}: {error:#}"));
        // The lowercase subject repeats the query's last 500 letters: the searches find them,
        // except where `-lcase_masking` masks that subject.
        if extra != ["-lcase_masking"] {
            assert!(!sink.is_empty(), "{extra:?}: no rows");
        }
    }
}

/// The exit code and the message of NCBI's error that a run ended with.
fn native_error(result: anyhow::Result<()>) -> (i32, String) {
    let error = result.expect_err("the run fails");
    let native = error
        .downcast_ref::<crate::cli::NativeError>()
        .unwrap_or_else(|| panic!("NCBI's error: {error:#}"));
    (
        native.exit,
        String::from_utf8(native.message.clone()).unwrap(),
    )
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:219-312 (x_CleanAndCompress) and
// 4066 (`NStr::HtmlDecode`): NCBI reads past the end of the title `, ,` (and crashes when
// such a subject has hits) and decodes `&amp;` in outfmt 0; the tabular formats print
// only the ids. LOSAT writes the title `, ` stopped at the end of the string (approved
// exception 2 of PD-LOSAT-NCBI-DEFECTS) and the decoded title (`report/defline.rs`).
#[test]
fn outfmt0_titles_are_written_as_ncbi_makes_them() {
    let inputs = Inputs::new();
    let queries = queries(&inputs.query.0);
    let sequence = fixture_sequence("LC738884.fasta");
    for (defline, heading) in [
        (", ,", "\n> , \n"),
        ("s &amp; t", "\n> s & t\n"),
        ("R&D; x", "\n> R&D; x\n"),
        ("a&foo;b", "\n> a&foo;b\n"),
        ("a&amp;", "\n> a&amp\n"),
    ] {
        let subject = TempFasta::new(
            "tblastx_title_subject.fna",
            &[(defline, &sequence[1_000..6_000])],
        );
        let subjects = subjects(&subject.0);
        for outfmt in FORMATS {
            let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
            let mut outputs =
                ReportOutputs::single(outfmt, OutputSink::Writer(&mut report), &mut diagnostics);
            let result = run_local_tblastx(
                inputs.args(&[]),
                &queries,
                &crate::api::QueryEnd::Input,
                &subjects,
                &mut outputs,
            );
            drop(outputs);
            // BLAST XML: NCBI crashes on the punctuation-only title of a subject with hits
            // (outfmt 0, 5, 15 and 16 alike), so LOSAT refuses it and writes nothing.
            if matches!(outfmt, "5" | "15" | "16") && defline == ", ," {
                let error = result.expect_err("outfmt 5, 15 and 16 refuse the punctuation title");
                assert!(error.to_string().contains("crashes on"), "{error}");
                assert!(report.is_empty(), "nothing is written");
                continue;
            }
            result.unwrap_or_else(|error| panic!("outfmt {outfmt} {defline:?}: {error}"));
            if outfmt == "0" {
                let report = String::from_utf8(report).expect("UTF-8 report");
                assert!(report.contains(heading), "{defline:?}: {report}");
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:649-652
// A batch whose queries all have fewer letters than a codon stops NCBI after the prolog
// when one of them has no letters, with one message per query without letters; a batch of
// queries of one or two letters only is not searched.
#[test]
fn a_batch_without_valid_contexts_and_with_queries_without_letters_stops() {
    let genome = fixture_sequence("LC738884.fasta");
    let subject = TempFasta::new("tblastx_no_data_subject.fna", &[("s1", &genome[0..5_000])]);
    for (records, message) in [
        (
            vec![("q1", &b""[..]), ("q2 two", &b""[..])],
            "LOSAT engine error: Warning: Sequence contains no data Warning: Sequence contains no data \n",
        ),
        (
            vec![("q1", &b"AC"[..]), ("q2 two", &b""[..])],
            "LOSAT engine error: Warning: Sequence contains no data \n",
        ),
    ] {
        let inputs = Inputs {
            query: TempFasta::new("tblastx_no_data_query.fna", &records),
            subject: TempFasta::new("tblastx_no_data_subject.fna", &[("s1", &genome[0..5_000])]),
        };
        let (outputs, diagnostics, result) = run_local_outputs(&inputs, &["0", "6"], &[]);
        assert_eq!(native_error(result), (3, message.to_string()));
        assert!(diagnostics.is_empty(), "{diagnostics:?}");
        let prolog = String::from_utf8_lossy(&outputs[0]);
        assert!(
            prolog.starts_with(&format!("TBLASTX (LOSAT {})", env!("CARGO_PKG_VERSION"))) && !prolog.contains("Query="),
            "{prolog}"
        );
        assert!(outputs[1].is_empty());
    }
    let inputs = Inputs {
        query: TempFasta::new("tblastx_short_query.fna", &[("q1", b"AC"), ("q2", b"A")]),
        subject,
    };
    let (outputs, diagnostics, result) = run_local_outputs(&inputs, &["7"], &[]);
    result.expect("a batch of short queries is reported unsearched");
    let warnings = String::from_utf8_lossy(&diagnostics);
    assert_eq!(
        warnings
            .matches("Could not calculate ungapped Karlin-Altschul parameters")
            .count(),
        2,
        "{warnings}"
    );
    let report = String::from_utf8_lossy(&outputs[0]);
    assert!(
        report.ends_with("# BLAST processed 2 queries\n"),
        "{report}"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-980
// Subjects with fewer letters than subjects (every subject without residues; AUTHORITY
// §E3, BI-44) stop NCBI when it searches the first batch with a valid context, after the
// subjects' warnings and the prolog.
#[test]
fn subjects_with_fewer_letters_than_subjects_stop_the_search() {
    let genome = fixture_sequence("LC738884.fasta");
    for (subjects, warnings) in [
        (
            vec![("s1", &b"A"[..]), ("s2", &b""[..])],
            "Warning: [tblastx] Subject_2 s2: Subject sequence contains no data\n",
        ),
        (
            vec![("s1 one", &b""[..]), ("s2", &b""[..])],
            "Warning: [tblastx] Subject_1 s1 one: Subject sequence contains no data\n\
             Warning: [tblastx] Subject_2 s2: Subject sequence contains no data\n",
        ),
    ] {
        let inputs = Inputs {
            query: TempFasta::new(
                "tblastx_short_subjects_query.fna",
                &[("q1", &genome[0..500])],
            ),
            subject: TempFasta::new("tblastx_short_subjects.fna", &subjects),
        };
        let (outputs, diagnostics, result) = run_local_outputs(&inputs, &["0", "7"], &[]);
        assert_eq!(
            native_error(result),
            (
                3,
                "LOSAT engine error: The average subject length is too short\n".to_string()
            )
        );
        assert_eq!(String::from_utf8_lossy(&diagnostics), warnings);
        assert!(String::from_utf8_lossy(&outputs[0])
            .starts_with(&format!("TBLASTX (LOSAT {})", env!("CARGO_PKG_VERSION"))));
        assert!(outputs[1].is_empty());
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:458-460
// A range that starts just past a record's end gives an interval without letters, which
// NCBI sets up as a record without residues.
#[test]
fn intervals_without_letters_are_records_without_residues() {
    let genome = fixture_sequence("LC738884.fasta");
    let inputs = Inputs {
        query: TempFasta::new(
            "tblastx_empty_interval_query.fna",
            &[("q1", &genome[0..2_000]), ("q2 short", &genome[0..300])],
        ),
        subject: TempFasta::new(
            "tblastx_empty_interval_subject.fna",
            &[("s1", &genome[0..5_000]), ("s2 short", &genome[0..300])],
        ),
    };
    let run = inputs.run(&["6"], &["-subject_loc", "301-1000"], false);
    assert_eq!(
        String::from_utf8_lossy(&run.diagnostics),
        "Warning: [tblastx] Subject_2 s2 short: Subject sequence contains no data\n"
    );
    let rows = String::from_utf8_lossy(&run.outputs[0]);
    assert!(rows.lines().all(|row| row.contains("\ts1\t")), "{rows}");
    assert!(!rows.is_empty());
    let run = inputs.run(&["7"], &["-query_loc", "301-1000"], false);
    assert_eq!(
        String::from_utf8_lossy(&run.diagnostics),
        "Warning: [tblastx] Query_2 q2 short: Sequence contains no data \n"
    );
    let report = String::from_utf8_lossy(&run.outputs[0]);
    assert!(
        report.contains("# Query: q2 short\n") && report.contains("# BLAST processed 2 queries\n"),
        "{report}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:919-935 (CFastaReader: a residue that is
// not an IUPAC nucleotide letter is removed with a warning). NCBI's check of the hit saving
// options (blast_options.c:1518-1523) comes before `Query is Empty!`.
// This is the half about the entry: a hand-set expect value of 0 (or one that underflows to 0) is
// refused with and without queries, and nothing is written. The command line's half (the
// warning for the invalid residue) is in `LOSAT/tests/run_local_tblastx.rs`.
#[test]
fn residues_are_read_as_ncbis_reader_reads_them() {
    let inputs = Inputs::new();
    let queries = queries(&inputs.query.0);
    let subjects = subjects(&inputs.subject.0);
    let run = |extra: &[&str], queries: &[FastaRecord]| {
        let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
        let mut outputs =
            ReportOutputs::single("6", OutputSink::Writer(&mut report), &mut diagnostics);
        let result = run_local_tblastx(
            inputs.args(extra),
            queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            &mut outputs,
        );
        drop(outputs);
        assert!(report.is_empty() && diagnostics.is_empty());
        result.expect_err("rejected").to_string()
    };
    for evalue in ["0", "1e-400"] {
        for queries in [&queries[..], &[]] {
            assert_eq!(
                run(&["-evalue", evalue], queries),
                "LOSAT query/options error: expect value or cutoff score must be greater than zero\nPlease refer to the LOSAT user manual.\n"
            );
        }
    }
}

// The hit records that the library API and the Web adapter hand out show the query row's masks
// (`-lcase_masking`) in lower case, as outfmt 0 writes the row (`report::query_row_masks`,
// `x_OutputSeq`), in each frame of the query; the subject rows show none. The rows are those that
// the release before T4a1 (1ede53b7b) shows in outfmt 0 for the same search: a minus frame's mask
// shows one residue less (`query_dna_masks`).
#[test]
fn hit_records_keep_the_query_masks_in_lower_case() {
    let nucleotides =
        "ATGAAAACCGCTTACATCGCTAAACAGCGTCAGATCTCTTTCGTTAAATCTCACTTCTCTCGTCAGCTGGAAGAACGTCTGG\
        GTCTGATCGAAGTTCAGGCTCCGATCCTGTCTCGTGTT";
    // Nucleotides 31 to 48 in lower case.
    let masked: Vec<u8> = nucleotides
        .bytes()
        .enumerate()
        .map(|(index, letter)| {
            if (30..48).contains(&index) {
                letter.to_ascii_lowercase()
            } else {
                letter
            }
        })
        .collect();
    let query = TempFasta::new("tblastx_lcase_query.fna", &[("q1", &masked)]);
    let subject = TempFasta::new(
        "tblastx_lcase_subject.fna",
        &[("s1", nucleotides.as_bytes())],
    );
    let argv = [
        "losat",
        "tblastx",
        "-query",
        "q",
        "-subject",
        "s",
        "-lcase_masking",
        "-seg",
        "no",
    ];
    let cli: Cli = try_parse_from(argv).expect("tblastx argv");
    let args = match cli.command {
        Commands::Tblastx(args) => args,
        _ => unreachable!("tblastx subcommand"),
    };
    let (queries, subjects) = (queries(&query.0), subjects(&subject.0));
    let run = run_formats(&["0"], true, |outputs| {
        run_local_tblastx(
            args,
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            outputs,
        )
    });
    let report = String::from_utf8(run.outputs[0].clone()).expect("UTF-8 report");
    for (frame, shown) in [
        (1, "MKTAYIAKQRqisfvkSHFSRQLEERLGLIEVQAPILSRV"),
        (2, "*KPLTSLNSvrslslnLTSLVSWKNVWV*SKFRLRSCLV"),
        (3, "ENRLHR*TAsdlfr*iSLLSSAGRTSGSDRSSGSDPVSC"),
        (-1, "NTRQDRSLNFDQTQTFFQLTREVRfnerdLTLFSDVSGFH"),
        (-2, "TRDRIGA*TSIRPRRSSS*REK*dltkei*RCLAM*AVF"),
        (-3, "HETGSEPELRSDPDVLPADERSEi*rkrsDAV*RCKRFS"),
    ] {
        let hit = run
            .hits
            .iter()
            .find(|hit| {
                (hit.query_frame, hit.subject_frame) == (Some(frame), Some(frame))
                    && hit.hit.length == shown.len()
            })
            .unwrap_or_else(|| panic!("the HSP of frame {frame}"));
        assert_eq!(hit.query_seq.as_deref(), Some(shown), "frame {frame}");
        assert_eq!(
            hit.subject_seq.as_deref(),
            Some(shown.to_ascii_uppercase().as_str()),
            "frame {frame}"
        );
        assert!(report.contains(shown), "frame {frame}: {report}");
    }
}

// A query of a later query batch that finds a database sequence by the Seq-id of an earlier
// batch's query under `-parse_deflines`: lcl|kco1, padded past TBLASTX's query batch of 10002
// nucleotides, fills the first batch alone and has no hit (its letters are lcl|qa's reversed),
// and lcl|qa of the second batch finds the database sequence lcl|kco1. NCBI BLAST+ 2.17.0 writes
// the database sequence in outfmt 0 and 6 alone, whose scope holds one batch ("kc12c own_lcl
// subject", `Length=360`), and lcl|kco1's record in outfmt 5 (`Hit_def` "q first", `Hit_len`
// 10362). Beside outfmt 5 the other formats refuse the find, until each format writes with its
// own scope (`QueryScopes::with_batch_starts` in `run_impl::run_batch_loop`; line RG item X7-2h
// step 6a, lead answer L17; review RV2H-1 B2-2).
#[test]
fn a_find_of_an_earlier_batchs_query_seq_id_beside_outfmt_5_refuses_the_other_format() {
    let fasta = super::support::with_padded_first_record(
        "tests/db_search/x76/qnn_batch_rev.fna",
        b'N',
        10_002,
    );
    let query = fasta.0.display().to_string();
    let argv = [
        "losat",
        "tblastx",
        "-query",
        &query,
        "-db",
        "tests/db_search/kb12c/kcn",
        "-parse_deflines",
        "-evalue",
        "1e-10",
    ];
    for formats in [["5", "6"], ["0", "5"]] {
        super::support::assert_refused_beside_outfmt_5(
            &argv,
            &formats,
            "the id of an earlier query batch's query read with -parse_deflines: NCBI BLAST+ \
             keeps the run's scope, which holds that query, only for outfmt 5, and shows the \
             sequence itself in the formats whose scope holds one batch",
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1951-1957, 1975-1991
// (`-strand` of a nucleotide query: `both`, `plus` or `minus`)
// The command line checks `-strand` at parsing; `run_local` takes the arguments as a struct, so it
// checks the value itself: an unknown strand is the parser's argument error and nothing is
// written, while `plus` and `minus` search one strand of the query and `both` is the plain search.
#[test]
fn run_local_reads_the_query_strand() {
    let inputs = Inputs::new();
    let queries = queries(&inputs.query.0);
    let subjects = subjects(&inputs.subject.0);
    for strand in ["foo", "", "PLUS", "plus "] {
        let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
        let mut outputs =
            ReportOutputs::single("6", OutputSink::Writer(&mut report), &mut diagnostics);
        let mut args = inputs.args(&[]);
        args.strand = strand.to_string();
        let result = run_local_tblastx(
            args,
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            &mut outputs,
        );
        drop(outputs);
        assert_eq!(
            result
                .expect_err("an unknown strand is an error")
                .to_string(),
            format!(
                "Argument \"strand\". Illegal value, expected `both', `minus', `plus':  `{strand}'"
            )
        );
        assert!(report.is_empty() && diagnostics.is_empty(), "{strand:?}");
    }
    // Checked first, as at parsing: before the output format is read.
    let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
    let mut outputs =
        ReportOutputs::single("99", OutputSink::Writer(&mut report), &mut diagnostics);
    let mut args = inputs.args(&[]);
    args.strand = "x".to_string();
    let error = run_local_tblastx(
        args,
        &queries,
        &crate::api::QueryEnd::Input,
        &subjects,
        &mut outputs,
    )
    .expect_err("an unknown strand is an error")
    .to_string();
    drop(outputs);
    assert!(error.starts_with("Argument \"strand\""), "{error}");
    let plain = inputs.run(&["6 qseqid sseqid qframe"], &[], false);
    let both = inputs.run(&["6 qseqid sseqid qframe"], &["-strand", "both"], false);
    assert_eq!(both.outputs, plain.outputs);
    for (strand, sign) in [("plus", '-'), ("minus", '+')] {
        let run = inputs.run(&["6 qseqid sseqid qframe"], &["-strand", strand], false);
        let rows = String::from_utf8(run.outputs[0].clone()).unwrap();
        assert!(!rows.is_empty(), "{strand}");
        // No row of a query frame of the other strand (`qframe` is the last field).
        assert!(
            rows.lines()
                .all(|row| !row.rsplit('\t').next().unwrap().starts_with(sign)),
            "{strand}: {rows}"
        );
    }
}

// BLASTX's test of this name (review RV2H-1 F1 of line RG item X7-2h), for TBLASTX: the
// first record padded past its first query batch, as `BATCH_SIZE=1` splits row
// `db.x7.tx.q2x.b1.f5.reject`; `-evalue 0.01` keeps the padded query's HSPs those of the fixture
// (the pad raises their E-values: two of 0.98 and 9.1 would go, NCBI 2.17.0).
#[test]
fn a_find_of_a_later_batchs_generated_query_id_beside_outfmt_5_leaves_each_format_as_alone() {
    assert_later_batch_find_as_alone(
        "tblastx",
        ("tests/db_search/x7r/n2.fa", b'N', 10_002),
        &["-db", "tests/db_search/x7r/nq2", "-evalue", "0.01"],
        "6",
    );
}

// A `-subject` record that a later batch's query is, and that NCBI finds as a query of the first
// batch until then (line RG-XT item pp-names-distinct-bioseq, rows `db.ppn.tx.repeatlater.*` and
// `db.ppn.tx.repeatshown.*`; the first record padded past its query batch): written where no report
// of the first batch shows it, whatever the formats; else each refuses it, outfmt 6 at the later
// query's batch, which NCBI reads as the query found.
#[test]
fn a_record_of_a_later_query_is_refused_only_where_a_report_shows_it() {
    for (name, refuses) in [("repeatlater", false), ("repeatshown", true)] {
        let padded = super::support::with_padded_first_record(
            &format!("tests/db_search/ppn/qn_{name}.fna"),
            b'N',
            10_002,
        );
        let subject = format!("tests/db_search/ppn/sn_{name}.fna");
        let argv = [
            "losat",
            "tblastx",
            "-query",
            padded.0.to_str().expect("path"),
            "-subject",
            &subject,
            "-evalue",
            "1e-10",
            "-seg",
            "no",
            "-parse_deflines",
        ];
        assert_formats_as_alone(&argv, &[("6", refuses), ("0", refuses)]);
        assert_formats_as_alone(&argv, &[("0", refuses), ("6", refuses), ("7", refuses)]);
    }
}

// The refusals of outfmt 0 to 4 that TBLASTX's writers make for a `-db` call
// (`anchored::refuse_pairwise_reports`) are each format's (line RG item X7-2h, review RV2H-1
// A-F5): a query whose own record is a reported database sequence, whose query-anchored section's
// merge NCBI BLAST+ 2.17.0 ends with an exception, which LOSAT writes too (rows
// db.x73.tbx.own_lcl.mp2d.*), fails outfmt 1 and 3 alone, and outfmt 0 and 6 write it. The query lcl|kcz2 hits gi|91008|lcl|kcd8, whose display id NCBI's
// scope finds as the record lcl|kcd8 that `-query_loc` skips: outfmt 0 writes that record's title
// (rows db.x73.tx.disp.skip.ql.*), so no format refuses. The other formats of a call write as
// their command lines alone (LOSAT Web's outfmt 0 beside the argv's 6), in the engine's own call
// and in the library's, which gives a format that ends part-way its run alone.
#[test]
fn a_pairwise_format_that_refuses_a_database_sequence_alone_leaves_the_others_as_alone() {
    let own = [
        "losat",
        "tblastx",
        "-db",
        "tests/db_search/kb12c/kcn",
        "-query",
        "tests/db_search/kb12c/qnn_own_lcl_2.fna",
        "-evalue",
        "1e-10",
        "-parse_deflines",
    ];
    assert_formats_as_alone(
        &own,
        &[("6", false), ("1", true), ("0", false), ("3", true)],
    );
    super::support::assert_owned_formats_as_alone(
        &own,
        &[
            ("11", false),
            ("1", true),
            ("0", false),
            ("3", true),
            ("8", false),
            ("6", false),
            ("5", false),
        ],
    );
    let skipped = [
        "losat",
        "tblastx",
        "-db",
        "tests/db_search/kb12c/kcn",
        "-query",
        "tests/db_search/kb12c/qnn_skip_1.fna",
        "-evalue",
        "1e-10",
        "-parse_deflines",
        "-query_loc",
        "41-400",
    ];
    assert_formats_as_alone(&skipped, &[("6", false), ("0", false), ("7", false)]);
}

// A plus-strand HSP of a sequence that NCBI's scope finds as a query, which straddles the found
// query's end with a clipped length not divisible by 3: NCBI stops where a format translates the
// found query's Bioseq for the subject row (a table that reads the rows, BLAST XML, XML2 and
// JSON) and writes the others, so only such a format refuses, as its command line alone, beside
// one that reads no row (line RG item X7-2h, review RV2H-1 F2; until then the call failed in
// every format): a database sequence found by a generated id (rows db.x7.tx.q2t.f6.reject and
// db.x7.tx.q2t.f6pos) or by the query's own id under `-parse_deflines` (db.x76.tblastx.db_short.f5.reject),
// and a `-subject` record found so (db.x76.tblastx.short.f5.reject).
#[test]
fn a_rows_throw_of_a_found_query_refuses_only_the_formats_that_translate_the_rows() {
    let no_rows = "6 qseqid sseqid qstart qend sstart send sframe slen evalue";
    let generated = [
        "losat",
        "tblastx",
        "-db",
        "tests/db_search/x7r/nq2t",
        "-query",
        "tests/db_search/x7r/n2.fa",
    ];
    assert_formats_as_alone(&generated, &[(no_rows, false), ("6", true)]);
    assert_formats_as_alone(&generated, &[("6", true), ("11", false), (no_rows, false)]);
    let own = [
        "losat",
        "tblastx",
        "-query",
        "tests/db_search/x76/qnn_short.fna",
        "-evalue",
        "1e-10",
        "-parse_deflines",
    ];
    let database = [&own[..], &["-db", "tests/db_search/kb12c/kcn"]].concat();
    assert_formats_as_alone(
        &database,
        &[("11", false), ("6", true), ("5", true), (no_rows, false)],
    );
    let subject = [&own[..], &["-subject", "tests/db_search/x76/kcn.fa"]].concat();
    assert_formats_as_alone(&subject, &[("11", false), ("16", true), (no_rows, false)]);
}

// TBLASTX: a call whose formats all failed alone ends the run (`assert_all_failed_call_ends_run`;
// line RG item X7-2h PR 1, F7h): LOSAT Web's call of outfmt 0 alone holds 0's refusal of the
// first query batch instead of the second batch's prefetch error.
#[test]
fn a_call_whose_formats_all_failed_alone_ends_the_run() {
    assert_all_failed_call_ends_run("tblastx", (b'N', 10_002));
}

// TBLASTX: a call whose formats all failed alone at the `-db` list's sums check ends there, before
// the search (`assert_all_failed_at_the_sums_check_ends_there`; line RG item X7-2h PR 1, docs check
// FC2H-7 3).
#[test]
fn a_call_whose_formats_all_failed_at_the_sums_check_ends_there() {
    super::support::assert_all_failed_at_the_sums_check_ends_there("tblastx");
}

// TBLASTX: a call whose formats all failed alone at a query batch's `-parse_deflines` check of its
// found queries ends there, before the batch's prefetch
// (`assert_all_failed_at_the_found_check_ends_there`; line RG item X7-2h PR 1, review RV2H-2 N1).
#[test]
fn a_call_whose_formats_all_failed_at_a_found_check_ends_before_its_prefetch() {
    super::support::assert_all_failed_at_the_found_check_ends_there("tblastx");
}

// TBLASTX: a call whose formats all failed alone at the `-subject` records' finds of its first
// query batch (`resolve_subject_finds`: outfmt 0 of a record found by its display id, row
// `db.x76.tblastx.disp.p1.f0.reject`) ends there, before the batch's search strategy request and
// search, after the batch's reader messages, as the format's run alone
// (`assert_all_failed_at_the_subject_finds_ends_there`; line RG item X7-2h PR 1, audit of the
// `-subject` finds checks).
#[test]
fn a_call_whose_formats_all_failed_at_the_subject_finds_ends_there() {
    super::support::assert_all_failed_at_the_subject_finds_ends_there(
        "tblastx",
        "tests/db_search/x76/qnn_disp_1.fna",
        (b'N', 10_002),
        ("0", &[]),
    );
}

// TBLASTX: a call whose formats all failed alone at the check of its first query batch's reported
// pairs with a `-subject` record found as a query (`check_found_records`, after the search: BLAST
// XML, outfmt 5, of an HSP past the end of the shorter found query, row
// `db.x76.tblastx.short.f5.reject`) ends as the format's run alone, with no end of its own there:
// the batch's reports write nothing of the formats, then the call ends after them where the loop
// writes each batch's reports, else at the next batch's finds (`resolve_subject_finds`, before
// its request and search) (`assert_all_failed_at_the_subject_finds_ends_there`; line RG item
// X7-2h PR 1, audit of the `-subject` finds checks).
#[test]
fn a_call_whose_formats_all_failed_at_the_reported_subject_finds_ends_there() {
    super::support::assert_all_failed_at_the_subject_finds_ends_there(
        "tblastx",
        "tests/db_search/x76/qnn_short.fna",
        (b'N', 10_002),
        ("5", &[]),
    );
}

// TBLASTX: `a_call_whose_formats_all_failed_alone_ends_the_run` on LOSAT Web's path (the call takes
// the hits, so each batch is reported after its search, not streamed), posts included
// (`assert_all_failed_web_call_ends_run`; line RG item X7-2h PR 1, docs check FC2H-7 note 1).
#[test]
fn a_web_call_whose_formats_all_failed_alone_ends_the_run() {
    super::support::assert_all_failed_web_call_ends_run("tblastx", (b'N', 10_002));
}

// TBLASTX: a call whose format fails alone at the load that ends NCBI's run in the reports of the
// batches before a refused batch (`BatchReports::write_before_refusal` of the one call after the
// loop, `report_stream::Writes::Whole`) ends there, as the format's run alone, not with the later
// batch's refusal (`assert_failed_alone_as_alone`; line RG-XT item X7-2h-U12, review RVU12C N9).
// The cell `tblastx mz.fna` of `tests/run_end_batch_refusals.rs` (NCBI BLAST+ 2.17.0's rows and
// error, exit status 2): `BATCH_SIZE=1` and `PRE_FETCH_SEQS_LIMIT=0`, `-outfmt "6 qseqid slen"`,
// queries mix2_u, ENST00000320868.9 and z1's `qz` on `multidb/na multidb/nnp tchar/tc_v5z_n`; the
// second query's report loads `na`'s subject, whose lookup walks `nnp` (no accession table) and
// throws, so z1's batch, which LOSAT refuses, is never reached. The call returned z1's refusal.
#[test]
fn a_format_that_fails_alone_where_the_run_ends_before_a_refused_batch_ends_the_call_there() {
    let test =
        "a_format_that_fails_alone_where_the_run_ends_before_a_refused_batch_ends_the_call_there";
    let vars = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let mut text = std::fs::read_to_string(fixtures.join("multidb/mix2_q.fna")).expect("mix2_q");
    let qv5z = std::fs::read_to_string(fixtures.join("tchar/tc_qv5z.fna")).expect("tc_qv5z");
    text.push_str(&qv5z[qv5z.find(">qz ").expect("z1's query")..]);
    let file = TempFasta(super::support::temp_path("run_end_refused_batch.fna"));
    std::fs::write(&file.0, text).expect("the query file");
    let query = file.0.display().to_string();
    let database = ["multidb/na", "multidb/nnp", "tchar/tc_v5z_n"]
        .map(|name| fixtures.join(name).display().to_string())
        .join(" ");
    let argv = [
        "losat",
        "tblastx",
        "-query",
        query.as_str(),
        "-db",
        database.as_str(),
        "-num_threads",
        "1",
        "-evalue",
        "1e-10",
        "-max_hsps",
        "1",
    ];
    let outfmt = "6 qseqid slen";
    let alone = super::support::search_refusing(&argv, &[(outfmt, false)])
        .0
        .expect_err("the run alone ends at the load");
    assert!(
        alone.contains("DB contains no accession info."),
        "the run alone: {alone}"
    );
    super::support::assert_failed_alone_as_alone(&argv, outfmt, &[]);
}

// TBLASTX under `-subject_loc 13-300`: `-subject`'s record `gb|KCW91004|`, which NCBI's scope finds
// weakly as the query `gb|KCW91004.1|`, keeps its Seq-align at the searched coordinates (the
// remap's mapper names the query on that row, `seqid::relation::subject_remap_kept`), so its rows
// read the found query there; the record `kcb3`, found as nothing, moves by the interval's start.
// Rows of NCBI BLAST+ 2.17.0 (line WUX item D-59-3, review 6 High-2). The kept pair's HSPs were 12
// letters past NCBI's and their identities were counted on the query's letters there.
#[test]
fn a_weak_find_that_the_subject_remap_keeps_stays_at_the_searched_coordinates() {
    let table = super::support::subject_loc_table(
        &[
            "losat",
            "tblastx",
            "-query",
            "tests/db_search/x76/qnn_weak_unver_2.fna",
            "-subject",
            "tests/db_search/x76/kcn.fa",
            "-parse_deflines",
        ],
        "13-300",
        "6 qseqid sseqid sstart send nident",
    );
    assert_eq!(
        table,
        concat!(
            "gb|KCW91004.1|\tgb|KCW91004.1|\t1\t288\t3\n",
            "gb|KCW91004.1|\tgb|KCW91004.1|\t287\t3\t6\n",
            "gb|KCW91004.1|\tgb|KCW91004.1|\t288\t13\t8\n",
            "gb|KCW91004.1|\tgb|KCW91004.1|\t99\t287\t8\n",
            "gb|KCW91004.1|\tgb|KCW91004.1|\t3\t41\t0\n",
            "gb|KCW91004.1|\tgb|KCW91004.1|\t35\t61\t0\n",
            "gb|KCW91004.1|\tgb|KCW91004.1|\t286\t128\t6\n",
            "gb|KCW91004.1|\tgb|KCW91004.1|\t52\t2\t0\n",
            "gb|KCW91004.1|\tgb|KCW91004.1|\t188\t286\t2\n",
            "gb|KCW91004.1|\tkcb3\t13\t300\t96\n",
            "gb|KCW91004.1|\tkcb3\t299\t15\t95\n",
            "gb|KCW91004.1|\tkcb3\t300\t13\t96\n",
            "gb|KCW91004.1|\tkcb3\t147\t299\t51\n",
            "gb|KCW91004.1|\tkcb3\t15\t116\t34\n",
            "gb|KCW91004.1|\tkcb3\t298\t146\t51\n",
            "gb|KCW91004.1|\tkcb3\t88\t14\t25\n",
            "gb|KCW91004.1|\tkcb3\t161\t298\t46\n",
            "gb|KCW91004.1|\tkcb3\t14\t70\t19\n",
        )
    );
}

// TBLASTX under `-subject_loc 13-300`: the caller's hit records (LOSAT Web's) of the subjects
// that NCBI's scope finds weakly as the query show the table's `sstart send nident sseq`, for the
// pair `gb||KCNAMEE` / `gb|KCW91005.1|KCNAMEE` that the remap moves by the interval's start as for
// the pair `gb|KCW91004.1|` / `gb|KCW91004|` that it keeps at the searched coordinates (line WUX
// item D-59-3, review 6 open point; `assert_hit_records_as_table`). The moved pair's records read
// the found query at the searched coordinates, 12 letters before the table's, and counted their
// identities there (`report::set_found_rows`, before `found_rows_at_records`). Since review rvM70
// L1 the rows themselves read the found query at the record coordinates (`report::PairwiseRows::
// hit`, the one producer for the reports and these records); nothing overwrites them after.
#[test]
fn the_hit_records_of_a_found_subject_under_subject_loc_are_the_tables_rows() {
    super::support::assert_hit_records_as_table(
        "tblastx",
        &[
            "tests/db_search/x76/qnn_weak_name_2.fna",
            "tests/db_search/x76/qnn_weak_unver_2.fna",
        ],
        "tests/db_search/x76/kcn.fa",
        "13-300",
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452
// Each format's receiver holds what its command line's run alone writes beside the lines that the
// run of every format writes, the texts of its reads of the subjects too: the diagnostics without
// the first format's receiver, with a later format's receiver, are the lines of that format's run
// alone, as LOSAT Web counts them (stream 3; line WQA's walk F2, open point (ii), 2026-12-24).
// tblastx, q0 (`t5/hd_q0.fna`) hits nds's `gb|DUP00001.1|`, whose lookup reads ndo_same's copy, of
// a UTF8String title (the warning, at the batch's prefetch, which outfmt 6, 7, 0 and 5 make alike;
// no frozen tblastx row of these volumes, whose tblastn rows show the warning there: each format's
// run alone is LOSAT's; tests/db_search/README.md, item T5d fix 3).
#[test]
fn a_later_formats_receiver_holds_the_texts_of_its_reads_as_its_run_alone() {
    let database = db_search_volumes(&["t5/ndo_same", "t5/nds"]);
    let argv = later_reads_argv(&database);
    for formats in [["6", "0"], ["0", "6"], ["0", "7"], ["5", "6"]] {
        assert_later_receivers_as_alone(&argv, &formats);
    }
}

/// tblastx's command line of q0 (`t5/hd_q0.fna`) on `database` with NCBI's rows' `-evalue 1e-5
/// -max_target_seqs 1` (`a_later_formats_receiver_holds_the_texts_of_its_reads_as_its_run_alone`).
fn later_reads_argv(database: &str) -> [&str; 10] {
    [
        "losat",
        "tblastx",
        "-query",
        "tests/db_search/t5/hd_q0.fna",
        "-db",
        database,
        "-evalue",
        "1e-5",
        "-max_target_seqs",
        "1",
    ]
}

// Review rvM70 L1 (line RG-KB item X7-3 PR-D, Decision C of the merge of line RG-XT item X7-6):
// the caller's hit records of a `-subject` record that NCBI's scope finds as the query show the
// subject frame that the custom tabular report of the same call writes (`sframe`: in the found
// query's Bioseq, whose length the frame of a minus-strand row reads), as a database sequence's
// found pair does; before the merge the records' frame read the `-subject` record's own length.
// With and without `-subject_loc`. The found queries are 961 and 962 letters long and the
// records 360 (288 searched under `-subject_loc`), so a minus-strand row's frame in the found
// query differs from the one in the record (review rv70f LOW-1; NCBI BLAST+ 2.17.0's `sframe` of
// these runs is the found query's, probed on the local oracle); the rows of the found pairs show
// the query's Seq-id as `sseqid`.
#[test]
fn the_hit_records_of_a_found_subject_show_the_tables_subject_frame() {
    const FIELDS: &str = "6 qseqid sseqid sstart send sframe";
    const RECORD_LENGTH: usize = 360;
    for query in [
        "tests/db_search/x76/qnn_weak_name_2l.fna",
        "tests/db_search/x76/qnn_weak_unver_2l.fna",
    ] {
        for loc in [None, Some("13-300")] {
            let mut argv = vec![
                "losat",
                "tblastx",
                "-query",
                query,
                "-subject",
                "tests/db_search/x76/kcn.fa",
                "-parse_deflines",
                "-evalue",
                "1e-10",
            ];
            argv.extend(loc.map(|loc| ["-subject_loc", loc]).into_iter().flatten());
            let super::support::Called {
                result,
                sinks,
                hit_records: records,
                ..
            } = super::support::search_called(&argv, &[(FIELDS, false)], true, None, None);
            assert_eq!(result, Ok(()), "{argv:?}");
            let table = String::from_utf8(sinks[0].clone()).expect("the rows are UTF-8");
            let found_minus: Vec<(usize, i32)> = table
                .lines()
                .filter_map(|row| {
                    let cells: Vec<&str> = row.split('\t').collect();
                    let frame: i32 = cells[4].parse().expect("sframe");
                    let high = cells[2]
                        .parse::<usize>()
                        .expect("sstart")
                        .max(cells[3].parse().expect("send"));
                    (cells[0] == cells[1] && frame < 0).then_some((high, frame))
                })
                .collect();
            assert!(
                !found_minus.is_empty(),
                "{argv:?}: no minus-strand row of the found pair"
            );
            for (high, frame) in found_minus {
                let in_record =
                    crate::blastinput::seq_range::record_frame(false, high - 1, RECORD_LENGTH);
                assert_ne!(frame, in_record, "{argv:?}: high end {high}");
            }
            let mut rows: Vec<String> = table
                .lines()
                .map(|row| row.splitn(3, '\t').nth(2).unwrap_or_default().to_owned())
                .collect();
            let mut shown: Vec<String> = records
                .iter()
                .map(|record| {
                    let frame = record
                        .shown_subject_frame()
                        .expect("a translated subject row");
                    format!("{}\t{}\t{frame}", record.hit.s_start, record.hit.s_end)
                })
                .collect();
            assert!(!rows.is_empty(), "{argv:?}: no rows");
            rows.sort();
            shown.sort();
            assert_eq!(shown, rows, "{argv:?}");
        }
    }
}
