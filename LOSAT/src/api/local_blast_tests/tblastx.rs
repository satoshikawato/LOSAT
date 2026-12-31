//! The shared TBLASTX entry `run_local` in process: what the entry itself does, not what the
//! command line writes. The tests that compare the entry's reports with the `losat` binary go
//! through `losat::api` (`LOSAT/tests/run_local_tblastx.rs`).

use super::support::{
    assert_formats_as_alone, assert_later_receivers_as_alone, assert_observer_ranges,
    assert_receivers_as_alone, assert_rows_show_their_records, assert_tabular_ranges,
    database_own_records, db_search_volumes, fasta_own_records, fixture_letters, fixture_sequence,
    reader_records, run_formats, OwnRecord, Run, TempFasta,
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

/// The records of the database `kb12c/kcn`, and of the `-subject` file `x76/kcn.fa`.
const KCN: &str = "tests/db_search/x76/kcn.fa";

// A database sequence whose Seq-id is an earlier batch's query's under `-parse_deflines`: lcl|kco1,
// padded past TBLASTX's query batch of 10002 nucleotides, fills the first batch alone and has no hit
// (its letters are lcl|qa's reversed), and lcl|qa of the second batch hits the database sequence
// lcl|kco1. NCBI BLAST+ 2.17.0 writes the database sequence in outfmt 0 and 6, whose scope holds one
// batch, and the query lcl|kco1 in outfmt 5 (`Hit_def` "q first", `Hit_len` 10362), whose scope holds
// the run's. LOSAT writes the database sequence in each, alone and in one call.
#[test]
fn a_hit_with_an_earlier_batchs_query_seq_id_is_itself_in_every_format() {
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
        assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
    }
    assert_rows_show_their_records(&argv, &fasta_own_records(&[KCN]), &["lcl|kco1"]);
    let xml = super::support::search_refusing(&argv, &[("5", false)])
        .1
        .remove(0);
    let xml = String::from_utf8_lossy(&xml);
    for line in [
        "<Hit_def>kc12c own_lcl subject</Hit_def>",
        "<Hit_len>360</Hit_len>",
    ] {
        assert!(xml.contains(line), "outfmt 5: {line}");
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

// A database sequence whose Seq-id is a query's generated id: `x7r/nq2`'s `lcl|Query_2`, which the
// first query hits, whether the second query is of its batch or (the first record padded past
// TBLASTX's query batch, as `BATCH_SIZE=1` splits row `db.x7.tx.q2x.b1.f5`) of a later one.
// NCBI BLAST+ 2.17.0 takes the second query for the sequence where the format's scope holds it. LOSAT
// writes the sequence in both, the same fields, and each format as its command line alone.
// `-evalue 0.01` keeps the padded query's HSPs those of the fixture (the pad raises their E-values:
// two of 0.98 and 9.1 would go, NCBI 2.17.0).
#[test]
fn a_hit_with_a_querys_generated_id_is_itself_in_every_format() {
    let fixture = "tests/db_search/x7r/n2.fa";
    let database = "tests/db_search/x7r/nq2";
    let padded = super::support::with_padded_first_record(fixture, b'N', 10_002);
    let padded = padded.0.display().to_string();
    let argv = |query| {
        [
            "losat", "tblastx", "-query", query, "-db", database, "-evalue", "0.01",
        ]
    };
    let own = database_own_records(database);
    let mut fields = Vec::new();
    for query in [fixture, &padded] {
        let argv = argv(query);
        assert_rows_show_their_records(&argv, &own, &["lcl|Query_2"]);
        for formats in [["6", "5"], ["5", "6"]] {
            assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
        }
        let shown = [("6 qseqid sseqid slen sseq", false)];
        let (result, mut sinks, _) = super::support::search_refusing(&argv, &shown);
        assert_eq!(result, Ok(()), "{query}");
        fields.push(sinks.remove(0));
    }
    assert!(!fields[0].is_empty() && fields[0] == fields[1]);
}

// The pairwise and query-anchored reports of a `-db` call whose hit has a query's Seq-id: lcl|kco1,
// the query's own (NCBI BLAST+ 2.17.0 ends outfmt 1 and 3 with an exception of the query-anchored
// section's merge, rows db.x73.tbx.own_lcl.mp2d.*), and gi|91008|lcl|kcd8, hit by lcl|kcz2, whose
// display id is the record lcl|kcd8 that `-query_loc` skips (NCBI's outfmt 0 writes that record's
// title, rows db.x73.tx.disp.skip.ql.*). LOSAT writes the database sequence in every format, and each
// format of a call as its command line alone, in the engine's own call and in the library's.
#[test]
fn a_hit_with_a_querys_seq_id_is_itself_in_the_pairwise_reports() {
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
    assert_formats_as_alone(&own, &["6", "1", "0", "3"].map(|outfmt| (outfmt, false)));
    super::support::assert_owned_formats_as_alone(
        &own,
        &["11", "1", "0", "3", "8", "6", "5"].map(|outfmt| (outfmt, false)),
    );
    assert_rows_show_their_records(&own, &fasta_own_records(&[KCN]), &["lcl|kco1", "lcl|kcb0"]);
    assert_pairwise_title(&own, "\nkco1 kc12c own_lcl subject ");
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
    assert_formats_as_alone(&skipped, &["6", "0", "7"].map(|outfmt| (outfmt, false)));
    assert_rows_show_their_records(&skipped, &fasta_own_records(&[KCN]), &["gi|91008|lcl|kcd8"]);
    assert_pairwise_title(&skipped, "\nkcd8 kc12c disp subject ");
}

/// The description lines of outfmt 0 of the search `argv` hold `line`.
fn assert_pairwise_title(argv: &[&str], line: &str) {
    let (result, sinks, _) = super::support::search_refusing(argv, &[("0", false)]);
    assert_eq!(result, Ok(()), "{argv:?}");
    let report = String::from_utf8_lossy(&sinks[0]);
    assert!(report.contains(line), "{argv:?}: {line:?}: {report}");
}

// A plus-strand HSP of a sequence that has a query's Seq-id, which straddles that query's end with a
// clipped length not divisible by 3: NCBI BLAST+ 2.17.0 reads the query's Bioseq for the subject row
// and stops where a format translates it (a table that reads the rows, BLAST XML, XML2 and JSON).
// LOSAT reads the hit's own letters, so every format writes, as its command line alone: a database
// sequence with a generated id (row db.x7.tx.q2t.f6pos) or with the
// query's own id under `-parse_deflines`, and a `-subject` record
// with it (db.x76.tblastx.short.f5).
#[test]
fn a_hit_past_the_end_of_the_query_with_its_seq_id_shows_its_own_rows() {
    let no_rows = "6 qseqid sseqid qstart qend sstart send sframe slen evalue";
    let generated = [
        "losat",
        "tblastx",
        "-db",
        "tests/db_search/x7r/nq2t",
        "-query",
        "tests/db_search/x7r/n2.fa",
    ];
    assert_formats_as_alone(&generated, &[(no_rows, false), ("6", false)]);
    assert_formats_as_alone(&generated, &[("6", false), ("11", false), (no_rows, false)]);
    let own = database_own_records("tests/db_search/x7r/nq2t");
    assert_rows_show_their_records(&generated, &own, &["lcl|Query_2"]);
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
    let subject = [&own[..], &["-subject", KCN]].concat();
    assert_formats_as_alone(
        &database,
        &["11", "6", "5", no_rows].map(|outfmt| (outfmt, false)),
    );
    assert_formats_as_alone(
        &subject,
        &["11", "16", no_rows].map(|outfmt| (outfmt, false)),
    );
    for argv in [&database, &subject] {
        assert_rows_show_their_records(argv, &fasta_own_records(&[KCN]), &["lcl|kco1"]);
        assert_pairwise_title(argv, "\nkco1 kc12c own_lcl subject ");
    }
}

/// The query file, padded past TBLASTX's first query batch, of the calls whose one format fails alone
/// at a row of the first batch: `idlist/lnq1.fna`, whose hit in `idlist/pn` has a definition line
/// without a Seq-id, whose `sallacc` LOSAT refuses (row `db.il.tbx.pn.q1.rej.6`), then a record whose
/// hyphen and invalid residue the reader posts where the call goes on to the second batch.
fn failing_first_batch() -> TempFasta {
    let mut first = fixture_letters("tests/db_search/idlist/lnq1.fna");
    let mut second = first[..60].to_vec();
    second.extend_from_slice(b"-1");
    second.extend_from_slice(&first[60..120]);
    first.extend(std::iter::repeat_n(b'N', 10_002));
    TempFasta::new(
        "failing_first_batch.fna",
        &[
            ("q1", &first),
            ("second a hyphen and an invalid residue", &second),
        ],
    )
}

/// The call of `failing_first_batch`'s format, which takes the hits where `hits`, ends as the
/// format's run alone, with its refusal, bytes and posts.
fn assert_failing_first_batch_ends_the_run(hits: bool) {
    let file = failing_first_batch();
    let query = file.0.display().to_string();
    let argv = [
        "losat",
        "tblastx",
        "-query",
        &query,
        "-db",
        "tests/db_search/idlist/pn",
        "-evalue",
        "1e-5",
    ];
    let outfmt = "6 qseqid sallacc";
    let error = super::support::search_refusing(&argv, &[(outfmt, false)])
        .0
        .expect_err("the format's run alone refuses");
    assert!(
        error.contains("has a definition line without a Seq-id"),
        "{error}"
    );
    super::support::assert_failed_alone_as_alone_with(&argv, outfmt, &[], hits);
}

// TBLASTX: a call whose formats all failed alone ends the run, as each format's run alone ended with
// its refusal (line RG item X7-2h PR 1, F7h): no later batch is read or searched. (Until the hits
// were shown as their own records the case was outfmt 0 of `pdbnnorm`'s 1AB8,
// `support::assert_all_failed_call_ends_run`, which LOSAT's TBLASTX now writes: the test below.)
#[test]
fn a_call_whose_formats_all_failed_alone_ends_the_run() {
    assert_failing_first_batch_ends_the_run(false);
}

// The pdb records that NCBI's lookup by the Seq-align id does not give: `pdbnnorm`'s 1AB8, of a chain
// number past 126, for which the scope finds no Bioseq, and `pdbndualx`'s record of two chains, whose
// Bioseq's build throws (`oid headers do not contain target gi/seq_id`). TBLASTX writes each hit with
// its own title and letters, under `-show_gis` too, and the call goes on to the second batch.
#[test]
fn a_hit_that_no_lookup_gives_is_shown_as_itself() {
    let letters = fixture_letters("tests/db_search/pdbchain/q_dualx.fna");
    let argv = [
        "losat",
        "tblastx",
        "-query",
        "tests/db_search/pdbchain/q_dualx.fna",
        "-db",
        "tests/db_search/pdbchain/pdbndualx",
        "-evalue",
        "1e-10",
        "-show_gis",
    ];
    assert_formats_as_alone(&argv, &["0", "6", "5"].map(|outfmt| (outfmt, false)));
    // The query is the letters of the database's third record.
    let own = OwnRecord::new("pdb|1AB1|A other", &letters);
    assert_rows_show_their_records(&argv, &[own], &["pdb|1AB1|A"]);
    let (_file, argv) = super::support::all_failed_call_argv("tblastx", (b'N', 10_002));
    let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
    let (result, sinks, _) = super::support::search_refusing(&argv, &[("0", false)]);
    assert_eq!(result, Ok(()), "outfmt 0");
    let report = String::from_utf8_lossy(&sinks[0]);
    assert!(!report.contains("Unknown"), "{report}");
    assert_eq!(report.matches("\nQuery= ").count(), 2, "{report}");
}

// TBLASTX: a call whose formats all failed alone at the `-db` list's sums check ends there, before
// the search (`assert_all_failed_at_the_sums_check_ends_there`; line RG item X7-2h PR 1, docs check
// FC2H-7 3).
#[test]
fn a_call_whose_formats_all_failed_at_the_sums_check_ends_there() {
    super::support::assert_all_failed_at_the_sums_check_ends_there("tblastx");
}

// TBLASTX: the query `pdb|1AB1|A` against `pdbn`, whose first record has that Seq-id, and `pdbndualx`,
// whose second record has it as one of two (NCBI BLAST+ 2.17.0 writes `pdbn`'s record for it, and
// fails to load it alone): every hit is written with its own title and letters. Each record differs
// from the query in one codon (`record_letters` of `make_pdbchain.py`).
#[test]
fn two_hits_with_the_querys_pdb_id_are_each_their_own_record() {
    let query = fixture_letters("tests/db_search/pdbchain/q_pdb1ab1.fna");
    let changed = |codon: usize| {
        let mut letters = query.clone();
        letters[3 * codon..3 * codon + 3].copy_from_slice(b"TGG");
        letters
    };
    let (first, second) = (changed(10), changed(20));
    let own = [
        OwnRecord::new("pdb|1AB1|A", &first),
        OwnRecord::new("pdb|1AB2|A", &second),
        OwnRecord::new("gb|AB600001.1| first", &first),
        OwnRecord::new("pdb|1AB1|A|pdb|1AB1|B dual", &second),
    ];
    let argv = [
        "losat",
        "tblastx",
        "-db",
        "tests/db_search/pdbchain/pdbn tests/db_search/pdbchain/pdbndualx",
        "-query",
        "tests/db_search/pdbchain/q_pdb1ab1.fna",
        "-parse_deflines",
        "-query_loc",
        "1-600",
        "-evalue",
        "1e-10",
    ];
    assert_formats_as_alone(&argv, &["0", "6", "5"].map(|outfmt| (outfmt, false)));
    let reported = [
        "pdb|1AB1|A",
        "pdb|1AB2|A",
        "gb|AB600001.1|",
        "pdb|1AB1|A|pdb|1AB1|B",
    ];
    assert_rows_show_their_records(&argv, &own, &reported);
}

// TBLASTX: a `-subject` record whose display id is the query's (gi|91008|lcl|kcd8 for lcl|kcd8, row
// `db.x76.tblastx.disp.p1.f0`; NCBI BLAST+ 2.17.0 writes the query's title "q disp pos1") is
// written with its own title.
#[test]
fn a_subject_record_with_the_querys_display_id_is_shown_as_itself() {
    let argv = [
        "losat",
        "tblastx",
        "-query",
        "tests/db_search/x76/qnn_disp_1.fna",
        "-subject",
        KCN,
        "-evalue",
        "1e-10",
        "-parse_deflines",
    ];
    assert_formats_as_alone(&argv, &["0", "6", "5"].map(|outfmt| (outfmt, false)));
    assert_rows_show_their_records(&argv, &fasta_own_records(&[KCN]), &["gi|91008|lcl|kcd8"]);
    assert_pairwise_title(&argv, "\nkcd8 kc12c disp subject ");
}

/// The outfmt 0 to 4 reports of the search `argv` of the query file `query` are those of the same
/// search whose query has the id `other` in place of `id`, a subject's: that id apart, byte for
/// byte. Gives the outfmt 0 report.
fn assert_pairwise_reports_as_of_another_id(
    argv: &[&str],
    query: &str,
    (id, other): (&str, &str),
) -> String {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join(query);
    let records = std::fs::read_to_string(path).expect(query);
    assert_eq!(id.len(), other.len());
    let reports = [id, other].map(|shown| {
        let file = TempFasta(super::support::temp_path("another_id.fna"));
        std::fs::write(&file.0, records.replace(id, shown)).expect("write the query");
        let mut argv = argv.to_vec();
        argv.extend(["-parse_deflines", "-query", file.0.to_str().unwrap()]);
        let formats = ["0", "1", "2", "3", "4"].map(|outfmt| (outfmt, false));
        let (result, sinks, _) = super::support::search_refusing(&argv, &formats);
        assert_eq!(result, Ok(()), "{argv:?}");
        (sinks.into_iter())
            .map(|sink| {
                String::from_utf8(sink)
                    .expect("UTF-8 report")
                    .replace(other, id)
            })
            .collect::<Vec<_>>()
    });
    for (outfmt, (report, expected)) in reports[0].iter().zip(&reports[1]).enumerate() {
        assert_eq!(report, expected, "{argv:?}: outfmt {outfmt}");
    }
    reports[0][0].clone()
}

/// The reports `formats` of `ids/ndup_q.fna` against three databases, listed in this order: `ndup.fna`,
/// `ndupe.fna` (the same letters, another id and no title) and `ndup.fna` again, each with its taxid of
/// `taxids`. The last one's hit is written first, that of `ndupe.fna` between the two copies. The
/// reports are those of the same search in which the last copy has the id `gb|EEN00015.1|`, that id
/// apart, byte for byte.
fn reports_of_copies_around_another_hit(
    taxids: [Option<&str>; 3],
    formats: &[&str],
) -> Vec<String> {
    let folder = super::support::temp_path("copies_around");
    std::fs::create_dir_all(&folder).expect("database folder");
    let directory = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids");
    let (id, other) = ("EEN00005", "EEN00015");
    let reports = [id, other].map(|last| {
        let databases: Vec<String> = ["ndup.fna", "ndupe.fna", "ndup.fna"]
            .iter()
            .zip(taxids)
            .enumerate()
            .map(|(index, (file, taxid))| {
                let mut records = std::fs::read_to_string(directory.join(file)).expect(file);
                if index == 2 {
                    records = records.replace(id, last);
                }
                let path = |name: &str| folder.join(name).display().to_string();
                let (fasta, database) = (path("records.fna"), path(&format!("{last}_{index}")));
                std::fs::write(&fasta, records).expect("write the records");
                let title = index.to_string();
                let mut argv = vec!["-in", &fasta, "-dbtype", "nucl", "-parse_seqids"];
                argv.extend(["-title", &title, "-out", &database]);
                argv.extend(taxid.iter().flat_map(|&taxid| ["-taxid", taxid]));
                let (mut out, mut err) = (Vec::new(), Vec::new());
                crate::api::run_makeblastdb(&argv, &mut std::io::empty(), &mut out, &mut err)
                    .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
                database
            })
            .collect();
        let databases = databases.join(" ");
        let argv = [
            "losat",
            "tblastx",
            "-query",
            "tests/db_search/ids/ndup_q.fna",
            "-db",
            &databases,
            "-evalue",
            "1e-10",
            "-max_hsps",
            "1",
        ];
        let formats: Vec<(&str, bool)> = formats.iter().map(|&outfmt| (outfmt, false)).collect();
        let (result, sinks, _) = super::support::search_refusing(&argv, &formats);
        assert_eq!(result, Ok(()), "{argv:?}");
        (sinks.into_iter())
            .map(|sink| {
                String::from_utf8(sink)
                    .expect("UTF-8 report")
                    .replace(other, id)
            })
            .collect::<Vec<_>>()
    });
    let _ = std::fs::remove_dir_all(&folder);
    let [reports, expected] = reports;
    for ((outfmt, report), expected) in formats.iter().zip(&reports).zip(&expected) {
        assert_eq!(report, expected, "{taxids:?}: outfmt {outfmt}");
    }
    reports
}

/// NCBI BLAST+ 2.17.0's `-outfmt 18` of `a_copy_after_a_hit_without_an_organism_stays_in_the_organism_report`.
const ORGANISMS_OF_TWO_COPIES: &str = concat!(
    "\n",
    "                                          Tax BLAST report                                          \n",
    "\n",
    "Query= ndq query of the duplicated nucleotide record\n",
    "\n",
    "Length=660\n",
    "\n",
    "                                           Organism Report                                           \n",
    "Accession                                 Description                                Score E-value \n",
    "\n",
    "                              Last entry sp. (last common) [lastblast]                              \n",
    " EEN00005  duplicated nucleotide record                                                604   2e-177  \n",
    "\n",
    "                                   Homo sapiens (human) [primates]                                   \n",
    " EEN00005  duplicated nucleotide record                                                604   2e-177  \n",
);

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:989-993, 1031-1034
// TBLASTX: two copies of one record with other taxids, and between them in the hit list a sequence
// without a taxid, of which the organism report writes nothing: both copies are written, each under its
// own organism. The report is NCBI BLAST+ 2.17.0's of the same search with another id for the last copy.
#[test]
fn a_copy_after_a_hit_without_an_organism_stays_in_the_organism_report() {
    let test = "a_copy_after_a_hit_without_an_organism_stays_in_the_organism_report";
    let manifest = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let taxdb = manifest
        .join("tests/seqdb/taxdb/good")
        .display()
        .to_string();
    let vars = [("BLASTDB", taxdb.as_str())];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    // Outfmt 1 to 4 keep the rows of the copies together, so they are not among these.
    let formats = ["18", "0", "5", "15", "16"];
    let taxids = [Some("9606"), None, Some("99990")];
    let reports = reports_of_copies_around_another_hit(taxids, &formats);
    assert_eq!(reports[0], ORGANISMS_OF_TWO_COPIES);
}

// TBLASTX: a query's masks lie on its own letters. The query's lower-case nucleotides 301 to 360 lie
// past its alignment (1 to 300 with 151 to 450 of the subject of its Seq-id); NCBI BLAST+ 2.17.0 reads
// 301 to 360 in the subject's record there and writes the query's residues 51 to 70 in lower case
// (row db.kb12d.tblastx.V.ap.lc.f0), but not where the ids differ.
#[test]
fn a_querys_masks_are_not_read_in_a_subject_with_its_seq_id() {
    let query = "tests/db_search/kb12d/q_tblastx_V_ap_lc.fa";
    for (option, subjects) in [
        ("-db", "tests/db_search/kb12d/db_tblastx"),
        ("-subject", "tests/db_search/kb12d/db_tblastx.fa"),
    ] {
        let argv = [
            "losat",
            "tblastx",
            option,
            subjects,
            "-evalue",
            "1e-5",
            "-lcase_masking",
        ];
        let ids = ("KCW92025", "KCW92095");
        let report = assert_pairwise_reports_as_of_another_id(&argv, query, ids);
        let row = "Query  1    PYATHKSWSAFFTRFSVCSCKMQDNDHHNVPAPHNINGFVMTSKNRRAEPPLCIFRAALC  180";
        assert!(report.contains(row), "{option}: {report}");
    }
}

// TBLASTX: a `-subject` record that repeats the query's (one id, title and letters) has rows of its
// own in the query-anchored formats, as with another id; NCBI BLAST+ 2.17.0 merges the two sequences
// into one and writes no subject row (row db.of1.tx.gap.l2.f1).
#[test]
fn a_subject_that_repeats_the_query_has_its_own_query_anchored_rows() {
    let argv = [
        "losat",
        "tblastx",
        "-subject",
        "tests/db_search/of1/txgapq2.fa",
    ];
    let query = "tests/db_search/of1/txgapq.fa";
    let report = assert_pairwise_reports_as_of_another_id(&argv, query, ("gap1", "gap2"));
    assert!(report.contains("\nSbjct  1  "), "{report}");
}

// TBLASTX: three copies of one record in three databases, another record's hit between the second and
// the third (`JHA00006.1`), have their rows together in the query-anchored formats: NCBI BLAST+
// 2.17.0's default run writes the bytes of the rows db.sortjoin.tblastx.pf1.join.{1,3}, which have
// PRE_FETCH_SEQS_LIMIT=1 (2026-12-31).
#[test]
fn copies_of_a_record_apart_from_each_other_have_their_query_anchored_rows_together() {
    let argv = [
        "losat",
        "tblastx",
        "-query",
        "tests/db_search/ids/njoin_q.fna",
        "-db",
        "tests/db_search/ids/njoin_abc",
    ];
    for outfmt in ["1", "3"] {
        let row = format!("tests/fixtures/db_search/db.sortjoin.tblastx.pf1.join.{outfmt}.out");
        let section = |report: &[u8]| {
            let report = String::from_utf8(report.to_vec()).unwrap();
            let start = report.find("\nQuery_1 ").expect("a query row");
            let end = report.find("\nLambda ").expect("the statistics");
            report[start..end].to_string()
        };
        let report = super::support::search_refusing(&argv, &[(outfmt, false)])
            .1
            .remove(0);
        let ncbi = std::fs::read(row).unwrap();
        assert_eq!(section(&report), section(&ncbi), "outfmt {outfmt}");
    }
}

// TBLASTX: a `-subject` record with the Seq-id of a shorter query (lcl|kco1, 360 and 300 letters, row
// `db.x76.tblastx.short.f5`) keeps its own length and title in BLAST XML, whose hit NCBI BLAST+
// 2.17.0 reads from the query.
#[test]
fn a_subject_record_with_a_shorter_querys_id_is_itself_in_the_xml() {
    let argv = [
        "losat",
        "tblastx",
        "-query",
        "tests/db_search/x76/qnn_short.fna",
        "-subject",
        KCN,
        "-evalue",
        "1e-10",
        "-parse_deflines",
    ];
    assert_formats_as_alone(&argv, &["5", "0"].map(|outfmt| (outfmt, false)));
    let xml = super::support::search_refusing(&argv, &[("5", false)])
        .1
        .remove(0);
    let xml = String::from_utf8_lossy(&xml);
    for line in [
        "<Hit_def>kc12c own_lcl subject</Hit_def>",
        "<Hit_len>360</Hit_len>",
    ] {
        assert!(xml.contains(line), "outfmt 5: {line}");
    }
    assert!(!xml.contains("<Hit_def>q short tail</Hit_def>"));
}

// TBLASTX: `a_call_whose_formats_all_failed_alone_ends_the_run` on LOSAT Web's path (the call takes
// the hits, so each batch is reported after its search, not streamed), posts included
// (line RG item X7-2h PR 1, docs check FC2H-7 note 1).
#[test]
fn a_web_call_whose_formats_all_failed_alone_ends_the_run() {
    assert_failing_first_batch_ends_the_run(true);
}

// TBLASTX: a run that NCBI BLAST+ 2.17.0 ends at a load in the second query's report (the cell
// `tblastx mz.fna` of `tests/run_end_batch_refusals.rs`: `BATCH_SIZE=1` and `PRE_FETCH_SEQS_LIMIT=0`,
// `-outfmt "6 qseqid slen"`, queries mix2_u, ENST00000320868.9 and z1's `qz` on `multidb/na
// multidb/nnp tchar/tc_v5z_n`; the lookup of `na`'s subject walks `nnp`, which has no accession table)
// goes on in LOSAT, which writes the hits' own records: the first two queries' rows alone, and with
// z1's batch LOSAT's refusal of that batch, the call's as the run's alone.
#[test]
fn a_run_goes_on_past_a_lookup_that_throws_to_a_refused_batch() {
    let test = "a_run_goes_on_past_a_lookup_that_throws_to_a_refused_batch";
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
    let refused = file.0.display().to_string();
    let database = db_search_volumes(&["multidb/na", "multidb/nnp", "tchar/tc_v5z_n"]);
    let argv = |query| {
        [
            "losat",
            "tblastx",
            "-query",
            query,
            "-db",
            database.as_str(),
            "-num_threads",
            "1",
            "-evalue",
            "1e-10",
            "-max_hsps",
            "1",
        ]
    };
    let own = fasta_own_records(&[
        "tests/db_search/multidb/na.fa",
        "tests/db_search/multidb/nnp.fa",
    ]);
    let reported = ["ENST00000320868.9", "ENSTTEST0001.1", "FBtr0083245"];
    let written = argv("tests/db_search/multidb/mix2_q.fna");
    assert_rows_show_their_records(&written, &own, &reported);
    let argv = argv(refused.as_str());
    let outfmt = "6 qseqid slen";
    let alone = super::support::search_refusing(&argv, &[(outfmt, false)])
        .0
        .expect_err("the run alone refuses z1's batch");
    assert!(
        alone.contains("database sequence 17 has a stored Seq-id with a byte outside"),
        "the run alone: {alone}"
    );
    let (call, _, format) = super::support::search_refusing(&argv, &[(outfmt, true)]);
    assert_eq!(call.err().or(format[0].clone()), Some(alone), "the call");
}

// TBLASTX under `-subject_loc 13-300`: `-subject`'s record `gb|KCW91004|`, which NCBI's scope finds
// weakly as the query `gb|KCW91004.1|`, is shown as itself at its own coordinates, inside the
// searched interval, as the record `kcb3`, found as nothing. NCBI BLAST+ 2.17.0 names the query on
// that row and keeps the searched coordinates (1 to 288: the remap's mapper takes the row for the
// query's), so it shows letters 12 before those that the search aligned and counts identities on the
// query's (3 of 96 for the first row). The identities are those of the record's letters at the shown
// coordinates, which are the query's from nucleotide 613 on but for a few codons.
#[test]
fn a_weak_find_is_shown_as_itself_at_its_own_coordinates() {
    let argv = [
        "losat",
        "tblastx",
        "-query",
        "tests/db_search/x76/qnn_weak_unver_2.fna",
        "-subject",
        KCN,
        "-parse_deflines",
    ];
    let table =
        super::support::subject_loc_table(&argv, "13-300", "6 qseqid sseqid sstart send nident");
    assert_eq!(
        table,
        concat!(
            "gb|KCW91004.1|\tgb|KCW91004|\t13\t300\t96\n",
            "gb|KCW91004.1|\tgb|KCW91004|\t299\t15\t95\n",
            "gb|KCW91004.1|\tgb|KCW91004|\t300\t25\t92\n",
            "gb|KCW91004.1|\tgb|KCW91004|\t111\t299\t63\n",
            "gb|KCW91004.1|\tgb|KCW91004|\t15\t53\t13\n",
            "gb|KCW91004.1|\tgb|KCW91004|\t47\t73\t9\n",
            "gb|KCW91004.1|\tgb|KCW91004|\t298\t140\t53\n",
            "gb|KCW91004.1|\tgb|KCW91004|\t64\t14\t17\n",
            "gb|KCW91004.1|\tgb|KCW91004|\t200\t298\t33\n",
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
    let argv = [&argv[..], &["-subject_loc", "13-300", "-evalue", "1e-10"]].concat();
    let own = fasta_own_records(&[KCN]);
    assert_rows_show_their_records(&argv, &own, &["gb|KCW91004|", "lcl|kcb3"]);
    assert_pairwise_title(&argv, " kc12c weak_unver subject ");
}

// TBLASTX under `-subject_loc 13-300`: the caller's hit records (LOSAT Web's) of the subjects
// that NCBI's scope finds weakly as the query (`gb||KCNAMEE` / `gb|KCW91005.1|KCNAMEE` and
// `gb|KCW91004.1|` / `gb|KCW91004|`) show the table's `sstart send nident sseq`, the subject's own
// (line WUX item D-59-3, review 6 open point; `assert_hit_records_as_table`), from one producer
// (`report::PairwiseRows::hit`, review rvM70 L1).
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
// tblastx: the titles of `tchar/tc_n` with a byte outside ASCII, whose posts outfmt 0 writes at each
// description line and heading, outfmt 5 at each hit and outfmt 6 and 7 at the prefetch alone (rows
// `db.tchar.tblastx.0`, `.5` and `.6`, NCBI BLAST+ 2.17.0).
#[test]
fn a_later_formats_receiver_holds_the_texts_of_its_reads_as_its_run_alone() {
    let argv = [
        "losat",
        "tblastx",
        "-query",
        "tests/db_search/tchar/tc_q2.fna",
        "-db",
        "tests/db_search/tchar/tc_n",
    ];
    for formats in [["6", "0"], ["0", "6"], ["0", "7"], ["5", "6"]] {
        assert_later_receivers_as_alone(&argv, &formats);
    }
}

// q0 (`t5/hd_q0.fna`) hits `gb|DUP00001.1|`, which `ndo_same` (of a UTF8String title) and `nds` both
// hold. NCBI BLAST+ 2.17.0 looks a hit of `nds` up by its Seq-id and reads `ndo_same`'s copy, with
// the warning of its title. TBLASTX looks no hit up, so no format has a line of its own.
#[test]
fn no_format_reads_another_copy_of_its_hit() {
    let database = db_search_volumes(&["t5/ndo_same", "t5/nds"]);
    let argv = [
        "losat",
        "tblastx",
        "-query",
        "tests/db_search/t5/hd_q0.fna",
        "-db",
        &database,
        "-evalue",
        "1e-5",
        "-max_target_seqs",
        "1",
    ];
    for formats in [["6", "0"], ["0", "6"], ["0", "7"], ["5", "6"]] {
        let (refused, receivers) = assert_receivers_as_alone(&argv, &formats);
        assert_eq!(refused, [None, None], "{formats:?}");
        assert!(
            receivers.iter().all(Vec::is_empty),
            "{formats:?}: {receivers:?}"
        );
    }
    let letters = fixture_letters("tests/db_search/t5/hd_q0.fna");
    let own = OwnRecord::new("gb|DUP00001.1| subject record", &letters);
    assert_rows_show_their_records(&argv, &[own], &["gb|DUP00001.1|"]);
}

// Review rvM70 L1 (line RG-KB item X7-3 PR-D, Decision C of the merge of line RG-XT item X7-6):
// the caller's hit records of a `-subject` record whose Seq-id is the query's show the subject frame
// that the custom tabular report of the same call writes (`sframe`), which is that of the record's
// own length (360), with and without `-subject_loc`. The queries are 961 and 962 letters long, so a
// minus-strand row's frame in the query, which NCBI BLAST+ 2.17.0 writes, is another one.
#[test]
fn the_hit_records_of_a_found_subject_show_the_tables_subject_frame() {
    const FIELDS: &str = "6 qseqid sseqid sstart send sframe";
    const RECORD_LENGTH: usize = 360;
    for (query, own) in [
        (
            "tests/db_search/x76/qnn_weak_name_2l.fna",
            "gb|KCW91005.1|KCNAMEE",
        ),
        ("tests/db_search/x76/qnn_weak_unver_2l.fna", "gb|KCW91004|"),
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
            let own_minus: Vec<(usize, i32)> = table
                .lines()
                .filter_map(|row| {
                    let cells: Vec<&str> = row.split('\t').collect();
                    let frame: i32 = cells[4].parse().expect("sframe");
                    let high = cells[2]
                        .parse::<usize>()
                        .expect("sstart")
                        .max(cells[3].parse().expect("send"));
                    (cells[1] == own && frame < 0).then_some((high, frame))
                })
                .collect();
            assert!(
                !own_minus.is_empty(),
                "{argv:?}: no minus-strand row of {own}"
            );
            for (high, frame) in own_minus {
                let in_record =
                    crate::blastinput::seq_range::record_frame(false, high - 1, RECORD_LENGTH);
                assert_eq!(frame, in_record, "{argv:?}: high end {high}");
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
