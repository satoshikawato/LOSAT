//! The shared BLASTN entry `run_local` in process: what the entry itself does, not what the
//! command line writes. The tests that compare the entry's reports with the `losat` binary go
//! through `losat::api` (`LOSAT/tests/run_local_blastn.rs`).

use super::support::{
    assert_all_failed_call_ends_run, assert_formats_as_alone, assert_later_batch_find_as_alone,
    assert_later_prefetch_leaves_found_queries_out, assert_later_receivers_as_alone,
    assert_observer_ranges, assert_once_per_process_warning_as_alone, assert_refusals_as_alone,
    assert_refused_beside_outfmt_5, db_search_volumes, fixture_sequence, read_records,
    reader_records, run_formats, search_called, temp_path, with_padded_first_record, Run,
    TempFasta,
};
use crate::algorithm::blastn::BlastnArgs;
use crate::api::local_blast::{
    run_local_blastn, FormatObserver, FormatOutput, HspIndex, OutputSink, ReportOutputs,
};
use crate::api::{read_fasta, run_batches, validate, Inputs as ApiInputs, Program, Role};
use crate::blastinput::fasta_reader::ReaderConfig;
use crate::cli::{try_parse_from, Cli, Commands};
use crate::lib_child_support;
use std::path::Path;

const FORMATS: [&str; 12] = [
    "0", "6", "7", "8", "9", "12", "5", "15", "16", "11", "17", "17 SQ SR",
];

/// Three queries against four subjects cut from two genomes. The first query overlaps
/// two subjects, so `-max_target_seqs 1` removes a subject from its hit list.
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
                "blastn_query.fna",
                &[
                    ("q_a0", &a[0..20_000]),
                    ("q_a100k", &a[100_000..120_000]),
                    ("q_b50k", &b[50_000..60_000]),
                ],
            ),
            subject: TempFasta::new(
                "blastn_subject.fna",
                &[
                    ("s_a10k", &a[10_000..40_000]),
                    ("s_a90k", &a[90_000..130_000]),
                    ("s_a5k", &a[5_000..25_000]),
                    ("s_b45k", &b[45_000..70_000]),
                ],
            ),
        }
    }

    fn args(&self, extra: &[&str]) -> BlastnArgs {
        let query = self.query.0.display().to_string();
        let subject = self.subject.0.display().to_string();
        let mut argv = vec![
            "losat", "blastn", "-query", &query, "-subject", &subject, "-outfmt", "6",
        ];
        argv.extend_from_slice(extra);
        let cli: Cli = try_parse_from(argv).expect("blastn argv");
        match cli.command {
            Commands::Blastn(args) => args,
            _ => unreachable!("blastn subcommand"),
        }
    }

    fn run(&self, formats: &[&str], extra: &[&str], observe: bool) -> Run {
        let queries = reader_records(
            &self.query.0,
            ReaderConfig::query("BLASTN", false, true).with_defline(true),
        );
        let subjects = reader_records(
            &self.subject.0,
            ReaderConfig::subject("BLASTN", false, true).with_defline(true),
        );
        run_formats(formats, observe, |outputs| {
            run_local_blastn(
                self.args(extra),
                &queries,
                &crate::api::QueryEnd::Input,
                &subjects,
                outputs,
            )
        })
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1970-1973
#[test]
fn observer_ranges_are_exact_rows_and_sections_of_the_same_hsp() {
    let inputs = Inputs::new();
    for extra in [
        &[][..],
        &["-max_target_seqs", "1"][..],
        &["-task", "blastn"][..],
    ] {
        let result = inputs.run(&FORMATS, extra, true);
        assert_observer_ranges(&result, [0, 1, 2], &format!("blastn {extra:?}"));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2800-2803
#[test]
fn unsupported_formats_fail_before_searching() {
    let inputs = Inputs::new();
    let queries = reader_records(
        &inputs.query.0,
        ReaderConfig::query("BLASTN", false, true).with_defline(true),
    );
    let subjects = reader_records(
        &inputs.subject.0,
        ReaderConfig::subject("BLASTN", false, true).with_defline(true),
    );
    // NCBI ignores a custom specification with outfmt 0 (c++/src/algo/blast/blastinput/blast_args.cpp:2845-2851); a delimiter
    // that a field uses between its entries is NCBI's error (blast_args.cpp:2753-2792). Outfmt 19
    // (AIRR) is igblastn's alone (BLASTN writes 1 to 4 since line RG T3b).
    for outfmt in ["19", "6 delim=; qseqid staxids", "abc"] {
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
        let result = run_local_blastn(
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
    let queries = reader_records(
        &inputs.query.0,
        ReaderConfig::query("BLASTN", false, true).with_defline(true),
    );
    let subjects = reader_records(
        &inputs.subject.0,
        ReaderConfig::subject("BLASTN", false, true).with_defline(true),
    );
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
        let result = run_local_blastn(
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

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:672-674
// The preliminary search reads the N of the subject as random bases, so seeds of the query
// land in them; the traceback scores those HSPs 0, and no format or hit record shows them.
#[test]
fn hsps_of_score_zero_are_not_reported() {
    let inputs = Inputs {
        query: TempFasta::new("blastn_score0_query.fna", &[("q11", b"GTCTGTCACAA")]),
        subject: TempFasta::new("blastn_score0_subject.fna", &[("sN", &[b'N'; 100])]),
    };
    let run = inputs.run(
        &["6", "7"],
        &["-task", "blastn", "-word_size", "4", "-evalue", "1e6"],
        true,
    );
    assert!(run.outputs[0].is_empty(), "{:?}", run.outputs[0]);
    assert!(String::from_utf8_lossy(&run.outputs[1]).contains("# 0 hits found"));
    assert!(run.hits.is_empty());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:977,989
// Without -lcase_masking, the letter case of the query changes nothing: both strands come
// from the same case-free sequence data.
#[test]
fn a_lowercase_query_finds_the_same_hits_on_both_strands() {
    let genome = fixture_sequence("LC738884.fasta");
    let segment = &genome[20_000..22_000];
    let reverse: Vec<u8> = segment
        .iter()
        .rev()
        .map(|base| match base.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect();
    let subject = TempFasta::new(
        "blastn_case_subject.fna",
        &[("plus", segment), ("minus", &reverse)],
    );
    let lower: Vec<u8> = segment.to_ascii_lowercase();
    let mut outputs = Vec::new();
    for (name, sequence) in [("upper", segment), ("lower", &lower[..])] {
        let query = TempFasta::new(&format!("blastn_case_{name}.fna"), &[("q", sequence)]);
        // The subject file belongs to `subject`; the copy of its path in `inputs` is
        // forgotten below so that it does not delete the file.
        let inputs = Inputs {
            query,
            subject: TempFasta(subject.0.clone()),
        };
        for task in ["megablast", "blastn"] {
            let run = inputs.run(&["6"], &["-task", task], false);
            outputs.push((name, task, run.outputs[0].clone()));
        }
        std::mem::forget(inputs.subject);
    }
    for task in ["megablast", "blastn"] {
        let rows: Vec<&Vec<u8>> = outputs
            .iter()
            .filter(|(_, t, _)| *t == task)
            .map(|(_, _, rows)| rows)
            .collect();
        assert_eq!(rows[0], rows[1], "{task}: lowercase and uppercase queries");
        let text = String::from_utf8_lossy(rows[0]);
        assert!(
            text.lines().any(|row| row.contains("\tminus\t")),
            "{task}: the fixture has a minus-strand hit"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:218-225
// The tabular subject ID of a title whose first word starts with `Subject_` is the first
// word of the decoded title (oracle RP v01: `Subject_&amp;x desc` -> `Subject_&x`; v09:
// `Subject_4.` -> `Subject_4`); the query ID stays the title's first word. A title that NCBI
// cannot decode (v06, `Subject_\x81`) stops NCBI in the tabular formats (exit 255), which
// LOSAT rejects; its outfmt 0 report names it `Unknown`.
#[test]
fn subject_ids_of_subject_titles_follow_get_seq_id_list() {
    let genome = fixture_sequence("LC738884.fasta");
    let segment = &genome[1_000..1_330];
    let mut subject_sequence = genome[5_000..5_060].to_vec();
    subject_sequence.extend_from_slice(segment);
    let write = |name: &str, title: &[u8], sequence: &[u8]| {
        let path = crate::utils::test_dir::temp_dir().join(format!(
            "losat_run_local_subject_ids_{}_{name}",
            crate::utils::test_dir::process_id()
        ));
        let mut text = b">".to_vec();
        text.extend_from_slice(title);
        text.push(b'\n');
        for line in sequence.chunks(60) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
        std::fs::write(&path, text).expect("write temporary FASTA");
        TempFasta(path)
    };
    for (title, query_id, subject_id) in [
        (
            &b"Subject_&amp;x desc"[..],
            &b"Subject_&amp;x"[..],
            &b"Subject_&x"[..],
        ),
        (b"Subject_4.", b"Subject_4.", b"Subject_4"),
        (b"s1 Subject_&amp;x", b"s1", b"s1"),
    ] {
        let inputs = Inputs {
            query: write("q.fna", title, segment),
            subject: write("s.fna", title, &subject_sequence),
        };
        let run = inputs.run(&["6"], &[], false);
        let row = run.outputs[0].split(|&byte| byte == b'\n').next().unwrap();
        let fields: Vec<&[u8]> = row.split(|&byte| byte == b'\t').collect();
        assert_eq!(fields[0], query_id, "{:?}", String::from_utf8_lossy(title));
        assert_eq!(
            fields[1],
            subject_id,
            "{:?}",
            String::from_utf8_lossy(title)
        );
    }
    let unknown = b"Subject_\x81 desc";
    let inputs = Inputs {
        query: write("q.fna", b"q1", segment),
        subject: write("s.fna", unknown, &subject_sequence),
    };
    let queries = reader_records(
        &inputs.query.0,
        ReaderConfig::query("BLASTN", false, true).with_defline(true),
    );
    let subjects = reader_records(
        &inputs.subject.0,
        ReaderConfig::subject("BLASTN", false, true).with_defline(true),
    );
    for outfmt in ["6", "7"] {
        let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: vec![FormatOutput {
                outfmt: outfmt.as_bytes(),
                refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                sink: OutputSink::Writer(&mut output),
            }],
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        let error = run_local_blastn(
            inputs.args(&[]),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            &mut outputs,
        )
        .expect_err("a Subject_ title that NCBI cannot decode is rejected");
        drop(outputs);
        let message = format!("{error:#}");
        assert!(
            message.contains("non-UTF-8") && message.contains("not supported by LOSAT's BLASTN"),
            "{message}"
        );
        // NCBI's bytes before the row's stop at `saccver` (line RG-KB item 18b): the first row's
        // `qaccver` and its tab, after outfmt 7's comment lines.
        assert!(
            output.ends_with(b"q1\t")
                && (outfmt == "6") == (output == b"q1\t")
                && (outfmt == "7") == output.starts_with(b"# BLASTN"),
            "outfmt {outfmt}: {}",
            String::from_utf8_lossy(&output)
        );
    }
    let run = inputs.run(&["0"], &[], false);
    let report = String::from_utf8_lossy(&run.outputs[0]);
    assert!(report.contains("\nUnknown "), "{report}");
    assert!(
        report.contains(
            "Sequence with id Subject_1 no longer exists in database...alignment skipped"
        ),
        "{report}"
    );
}

/// Runs `run_local` with one writer per format and returns the outputs, the diagnostics
/// and the result.
fn run_local_outputs(
    inputs: &Inputs,
    formats: &[&str],
    extra: &[&str],
) -> (Vec<Vec<u8>>, Vec<u8>, anyhow::Result<()>) {
    let queries = reader_records(
        &inputs.query.0,
        ReaderConfig::query("BLASTN", false, true).with_defline(true),
    );
    let subjects = reader_records(
        &inputs.subject.0,
        ReaderConfig::subject("BLASTN", false, true).with_defline(true),
    );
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
        run_local_blastn(
            inputs.args(extra),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            &mut outputs,
        )
    };
    (sinks, diagnostics, result)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1312-1326
// The command line's `-word_size` is at least 4 (NCBI's argument reader); a caller of
// `run_local` that sets the field itself gets the error of NCBI's core (the task's lookup word
// is longer, so the search would have wrapped `word - lut + 1` and reported other hits).
#[test]
fn a_word_size_below_four_is_ncbis_core_error() {
    let inputs = Inputs::new();
    for (task, word, message) in [
        ("megablast", 0, "Word-size must be greater than zero"),
        (
            "blastn",
            3,
            "Word-size must be 4 or greater for nucleotide comparison",
        ),
        (
            "blastn-short",
            1,
            "Word-size must be 4 or greater for nucleotide comparison",
        ),
    ] {
        let queries = reader_records(
            &inputs.query.0,
            ReaderConfig::query("BLASTN", false, true).with_defline(true),
        );
        let subjects = reader_records(
            &inputs.subject.0,
            ReaderConfig::subject("BLASTN", false, true).with_defline(true),
        );
        let mut args = inputs.args(&["-task", task]);
        args.word_size = Some(word);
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
            run_local_blastn(
                args,
                &queries,
                &crate::api::QueryEnd::Input,
                &subjects,
                &mut outputs,
            )
        };
        assert_eq!(
            native_error(result),
            (
                1,
                format!("LOSAT query/options error: {message}\nPlease refer to the LOSAT user manual.\n")
            ),
            "-task {task} word size {word}"
        );
        assert!(sink.is_empty() && diagnostics.is_empty());
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1263-1269 and :1422-1427
// (cited at `check_scoring_options_with`); c++/src/algo/blast/api/blast_aux.cpp:662-673
// (`ThrowIfInvalidTask`, cited at `TaskParser::check`). Values that the command line cannot give
// (a template length the parser refuses, `limit_lookup`, which has no spelling, a task the parser
// refuses) get NCBI's errors, or LOSAT's for another program's task, instead of a search.
#[test]
fn hand_set_template_lookup_and_task_are_refused() {
    let inputs = Inputs::new();
    let queries = reader_records(
        &inputs.query.0,
        ReaderConfig::query("BLASTN", false, true).with_defline(true),
    );
    let subjects = reader_records(
        &inputs.subject.0,
        ReaderConfig::subject("BLASTN", false, true).with_defline(true),
    );
    let cases: [(&[&str], &str, fn(&mut BlastnArgs)); 5] = [
        (
            &["-task", "dc-megablast"],
            "Invalid discontiguous template parameters: template length must be 16, 18, or 21",
            |a| a.template_length = Some(17),
        ),
        // NCBI's options factory reads the task in lower case (c++/src/algo/blast/api/blast_options_handle.cpp:341):
        // DC-MEGABLAST is dc-megablast, whose template the next check refuses.
        (
            &["-task", "dc-megablast"],
            "Invalid discontiguous template parameters: template length must be 16, 18, or 21",
            |a| {
                a.task = "DC-MEGABLAST".into();
                a.template_length = Some(17)
            },
        ),
        (
            &["-task", "blastn"],
            "The limit_lookup option can only be used with word size >= 16",
            |a| a.limit_lookup = true,
        ),
        (&[], "'blastz' is not a supported task", |a| a.task = "BlastZ".into()),
        (
            &[],
            "the task tblastn is not supported by LOSAT's BLASTN (use megablast, dc-megablast, blastn, blastn-short or rmblastn)",
            |a| a.task = "tblastn".into(),
        ),
    ];
    for (extra, message, set) in cases {
        let mut args = inputs.args(extra);
        set(&mut args);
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
            run_local_blastn(
                args,
                &queries,
                &crate::api::QueryEnd::Input,
                &subjects,
                &mut outputs,
            )
        };
        let error = format!("{:#}", result.expect_err(message));
        assert!(error.contains(message), "{message}: {error}");
        assert!(sink.is_empty() && diagnostics.is_empty(), "{message}");
    }
    // The database entry checks the task first too (before the database is opened).
    let mut args = inputs.args(&[]);
    args.db = Some("no_such_database".into());
    args.task = "blastz".into();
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
        super::support::search_database_alone(
            crate::cli::Commands::Blastn(args),
            &queries,
            &crate::api::QueryEnd::Input,
            &mut outputs,
        )
    };
    let error = format!("{:#}", result.expect_err("refused"));
    assert!(
        error.contains("'blastz' is not a supported task"),
        "{error}"
    );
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

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:649-652
// A batch of queries without residues only stops NCBI after the prolog with one message
// per query (oracle BI e03).
#[test]
fn a_batch_of_queries_without_residues_stops_after_the_prolog() {
    let genome = fixture_sequence("LC738884.fasta");
    let inputs = Inputs {
        query: TempFasta::new(
            "blastn_all_empty_query.fna",
            &[("q1", b""), ("q2 two", b"")],
        ),
        subject: TempFasta::new("blastn_all_empty_subject.fna", &[("s1", &genome[0..5_000])]),
    };
    let (outputs, diagnostics, result) = run_local_outputs(&inputs, &["0", "6"], &[]);
    assert_eq!(
        native_error(result),
        (
            3,
            "LOSAT engine error: Warning: Sequence contains no data Warning: Sequence contains no data \n"
                .to_string()
        )
    );
    assert!(diagnostics.is_empty(), "{diagnostics:?}");
    let prolog = String::from_utf8_lossy(&outputs[0]);
    assert!(
        prolog.starts_with(&format!("BLASTN (LOSAT {})", env!("CARGO_PKG_VERSION")))
            && !prolog.contains("Query="),
        "{prolog}"
    );
    assert!(outputs[1].is_empty());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:153-156
// With scores that have no Karlin-Altschul values, each query of the batch gets the error,
// and a query without residues keeps its warning after it (`scoring::karlin_error`; NCBI
// 2.17.0 with `-reward 1 -penalty -6`).
#[test]
fn a_query_without_residues_keeps_its_warning_in_a_table_error() {
    let genome = fixture_sequence("LC738884.fasta");
    let inputs = Inputs {
        query: TempFasta::new(
            "blastn_kaempty_query.fna",
            &[("q1", b""), ("q2", &genome[0..500]), ("q3 three", b"")],
        ),
        subject: TempFasta::new("blastn_kaempty_subject.fna", &[("s1", &genome[0..5_000])]),
    };
    let (outputs, diagnostics, result) =
        run_local_outputs(&inputs, &["0", "6"], &["-reward", "1", "-penalty", "-6"]);
    let error = "Error: Substitution scores 1 and -6 are not supported ";
    let warning = "Warning: Sequence contains no data ";
    assert_eq!(
        native_error(result),
        (
            3,
            format!("LOSAT engine error: {error}{warning}{error}{error}{warning}\n")
        )
    );
    assert!(diagnostics.is_empty(), "{diagnostics:?}");
    let prolog = String::from_utf8_lossy(&outputs[0]);
    assert!(
        prolog.starts_with(&format!("BLASTN (LOSAT {})", env!("CARGO_PKG_VERSION")))
            && !prolog.contains("Query="),
        "{prolog}"
    );
    assert!(outputs[1].is_empty());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-980
// Subjects with fewer letters than subjects (every subject without residues, oracle BI e08)
// stop NCBI when it searches the first batch, after the subjects' warnings and the prolog.
#[test]
fn subjects_with_fewer_letters_than_subjects_stop_the_search() {
    let genome = fixture_sequence("LC738884.fasta");
    for (subjects, warnings) in [
        (
            vec![("s1", &b"A"[..]), ("s2", &b""[..])],
            "Warning: [blastn] Subject_2 s2: Subject sequence contains no data\n",
        ),
        (
            vec![("s1 one", &b""[..]), ("s2", &b""[..])],
            "Warning: [blastn] Subject_1 s1 one: Subject sequence contains no data\n\
             Warning: [blastn] Subject_2 s2: Subject sequence contains no data\n",
        ),
    ] {
        let inputs = Inputs {
            query: TempFasta::new(
                "blastn_short_subjects_query.fna",
                &[("q1", &genome[0..500])],
            ),
            subject: TempFasta::new("blastn_short_subjects.fna", &subjects),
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
            .starts_with(&format!("BLASTN (LOSAT {})", env!("CARGO_PKG_VERSION"))));
        assert!(outputs[1].is_empty());
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:458-460
// A range that starts just past a record's end gives an interval without letters, which
// NCBI sets up as a record without residues (oracle BI r3, r4).
#[test]
fn intervals_without_letters_are_records_without_residues() {
    let genome = fixture_sequence("LC738884.fasta");
    let inputs = Inputs {
        query: TempFasta::new(
            "blastn_empty_interval_query.fna",
            &[("q1", &genome[0..2_000]), ("q2 short", &genome[0..300])],
        ),
        subject: TempFasta::new(
            "blastn_empty_interval_subject.fna",
            &[("s1", &genome[0..5_000]), ("s2 short", &genome[0..300])],
        ),
    };
    let run = inputs.run(&["6"], &["-subject_loc", "301-1000"], false);
    assert_eq!(
        String::from_utf8_lossy(&run.diagnostics),
        "Warning: [blastn] Subject_2 s2 short: Subject sequence contains no data\n"
    );
    let rows = String::from_utf8_lossy(&run.outputs[0]);
    assert!(rows.lines().all(|row| row.contains("\ts1\t")), "{rows}");
    assert!(!rows.is_empty());
    let run = inputs.run(&["7"], &["-query_loc", "301-1000"], false);
    assert_eq!(
        String::from_utf8_lossy(&run.diagnostics),
        "Warning: [blastn] Query_2 q2 short: Sequence contains no data \n"
    );
    let report = String::from_utf8_lossy(&run.outputs[0]);
    assert!(
        report.contains("# Query: q2 short\n") && report.contains("# BLAST processed 2 queries\n"),
        "{report}"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1953-1955
// The command line checks `-strand` at parsing; `run_local` takes the arguments as a struct, so
// it checks the value itself: an unknown strand is an argument error and nothing is written,
// while `plus` and `minus` search and `both` is the plain search.
#[test]
fn run_local_rejects_an_unknown_strand() {
    let inputs = Inputs::new();
    let queries = reader_records(
        &inputs.query.0,
        ReaderConfig::query("BLASTN", false, true).with_defline(true),
    );
    let subjects = reader_records(
        &inputs.subject.0,
        ReaderConfig::subject("BLASTN", false, true).with_defline(true),
    );
    for strand in ["foo", "", "PLUS", "plus "] {
        let (mut sink, mut diagnostics) = (Vec::new(), Vec::new());
        let mut outputs =
            ReportOutputs::single("6", OutputSink::Writer(&mut sink), &mut diagnostics);
        let mut args = inputs.args(&[]);
        args.strand = strand.to_string();
        let result = run_local_blastn(
            args,
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            &mut outputs,
        );
        drop(outputs);
        let error = result
            .expect_err("an unknown strand is an error")
            .to_string();
        assert_eq!(
            error,
            format!(
                "Argument \"strand\". Illegal value, expected `both', `minus', `plus':  `{strand}'"
            )
        );
        assert!(sink.is_empty() && diagnostics.is_empty(), "{strand:?}");
    }
    let both = inputs.run(&["6"], &["-strand", "both"], false);
    let plain = inputs.run(&["6"], &[], false);
    assert_eq!(both.outputs, plain.outputs);
    for strand in ["plus", "minus"] {
        let run = inputs.run(&["6"], &["-strand", strand], false);
        assert!(!run.outputs[0].is_empty(), "{strand}");
    }
}

/// The extensions of each batch of a search, as the engine reports them.
#[derive(Default)]
struct Extensions(Vec<i32>);

impl FormatObserver for Extensions {
    fn hsp_begin(&mut self, _format: usize, _hsp: HspIndex) {}

    fn hsp_end(&mut self, _format: usize, _hsp: HspIndex) {}

    fn batch_extensions(&mut self, extensions: i32) {
        self.0.push(extensions);
    }
}

#[test]
fn blastn_batches_are_those_of_the_search_of_all_queries() {
    // `CBatchSizeMixer` sizes BLASTN's batches by the extensions of the batch before.
    let once = std::fs::read(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/small_test.fasta"),
    )
    .expect("fixture");
    let copied = once.repeat(30);
    let queries = read_fasta(Program::Blastn, Role::Query, &copied).unwrap();
    let subjects = read_fasta(Program::Blastn, Role::Subject, &once).unwrap();
    for task in ["blastn", "megablast"] {
        let cli = crate::cli::try_parse_from([
            "losat", "blastn", "-query", "q", "-subject", "s", "-task", task,
        ])
        .unwrap();
        let crate::cli::Commands::Blastn(args) = cli.command else {
            panic!("a BLASTN command")
        };
        let mut extensions = Extensions::default();
        let mut report = Vec::new();
        let mut diagnostics = Vec::new();
        {
            let mut on_hits = |_| {};
            let mut outputs = ReportOutputs {
                other_outfmts: &[],
                html_posts: None,
                formats: vec![FormatOutput {
                    outfmt: b"6",
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(&mut report),
                }],
                diagnostics: &mut diagnostics,
                later_warnings: None,
                hits: Some(&mut on_hits),
                observer: Some(&mut extensions),
            };
            run_local_blastn(
                args,
                &queries,
                &crate::api::QueryEnd::Input,
                &subjects,
                &mut outputs,
            )
            .unwrap();
        }
        let search = validate(Program::Blastn, &["-task", task]).unwrap();
        let batches = run_batches(&search, ApiInputs::new(&queries, &subjects))
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(batches.len(), extensions.0.len(), "{task}");
        assert!(batches.len() > 1, "{task}");
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-301
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:65-81
// A MegaBLAST database search whose batches follow the extensions of the batch before
// (`CBatchSizeMixer`): the first query, (AC)^2500 without DUST, makes thousands of extensions
// against the database's (AC)^50 records, so the second batch (5,000-letter queries without a
// hit there) is cut short by them and the third follows. Each later query has one match, to one more
// record, so a later batch's count is the number of its queries. The batches are those that the
// mixer replayed on the batches' counts cuts (`LoopBatchSizes::replay`, with the loop's cut of
// `seq_range::next_counted_batch`).
#[test]
fn megablast_db_batches_are_the_mixer_replayed_on_their_extensions() {
    use crate::blastinput::query_batch::LoopBatchSizes;
    use crate::blastinput::seq_range::next_counted_batch;
    let repeat: Vec<u8> = b"AC".repeat(50);
    let subjects: Vec<(String, &[u8])> = (0..20)
        .map(|record| (format!("s{record}"), &repeat[..]))
        .collect();
    let mut state = 0x9E37_79B9_7F4A_7C15u64;
    let mut random = |length: usize| -> Vec<u8> {
        (0..length)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state >> 33) as usize % 4]
            })
            .collect()
    };
    let shared = random(60);
    let mut subjects: Vec<(&str, &[u8])> =
        subjects.iter().map(|(id, seq)| (&id[..], *seq)).collect();
    subjects.push(("shared", &shared));
    let records = TempFasta::new("mixer_replay_db.fa", &subjects);
    let dir = super::support::temp_path("mixer_replay_db");
    std::fs::create_dir_all(&dir).expect("database folder");
    let db = dir.join("db").display().to_string();
    let records_path = records.0.display().to_string();
    crate::api::run_makeblastdb(
        &["-in", &records_path, "-dbtype", "nucl", "-out", &db],
        &mut std::io::empty(),
        &mut Vec::new(),
        &mut Vec::new(),
    )
    .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
    let first = b"AC".repeat(2_500);
    let later: Vec<(String, Vec<u8>)> = (1..31)
        .map(|record| {
            let mut query = random(5_000);
            query[2_000..2_060].copy_from_slice(&shared);
            (format!("q{record}"), query)
        })
        .collect();
    let mut queries: Vec<(&str, &[u8])> = vec![("q0", &first[..])];
    queries.extend(later.iter().map(|(id, seq)| (&id[..], &seq[..])));
    let lengths: Vec<usize> = queries.iter().map(|(_, seq)| seq.len()).collect();
    let query = TempFasta::new("mixer_replay_q.fa", &queries);
    let query_path = query.0.display().to_string();
    let argv = [
        "losat",
        "blastn",
        "-query",
        &query_path,
        "-db",
        &db,
        "-dust",
        "no",
    ];
    let mut extensions = Extensions::default();
    let called =
        super::support::search_called(&argv, &[("6", false)], false, None, Some(&mut extensions));
    assert_eq!(called.result, Ok(()));
    let counts = extensions.0;
    let mut batches = vec![0..1];
    for &count in &counts[1..] {
        let first = batches[batches.len() - 1].end;
        batches.push(first..first + count as usize);
    }
    assert_eq!(batches[batches.len() - 1].end, lengths.len(), "{counts:?}");
    assert!(batches.len() >= 3, "{batches:?}");
    assert!(counts[0] > 1_000, "{counts:?}");
    // The mixer of the loop: the database is below 3,000,000,000 letters (the least target of
    // 1,000,000 hits), MegaBLAST's largest batch 5,000,000 less 1,000 letters.
    let sizes = LoopBatchSizes::of_blastn_app(0, 4_999_000, 2_060);
    let mut of_batch = counts.iter();
    let replayed = sizes.replay(
        0,
        lengths.len(),
        &mut |first: usize, size: u32| -> usize {
            next_counted_batch(lengths.len(), first, size, &mut |record| lengths[record]).0
        },
        &mut |_| *of_batch.next().expect("no more batches than the loop's") as u32 as u64,
    );
    assert_eq!(replayed, batches, "{counts:?}");
    // The first query's extensions, not the mixer's least or largest size, size the second
    // batch.
    let mut second = sizes.clone();
    second.searched(counts[0]);
    assert!(
        (101..4_999_000).contains(&second.current()),
        "{}",
        second.current()
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// The shapes of the BLASTN query batches searched (`FormatObserver::batch_shape`).
#[derive(Default)]
struct Shapes(Vec<crate::algorithm::blastn::blast_engine::BatchShape>);

impl FormatObserver for Shapes {
    fn hsp_begin(&mut self, _format: usize, _hsp: HspIndex) {}

    fn hsp_end(&mut self, _format: usize, _hsp: HspIndex) {}

    fn batch_shape(&mut self, shape: &crate::algorithm::blastn::blast_engine::BatchShape) {
        self.0.push(*shape);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:45-185
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:166-233
// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:111-139
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:455-463
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_options.h:130-146
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:660-661,674-681
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:130-141,181-184
// Each batch's shape follows from its own queries. One query of `L` letters without masks has
// two contexts of `L` letters (offsets 0 and `L + 1`): `2 * (L - 1)` table entries, the last
// offset `2 * L`, and a diagonal container chosen by `2 * L + 1` (an array up to 8000). The
// table: MegaBLAST's word 28 takes a width of 12 from 300,000 entries, 11 from 8,500, else
// NCBI's small table of width 8; BLASTN's word 11 takes the small table of width 8 below
// 12,000 entries and a width of 11 from 180,000. NCBI's small table holds fewer than 32,767
// entries and offsets below 32,768; past either the batch takes the ordinary table (`Na`) of the
// same width. A BLASTN query of 16,384 letters with `-lcase_masking`, lowercase but for its
// first letter and its last 100, has 198 entries and its last unmasked offset at the minus
// strand's last letter, 32,768: the ordinary table; with its first letter lowercase and its
// second not, that offset is 32,767: the small table. Each scan step is the word less the width,
// plus 1. A batch is searched in query chunks from twice the chunk size less the overlap
// (BLASTN: 2 x (1,000,000 - 100) letters). The X-dropoffs are the task's bits (BLASTN 30 and
// 100, MegaBLAST 25 and 100) times ln 2 over the gapped lambda of the scores (2/-3 with gaps
// 5/2: 0.625; 1/-2 with linear gaps: 1.28), cut to an integer: BLASTN 33 and 110, MegaBLAST 13
// and 54.
#[test]
fn each_blastn_batch_has_the_shape_of_its_own_queries() {
    use crate::algorithm::blastn::blast_engine::BatchShape;
    use crate::algorithm::blastn::coordination::LookupShape;
    use crate::algorithm::blastn::coordination::LookupTableKind::{Mb, Na, Small};
    let mut state = 0x2545_F491_4F6C_DD1Du64;
    let mut random = |length: usize| -> Vec<u8> {
        (0..length)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state >> 33) as usize % 4]
            })
            .collect()
    };
    let shape = |kind, width, word: usize, diag_array, split, x_drops| BatchShape {
        lookup: LookupShape {
            kind,
            width,
            two_stage: true,
            direct: false,
            scan_step: word - width + 1,
        },
        diag_array,
        split,
        x_drops,
    };
    let megablast = (13, 54);
    let blastn = (33, 110);
    let no_case: &[std::ops::Range<usize>] = &[];
    // (task, query letters, the letters written lowercase, the batch's shape)
    let cases: [(&str, usize, &[std::ops::Range<usize>], BatchShape); 8] = [
        (
            "megablast",
            160_000,
            no_case,
            shape(Mb, 12, 28, false, false, megablast),
        ),
        (
            "megablast",
            10_000,
            no_case,
            shape(Mb, 11, 28, false, false, megablast),
        ),
        (
            "megablast",
            3_000,
            no_case,
            shape(Small, 8, 28, true, false, megablast),
        ),
        (
            "blastn",
            4_000,
            no_case,
            shape(Small, 8, 11, false, false, blastn),
        ),
        (
            "blastn",
            3_999,
            no_case,
            shape(Small, 8, 11, true, false, blastn),
        ),
        (
            "blastn",
            2_000_000,
            no_case,
            shape(Mb, 11, 11, false, true, blastn),
        ),
        (
            "blastn",
            16_384,
            &[1..16_284],
            shape(Na, 8, 11, false, false, blastn),
        ),
        (
            "blastn",
            16_384,
            &[0..1, 2..16_284],
            shape(Small, 8, 11, false, false, blastn),
        ),
    ];
    for (index, (task, letters, lowercase, expected)) in cases.into_iter().enumerate() {
        let mut query = random(letters);
        for range in lowercase {
            query[range.clone()].make_ascii_lowercase();
        }
        let subject = query[..1_000].to_vec();
        let query_file = TempFasta::new(&format!("batch_shape_q{index}.fa"), &[("q", &query)]);
        let subject_file = TempFasta::new(&format!("batch_shape_s{index}.fa"), &[("s", &subject)]);
        let query_path = query_file.0.display().to_string();
        let subject_path = subject_file.0.display().to_string();
        let argv = [
            "losat",
            "blastn",
            "-query",
            &query_path,
            "-subject",
            &subject_path,
            "-task",
            task,
            "-dust",
            "no",
            "-lcase_masking",
        ];
        let mut shapes = Shapes::default();
        let called =
            super::support::search_called(&argv, &[("6", false)], false, None, Some(&mut shapes));
        assert_eq!(called.result, Ok(()), "{task} {letters} {lowercase:?}");
        assert_eq!(shapes.0, [expected], "{task} {letters} {lowercase:?}");
    }
}

// Line RG item T7-W (review 3 of line RG T7): with `-parse_deflines`, LOSAT refuses outfmt 0 of a
// `-subject` record whose description id is longer than 65 bytes, where NCBI BLAST+ 2.17.0 pads
// the description line without end (`common::database::refuse_described_records`, where the
// report prints that line: review 2 of line RG-KB item 12, N2). The refusal is outfmt
// 0's: a call in which outfmt 0 fails alone (`FormatRefusal::FailsAlone`, a LOSAT Web format that
// the argv does not ask for) writes outfmt 6, and one in which it fails the call (the command
// line's one format) fails with it.
#[test]
fn an_outfmt_0_refusal_of_a_parse_deflines_record_fails_outfmt_0_alone_or_the_call() {
    use crate::api::local_blast::FormatRefusal;
    let a = fixture_sequence("LC738884.fasta");
    let long =
        "gnl|ABCDEFGHIJKLMNOPQRSTUVWXYZABCDEFGH|ABCDEFGHIJKLMNOPQRSTUVWXYZABCDEFGHIJ long id";
    let query = TempFasta::new("t7w_parse_q.fna", &[("q1", &a[0..2000])]);
    let subject = TempFasta::new("t7w_parse_s.fna", &[(long, &a[0..2000])]);
    let queries = reader_records(
        &query.0,
        ReaderConfig::query("BLASTN", false, true).with_parse_deflines(true),
    );
    let subjects = reader_records(
        &subject.0,
        ReaderConfig::subject("BLASTN", false, true).with_parse_deflines(true),
    );
    let args = || -> BlastnArgs {
        let (query, subject) = (
            query.0.display().to_string(),
            subject.0.display().to_string(),
        );
        let argv = [
            "losat",
            "blastn",
            "-query",
            &query,
            "-subject",
            &subject,
            "-parse_deflines",
        ];
        let cli: Cli = try_parse_from(argv).expect("blastn argv");
        match cli.command {
            Commands::Blastn(args) => args,
            _ => unreachable!("blastn subcommand"),
        }
    };
    let refusal = "description id longer than 65 bytes";
    for alone in [true, false] {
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
                    refusal: if alone {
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
        let result = run_local_blastn(
            args(),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            &mut outputs,
        );
        if alone {
            result.expect("outfmt 0 fails alone");
            let error = outputs.formats[1]
                .refusal
                .take_refused()
                .expect("outfmt 0 refused");
            assert!(format!("{error:#}").contains(refusal), "{error:#}");
            assert!(outputs.formats[0].refusal.take_refused().is_none());
            drop(outputs);
            let rows = String::from_utf8_lossy(&six).into_owned();
            assert!(
                rows.starts_with("q1\t") && rows.contains("\t100.000\t2000\t"),
                "{rows}"
            );
        } else {
            let error = result.expect_err("outfmt 0 fails the call");
            assert!(format!("{error:#}").contains(refusal), "{error:#}");
        }
    }
}

/// `seq` with the letters of `run` in lower case.
fn with_lower_run(seq: &[u8], run: std::ops::Range<usize>) -> Vec<u8> {
    let mut seq = seq.to_vec();
    seq[run].make_ascii_lowercase();
    seq
}

/// The reverse complement of `seq`, each letter keeping its case.
fn reverse_complement_keeping_case(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&base| {
            let complement = match base.to_ascii_uppercase() {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => other,
            };
            if base.is_ascii_lowercase() {
                complement.to_ascii_lowercase()
            } else {
                complement
            }
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2495-2521
// `x_OutputSeq` puts the masked letters of a sequence row (not of the middle line or features)
// in lower case.
// The rows of the hit records that the library API hands out (`HspRecord::query_aligned`,
// `subject_aligned`) show the masks in lower case as outfmt 0 shows them (`HspMasks::lower_row`
// with the masks that `x_OutputSeq` reads): with `-lcase_masking`, the query's lowercase and a
// subject set's, the subject on either strand (its row reverse-complemented with the query's
// plus strand for a minus-strand HSP).
#[test]
fn hit_record_rows_show_the_lowercase_masks() {
    let genome = fixture_sequence("LC738884.fasta");
    let upper = genome[30_000..30_400].to_ascii_uppercase();
    let query = with_lower_run(&upper, 100..140);
    let plus = with_lower_run(&upper, 250..290);
    let minus_row = with_lower_run(&upper, 300..330);
    let minus = reverse_complement_keeping_case(&minus_row);
    let fasta = |records: &[(&str, &[u8])]| -> Vec<u8> {
        let mut bytes = Vec::new();
        for (id, seq) in records {
            bytes.extend_from_slice(format!(">{id}\n").as_bytes());
            bytes.extend_from_slice(seq);
            bytes.push(b'\n');
        }
        bytes
    };
    let queries = read_fasta(Program::Blastn, Role::Query, &fasta(&[("q", &query)])).unwrap();
    let subjects = read_fasta(
        Program::Blastn,
        Role::Subject,
        &fasta(&[("plus", &plus), ("minus", &minus)]),
    )
    .unwrap();
    let search = validate(Program::Blastn, &["-lcase_masking", "-dust", "no"]).unwrap();
    let outcome =
        crate::api::run_collect(&search, ApiInputs::new(&queries, &subjects), &["6", "0"]).unwrap();
    let text = |row: &[u8]| String::from_utf8(row.to_vec()).unwrap();
    for (s_idx, subject_row) in [(0, &plus), (1, &minus_row)] {
        let whole: Vec<_> = outcome
            .hsps
            .iter()
            .filter(|hsp| hsp.s_idx == s_idx && hsp.q_start == 1 && hsp.q_end == upper.len())
            .collect();
        assert_eq!(
            whole.len(),
            1,
            "subject {s_idx}: one HSP over the whole query"
        );
        assert_eq!(whole[0].query_aligned.as_deref(), Some(&text(&query)[..]));
        assert_eq!(
            whole[0].subject_aligned.as_deref(),
            Some(&text(subject_row)[..]),
            "subject {s_idx}"
        );
    }
}

// A query of a later query batch that finds a database sequence by the Seq-id of an earlier
// batch's query under `-parse_deflines` (`gb|KCW91005.1|KCNAMEE`): NCBI BLAST+ 2.17.0 keeps the
// run's scope for outfmt 5 and one batch's for the other formats, so outfmt 5 shows that query
// for it and the others the database sequence. Until each format writes with its own scope, the
// other formats refuse the find beside outfmt 5 with the text that says so (the found query is
// of an earlier batch; the formats of one batch's scope show the sequence itself), and each
// format alone writes (line RG item X7-2h step 6a, lead answer L17).
#[test]
fn a_find_of_an_earlier_batchs_query_seq_id_beside_outfmt_5_refuses_the_other_format() {
    let fasta = with_padded_first_record("tests/db_search/x72sq/dup_q2.fna", b'N', 5_000);
    let query = fasta.0.display().to_string();
    let argv = [
        "losat",
        "blastn",
        "-query",
        &query,
        "-db",
        "tests/db_search/x72sq/dupdb",
        "-parse_deflines",
    ];
    for formats in [["5", "6"], ["0", "5"]] {
        assert_refused_beside_outfmt_5(
            &argv,
            &formats,
            "the id of an earlier query batch's query read with -parse_deflines: NCBI BLAST+ \
             keeps the run's scope, which holds that query, only for outfmt 5, and shows the \
             sequence itself in the formats whose scope holds one batch",
        );
    }
}

// BLASTX's test of this name (review RV2H-1 F1 of line RG item X7-2h), for BLASTN: the
// first record padded past its first query batch, as `BATCH_SIZE=1` splits row
// `db.x7.bn.q2x.b1.f5.reject`.
#[test]
fn a_find_of_a_later_batchs_generated_query_id_beside_outfmt_5_leaves_each_format_as_alone() {
    assert_later_batch_find_as_alone(
        "blastn",
        ("tests/db_search/x7r/n2.fa", b'N', 5_000),
        &["-db", "tests/db_search/x7r/nq2"],
        "6",
    );
}

// The refusals of outfmt 0 to 4 that BLASTN's writers make before any format of a `-db` call is
// written (`report_write::refuse_pairwise_reports`) are each format's (line RG item X7-2h, review
// RV2H-1 A-F5): the query whose own record is a reported database sequence, whose query-anchored
// section NCBI BLAST+ 2.17.0 aborts on (rows db.x73.bn.own_self.*), refuses outfmt 1 and 3 alone
// and outfmt 0 and 6 write it. A database sequence gi|91008|lcl|kcd8 whose display id two queries
// lcl|kcd8 of its batch hold: NCBI BLAST+ 2.17.0's description line writes the title of the first
// added (row db.x76.blastn.disp_several.db.f0, exit status 0, the `-db` form of row
// db.x76.blastn.disp_several.f0.reject), as LOSAT's outfmt 0 alone does (item b5-2 of line
// RG-KB), and outfmt 6 and 7 write it too. The other formats of a call write as their command
// lines alone (LOSAT Web's outfmt 0 beside the argv's 6; until then the call failed in every
// format).
#[test]
fn a_pairwise_format_that_refuses_a_database_sequence_alone_leaves_the_others_as_alone() {
    let display = [
        "losat",
        "blastn",
        "-db",
        "tests/db_search/kb12c/kcn",
        "-query",
        "tests/db_search/x76/qnn_disp_several.fna",
        "-evalue",
        "1e-10",
        "-parse_deflines",
    ];
    assert_formats_as_alone(&display, &[("6", false), ("0", false), ("7", false)]);
    let own = [
        "losat",
        "blastn",
        "-db",
        "tests/db_search/of1/bself81",
        "-query",
        "tests/db_search/of1/bself81_q.fa",
        "-task",
        "blastn",
        "-parse_deflines",
    ];
    assert_formats_as_alone(
        &own,
        &[("6", false), ("1", true), ("0", false), ("3", true)],
    );
}

// BLASTN: a call whose formats all failed alone ends the run (`assert_all_failed_call_ends_run`;
// line RG item X7-2h PR 1, F7h): LOSAT Web's call of outfmt 0 alone holds 0's refusal of the
// first query batch instead of the second batch's prefetch error.
#[test]
fn a_call_whose_formats_all_failed_alone_ends_the_run() {
    assert_all_failed_call_ends_run("blastn", (b'N', 5_000));
}

// BLASTN: a call whose formats all failed alone at the `-db` list's sums check ends there, before
// the search (`assert_all_failed_at_the_sums_check_ends_there`; line RG item X7-2h PR 1, docs check
// FC2H-7 3).
#[test]
fn a_call_whose_formats_all_failed_at_the_sums_check_ends_there() {
    super::support::assert_all_failed_at_the_sums_check_ends_there("blastn");
}

// BLASTN: a call whose formats all failed alone at a query batch's `-parse_deflines` check of its
// found queries ends there, before the batch's prefetch
// (`assert_all_failed_at_the_found_check_ends_there`; line RG item X7-2h PR 1, review RV2H-2 N1).
#[test]
fn a_call_whose_formats_all_failed_at_a_found_check_ends_before_its_prefetch() {
    super::support::assert_all_failed_at_the_found_check_ends_there("blastn");
}

// BLASTN: a call whose formats all failed alone at the `-subject` records' finds of its first query
// batch (`resolve_subject_finds`: the archive, outfmt 11, of a record found weakly as two queries,
// gb|KCW91004.1| and gb|KCW91004.2|) ends there, before the batch's search strategy request and
// search, after the batch's reader messages, as the format's run alone
// (`assert_all_failed_at_the_subject_finds_ends_there`; line RG item X7-2h PR 1, audit of the
// `-subject` finds checks).
#[test]
fn a_call_whose_formats_all_failed_at_the_subject_finds_ends_there() {
    super::support::assert_all_failed_at_the_subject_finds_ends_there(
        "blastn",
        "tests/db_search/x76/qnn_sev_later.fna",
        (b'N', 5_000),
        ("11", &[]),
    );
}

// BLASTN: a call whose formats all failed alone at the check of its first query batch's reported
// pairs with a `-subject` record found as a query (`check_batch_subject_finds`, after the search:
// outfmt 0 of a record whose display id two queries hold, row
// `db.x76.blastn.disp_several.f0.reject`) ends there, before the batch's reports, as the format's
// run alone (`assert_all_failed_at_the_subject_finds_ends_there`; line RG item X7-2h PR 1, audit
// of the `-subject` finds checks).
#[test]
fn a_call_whose_formats_all_failed_at_the_reported_subject_finds_ends_there() {
    super::support::assert_all_failed_at_the_subject_finds_ends_there(
        "blastn",
        "tests/db_search/x76/qnn_disp_several.fna",
        (b'N', 5_000),
        ("0", &[]),
    );
}

// BLASTN: `a_call_whose_formats_all_failed_alone_ends_the_run` on LOSAT Web's path (the call takes
// the hits, so each batch is reported after its search, not streamed), posts included
// (`assert_all_failed_web_call_ends_run`; line RG item X7-2h PR 1, docs check FC2H-7 note 1).
#[test]
fn a_web_call_whose_formats_all_failed_alone_ends_the_run() {
    super::support::assert_all_failed_web_call_ends_run("blastn", (b'N', 5_000));
}

// BLASTN under `-subject_loc`: a `-subject` record that NCBI's scope finds as the query (`lcl|kco1`,
// 360 letters, `tests/db_search/x76/sn_loc.fa`, found as the query of 480) shows the found query's
// length in outfmt 0's heading and its letters at the Seq-align's record coordinates in every row,
// also where the interval starts past the first letter (`assert_found_subject_rows_at_records`;
// line WUX item D-59-1, 2026-12-18; rows `db.x76.blastn.sloc*`). The rows wrote the record's
// length (360) and read the found query's letters at the searched (interval) coordinates.
#[test]
fn a_subject_found_as_the_query_under_subject_loc_shows_the_query_at_record_coordinates() {
    super::support::assert_found_subject_rows_at_records(
        &[
            "losat",
            "blastn",
            "-query",
            "tests/db_search/x76/qnn_own_lcl_1.fna",
            "-subject",
            "tests/db_search/x76/sn_loc.fa",
            "-parse_deflines",
        ],
        &["1-90", "13-300", "1-360"],
        480,
    );
}

// BLASTN under `-subject_loc 13-300`: `-subject`'s record `gb|KCW91004|`, which NCBI's scope finds
// weakly as the query `gb|KCW91004.1|`, keeps its Seq-align at the searched coordinates (the
// remap's mapper names the query on that row, `seqid::relation::subject_remap_kept`), so its rows
// read the found query there; the record `kcb3`, found as nothing, moves by the interval's start.
// Rows of NCBI BLAST+ 2.17.0 (line WUX item D-59-3, review 6 High-2). The kept pair's row was `13
// 300` and read the query's letters 13-300.
#[test]
fn a_weak_find_that_the_subject_remap_keeps_stays_at_the_searched_coordinates() {
    let query = "tests/db_search/x76/qnn_weak_unver_2.fna";
    let table = super::support::subject_loc_table(
        &[
            "losat",
            "blastn",
            "-query",
            query,
            "-subject",
            "tests/db_search/x76/kcn.fa",
            "-parse_deflines",
        ],
        "13-300",
        "6 qseqid sseqid sstart send nident sseq",
    );
    assert_eq!(
        super::support::sseq_as_query_slices(&table, query),
        [
            "gb|KCW91004.1|\tkcb3\t13\t300\t288\tquery[12..300]",
            "gb|KCW91004.1|\tgb|KCW91004.1|\t1\t288\t79\tquery[0..288]",
        ]
    );
}

// BLASTN under `-subject_loc 13-300`: the caller's hit records (LOSAT Web's) of the subjects
// that NCBI's scope finds weakly as the query show the table's `sstart send nident sseq`, for the
// pair `gb||KCNAMEE` / `gb|KCW91005.1|KCNAMEE` that the remap moves by the interval's start as for
// the pair `gb|KCW91004.1|` / `gb|KCW91004|` that it keeps at the searched coordinates (line WUX
// item D-59-3, review 6 open point; `assert_hit_records_as_table`). The records read their rows
// after the shift (`run::shift_to_records`).
#[test]
fn the_hit_records_of_a_found_subject_under_subject_loc_are_the_tables_rows() {
    super::support::assert_hit_records_as_table(
        "blastn",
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
// blastn, q0 (`t5/hd_q0.fna`) hits nds's `gb|DUP00001.1|`, whose lookup reads ndo_same's copy, of a
// UTF8String title (the warning, at the batch's prefetch, which outfmt 6, 7, 0 and 5 make alike;
// rows `db.t5d.blastn.dup.same.6` and `.pf0.6`, NCBI BLAST+ 2.17.0; tests/db_search/README.md, item
// T5d fix 3).
#[test]
fn a_later_formats_receiver_holds_the_texts_of_its_reads_as_its_run_alone() {
    let database = db_search_volumes(&["t5/ndo_same", "t5/nds"]);
    let argv = later_reads_argv(&database);
    for formats in [["6", "0"], ["0", "6"], ["0", "7"], ["5", "6"]] {
        assert_later_receivers_as_alone(&argv, &formats);
    }
}

// The same where the first format makes no prefetch and the later one does (outfmt 8 never
// prefetches, `PrefetchFormat::reads_at`): the later format's prefetch texts come from the batch
// prefetch of its own answer, which the call models apart from the first format's
// (`other_answer::OtherAnswerRuns`; line WQA's walk F2, open point (ii), piece (d)).
#[test]
fn a_later_formats_receiver_holds_its_own_prefetch_texts_beside_a_first_format_without_one() {
    let database = db_search_volumes(&["t5/ndo_same", "t5/nds"]);
    let argv = later_reads_argv(&database);
    for formats in [["8", "6"], ["8", "0"]] {
        assert_later_receivers_as_alone(&argv, &formats);
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:734-736
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:819-838
// The same where no batch prefetches (`PRE_FETCH_SEQS_LIMIT=0`, `s_PreFetchSeqs`): the later
// format's reports load the subjects one by one, and its load of nds's `gb|DUP00001.1|` posts the
// warning at the row or the description line that reads it (rows `db.t5d.blastn.dup.same.pf0.6`
// and `.0`, NCBI BLAST+ 2.17.0; line WQA's walk F2, point 4 (a), 2026-12-26).
#[test]
fn a_later_formats_receiver_holds_the_texts_of_its_reports_loads_one_by_one() {
    let test = "a_later_formats_receiver_holds_the_texts_of_its_reports_loads_one_by_one";
    if !lib_child_support::in_child(module_path!(), test, &[("PRE_FETCH_SEQS_LIMIT", "0")]) {
        return;
    }
    let database = db_search_volumes(&["t5/ndo_same", "t5/nds"]);
    let argv = later_reads_argv(&database);
    for formats in [["8", "6"], ["8", "0"], ["8", "7"]] {
        let later = assert_later_receivers_as_alone(&argv, &formats);
        let own = String::from_utf8_lossy(&later[1]);
        assert!(
            own.lines().count() == 1 && own.starts_with("Warning: (803.10) [blastn] "),
            "outfmt {formats:?}: the later format's receiver: {own:?}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// The same where the later format's prefetch throws (`idlist/nw`, a database whose id lookup
// throws): the prefetch's warning is the later format's own, and outfmt 6, which NCBI's run alone
// ends at the throwing id's `saccver`, is refused as alone (rows `db.pfo.bn.thr.6s` and
// `.6.reject`, NCBI BLAST+ 2.17.0).
#[test]
fn a_later_formats_receiver_holds_the_warning_of_its_failed_prefetch() {
    let database = db_search_volumes(&["idlist/nw"]);
    let argv = [
        "losat",
        "blastn",
        "-query",
        "tests/db_search/idlist/pwq.fna",
        "-db",
        &database,
        "-task",
        "blastn",
        "-evalue",
        "1e-10",
    ];
    let formats = ["8", "6 qseqid sseqid evalue bitscore"];
    let later = assert_later_receivers_as_alone(&argv, &formats);
    assert_eq!(
        String::from_utf8_lossy(&later[1]),
        "Warning: [blastn] Error pre-fetching sequence data\n"
    );
    let refusals = assert_refusals_as_alone(&argv, &["8", "6"]);
    assert!(
        refusals[0].is_none() && refusals[1].is_some(),
        "{refusals:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
// The found query in BLASTN's prefetch of a later format's own answer (`other_answer::AnswerBatch`;
// rows `db.thr.blastn.nby.f0`, `.f1` and `.npd.f0`, NCBI BLAST+ 2.17.0).
#[test]
fn a_later_formats_prefetch_does_not_fail_at_a_subject_found_as_a_query() {
    let test = "a_later_formats_prefetch_does_not_fail_at_a_subject_found_as_a_query";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let database = db_search_volumes(&["t5/npig1"]);
    assert_later_prefetch_leaves_found_queries_out(
        "blastn",
        &database,
        "tests/db_search/t5/thr_nqy.fna",
    );
}

// NCBI reference (598d8ae6): c++/include/corelib/ncbidiag.hpp:617-622
// blastp's test of this name, for BLASTN (rows `db.walkf2.blastn.once.q.b1.8`, `.6` and `.0`, NCBI
// BLAST+ 2.17.0: one (803.10) each).
#[test]
fn a_later_format_holds_a_once_per_process_warning_once() {
    let test = "a_later_format_holds_a_once_per_process_warning_once";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let database = db_search_volumes(&["t5/ndo5_same", "t5/nds5", "t5/ndo_none"]);
    for (query, later_batch) in [("hd_q.fna", true), ("hd_q10.fna", false)] {
        let query = format!("tests/db_search/t5/{query}");
        let mut argv = later_reads_argv(&database);
        argv[3] = &query;
        assert_once_per_process_warning_as_alone(&argv, later_batch);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
// blastp's test of this name, for BLASTN: the run alone of the later format resets its scope after
// each batch as its own formatter does (never in outfmt 5), whatever the call's first format does:
// at one query a batch, with an offset past the end of `taxdb.btd`, outfmt 5's receiver holds the
// six offset errors of its run alone (row `db.tm.bn.cachengi.q2b1.5`, NCBI BLAST+ 2.17.0), and
// outfmt 6, which LOSAT refuses alone (row `db.tm.bn.cachengi.q2b1.6.reject`), is refused.
#[test]
fn a_later_formats_own_run_resets_its_scope_after_each_batch() {
    let test = "a_later_formats_own_run_resets_its_scope_after_each_batch";
    let taxdb = taxdb_variant("offset_last_past_end");
    let environment = [("BATCH_SIZE", "1"), ("BLASTDB", taxdb.as_str())];
    if !lib_child_support::in_child(module_path!(), test, &environment) {
        return;
    }
    let database = db_search_volumes(&["tm_cache_ngi"]);
    let query = "tests/db_search/tm_cache_ngi_q2.fna";
    let argv = ["losat", "blastn", "-query", query, "-db", &database];
    let later = assert_later_receivers_as_alone(&argv, &["8", "5"]);
    assert_eq!(offset_errors(&later[1]), 6, "outfmt 5's receiver");
    let refusals = assert_refusals_as_alone(&argv, &["8", "6"]);
    assert!(
        refusals[0].is_none() && refusals[1].is_some(),
        "{refusals:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// A database made without `-parse_seqids`, whose Seq-ids are ordinal numbers: outfmt 8, which reads
// nothing of the subjects, writes no offset error of the taxonomy database, and the prefetch of
// outfmt 6 or 0 after it writes one, to that format's receiver (rows `db.tm.bn.lastoff.6` and `.0`,
// `db.tm.bp.lastoff.6` and `.0`, NCBI BLAST+ 2.17.0; line WQA's walk F2, probe O3, 2026-12-26).
#[test]
fn a_later_formats_receiver_holds_the_offset_error_without_parsed_seq_ids() {
    let test = "a_later_formats_receiver_holds_the_offset_error_without_parsed_seq_ids";
    let taxdb = taxdb_variant("offset_last_past_end");
    if !lib_child_support::in_child(module_path!(), test, &[("BLASTDB", taxdb.as_str())]) {
        return;
    }
    for (program, name, query) in [
        ("blastn", "x16_ntaxid_99990", "x16_ntaxid_qwarn.fna"),
        ("blastp", "x16_taxid_99990", "x16_taxid_qwarn.faa"),
    ] {
        let database = db_search_volumes(&[name]);
        let query = format!("tests/db_search/{query}");
        let argv = ["losat", program, "-query", &query, "-db", &database];
        for later_format in ["6", "0"] {
            let later = assert_later_receivers_as_alone(&argv, &["8", later_format]);
            assert_eq!(
                (offset_errors(&later[0]), offset_errors(&later[1])),
                (0, 1),
                "{program}: the receivers of outfmt 8 and {later_format}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// blastp's `a_formats_receiver_holds_no_post_of_a_refused_formats_prefetch`, for BLASTN: the first
// format fails alone (LOSAT's refusal of outfmt 0 and 2 where a query's generated id finds
// `lcl|Query_1`), and the posts of the batch's prefetch, made for it, are not those of outfmt 8's
// run, which never prefetches. NCBI BLAST+ 2.17.0 writes the damaged `taxdb.bti`'s text once in
// outfmt 6 alone and never in outfmt 8 (exit status 0).
#[test]
fn the_first_written_format_holds_no_post_of_a_refused_formats_prefetch() {
    let test = "the_first_written_format_holds_no_post_of_a_refused_formats_prefetch";
    let taxdb = taxdb_variant("bad_magic");
    if !lib_child_support::in_child(module_path!(), test, &[("BLASTDB", taxdb.as_str())]) {
        return;
    }
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let queries = TempFasta(temp_path("refused_q.fna"));
    let mut records = std::fs::read(directory.join("of1/bnq.fa")).expect("bnq.fa");
    records.extend(std::fs::read(directory.join("nz_n.fna")).expect("nz_n.fna"));
    std::fs::write(&queries.0, records).expect("the queries");
    let query = queries.0.display().to_string();
    let database = db_search_volumes(&["of1/bnqid", "nz_n"]);
    let argv = [
        "losat", "blastn", "-query", &query, "-db", &database, "-evalue", "1e-3",
    ];
    let count = |bytes: &[u8]| {
        String::from_utf8_lossy(bytes)
            .matches("Tax database file has wrong magic number.")
            .count()
    };
    let mut failures = Vec::new();
    for refused in ["0", "2"] {
        for written in [&["8"][..], &["6"], &["8", "6"], &["6", "8"]] {
            let formats: Vec<(&str, bool)> = (std::iter::once(&refused).chain(written))
                .map(|&outfmt| (outfmt, true))
                .collect();
            let mut receivers = vec![Vec::new(); formats.len()];
            let called = search_called(&argv, &formats, false, Some(&mut receivers), None);
            assert_eq!(called.result, Ok(()), "{formats:?}");
            let refusals: Vec<bool> = called.refused.iter().map(Option::is_some).collect();
            let own: Vec<usize> = receivers.iter().map(|own| count(own)).collect();
            let ncbi: Vec<usize> = (written.iter())
                .map(|&outfmt| usize::from(outfmt == "6"))
                .collect();
            // The diagnostics hold what the receivers up to the first written format copy.
            if !refusals[0]
                || refusals[1..].contains(&true)
                || own[1..] != ncbi[..]
                || count(&called.posts) != own[0] + own[1]
            {
                let posts = count(&called.posts);
                failures.push(format!(
                    "{formats:?}: refused {refusals:?}, receivers {own:?}, diagnostics {posts}"
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// The prefetch of a later format's own answer does not fail in a batch whose query is found as
// `gnl|PIG|x001`, whose lookup throws on the id (`other_answer::AnswerBatch::posts`), so no report
// loads the batch's other subjects one by one after it: their offset errors are the prefetch's
// (NCBI BLAST+ 2.17.0: none in outfmt 8, six in 6, 0 and 5, exit status 0).
#[test]
fn a_later_formats_prefetch_beside_a_found_query_is_the_batchs_only_load() {
    let test = "a_later_formats_prefetch_beside_a_found_query_is_the_batchs_only_load";
    let taxdb = taxdb_variant("offset_last_past_end");
    let environment = [("BATCH_SIZE", "1"), ("BLASTDB", taxdb.as_str())];
    if !lib_child_support::in_child(module_path!(), test, &environment) {
        return;
    }
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let letters = |file: &str| {
        let records = read_records(&directory.join(file));
        records.first().expect("a record").seq().to_vec()
    };
    let mut found = letters("t5/thr_nqy.fna");
    let unlike: Vec<u8> = found.iter().rev().copied().collect();
    found.extend(letters("tm_cache_ngi_q2.fna"));
    let queries = TempFasta::new(
        "found_beside.fna",
        &[("lcl|qr", &unlike), ("gnl|PIG|x001", &found)],
    );
    let query = queries.0.display().to_string();
    let database = db_search_volumes(&["t5/npig1", "tm_cache_ngi"]);
    let argv = [
        "losat",
        "blastn",
        "-query",
        &query,
        "-db",
        &database,
        "-parse_deflines",
        "-evalue",
        "1e-5",
    ];
    for later_format in ["6", "0", "5"] {
        let later = assert_later_receivers_as_alone(&argv, &["8", later_format]);
        assert_eq!(
            (offset_errors(&later[0]), offset_errors(&later[1])),
            (0, 6),
            "the receivers of outfmt 8 and {later_format}"
        );
    }
}

/// The directory of `name` below `tests/seqdb/taxdb`, a value of `BLASTDB`.
fn taxdb_variant(name: &str) -> String {
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb");
    taxdb.join(name).display().to_string()
}

/// The number of NCBI's errors of an offset past the end of `taxdb.btd` in `lines`.
fn offset_errors(lines: &[u8]) -> usize {
    String::from_utf8_lossy(lines)
        .matches("Offset error at end of taxdb file")
        .count()
}

/// blastn's command line of q0 (`t5/hd_q0.fna`) on `database` with NCBI's rows' `-evalue 1e-5
/// -max_target_seqs 1` (`a_later_formats_receiver_holds_the_texts_of_its_reads_as_its_run_alone`).
fn later_reads_argv(database: &str) -> [&str; 10] {
    [
        "losat",
        "blastn",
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

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// The loads of a later format's own run across its batches (`assert_loads_of_batches_before`; rows
// `db.walkf2.blastn.hist.*`, NCBI BLAST+ 2.17.0; line WQA's walk F2, PR #2426).
#[test]
fn a_later_formats_run_goes_on_from_its_own_loads_of_the_batches_before() {
    let test = "a_later_formats_run_goes_on_from_its_own_loads_of_the_batches_before";
    let taxdb = taxdb_variant("offset_last_past_end");
    let environment = [("BATCH_SIZE", "1"), ("BLASTDB", taxdb.as_str())];
    if !lib_child_support::in_child(module_path!(), test, &environment) {
        return;
    }
    super::support::assert_loads_of_batches_before("blastn", "nv7", "fna");
}
