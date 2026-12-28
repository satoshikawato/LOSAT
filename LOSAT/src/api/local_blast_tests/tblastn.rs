//! The shared TBLASTN entry `run_local` in process: what the entry itself does, not what the
//! command line writes. The saved NCBI BLAST+ 2.17.0 bytes of three searches, the observer's
//! ranges, the entry's refusals and its sinks are checked here. The tests that compare the
//! entry's reports with the `losat` binary go through `losat::api`
//! (`LOSAT/tests/run_local_tblastn.rs`).
//! (Identity with the previous release over the Stage G matrix is checked by
//! docs/evidence/losat_web_e1a/capture_outputs.py.)

use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use super::support::{
    assert_all_failed_call_ends_run, assert_formats_as_alone, assert_later_batch_find_as_alone,
    assert_later_receivers_as_alone, assert_observer_ranges, assert_tabular_ranges,
    db_search_volumes, reader_records, run_formats, temp_path, Run, TempFasta,
};
use crate::algorithm::tblastn::TblastnArgs;
use crate::api::local_blast::{
    run_local_database_tblastn, run_local_tblastn, FormatOutput, FormatRefusal, OutputSink,
    ReportOutputs,
};
use crate::blastinput::fasta_reader::{FastaRecord, ReaderConfig};
use crate::blastinput::ncbi_environment::ApplicationSettings;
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
/// The formats of the saved NCBI outputs (`docs/evidence/tlosan_stage_g/`).
const SAVED_FORMATS: [&str; 3] = ["0", "6", "7"];

fn repository(path: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join(path)
}

/// Parses the TBLASTN options. `query` and `subject` are display names only.
fn tblastn_args(query: &str, subject: &str, extra: &[&str]) -> TblastnArgs {
    let mut argv = vec!["losat", "tblastn", "-query", query, "-subject", subject];
    argv.extend_from_slice(extra);
    let cli: Cli = try_parse_from(argv).expect("tblastn argv");
    match cli.command {
        Commands::Tblastn(args) => args,
        _ => unreachable!("tblastn subcommand"),
    }
}

/// The queries as NCBI's protein reader reads them (the CLI's `fasta_reader`).
fn queries(path: &Path) -> Vec<FastaRecord> {
    reader_records(path, ReaderConfig::query("TBLASTN", true, true))
}

/// The subjects as NCBI's nucleotide reader reads them (the CLI's `fasta_reader`).
fn subjects(path: &Path) -> Vec<FastaRecord> {
    reader_records(path, ReaderConfig::subject("TBLASTN", false, true))
}

fn run(
    query: &Path,
    subject: &Path,
    names: (&str, &str),
    formats: &[&str],
    extra: &[&str],
    observe: bool,
) -> Run {
    let queries = queries(query);
    let subjects = subjects(subject);
    run_formats(formats, observe, |outputs| {
        run_local_tblastn(
            tblastn_args(names.0, names.1, extra),
            &queries,
            &crate::api::QueryEnd::Input,
            &subjects,
            outputs,
        )
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:662-673 (`ThrowIfInvalidTask`,
// cited at `TaskParser::check`). The command line's parser refuses a task that is not TBLASTN's;
// a caller of `run_local` (or `run_local_database`, before it opens the database) that sets one
// itself gets NCBI's error for a name NCBI does not know, LOSAT's for another program's task,
// instead of a search with the default task.
#[test]
fn a_task_that_is_not_tblastns_is_refused() {
    let query = repository("LOSAT/tests/fasta/CoBV.faa");
    let subject = repository("LOSAT/tests/fasta/LC738874.fasta");
    for (task, database, message) in [
        (
            "tblastx",
            false,
            "the task tblastx is not supported by LOSAT's TBLASTN (use tblastn or tblastn-fast)",
        ),
        ("TBLASTZ", false, "'tblastz' is not a supported task"),
        ("tblastz", true, "'tblastz' is not a supported task"),
    ] {
        let mut args = tblastn_args("q", "s", &[]);
        args.task = task.into();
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
            if database {
                args.db = Some("no_such_database".into());
                run_local_database_tblastn(
                    args,
                    &queries(&query),
                    &crate::api::QueryEnd::Input,
                    ApplicationSettings::default(),
                    &mut outputs,
                )
            } else {
                run_local_tblastn(
                    args,
                    &queries(&query),
                    &crate::api::QueryEnd::Input,
                    &subjects(&subject),
                    &mut outputs,
                )
            }
        };
        let error = format!("{:#}", result.expect_err(message));
        assert!(error.contains(message), "{task}: {error}");
        assert!(sink.is_empty() && diagnostics.is_empty());
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-467
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1450-1451
// The saved NCBI outputs name the inputs by the paths NCBI read, so those paths are
// passed as the display names.
#[test]
fn formats_of_one_search_equal_the_ncbi_bytes_and_warn_once() {
    // Display names only (the library API reads `subject`, never these paths): the prefix is
    // the one that LOSAT/tests/frozen_paths.py names FROZEN_PREFIX for the tools' comparisons.
    let code1 = "/mnt/c/Users/genom/GitHub/LOSAT/docs/evidence/tlosan_stage_d/all_codes_20260925/fixtures/code1.fna";
    let cases = [
        (
            "docs/evidence/tlosan_stage_g/batch_boundary/valid_then_skipped",
            "/tmp/tlosan-stageg-batch-boundary-20260926/valid_then_skipped.faa",
            "docs/evidence/tlosan_stage_d/all_codes_20260925/fixtures/code1.fna",
            code1,
            ".ncbi",
            Some(".fmt0.ncbi.stderr"),
        ),
        (
            "docs/evidence/tlosan_stage_g/batch_boundary/skipped_then_valid",
            "/tmp/tlosan-stageg-batch-boundary-20260926/skipped_then_valid.faa",
            "docs/evidence/tlosan_stage_d/all_codes_20260925/fixtures/code1.fna",
            code1,
            ".ncbi",
            Some(".fmt0.ncbi.stderr"),
        ),
        (
            "docs/evidence/tlosan_stage_g/native_real/av_code1",
            "/tmp/tlosan-stageg-final-real-nohit-20260926/av_code1.faa",
            "LOSAT/tests/fasta/AvCLPV.fasta",
            // A display name only, as `code1` above.
            "/mnt/c/Users/genom/GitHub/LOSAT/LOSAT/tests/fasta/AvCLPV.fasta",
            ".oracle",
            None,
        ),
    ];
    // (saved output stem, NCBI query path, subject, NCBI subject path, output suffix,
    //  suffix of the saved NCBI standard error, if NCBI wrote any)
    for (stem, query_name, subject, subject_name, suffix, stderr_suffix) in cases {
        let query = repository(&format!("{stem}.faa"));
        let together = run(
            &query,
            &repository(subject),
            (query_name, subject_name),
            &SAVED_FORMATS,
            &[],
            true,
        );
        for (index, outfmt) in SAVED_FORMATS.iter().enumerate() {
            let expected = std::fs::read(repository(&format!("{stem}.fmt{outfmt}{suffix}")))
                .expect("saved NCBI output");
            // The saved bytes are NCBI's; LOSAT writes them in its own words.
            let expected = crate::wording::losat_output_bytes(&expected).into_owned();
            assert!(
                together.outputs[index] == expected,
                "{stem} outfmt {outfmt} differs from the saved NCBI bytes in LOSAT's words"
            );
        }
        let expected_stderr = stderr_suffix.map_or_else(Vec::new, |stderr_suffix| {
            std::fs::read(repository(&format!("{stem}{stderr_suffix}"))).expect("saved stderr")
        });
        assert_eq!(
            String::from_utf8_lossy(&together.diagnostics),
            String::from_utf8_lossy(&expected_stderr),
            "{stem}: the warnings are written once for three formats"
        );
    }
}

/// Temporary FASTA inputs: several queries (one of them invalid) against several
/// subjects, some of which hold more than one HSP.
struct Inputs {
    query: PathBuf,
    subject: PathBuf,
}

impl Inputs {
    fn new() -> Self {
        let concatenate = |name: &str, parts: &[&str]| {
            let path = temp_path(&format!("tblastn_{name}"));
            let mut bytes = Vec::new();
            for part in parts {
                bytes.extend(std::fs::read(repository(part)).expect("fixture"));
            }
            std::fs::write(&path, bytes).expect("write fixture");
            path
        };
        Self {
            query: concatenate(
                "query.faa",
                &[
                    "docs/evidence/tlosan_stage_c/multi_query_20260924/query.faa",
                    "docs/evidence/tlosan_stage_c/multi_hsp_20260924/query.faa",
                ],
            ),
            subject: concatenate(
                "subject.fna",
                &[
                    "docs/evidence/tlosan_stage_c/lowercase_20260923/subjects.fna",
                    "docs/evidence/tlosan_stage_c/multi_query_20260924/subjects.fna",
                    "docs/evidence/tlosan_stage_c/multi_hsp_20260924/subjects.fna",
                    "docs/evidence/tlosan_stage_d/all_codes_20260925/fixtures/code1.fna",
                ],
            ),
        }
    }

    fn names(&self) -> (String, String) {
        (
            self.query.display().to_string(),
            self.subject.display().to_string(),
        )
    }

    fn run(&self, formats: &[&str], extra: &[&str], observe: bool) -> Run {
        let (query_name, subject_name) = self.names();
        run(
            &self.query,
            &self.subject,
            (&query_name, &subject_name),
            formats,
            extra,
            observe,
        )
    }
}

impl Drop for Inputs {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.query);
        let _ = std::fs::remove_file(&self.subject);
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:289-301
// This is the engine half of the test of the same name in `LOSAT/tests/run_local_tblastn.rs`,
// which compares every format with the CLI run of that format through `losat::api`. Here the
// reference is the same entry in process: a search that requests every format together, with the
// hit records and the observer, writes for each format the bytes of the search of that format
// alone without them, and the observer and the hit records change neither the reports nor the
// warnings.
#[test]
fn every_format_of_one_search_matches_the_cli_run_of_that_format() {
    let inputs = Inputs::new();
    let mut hit_counts = Vec::new();
    for extra in [&[][..], &["-max_target_seqs", "1"][..]] {
        let together = inputs.run(&FORMATS, extra, true);
        assert!(!together.hits.is_empty(), "the fixture must produce hits");
        hit_counts.push(together.hits.len());
        for (index, outfmt) in FORMATS.iter().enumerate() {
            let alone = inputs.run(&[outfmt], extra, false);
            assert!(
                together.outputs[index] == alone.outputs[0],
                "run_local outfmt {outfmt} {extra:?}"
            );
            // The warnings go with the first format (outfmt 0 here); the formats that write no
            // query result warnings have none of the query warnings alone either.
            if !matches!(*outfmt, "5" | "8" | "9" | "11" | "12" | "15" | "16") {
                assert_eq!(
                    together.diagnostics, alone.diagnostics,
                    "warnings of {} formats equal those of the single-format run, outfmt {outfmt} {extra:?}",
                    FORMATS.len()
                );
            }
        }
    }
    assert!(
        hit_counts[1] < hit_counts[0],
        "-max_target_seqs 1 must drop subjects of this fixture: {hit_counts:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3971-3980
#[test]
fn observer_ranges_are_exact_rows_and_sections_of_the_same_hsp() {
    let inputs = Inputs::new();
    for extra in [&[][..], &["-max_target_seqs", "1"][..]] {
        let result = inputs.run(&FORMATS, extra, true);
        assert_observer_ranges(&result, [0, 1, 2], &format!("tblastn {extra:?}"));
        // One row per HSP in the custom tabular report too (outfmt 10, no comment lines).
        assert_eq!(
            assert_tabular_ranges(&result, 10, None, "tblastn outfmt 10"),
            result.hits.len()
        );
        // A translated HSP section ends with the blank line of x_DisplayAlnvecInfo.
        for &(hsp, start, end) in &result.ranges[0] {
            assert!(
                result.outputs[0][start..end].ends_with(b"\n\n"),
                "section {hsp} {extra:?}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2657-2660
#[test]
fn unsupported_formats_fail_before_searching() {
    let inputs = Inputs::new();
    let queries = queries(&inputs.query);
    let subjects = subjects(&inputs.subject);
    let (query_name, subject_name) = inputs.names();
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2845-2851: a custom specification of outfmt 0 is ignored, so
    // "0 qseqid" is outfmt 0. A delimiter that a field separates its entries with is NCBI's
    // error (blast_args.cpp:2753-2792, `s_ValidateCustomDelim`). SAM (17) is BLASTN's alone (TBLASTN
    // writes 1 to 4 since line RG T3b).
    for outfmt in ["17", "6 delim=; qseqid staxids"] {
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
        let args = tblastn_args(&query_name, &subject_name, &[]);
        let result = run_local_tblastn(
            args,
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
    let queries = queries(&inputs.query);
    let subjects = subjects(&inputs.subject);
    let (query_name, subject_name) = inputs.names();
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
        let result = run_local_tblastn(
            tblastn_args(&query_name, &subject_name, extra),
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

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:219-312 (x_CleanAndCompress) and
// 4066 (`NStr::HtmlDecode`): NCBI reads past the end of the title `, ,` (and crashes when
// such a subject has hits) and decodes `&amp;` in outfmt 0; the tabular formats print
// only the ids. LOSAT writes the title `, ` stopped at the end of the string (approved
// exception 2 of PD-LOSAT-NCBI-DEFECTS) and the decoded title (`report/defline.rs`).
#[test]
fn outfmt0_titles_are_written_as_ncbi_makes_them() {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock")
        .as_nanos();
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat_tblastn_titles_{}_{nanos}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).expect("temp dir");
    let query = dir.join("query.faa");
    std::fs::write(&query, ">pep\nWCDMTMSVIQVGGQFKPRTASAYFPYCISLCGKNQIVEHV\n").expect("query");
    let many = std::fs::read_to_string(repository(
        "LOSAT/tests/fasta/outfmt0/tblastx_many_subject.fasta",
    ))
    .expect("subject fixture");
    let sequence: String = many
        .lines()
        .skip(1)
        .take_while(|line| !line.starts_with('>'))
        .collect();
    let queries = queries(&query);
    for (defline, heading) in [
        (", ,", "\n> , \n"),
        ("s &amp; t", "\n> s & t\n"),
        ("R&D; x", "\n> R&D; x\n"),
    ] {
        let subject = dir.join("subject.fna");
        std::fs::write(&subject, format!(">{defline}\n{sequence}\n")).expect("subject");
        let subjects = subjects(&subject);
        for outfmt in FORMATS {
            let (mut report, mut diagnostics) = (Vec::new(), Vec::new());
            let mut outputs =
                ReportOutputs::single(outfmt, OutputSink::Writer(&mut report), &mut diagnostics);
            let result = run_local_tblastn(
                tblastn_args("q", "s", &[]),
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
    let _ = std::fs::remove_dir_all(&dir);
}

// The hit records that the library API and the Web adapter hand out show the query row's masks
// (`-lcase_masking`) in lower case, as outfmt 0 writes the row (`stage_e_report::query_row_masks`,
// `x_OutputSeq`); the subject row, a translation, shows none. The rows are those that the release
// before T4a1 (1ede53b7b) shows in outfmt 0 for the same search.
#[test]
fn hit_records_keep_the_query_masks_in_lower_case() {
    let shown = "MKTAYIAKQRQISFVKSHFSrqleerLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGE";
    // The protein's codons, frame +1.
    let nucleotides =
        "ATGAAAACCGCTTACATCGCTAAACAGCGTCAGATCTCTTTCGTTAAATCTCACTTCTCTCGTCAGCTGGAAGAACGTCTGG\
        GTCTGATCGAAGTTCAGGCTCCGATCCTGTCTCGTGTTGGTGACGGTACCCAGGACAACCTGTCTGGTGCTGAAAAAGCTGTTCAGGTTA\
        AAGTTAAAGCTCTGCCGGACGCTCAGTTCGAAGTTGTTCACTCTCTGGCTAAATGGAAACGTCAGACCCTGGGTCAGCACGACTTCTCTG\
        CTGGTGAA";
    let query = TempFasta::new("tblastn_lcase_query.faa", &[("q1", shown.as_bytes())]);
    let subject = TempFasta::new(
        "tblastn_lcase_subject.fna",
        &[("s1", nucleotides.as_bytes())],
    );
    let run = run(
        &query.0,
        &subject.0,
        ("q", "s"),
        &["0"],
        &["-lcase_masking", "-seg", "no"],
        true,
    );
    let whole = run
        .hits
        .iter()
        .find(|hit| (hit.hit.q_start, hit.hit.q_end) == (1, 90))
        .expect("the HSP of the whole query");
    assert_eq!(whole.query_seq.as_deref(), Some(shown));
    assert_eq!(
        whole.subject_seq.as_deref(),
        Some(shown.to_ascii_uppercase().as_str())
    );
    // An HSP after the mask shows none.
    for hit in run.hits.iter().filter(|hit| hit.hit.q_start > 26) {
        let row = hit.query_seq.as_deref().expect("a query row");
        assert!(
            !row.bytes().any(|letter| letter.is_ascii_lowercase()),
            "{row}"
        );
    }
    let report = String::from_utf8(run.outputs[0].clone()).expect("UTF-8 report");
    assert!(
        report.contains(
            "Query  1    MKTAYIAKQRQISFVKSHFSrqleerLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVK  60\n"
        ),
        "{report}"
    );
}

// PSI-TBLASTN's refusal of the archive (`tblastn::in_pssm::check_limits`, item PS15b of line PS)
// is a refusal of that format's report: it fails the call where the archive's refusal does (the
// command line's one format, the library's reports), and the archive alone where it fails alone
// (LOSAT Web's archive of a run whose argv does not ask for it, line WUX W1a-6), with the other
// formats written as their run without it writes them and no error archive.
#[test]
fn pssm_archive_refusal_fails_the_archive_alone() {
    let pssm = repository("LOSAT/tests/fixtures/pssm/q1b_gi.asn");
    let subjects = subjects(&repository("LOSAT/tests/fasta/psiblast/q1b_gi_nt.fna"));
    let args = || {
        let argv = [
            "losat",
            "tblastn",
            "-in_pssm",
            pssm.to_str().expect("UTF-8 path"),
            "-subject",
            "q1b_gi_nt.fna",
        ];
        match try_parse_from(argv).expect("tblastn argv").command {
            Commands::Tblastn(args) => args,
            _ => unreachable!("tblastn subcommand"),
        }
    };
    let search = |outputs: &mut ReportOutputs<'_>| {
        run_local_tblastn(
            args(),
            &[],
            &crate::api::QueryEnd::Input,
            &subjects,
            outputs,
        )
    };
    let without = run_formats(&["6"], false, search);
    assert!(!without.outputs[0].is_empty());
    let refusal = "output format 11 with -in_pssm is not supported by LOSAT's TBLASTN";
    for alone in [true, false] {
        let (mut six, mut archive, mut diagnostics) = (Vec::new(), Vec::new(), Vec::new());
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
                    outfmt: b"11",
                    sink: OutputSink::Writer(&mut archive),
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
        let result = search(&mut outputs);
        if alone {
            result.expect("the archive fails alone");
            let error = outputs.formats[1]
                .refusal
                .take_refused()
                .expect("the archive refused");
            assert!(format!("{error:#}").contains(refusal), "{error:#}");
            assert!(outputs.formats[0].refusal.take_refused().is_none());
            drop(outputs);
            assert_eq!(six, without.outputs[0]);
            assert_eq!(diagnostics, without.diagnostics);
            assert!(archive.is_empty(), "{} archive bytes", archive.len());
        } else {
            let error = result.expect_err("the archive fails the call");
            assert!(format!("{error:#}").contains(refusal), "{error:#}");
            drop(outputs);
            assert!(six.is_empty() && archive.is_empty());
        }
    }
}

// A query of a later query batch that finds a database sequence by the Seq-id of an earlier
// batch's query under `-parse_deflines`: lcl|kco1, padded past TBLASTN's query batch of 20000
// letters, fills the first batch alone and has no hit (its letters are lcl|qa's reversed), and
// lcl|qa of the second batch finds the database sequence lcl|kco1. NCBI BLAST+ 2.17.0 writes the
// database sequence in outfmt 0 and 6 alone, whose scope holds one batch ("kc12c own_lcl
// subject", `Length=360`), and lcl|kco1's record in outfmt 5 (`Hit_def` "q first", `Hit_len`
// 20160), which LOSAT's TBLASTN refuses alone (`FoundWriters::writes_one`). Beside outfmt 5 the
// other formats refuse the find too, until each format writes with its own scope
// (`QueryScopes::with_batch_starts` in `tblastn_app::tblastn_query_scopes`; line RG item X7-2h
// step 6a, lead answer L17; review RV2H-1 B2-2).
#[test]
fn a_find_of_an_earlier_batchs_query_seq_id_beside_outfmt_5_refuses_the_other_format() {
    let fasta = super::support::with_padded_first_record(
        "tests/db_search/x76/qnp_batch_rev.faa",
        b'X',
        20_000,
    );
    let query = fasta.0.display().to_string();
    let argv = [
        "losat",
        "tblastn",
        "-query",
        &query,
        "-db",
        "tests/db_search/kb12c/kcn",
        "-parse_deflines",
        "-evalue",
        "1e-10",
    ];
    for formats in [["5", "6"], ["0", "5"]] {
        super::support::assert_refused_beside_refused_outfmt_5(
            &argv,
            &formats,
            "the id of an earlier query batch's query read with -parse_deflines: NCBI BLAST+ \
             keeps the run's scope, which holds that query, only for outfmt 5, and shows the \
             sequence itself in the formats whose scope holds one batch",
        );
    }
}

// Line RG-XT item X7-2h step 5 (lead answer L12): the query lcl|kco1 finds the `-subject` record
// lcl|kco1 by its own id, which the remap's mapper of TBLASTN takes for one sequence
// (`query_batch::SubjectFinds::resolve`, rule 1; NCBI BLAST+ 2.17.0 exits 255 with its
// `eBadAlignment` in every format). Every format refuses it alone, and the refusal is the run's:
// a call whose formats fail alone (`FormatRefusal::FailsAlone`, LOSAT Web's setting) fails with the
// error of each format alone at its first batch (`QueryBatches::resolve_run_finds`), as a call
// whose formats fail the call, and no format writes or fails alone.
#[test]
fn a_subject_find_that_no_writer_makes_fails_the_call_under_fails_alone_too() {
    let (query, subject) = (
        "tests/db_search/x76/qpp_own_lcl_1.faa",
        "tests/db_search/x76/kcn.fa",
    );
    let extra = ["-evalue", "1e-10", "-parse_deflines"];
    let path = |name: &str| Path::new(env!("CARGO_MANIFEST_DIR")).join(name);
    // The records with the ids of their reading, which the finds need.
    let read = crate::api::input::read_search_inputs(
        crate::api::Program::Tblastn,
        &Commands::Tblastn(tblastn_args(query, subject, &extra)),
        Some(crate::api::input::RecordFiles::default()),
        true,
        &std::fs::read(path(query)).expect("query"),
        &std::fs::read(path(subject)).expect("subject"),
    )
    .map_err(|error| crate::api::Error::from(error).to_string())
    .expect("inputs");
    // The call of `formats`: its error, its sinks and which formats failed alone.
    let call = |formats: &[&str], fails_alone: bool| {
        let mut sinks = vec![Vec::new(); formats.len()];
        let mut diagnostics = Vec::new();
        let (result, refused) = {
            let mut outputs = ReportOutputs {
                other_outfmts: &[],
                html_posts: None,
                formats: formats
                    .iter()
                    .zip(sinks.iter_mut())
                    .map(|(outfmt, sink)| FormatOutput {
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
            let mut args = tblastn_args(query, subject, &extra);
            args.id_scope = read.id_scope.clone();
            let result = run_local_tblastn(
                args,
                &read.query,
                &crate::api::QueryEnd::Input,
                &read.subject,
                &mut outputs,
            );
            let refused: Vec<bool> = outputs
                .formats
                .iter()
                .map(|format| format.refusal.refused())
                .collect();
            (result.map_err(|error| error.to_string()), refused)
        };
        (result, sinks, refused)
    };
    let formats = ["6", "18"];
    let alone: Vec<String> = formats
        .iter()
        .map(|outfmt| {
            call(&[*outfmt], false)
                .0
                .expect_err("each format refuses the find alone")
        })
        .collect();
    assert_eq!(alone[0], alone[1]);
    assert!(alone[0].contains("lcl|kco1"), "{}", alone[0]);
    for fails_alone in [false, true] {
        let (result, sinks, refused) = call(&formats, fails_alone);
        assert_eq!(result.err().as_deref(), Some(alone[0].as_str()));
        assert!(sinks.iter().all(Vec::is_empty));
        assert!(refused.iter().all(|refused| !refused));
    }
}

// BLASTX's test of this name (review RV2H-1 F1 of line RG item X7-2h), for TBLASTN: the
// first record padded past its first query batch, as `BATCH_SIZE=1` splits row
// `db.x7.tn.q2x.b1.f5.reject`; `-evalue 0.01` leaves out the second query's own weak find of that
// sequence (E-value 1.4), which the table refuses in any batch.
#[test]
fn a_find_of_a_later_batchs_generated_query_id_beside_outfmt_5_leaves_each_format_as_alone() {
    assert_later_batch_find_as_alone(
        "tblastn",
        ("tests/db_search/x7r/tn2.fa", b'X', 20_000),
        &["-db", "tests/db_search/x7r/nq2t", "-evalue", "0.01"],
        "6",
    );
}

// The refusals of outfmt 0 to 4 that TBLASTN's writers make for a `-db` call
// (`stage_e_report::render`) are each format's (line RG item X7-2h, review RV2H-1 A-F5): a query
// whose own record is a reported database sequence, whose query-anchored section's merge NCBI
// BLAST+ 2.17.0 ends with an exception, which LOSAT writes too (rows db.x73.tbn.own_ref.mp1d.*),
// fails outfmt 1 and 3 alone, and outfmt 0 and 8 write it. A second query
// found for a database sequence whose lookup by its id would throw (rows db.x73.tbn.thr.*) is that
// sequence's record in NCBI's scope, so nothing looks the id up, and each format of the call writes
// as alone. (The tables refuse the first of the two cases.) The query lcl|kcz2 hits gi|91008|lcl|kcd8, whose display id NCBI's scope finds as the
// record lcl|kcd8 that `-query_loc` skips: outfmt 0 writes that record's title (rows
// db.x73.tn.disp.skip.ql.*), so no format refuses. The other formats of a call write as their
// command lines alone (LOSAT Web's outfmt 0 beside the argv's 6), in the engine's own call and in
// the library's, which gives a format that ends or refuses its run alone.
#[test]
fn a_pairwise_format_that_refuses_a_database_sequence_alone_leaves_the_others_as_alone() {
    let own = [
        "losat",
        "tblastn",
        "-db",
        "tests/db_search/kb12c/kcn",
        "-query",
        "tests/db_search/kb12c/qnp_own_ref_1.faa",
        "-evalue",
        "1e-10",
        "-parse_deflines",
    ];
    assert_formats_as_alone(
        &own,
        &[("8", false), ("1", true), ("0", false), ("3", true)],
    );
    super::support::assert_owned_formats_as_alone(
        &own,
        &[
            ("11", false),
            ("1", true),
            ("0", false),
            ("3", true),
            ("8", false),
        ],
    );
    let throws = [
        "losat",
        "tblastn",
        "-db",
        "tests/db_search/t5/npig1",
        "-query",
        "tests/db_search/kbx73/thr_qy.faa",
        "-evalue",
        "1e-5",
        "-parse_deflines",
    ];
    let formats = [("8", false), ("0", false), ("3", false)];
    assert_formats_as_alone(&throws, &formats);
    super::support::assert_owned_formats_as_alone(&throws, &formats);
    let skipped = [
        "losat",
        "tblastn",
        "-db",
        "tests/db_search/kb12c/kcn",
        "-query",
        "tests/db_search/kb12c/qpp_skip_1.faa",
        "-evalue",
        "1e-10",
        "-parse_deflines",
        "-query_loc",
        "11-120",
    ];
    assert_formats_as_alone(&skipped, &[("6", false), ("0", false), ("7", false)]);
}

// TBLASTN: a call whose formats all failed alone ends the run (`assert_all_failed_call_ends_run`;
// line RG item X7-2h PR 1, F7h): LOSAT Web's call of outfmt 0 alone holds 0's refusal of the
// first query batch instead of the second batch's prefetch error.
#[test]
fn a_call_whose_formats_all_failed_alone_ends_the_run() {
    assert_all_failed_call_ends_run("tblastn", (b'X', 20_000));
}

// TBLASTN: a call whose formats all failed alone at the `-db` list's sums check ends there, before
// the search (`assert_all_failed_at_the_sums_check_ends_there`; line RG item X7-2h PR 1, docs check
// FC2H-7 3).
#[test]
fn a_call_whose_formats_all_failed_at_the_sums_check_ends_there() {
    super::support::assert_all_failed_at_the_sums_check_ends_there("tblastn");
}

// TBLASTN: a call whose formats all failed alone at a query batch's `-parse_deflines` check of its
// found queries ends there, before the batch's prefetch
// (`assert_all_failed_at_the_found_check_ends_there`; line RG item X7-2h PR 1, review RV2H-2 N1).
#[test]
fn a_call_whose_formats_all_failed_at_a_found_check_ends_before_its_prefetch() {
    super::support::assert_all_failed_at_the_found_check_ends_there("tblastn");
}

// TBLASTN: a call whose formats all failed alone at the `-subject` records' finds of its first
// query batch (`QueryBatches::resolve_run_finds`: outfmt 0 of a record found by its display id,
// row `db.x76.tblastn.disp.p1.f0.reject`) ends there, before the batch's search strategy request
// and search, after the batch's reader messages, as the format's run alone
// (`assert_all_failed_at_the_subject_finds_ends_there`; line RG item X7-2h PR 1, audit of the
// `-subject` finds checks).
#[test]
fn a_call_whose_formats_all_failed_at_the_subject_finds_ends_there() {
    super::support::assert_all_failed_at_the_subject_finds_ends_there(
        "tblastn",
        "tests/db_search/x76/qnp_disp_1.faa",
        (b'X', 20_000),
        ("0", &[]),
    );
}

// TBLASTN: a call whose formats all failed alone at the check of its first query batch's reported
// pairs with a `-subject` record found as a query (`SubjectFound::check`, after the search: the
// tabular report with comment lines, outfmt 7, of a record found weakly as the query, row
// `db.x76.tblastn.weak_pir.p1.f7.reject`) ends there: the run stops at the batch and searches no
// later batch, as the format's run alone, with the batch's reader messages
// (`assert_all_failed_at_the_subject_finds_ends_there`; line RG item X7-2h PR 1, audit of the
// `-subject` finds checks).
#[test]
fn a_call_whose_formats_all_failed_at_the_reported_subject_finds_ends_there() {
    super::support::assert_all_failed_at_the_subject_finds_ends_there(
        "tblastn",
        "tests/db_search/x76/qnp_weak_pir_1.faa",
        (b'X', 20_000),
        ("7", &[]),
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
// A subject whose Seq-align id finds another database sequence's record in some query batches only
// (line DBID hlb step 2e-1, rows `db.hlb.tn.o2.*`): `BATCH_SIZE=1` and `PRE_FETCH_SEQS_LIMIT=1`,
// pq_12 on xnN vnN, where the batch of qp1 loads xnN's record by vnN's Seq-align id and the batch of
// qp2 vnN's own. NCBI's formatter empties its scope after each query batch, so the tables of each
// query write the record that its batch loaded: the default and a custom table (ids, titles and
// length) write NCBI BLAST+ 2.17.0's bytes (the rows' frozen outputs), where LOSAT refused the run
// before. A table that reads the subject's taxonomy is still refused by name: its taxids and names
// are the rank's, not the batch's (`tblastn::database::refuse_scoped_records`).
#[test]
fn tblastn_tables_write_each_query_batchs_record_of_a_subject() {
    let test = "tblastn_tables_write_each_query_batchs_record_of_a_subject";
    let vars = [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let argv = [
        "losat",
        "tblastn",
        "-query",
        "tests/db_search/multidb/pq_12.faa",
        "-db",
        "tests/db_search/multidb/xnN tests/db_search/multidb/vnN",
    ];
    for (outfmt, row) in [
        ("6", "db.hlb.tn.o2.q12.6"),
        (
            "6 qseqid sseqid sallseqid slen stitle pident",
            "db.hlb.tn.o2.q12.c6",
        ),
    ] {
        let (result, outputs, _) = super::support::search_refusing(&argv, &[(outfmt, false)]);
        result.unwrap_or_else(|error| panic!("outfmt {outfmt}: {error}"));
        let frozen = std::fs::read(format!("tests/fixtures/db_search/{row}.out")).expect(row);
        assert_eq!(
            String::from_utf8_lossy(&outputs[0]),
            String::from_utf8_lossy(&frozen),
            "outfmt {outfmt} (row {row})"
        );
    }
    let refused = super::support::search_refusing(&argv, &[("6 qseqid sseqid staxids", false)])
        .0
        .expect_err("a table with the subject's taxids");
    assert!(
        refused.contains("for which the reports of some query batches only write the record"),
        "{refused}"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
// Outfmt 5, whose formatter keeps one scope for the run, beside a table, whose formatter empties
// its scope after each query batch, on the same databases (line DBID hlb step 2e-1): where the two
// scopes give a subject different records (pq_12: the run's scope holds qp1's load at qp2's batch;
// pq_21: it holds the subject's own record at qp1's), the shared search refuses the call by name
// (`tblastn::database::refuse_scopes_apart`; it wrote the run's scope's record in the table before)
// and the library writes each format's run alone, the NCBI BLAST+ 2.17.0 bytes of the rows
// `db.hlb.tn.o2.q12.*` and `.q21.6`. Where the scopes agree (pq_11: every batch loads the same
// record), the one search writes both formats.
#[test]
fn tblastn_outfmt_5_beside_a_table_writes_each_formats_own_scope() {
    let test = "tblastn_outfmt_5_beside_a_table_writes_each_formats_own_scope";
    let vars = [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let database = "tests/db_search/multidb/xnN tests/db_search/multidb/vnN";
    for (query, apart) in [("pq_12", true), ("pq_21", true), ("pq_11", false)] {
        let query = format!("tests/db_search/multidb/{query}.faa");
        let argv = ["losat", "tblastn", "-query", &query, "-db", database];
        for formats in [["5", "6"], ["6", "5"], ["5", "7"]] {
            let formats = formats.map(|outfmt| (outfmt, false));
            super::support::assert_owned_formats_as_alone(&argv, &formats);
            let refused = super::support::search_refusing(&argv, &formats).0.err();
            assert_eq!(refused.is_some(), apart, "{query} {formats:?}: {refused:?}");
            assert!(
                refused.is_none_or(|refused| refused
                    .contains("for which outfmt 5 and another format of the call may write")),
                "{query} {formats:?}"
            );
        }
        // A table of other fields; outfmt 18 and a table with a taxonomy field, whose own runs
        // are refused where the batches' records differ, fail with that refusal.
        for (outfmt, refuses) in [
            ("6 qseqid sseqid sallseqid slen stitle pident", false),
            ("18", apart),
            ("6 qseqid sseqid staxids", apart),
        ] {
            let formats = [("5", false), (outfmt, refuses)];
            super::support::assert_owned_formats_as_alone(&argv, &formats);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
// The library's records of the same split
// (`tblastn_tables_write_each_query_batchs_record_of_a_subject`; line DBID hlb step 2e-1, review
// rv2e1 N6): each HSP record gives the id and length that its row of the table writes, and each
// hit the title, so a pair whose query's batch alone writes a holder's record for the subject
// (qp1's pair with vnN) is one record, the holder's (`FormatObserver::found_subjects`,
// `ShownSubjects::scoped_subjects`), not the holder's length with the id and title of the record
// in the subject's place.
#[test]
fn tblastn_library_records_of_a_query_batchs_holder_are_the_holders() {
    let test = "tblastn_library_records_of_a_query_batchs_holder_are_the_holders";
    let vars = [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let query_name = "tests/db_search/multidb/pq_12.faa";
    let database = "tests/db_search/multidb/xnN tests/db_search/multidb/vnN";
    let outfmt = "6 qseqid saccver slen stitle";
    let search = crate::api::validate(crate::api::Program::Tblastn, &[]).unwrap();
    let query = std::fs::read(query_name).unwrap();
    let (records, _) = crate::api::read_inputs(&search, &query, b"").unwrap();
    let outcome = crate::api::run_collect(
        &search,
        crate::api::Inputs::database(&records, database),
        &[outfmt],
    )
    .unwrap();
    let table = String::from_utf8(outcome.reports[0].bytes.clone()).unwrap();
    let rows: Vec<Vec<&str>> = table
        .lines()
        .map(|line| line.split('\t').collect())
        .collect();
    assert!(
        rows.iter()
            .any(|row| row[0] == "qp1" && row[3] == "xtitle holder with the letters of qp1"),
        "the split writes the holder's record in qp1's batch: {table}"
    );
    // Each HSP record's query, subject id and length, as the rows write them (one row per HSP).
    let mut written: Vec<(String, String, usize)> = rows
        .iter()
        .map(|row| {
            (
                row[0].to_owned(),
                row[1].to_owned(),
                row[2].parse().unwrap(),
            )
        })
        .collect();
    let mut recorded: Vec<(String, String, usize)> = outcome
        .hsps
        .iter()
        .map(|hsp| {
            (
                hsp.query_id.to_string_lossy().into_owned(),
                hsp.subject_id.to_string_lossy().into_owned(),
                hsp.subject_length,
            )
        })
        .collect();
    written.sort();
    recorded.sort();
    assert_eq!(
        recorded, written,
        "the HSP records' ids and lengths: {table}"
    );
    // Each hit's title (`Hit::subject_title`: the title after its first word), as the rows'
    // `stitle`.
    let argv = ["losat", "tblastn", "-query", query_name, "-db", database];
    let called = super::support::search_called(&argv, &[(outfmt, false)], true, None, None);
    called.result.unwrap();
    let mut titles: Vec<Option<String>> = called
        .hit_records
        .iter()
        .map(|hit| hit.subject_title.clone())
        .collect();
    let mut stitles: Vec<Option<String>> = rows
        .iter()
        .map(|row| row[3].split_once(' ').map(|(_, rest)| rest.to_owned()))
        .collect();
    titles.sort();
    stitles.sort();
    assert_eq!(titles, stitles, "the hits' titles: {table}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452
// Each format's receiver holds what its command line's run alone writes beside the lines that the
// run of every format writes, the texts of its reads of the subjects too: the diagnostics without
// the first format's receiver, with a later format's receiver, are the lines of that format's run
// alone, as LOSAT Web counts them (stream 3; line WQA's walk F2, open point (ii), 2026-12-24).
// tblastn, q0 (`t5/hd_q0.faa`) hits nds's `gb|DUP00001.1|`, whose lookup reads ndo_same's copy, of
// a UTF8String title (the warning, at the batch's prefetch, which outfmt 6, 7, 0 and 5 make alike;
// rows `db.t5d.tblastn.dup.same.6` and `.pf0.6`, NCBI BLAST+ 2.17.0; tests/db_search/README.md,
// item T5d fix 3).
#[test]
fn a_later_formats_receiver_holds_the_texts_of_its_reads_as_its_run_alone() {
    let database = db_search_volumes(&["t5/ndo_same", "t5/nds"]);
    let argv = later_reads_argv(&database);
    for formats in [["6", "0"], ["0", "6"], ["0", "7"], ["5", "6"]] {
        assert_later_receivers_as_alone(&argv, &formats);
    }
}

/// tblastn's command line of q0 (`t5/hd_q0.faa`) on `database` with NCBI's rows' `-evalue 1e-5
/// -max_target_seqs 1` (`a_later_formats_receiver_holds_the_texts_of_its_reads_as_its_run_alone`).
fn later_reads_argv(database: &str) -> [&str; 10] {
    [
        "losat",
        "tblastn",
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
