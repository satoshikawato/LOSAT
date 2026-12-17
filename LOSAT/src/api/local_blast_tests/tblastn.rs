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
    assert_observer_ranges, assert_tabular_ranges, reader_records, run_formats, temp_path, Run,
    TempFasta,
};
use crate::algorithm::tblastn::TblastnArgs;
use crate::api::local_blast::{
    run_local_database_tblastn, run_local_tblastn, FormatOutput, OutputSink, ReportOutputs,
};
use crate::blastinput::fasta_reader::{FastaRecord, ReaderConfig};
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::cli::{try_parse_from, Cli, Commands};

#[path = "../../../tests/lib_child_support/mod.rs"]
mod lib_child_support;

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

// Line RG-XT item X7-2h step 5 (lead answer L12): the query lcl|kco1 finds the `-subject` record
// lcl|kco1 by its own id, which the remap's mapper of TBLASTN takes for one sequence
// (`query_batch::SubjectFinds::resolve`, rule 1; NCBI BLAST+ 2.17.0 exits 255 with its
// `eBadAlignment` in every format). Every format refuses it alone, and the refusal is the run's:
// a call whose formats fail alone (`FormatRefusal::FailsAlone`, LOSAT Web's setting) fails with the
// error of each format alone at its first batch (`QueryBatches::resolve_run_finds`), as a call
// whose formats fail the call, and no format writes or fails alone.
#[test]
fn a_subject_find_that_no_writer_makes_fails_the_call_under_fails_alone_too() {
    use crate::api::local_blast::FormatRefusal;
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
    .map_err(|error| error.to_string())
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

/// A library call of `tblastn -db tests/db_search/tchar/tc_pst_n` on `query` (under
/// `tests/db_search/tchar/`) writing `formats` (outfmt, `FailsAlone` if `true` else `FailsCall`).
fn tblastn_pst_call(
    query: &str,
    formats: &[(&str, bool)],
) -> super::database_refusal::DatabaseCall {
    use crate::api::local_blast::FormatRefusal;
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let query_rel = format!("tests/db_search/tchar/{query}");
    let query_bytes = std::fs::read(manifest.join(&query_rel)).expect("-query");
    let argv = [
        "losat",
        "tblastn",
        "-db",
        "tests/db_search/tchar/tc_pst_n",
        "-query",
        query_rel.as_str(),
        "-num_threads",
        "1",
    ];
    let command = try_parse_from(argv).expect("argv").command;
    let records = crate::api::input::read_search_inputs(
        crate::api::Program::Tblastn,
        &command,
        None,
        true,
        &query_bytes,
        &[],
    )
    .expect("records");
    let args = match command {
        Commands::Tblastn(args) => args,
        _ => unreachable!("tblastn command"),
    };
    let mut sinks: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
    let mut diagnostics: Vec<u8> = Vec::new();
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
    let result = run_local_database_tblastn(
        args,
        &records.query,
        &records.query_end,
        ApplicationSettings::default(),
        &mut outputs,
    );
    let refused: Vec<Option<String>> = outputs
        .formats
        .iter_mut()
        .map(|format| format.refusal.take_refused().map(|error| error.to_string()))
        .collect();
    drop(outputs);
    (
        result.map_err(|error| error.to_string()),
        sinks,
        refused,
        diagnostics,
    )
}

fn ncbi_pst_reference(file: &str) -> Vec<u8> {
    let raw = std::fs::read(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/unit/helpers/ncbi_reference_data")
            .join(file),
    )
    .expect("NCBI reference output");
    crate::wording::losat_output_bytes(&raw).into_owned()
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1146-1169
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// Line RG-XT item X7-2h PR 2, TTW: `tc_pst_n` has parsed Seq-ids and taxid 9606, with OID 0
// holding an empty first defline (`lcl|pst1`) and a second defline (`lcl|pst1b`) whose stored
// title holds 0xE9, and OID 2 (`lcl|pst3`) holding a clean empty defline. With an empty
// `taxdb.btd` (`btd_empty`, where NCBI BLAST+ 2.17.0 faults in `s_PreFetchSeqs` for outfmt 0, 6
// and 7, while outfmt 11 writes the archive and posts 803.7), each of the Web lists [6, 7, 11, 0],
// [11, 6, 7, 0] and [0, 6, 7, 11] judges every format and posts as its run alone.
#[test]
fn tblastn_formats_with_null_mapped_parsed_source_and_replaced_title_match_alone() {
    let test = "tblastn_formats_with_null_mapped_parsed_source_and_replaced_title_match_alone";
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/btd_empty");
    let taxdb = taxdb.display().to_string();
    let vars = [("BLASTDB", taxdb.as_str()), ("BATCH_SIZE", "1")];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let expected_posts = b"Error: (803.7) [tblastn] Blast-def-line-set.E.title\n\
        Bad char [0xE9] in string at byte 55\nfam\xe9one\n";
    for (query, expected_f11, zero_needle) in [
        (
            "tc_q1.faa",
            "tblastn_tc_pst_q1_btd_empty_f11.out",
            "stored title with a byte outside",
        ),
        (
            "tc_qpst.faa",
            "tblastn_tc_pst_qpst_b1_btd_empty_f11.out",
            "stored title with a byte outside",
        ),
        (
            "tc_qpstn.faa",
            "tblastn_tc_pst_qpstn_b1_btd_empty_f11.out",
            "reaches past the mapped end of the file (0 bytes)",
        ),
    ] {
        let expected_archive = ncbi_pst_reference(expected_f11);
        let call = |formats: &[(&str, bool)]| tblastn_pst_call(query, formats);
        let (res11, sinks11, _, posts11) = call(&[("11", false)]);
        assert_eq!(res11, Ok(()), "{query}: outfmt 11 alone");
        assert!(
            sinks11[0] == expected_archive,
            "{query}: outfmt 11 alone matches NCBI 2.17.0"
        );
        assert_eq!(
            posts11.as_slice(),
            expected_posts,
            "{query}: outfmt 11 alone posts"
        );
        for (fmt, needle) in [
            ("6", "stored title with a byte outside"),
            ("7", "stored title with a byte outside"),
            ("0", zero_needle),
        ] {
            let err = call(&[(fmt, false)]).0.expect_err("format refuses alone");
            assert!(err.contains(needle), "{query}: outfmt {fmt} alone: {err}");
        }
        for (formats, pos11) in [
            ([("6", true), ("7", true), ("11", false), ("0", true)], 2),
            ([("11", false), ("6", true), ("7", true), ("0", true)], 0),
            ([("0", true), ("6", true), ("7", true), ("11", false)], 3),
        ] {
            super::blastp::assert_call_formats_as_alone(call, &formats);
            let (_, sinks, _, posts) = call(&formats);
            assert!(
                sinks[pos11] == expected_archive,
                "{query} {formats:?}: outfmt 11 bytes"
            );
            assert_eq!(
                posts.as_slice(),
                expected_posts,
                "{query} {formats:?}: posts match outfmt 11 alone"
            );
            let all_alone = formats.map(|(outfmt, _)| (outfmt, true));
            let (result, sinks_all, refused_all, posts_all) = call(&all_alone);
            assert_eq!(result, Ok(()), "{query} {all_alone:?}");
            assert!(
                sinks_all[pos11] == expected_archive,
                "{query} {all_alone:?}: outfmt 11 bytes"
            );
            assert_eq!(refused_all[pos11], None, "{query} {all_alone:?}");
            assert_eq!(
                posts_all.as_slice(),
                expected_posts,
                "{query} {all_alone:?}: posts"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
// Line RG-XT item X7-2h PR 2, TTW (`held_batch`): with `BATCH_SIZE=1` and `bad_magic`, query 2 of
// `tc_qpsth.faa` (`lcl|Query_2`) reports OID 1 (`lcl|Query_2`, a held generated-id refusal for
// formats that read the Bioseq) and OID 0 (`lcl|pst1`, taxid 9606, second defline holding 0xE9).
// Outfmt 8 and 11 write NCBI 2.17.0's bytes and 803.7 post; `[8, 6]`, `[6, 8]` and the Web lists
// match each format's run alone in result, bytes, errors and posts.
#[test]
fn tblastn_held_batch_with_replaced_parsed_title_matches_each_format_alone() {
    let test = "tblastn_held_batch_with_replaced_parsed_title_matches_each_format_alone";
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/bad_magic");
    let taxdb = taxdb.display().to_string();
    let vars = [("BLASTDB", taxdb.as_str()), ("BATCH_SIZE", "1")];
    if !lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let expected_posts = b"Error: (803.7) [tblastn] Blast-def-line-set.E.title\n\
        Bad char [0xE9] in string at byte 55\nfam\xe9one\n";
    let expected_f8 = ncbi_pst_reference("tblastn_tc_pst_qpsth_b1_bad_magic_f8.out");
    let expected_f11 = ncbi_pst_reference("tblastn_tc_pst_qpsth_b1_bad_magic_f11.out");
    let call = |formats: &[(&str, bool)]| tblastn_pst_call("tc_qpsth.faa", formats);
    let (res8, sinks8, _, posts8) = call(&[("8", false)]);
    assert_eq!(res8, Ok(()), "outfmt 8 alone");
    assert!(
        sinks8[0] == expected_f8,
        "outfmt 8 alone matches NCBI 2.17.0"
    );
    assert_eq!(posts8.as_slice(), expected_posts, "outfmt 8 alone posts");
    let (res11, sinks11, _, posts11) = call(&[("11", false)]);
    assert_eq!(res11, Ok(()), "outfmt 11 alone");
    assert!(
        sinks11[0] == expected_f11,
        "outfmt 11 alone matches NCBI 2.17.0"
    );
    assert_eq!(posts11.as_slice(), expected_posts, "outfmt 11 alone posts");
    let expected_posts6 = [expected_posts.as_slice(), expected_posts.as_slice()].concat();
    let (res6, _, _, posts6) = call(&[("6", false)]);
    let err6 = res6.expect_err("outfmt 6 alone refuses lcl|Query_2");
    assert!(
        err6.contains("has the Seq-id lcl|Query_2"),
        "outfmt 6: {err6}"
    );
    assert_eq!(posts6, expected_posts6, "outfmt 6 alone posts");
    for (formats, expected_fail_posts) in [
        ([("8", false), ("6", true)], expected_posts.as_slice()),
        ([("6", true), ("8", false)], expected_posts6.as_slice()),
    ] {
        super::blastp::assert_call_formats_as_alone(call, &formats);
        let (_, _, _, posts) = call(&formats);
        assert_eq!(
            posts.as_slice(),
            expected_posts,
            "{formats:?}: posts match outfmt 8 alone"
        );
        let fails_call = formats.map(|(outfmt, _)| (outfmt, false));
        let (res, _, _, fail_posts) = call(&fails_call);
        assert_eq!(res, Err(err6.clone()), "{fails_call:?}");
        assert_eq!(
            fail_posts.as_slice(),
            expected_fail_posts,
            "{fails_call:?}: posts match the first format's reads before the held refusal"
        );
    }
    for formats in [
        [("6", true), ("7", true), ("11", false), ("0", true)],
        [("11", false), ("6", true), ("7", true), ("0", true)],
        [("0", true), ("6", true), ("7", true), ("11", false)],
    ] {
        super::blastp::assert_call_formats_as_alone(call, &formats);
        let (_, _, _, posts) = call(&formats);
        assert_eq!(
            posts.as_slice(),
            expected_posts,
            "{formats:?}: posts match outfmt 11 alone"
        );
    }
}
