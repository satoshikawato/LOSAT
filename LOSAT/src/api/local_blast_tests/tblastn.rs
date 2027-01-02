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
    assert_formats_as_alone, assert_later_receivers_as_alone, assert_observer_ranges,
    assert_pairwise_title, assert_receivers_as_alone, assert_rows_show_their_records,
    assert_tabular_ranges, database_own_records, db_search_volumes, fasta_own_records,
    fixture_letters, reader_records, run_formats, temp_path, OwnRecord, Run, TempFasta, KCN,
};
use crate::algorithm::tblastn::TblastnArgs;
use crate::api::local_blast::{
    run_local_tblastn, FormatOutput, FormatRefusal, OutputSink, ReportOutputs,
};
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
// a caller of `run_local` (or `search_database`, before it opens the database) that sets one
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
                super::support::search_database_alone(
                    crate::cli::Commands::Tblastn(args),
                    &queries(&query),
                    &crate::api::QueryEnd::Input,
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

// A hit whose Seq-id is a query's: of an earlier query batch (lcl|kco1, padded past TBLASTN's batch, whose
// letters are lcl|qa's reversed; NCBI BLAST+ 2.17.0's outfmt 5, whose scope holds the run's queries, fails
// there), of the batch that reports it (ref|NM_912002.1|), one of the sequence's ids (gi|91008|lcl|kcd8 for the
// record lcl|kcd8 that `-query_loc` skips, whose title NCBI's outfmt 0 writes) and, for a `-subject` record, the
// query's own (lcl|kco1, where NCBI stops in every format). LOSAT writes the hit in every format,
// each format of a call as its command line alone.
#[test]
fn a_hit_with_a_querys_seq_id_is_itself_in_every_format() {
    let earlier = super::support::with_padded_first_record(
        "tests/db_search/x76/qnp_batch_rev.faa",
        b'X',
        20_000,
    );
    let earlier = earlier.0.display().to_string();
    let database = ["-db", "tests/db_search/kb12c/kcn"];
    for (query, subjects, range, id, title) in [
        (
            earlier.as_str(),
            database,
            &[][..],
            "lcl|kco1",
            "\nkco1 kc12c own_lcl subject ",
        ),
        (
            "tests/db_search/kb12c/qnp_own_ref_1.faa",
            database,
            &[],
            "ref|NM_912002.1|",
            "\nNM_912002.1 kc12c own_ref subject ",
        ),
        (
            "tests/db_search/kb12c/qpp_skip_1.faa",
            database,
            &["-query_loc", "11-120"],
            "gi|91008|lcl|kcd8",
            "\nkcd8 kc12c disp subject ",
        ),
        (
            "tests/db_search/x76/qpp_own_lcl_1.faa",
            ["-subject", KCN],
            &[],
            "lcl|kco1",
            "\nkco1 kc12c own_lcl subject ",
        ),
    ] {
        let argv = ["losat", "tblastn", "-query", query, "-parse_deflines"];
        let argv = [&argv, &subjects[..], range, &["-evalue", "1e-10"]].concat();
        for formats in [["5", "6", "1"], ["0", "5", "3"]] {
            let formats = formats.map(|outfmt| (outfmt, false));
            assert_formats_as_alone(&argv, &formats);
            super::support::assert_owned_formats_as_alone(&argv, &formats);
        }
        assert_rows_show_their_records(&argv, &fasta_own_records(&[KCN]), &[id]);
        assert_pairwise_title(&argv, title);
    }
}

// A database sequence whose Seq-id is a query's generated id: `x7r/nq2t`'s `lcl|Query_2`, which the
// first query hits, whether the second query is of its batch or (the first record padded past TBLASTN's
// batch, as `BATCH_SIZE=1` splits row `db.x7.tn.q2x.b1.f5`) of a later one. `-evalue 0.01` leaves out
// the second query's own weak hit of that sequence (E-value 1.4).
#[test]
fn a_hit_with_a_querys_generated_id_is_itself_in_every_format() {
    let fixture = "tests/db_search/x7r/tn2.fa";
    let database = "tests/db_search/x7r/nq2t";
    let padded = super::support::with_padded_first_record(fixture, b'X', 20_000);
    let padded = padded.0.display().to_string();
    let own = database_own_records(database);
    let fields = [fixture, &padded].map(|query| {
        let argv = [
            "losat", "tblastn", "-query", query, "-db", database, "-evalue", "0.01",
        ];
        assert_rows_show_their_records(&argv, &own, &["lcl|Query_2"]);
        for formats in [["6", "5"], ["5", "6"]] {
            assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
        }
        let shown = [("6 qseqid sseqid slen sseq", false)];
        let (result, mut sinks, _) = super::support::search_refusing(&argv, &shown);
        assert_eq!(result, Ok(()), "{query}");
        sinks.remove(0)
    });
    assert!(!fields[0].is_empty() && fields[0] == fields[1]);
}

// The records that NCBI's lookup by the Seq-align id does not give: gnl|PIG|x001, whose lookup throws
// (row db.x73.tbn.thr.f0), and `pdbndualx`'s record of two chains, whose Bioseq's build throws (`oid
// headers do not contain target gi/seq_id`). TBLASTN writes each hit with its own title and letters,
// under `-show_gis` too, and goes on to the second batch.
#[test]
fn a_hit_that_no_lookup_gives_is_shown_as_itself() {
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
    assert_formats_as_alone(&throws, &["8", "0", "6"].map(|outfmt| (outfmt, false)));
    let letters = fixture_letters("tests/db_search/t5/hd_q1.fna");
    let own = OwnRecord::new("gnl|PIG|x001 throwing record", &letters);
    assert_rows_show_their_records(&throws, &[own], &["gnl|PIG|x001"]);
    let dual = [
        "losat",
        "tblastn",
        "-query",
        "tests/db_search/pdbchain/q_dualx.faa",
        "-db",
        "tests/db_search/pdbchain/pdbndualx",
        "-evalue",
        "1e-10",
        "-show_gis",
    ];
    assert_formats_as_alone(&dual, &["0", "6", "5"].map(|outfmt| (outfmt, false)));
    // The letters of the database's third record.
    let letters = fixture_letters("tests/db_search/pdbchain/q_dualx.fna");
    let own = OwnRecord::new("pdb|1AB1|A other", &letters);
    assert_rows_show_their_records(&dual, &[own], &["pdb|1AB1|A"]);
    let (_file, argv) = super::support::all_failed_call_argv("tblastn", (b'X', 20_000));
    let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
    let (result, sinks, _) = super::support::search_refusing(&argv, &[("0", false)]);
    assert_eq!(result, Ok(()), "outfmt 0");
    let report = String::from_utf8_lossy(&sinks[0]);
    assert!(!report.contains("Unknown"), "{report}");
    assert_eq!(report.matches("\nQuery= ").count(), 2, "{report}");
}

// TBLASTN: a call whose formats all failed alone ends the run, as each format's run alone ended with
// its refusal (line RG item X7-2h PR 1, F7h): no later batch is read or searched. The first query, padded
// past its batch, hits the sequence of `idlist/pn` that has a definition line without a Seq-id, whose
// `sallacc` LOSAT refuses; the second record's hyphen and invalid residue the reader posts where the call
// goes on.
#[test]
fn a_call_whose_formats_all_failed_alone_ends_the_run() {
    let letters = fixture_letters("tests/db_search/idlist/lnq1.fna");
    let whole = letters.len() / 3 * 3;
    let mut first = OwnRecord::new("q1", &letters)
        .row_letters("tblastn", 1, whole)
        .expect("whole codons")
        .into_bytes();
    let mut second = first[..20].to_vec();
    second.extend_from_slice(b"-1");
    second.extend_from_slice(&first[20..40]);
    first.extend(std::iter::repeat_n(b'X', 20_000));
    let file = TempFasta::new(
        "failing_first_batch.faa",
        &[
            ("q1", &first),
            ("second a hyphen and an invalid residue", &second),
        ],
    );
    let query = file.0.display().to_string();
    let argv = [
        "losat",
        "tblastn",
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
    for hits in [false, true] {
        super::support::assert_failed_alone_as_alone_with(&argv, outfmt, &[], hits);
    }
}

// TBLASTN: a call whose formats all failed alone at the `-db` list's sums check ends there, before
// the search (`assert_all_failed_at_the_sums_check_ends_there`; line RG item X7-2h PR 1, docs check
// FC2H-7 3).
#[test]
fn a_call_whose_formats_all_failed_at_the_sums_check_ends_there() {
    super::support::assert_all_failed_at_the_sums_check_ends_there("tblastn");
}

// Two database sequences whose Seq-ids match (`xnN`'s gi|5201|ref|NM_100001.1| and `vnN`'s
// ref|NM_100001|) with batches of one query and the prefetch off after one sequence, where NCBI's
// batches load the one or the other for `vnN`'s hit (rows `db.hlb.tn.o2.*`): the tables, one with a
// taxonomy field too, outfmt 5 beside them, and the library's records show each hit as itself in every
// batch, and no call needs a search apart.
#[test]
fn two_sequences_whose_ids_match_are_themselves_in_every_batch() {
    let test = "two_sequences_whose_ids_match_are_themselves_in_every_batch";
    let vars = [("PRE_FETCH_SEQS_LIMIT", "1"), ("BATCH_SIZE", "1")];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let database = "tests/db_search/multidb/xnN tests/db_search/multidb/vnN";
    let own = fasta_own_records(&[
        "tests/db_search/multidb/xnN.fa",
        "tests/db_search/multidb/vnN.fa",
    ]);
    for query in ["pq_12", "pq_21", "pq_11"] {
        let query = format!("tests/db_search/multidb/{query}.faa");
        let argv = ["losat", "tblastn", "-query", &query, "-db", database];
        for outfmt in ["6", "7", "18", "6 qseqid sseqid staxids"] {
            for formats in [["5", outfmt], [outfmt, "5"]] {
                assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
            }
        }
        let argv = [&argv[..], &["-evalue", "1e-10"]].concat();
        let reported = ["gi|5201|ref|NM_100001.1|", "ref|NM_100001|"];
        assert_rows_show_their_records(&argv, &own, &reported);
    }
    // The library's records: each HSP has the id and the length of its row, each hit the title.
    let query_name = "tests/db_search/multidb/pq_12.faa";
    let outfmt = "6 qseqid saccver slen stitle";
    let search = crate::api::validate(crate::api::Program::Tblastn, &[]).unwrap();
    let query = std::fs::read(query_name).unwrap();
    let (records, _) = crate::api::read_inputs(&search, &query, b"").unwrap();
    let inputs = crate::api::Inputs::database(&records, database);
    let outcome = crate::api::run_collect(&search, inputs, &[outfmt]).unwrap();
    let table = String::from_utf8(outcome.reports[0].bytes.clone()).unwrap();
    let rows: Vec<Vec<&str>> = (table.lines())
        .map(|line| line.split('\t').collect())
        .collect();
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
    let mut recorded: Vec<(String, String, usize)> = (outcome.hsps.iter())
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
    assert_eq!(recorded, written, "the HSP records: {table}");
    let argv = ["losat", "tblastn", "-query", query_name, "-db", database];
    let called = super::support::search_called(&argv, &[(outfmt, false)], true, None, None);
    called.result.unwrap();
    // `stitle` after its first word, which a database made without `-parse_seqids` keeps in it.
    let mut titles: Vec<Option<String>> = (called.hit_records.iter())
        .map(|hit| hit.subject_title.clone())
        .collect();
    let mut stitles: Vec<Option<String>> = (rows.iter())
        .map(|row| row[3].split_once(' ').map(|(_, rest)| rest.to_owned()))
        .collect();
    titles.sort();
    stitles.sort();
    assert_eq!(titles, stitles, "the hits' titles: {table}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1452
// Each format's receiver holds what its command line's run alone writes beside the lines that the
// run of every format writes, the texts of its reads of the subjects too (stream 3; line WQA's walk F2, open
// point (ii), 2026-12-24): the titles of `tchar/tc_n` with a byte outside ASCII, whose posts outfmt 0
// writes at each description line and heading, outfmt 5 at each hit and outfmt 6 and 7 at the
// prefetch alone.
#[test]
fn a_later_formats_receiver_holds_the_texts_of_its_reads_as_its_run_alone() {
    let argv = [
        "losat",
        "tblastn",
        "-query",
        "tests/db_search/tchar/tc_q2.faa",
        "-db",
        "tests/db_search/tchar/tc_n",
    ];
    for formats in [["6", "0"], ["0", "6"], ["0", "7"], ["5", "6"]] {
        assert_later_receivers_as_alone(&argv, &formats);
    }
}

// q0 (`t5/hd_q0.faa`) hits `gb|DUP00001.1|`, which `ndo_same` (of a UTF8String title) and `nds` both
// hold. NCBI BLAST+ 2.17.0 looks a hit of `nds` up by its Seq-id and reads `ndo_same`'s copy, with
// the warning of its title (rows `db.t5d.tblastn.dup.same.6` and `.pf0.6`). TBLASTN looks no hit up,
// so no format has a line of its own.
#[test]
fn no_format_reads_another_copy_of_its_hit() {
    let database = db_search_volumes(&["t5/ndo_same", "t5/nds"]);
    let argv = [
        "losat",
        "tblastn",
        "-query",
        "tests/db_search/t5/hd_q0.faa",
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

// Two copies of one record, `lcl|Subject_1` without a title, of which the second in the order of the
// ordinal ids has a taxid. A table prints the first word of each copy's title as its id, which for
// that copy is made with the organism's name (`Homo` with a good database). So with a damaged
// database the message that says why the id is another one is there, once, with the prefetch and
// without it; a table without an id reads the first copy alone and has no message.
fn assert_a_copys_named_id_has_its_message() {
    let folder = temp_path("named_copies");
    std::fs::create_dir_all(&folder).expect("database folder");
    let path = |name: &str| folder.join(name).display().to_string();
    let letters = fixture_letters("tests/db_search/ids/ndup_q.fna");
    let letters = String::from_utf8(letters).expect("ASCII letters");
    let fasta = path("record.fna");
    std::fs::write(&fasta, format!(">lcl|Subject_1\n{letters}\n")).expect("the record");
    let made = |name: &str, taxid: &[&str]| {
        let database = path(name);
        let mut argv = vec!["-in", &fasta, "-dbtype", "nucl", "-parse_seqids"];
        argv.extend(["-title", name, "-out", &database]);
        argv.extend(taxid);
        let (mut out, mut err) = (Vec::new(), Vec::new());
        crate::api::run_makeblastdb(&argv, &mut std::io::empty(), &mut out, &mut err)
            .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
        database
    };
    let database = format!("{} {}", made("an", &[]), made("bt", &["-taxid", "9606"]));
    for (program, query) in [("tblastn", "pdup_q.faa"), ("tblastx", "ndup_q.fna")] {
        let query = format!("tests/db_search/ids/{query}");
        for (outfmt, messages) in [("6", 1), ("6 sseqid evalue", 1), ("6 evalue", 0)] {
            let argv = [
                "losat",
                program,
                "-query",
                &query,
                "-db",
                &database,
                "-evalue",
                "1e-20",
                "-max_hsps",
                "1",
            ];
            let (result, sinks, _, posts) =
                super::support::search_refusing_posts(&argv, &[(outfmt, false)]);
            let posts = String::from_utf8(posts).expect("UTF-8 messages");
            assert_eq!(result, Ok(()), "{program} {outfmt}");
            let found = posts.matches("wrong magic number").count();
            assert_eq!(found, messages, "{program} {outfmt}: {posts}");
            let rows = String::from_utf8(sinks[0].clone()).expect("UTF-8 rows");
            assert_eq!(rows.lines().count(), 2, "{program} {outfmt}: {rows}");
        }
    }
    let _ = std::fs::remove_dir_all(&folder);
}

#[test]
fn a_copys_named_id_has_its_message_with_the_prefetch() {
    let test = "a_copys_named_id_has_its_message_with_the_prefetch";
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/bad_magic");
    let vars = [("BLASTDB", taxdb.to_str().expect("a UTF-8 path"))];
    if crate::lib_child_support::in_child(module_path!(), test, &vars) {
        assert_a_copys_named_id_has_its_message();
    }
}

#[test]
fn a_copys_named_id_has_its_message_without_the_prefetch() {
    let test = "a_copys_named_id_has_its_message_without_the_prefetch";
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/taxdb/bad_magic");
    let taxdb = taxdb.to_str().expect("a UTF-8 path");
    let vars = [("BLASTDB", taxdb), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if crate::lib_child_support::in_child(module_path!(), test, &vars) {
        assert_a_copys_named_id_has_its_message();
    }
}
