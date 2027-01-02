//! The shared BLASTX entry `run_local` in process: what the entry itself does (its observer, its
//! refusals of hand-set arguments and of format sets, its typed errors), not what the command line
//! writes. The tests that compare the entry's reports with the `losat` binary go through
//! `losat::api` (`LOSAT/tests/run_local_blastx.rs`); the tests of the same name here check the
//! halves of those that the api does not reach.

use std::path::{Path, PathBuf};

use super::support::{
    assert_failed_alone_as_alone, assert_failing_first_batch_ends_the_run, assert_formats_as_alone,
    assert_observer_ranges, assert_owned_formats_as_alone, assert_pairwise_title,
    assert_rows_show_their_records, assert_tabular_ranges, database_own_records, fasta_own_records,
    fixture_letters, fixture_sequence, pdbnorm_1ab8_letters, reader_records, run_formats_with,
    search_refusing, temp_path, with_padded_first_record, OwnRecord, Run, TempFasta,
};
use crate::algorithm::blastx::BlastxArgs;
use crate::api::local_blast::{
    run_local_blastx, with_run_pool, FormatOutput, FormatRefusal, OutputSink, ReportOutputs,
};
use crate::blastinput::fasta_reader::{FastaRecord, ReaderConfig};
use crate::cli::{try_parse_from, Cli, Commands};

const FORMATS: [&str; 3] = ["0", "6", "7"];

/// The LOSAT crate's directory, where the manifests' paths start.
fn crate_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

/// Parses the BLASTX options. `query` and `subject` are display names only.
fn blastx_args(query: &str, subject: &str, extra: &[&str]) -> BlastxArgs {
    let mut argv = vec!["losat", "blastx", "-query", query, "-subject", subject];
    argv.extend_from_slice(extra);
    let cli: Cli = try_parse_from(argv).expect("blastx argv");
    match cli.command {
        Commands::Blastx(args) => args,
        _ => unreachable!("blastx subcommand"),
    }
}

/// The queries as NCBI's nucleotide reader reads them (LOSAT Web's `register`).
fn queries(path: &Path) -> Vec<FastaRecord> {
    reader_records(path, ReaderConfig::query("BLASTX", false, true))
}

/// The subjects as NCBI's protein reader reads them (LOSAT Web's `register`).
fn subjects(path: &Path) -> Vec<FastaRecord> {
    reader_records(path, ReaderConfig::subject("BLASTX", true, true))
}

/// `run_local` over `queries` and `subjects` (shown as `inputs`' names), with a sink of its own for
/// each format: the result, the outputs and the diagnostics.
fn try_run(
    inputs: &Inputs,
    queries: &[FastaRecord],
    subjects: &[FastaRecord],
    formats: &[&str],
    extra: &[&str],
) -> (anyhow::Result<()>, Vec<Vec<u8>>, Vec<u8>) {
    let mut sinks = vec![Vec::new(); formats.len()];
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
                    refusal: FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(sink),
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        run_local_blastx(
            blastx_args(&inputs.query, &inputs.subject, extra),
            queries,
            &crate::api::QueryEnd::Input,
            subjects,
            &mut outputs,
        )
    };
    (result, sinks, diagnostics)
}

/// The input paths of a run, as given to the CLI (relative to the crate's directory or
/// absolute); `run_local` shows them as its display names.
struct Inputs {
    query: String,
    subject: String,
}

impl Inputs {
    fn new(query: impl AsRef<Path>, subject: impl AsRef<Path>) -> Self {
        Self {
            query: query.as_ref().display().to_string(),
            subject: subject.as_ref().display().to_string(),
        }
    }

    fn path(name: &str) -> PathBuf {
        crate_dir().join(name)
    }

    /// `run_local` with every format of `formats`.
    fn run(&self, formats: &[&str], extra: &[&str], observe: bool) -> Run {
        self.run_with(formats, extra, observe, observe)
    }

    /// `run`, with the observer and the hit records requested apart.
    fn run_with(&self, formats: &[&str], extra: &[&str], observe: bool, hits: bool) -> Run {
        let queries = queries(&Self::path(&self.query));
        let subjects = subjects(&Self::path(&self.subject));
        run_formats_with(formats, observe, hits, |outputs| {
            run_local_blastx(
                blastx_args(&self.query, &self.subject, extra),
                &queries,
                &crate::api::QueryEnd::Input,
                &subjects,
                outputs,
            )
        })
    }
}

/// A query of several reader batches (more than 10,002 letters in all): a record without letters
/// and a long record, then records with the reader's warnings, a record with a lower-case island
/// and a query too short to search; the subjects hold a record without letters.
struct Batches {
    query: PathBuf,
    subject: PathBuf,
}

impl Batches {
    fn new() -> Self {
        let genome = fixture_sequence("MjeNMV.fasta");
        // The first batch: a record without letters and one of 10,100 letters.
        let mut query = b">empty record\n".to_vec();
        query.extend_from_slice(b">long record of 10100 letters\n");
        for line in genome[0..10_100].chunks(70) {
            query.extend_from_slice(line);
            query.push(b'\n');
        }
        // The reader's warnings (invalid residues, hyphens) in the second batch.
        query.extend_from_slice(
            &std::fs::read(Inputs::path(
                "tests/fixtures/fasta_input/batch_late_warn.nuc.fa",
            ))
            .expect("fixture"),
        );
        query.extend_from_slice(b">lower case island\n");
        query.extend_from_slice(&genome[20_000..20_300]);
        query.extend(genome[20_300..20_600].iter().map(u8::to_ascii_lowercase));
        query.extend_from_slice(&genome[20_600..21_200]);
        query.extend_from_slice(b"\n>short\nAC\n");
        let query_path = temp_path("blastx_batches_query.fna");
        std::fs::write(&query_path, query).expect("write query");
        let mut subject =
            std::fs::read(Inputs::path("tests/fasta/MjeNMV.faa")).expect("subject fixture");
        subject.extend_from_slice(b">no letters\n");
        subject.extend_from_slice(
            &std::fs::read(Inputs::path("tests/fixtures/fasta_input/base.s.prot.faa"))
                .expect("fixture"),
        );
        let subject_path = temp_path("blastx_batches_subject.faa");
        std::fs::write(&subject_path, subject).expect("write subject");
        Self {
            query: query_path,
            subject: subject_path,
        }
    }

    fn inputs(&self) -> Inputs {
        Inputs::new(&self.query, &self.subject)
    }
}

impl Drop for Batches {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.query);
        let _ = std::fs::remove_file(&self.subject);
    }
}
// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:259-297
// The half of the test of this name in `LOSAT/tests/run_local_blastx.rs` that the api does not
// reach: the observer must report the exact bytes of every HSP in every format (the CLI half
// there compares the reports and the warnings with the CLI runs). The reference is the entry's
// own hit records.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn every_format_of_one_search_matches_the_cli_run_of_that_format() {
    let batches = Batches::new();
    // (inputs, whether they have hits)
    let cases = [
        (
            Inputs::new("tests/db_search/bslice_q.fna", "tests/db_search/bslice.faa"),
            true,
        ),
        (batches.inputs(), true),
        (
            Inputs::new("tests/fasta/small_test.fasta", "tests/fasta/PajaWSV.faa"),
            false,
        ),
    ];
    for (inputs, hits) in &cases {
        for threads in ["1", "2", "4"] {
            for extra in [&[][..], &["-lcase_masking"][..]] {
                let extra = [extra, &["-num_threads", threads]].concat();
                let context = format!("{} {extra:?}", inputs.query);
                assert_observer_ranges_of(inputs, &extra, *hits, &context);
            }
        }
    }
    // The observer without the hit records numbers the HSPs of later batches on from those of
    // the earlier ones, as with them; outfmt 0 need not come first.
    let inputs = batches.inputs();
    let tabular = inputs.run_with(&["6", "7"], &["-num_threads", "2"], true, false);
    assert!(tabular.hits.is_empty());
    let rows = assert_tabular_ranges(&tabular, 0, Some(1), "observer without hits");
    let reordered = inputs.run(&["7", "0", "6"], &["-num_threads", "2"], true);
    assert_observer_ranges(&reordered, [1, 2, 0], "outfmt 7, 0, 6");
    assert_eq!(rows, reordered.hits.len());
    assert!(tabular.ranges == [reordered.ranges[2].clone(), reordered.ranges[0].clone()]);
}

/// One `run_local` call of outfmt 0, 6 and 7: for inputs with hits, its observer and hits agree
/// with the reports; else it has no hits and no ranges.
fn assert_observer_ranges_of(inputs: &Inputs, extra: &[&str], hits: bool, context: &str) {
    let together = inputs.run(&FORMATS, extra, true);
    if hits {
        assert_observer_ranges(&together, [0, 1, 2], context);
    } else {
        assert!(together.hits.is_empty(), "{context}: no hits");
        assert!(
            together.ranges.iter().all(Vec::is_empty),
            "{context}: no ranges"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2894-2973
// The half of the test of this name in `LOSAT/tests/run_local_blastx.rs` that the api does not
// reach: the entry refuses formats that need different hit list sizes (the api splits them into
// searches itself), and the formats searched by separate calls share one pool.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn display_counts_of_the_pairwise_report() {
    let inputs = Inputs::new("tests/db_search/bslice_q.fna", "tests/db_search/bslice.faa");
    let extra = [
        "-num_descriptions",
        "3",
        "-num_alignments",
        "2",
        "-num_threads",
        "2",
    ];
    let queries = queries(&Inputs::path(&inputs.query));
    let subjects = subjects(&Inputs::path(&inputs.subject));
    let (refused, outputs, diagnostics) = try_run(&inputs, &queries, &subjects, &FORMATS, &extra);
    let error = refused.expect_err("formats with different hit list sizes are refused");
    assert!(
        error.to_string().contains("different hit list sizes"),
        "{error}"
    );
    assert!(outputs.iter().all(Vec::is_empty) && diagnostics.is_empty());
    let (pairwise, tabular) = with_run_pool(2, "BLASTX", || {
        (
            inputs.run(&["0"], &extra, false),
            inputs.run(&["6", "7"], &extra, false),
        )
    });
    assert!(!pairwise.outputs[0].is_empty(), "outfmt 0");
    assert!(
        tabular.outputs.iter().all(|output| !output.is_empty()),
        "outfmt 6 and 7"
    );
    assert!(
        String::from_utf8_lossy(&tabular.diagnostics).contains("-num_descriptions is ignored"),
        "the tabular formats' warning"
    );
}

/// Outfmt 13 and 14 without a file name or a receiver of their side files end with NCBI's error
/// before anything is written, as on the command line (`ReportOutputs::xinclude_check`; line RG
/// F/d36 review 2).
#[test]
fn refusals_come_before_any_output() {
    let inputs = Inputs::new("tests/fasta/small_test.fasta", "tests/fasta/PajaWSV.faa");
    let queries = queries(&Inputs::path(&inputs.query));
    let subjects = subjects(&Inputs::path(&inputs.subject));
    let (result, outputs, diagnostics) = try_run(&inputs, &queries, &subjects, &["14"], &[]);
    let error = result.expect_err("NCBI's error");
    assert!(
        error
            .to_string()
            .contains("Please provide a file name for outfmt 14."),
        "{error}"
    );
    assert!(outputs.iter().all(Vec::is_empty) && diagnostics.is_empty());
}

/// `check_options` (LOSAT Web's `validate`) fails where a run of the same formats fails before it
/// searches, with the run's error: LOSAT Web's refusals, LOSAT's BLASTX limits, formats that need
/// different hit lists, and NCBI's errors of the options, among them the hit list size of each
/// format (`-num_alignments 0` empties the tabular formats' list only).
#[test]
fn check_options_fails_as_a_run_does() {
    let inputs = Inputs::new("tests/fasta/small_test.fasta", "tests/fasta/PajaWSV.faa");
    let queries = queries(&Inputs::path(&inputs.query));
    let subjects = subjects(&Inputs::path(&inputs.subject));
    let mut failed = 0;
    for (formats, extra) in [
        (&FORMATS[..], &[][..]),
        (&["11"][..], &[][..]),
        // NCBI's formatting handler: a custom delimiter that a field uses (W10).
        (&["6 delim=; qseqid staxids", "0"][..], &[][..]),
        // NCBI's error of a matrix BLASTX does not take (IDENTITY, `std_matrix_only`).
        (&FORMATS[..], &["-matrix", "IDENTITY"][..]),
        (&FORMATS[..], &["-evalue", "0"][..]),
        (&FORMATS[..], &["-ungapped"][..]),
        (&["6", "7"][..], &["-num_alignments", "0"][..]),
        (&["0"][..], &["-num_alignments", "0"][..]),
        (&["0", "6"][..], &["-num_alignments", "3"][..]),
        // The ranges' syntax where the command line reads them: the subject range before the
        // query range, both after LOSAT's limits and before NCBI's errors of the options.
        (&FORMATS[..], &["-query_loc", "2-1"][..]),
        (&FORMATS[..], &["-subject_loc", "abc"][..]),
        (
            &FORMATS[..],
            &["-query_loc", "2-1", "-subject_loc", "5-1"][..],
        ),
        (
            &FORMATS[..],
            &["-subject_loc", "2-1", "-matrix", "IDENTITY"][..],
        ),
        (&FORMATS[..], &["-query_loc", "2-1", "-evalue", "0"][..]),
        (
            &FORMATS[..],
            &["-query_loc", "1-100", "-subject_loc", "2-50"][..],
        ),
    ] {
        let args = blastx_args(&inputs.query, &inputs.subject, extra);
        let checked = crate::algorithm::blastx::check_options(&args, formats)
            .map_err(|error| format!("{error:#}"));
        let (result, _, _) = try_run(&inputs, &queries, &subjects, formats, extra);
        let run = result.map_err(|error| format!("{error:#}"));
        assert_eq!(checked, run, "{formats:?} {extra:?}");
        failed += usize::from(run.is_err());
    }
    // Every case but the three searches and the valid ranges fails.
    assert_eq!(failed, 11);
    // `-parse_deflines` passes the check: the records come later, read with the ids of their
    // deflines (LOSAT Web's `register_inputs`; line WQA's sweep, D7, 2026-11-19).
    let args = blastx_args(&inputs.query, &inputs.subject, &["-parse_deflines"]);
    crate::algorithm::blastx::check_options(&args, &["6"]).unwrap();
}

// Two empty inputs end the command line's run with NCBI's error, with `-parse_deflines` as without
// it (native CLI, `blastx -query empty -subject empty [-parse_deflines] -outfmt 6`: exit 3, `BLAST
// engine error: Empty CBlastQueryVector`); `run_local` refused them with a message of LOSAT Web
// under the option until line WQA's sweep, D7, 2026-11-19.
#[test]
fn two_empty_inputs_end_with_ncbis_error_with_parse_deflines_too() {
    let inputs = Inputs::new("tests/fasta/small_test.fasta", "tests/fasta/PajaWSV.faa");
    for extra in [&[][..], &["-parse_deflines"][..]] {
        let (result, outputs, diagnostics) = try_run(&inputs, &[], &[], &["6"], extra);
        // NCBI's message as the command line writes it to its standard error.
        let error = format!("{:#}", result.expect_err("no records"));
        assert_eq!(
            error, "LOSAT engine error: Empty sequence list\n",
            "{extra:?}"
        );
        assert!(outputs.iter().all(Vec::is_empty) && diagnostics.is_empty());
    }
}

/// Values that the command line's parser refuses and a caller of `run_local` can set itself get
/// NCBI's errors of the options where NCBI's core checks them (c++/src/algo/blast/core/blast_options.c:1312-1348 for the
/// word size, :1510-1516 for the hit list size; blast_aux.cpp:662-673 for a task NCBI does not
/// know, read in lower case), else LOSAT's refusal of what it does not run, instead of a search.
#[test]
fn hand_set_values_are_refused_as_ncbis_api_or_losat_refuses_them() {
    let inputs = Inputs::new("tests/fasta/small_test.fasta", "tests/fasta/PajaWSV.faa");
    let queries = queries(&Inputs::path(&inputs.query));
    let subjects = subjects(&Inputs::path(&inputs.subject));
    let cases: [(&str, fn(&mut BlastxArgs)); 9] = [
        ("Word-size must be greater than zero", |a| {
            a.word_size = Some(0)
        }),
        (
            "Word-size must be less than 8 for a tblastn, blastp or blastx search",
            |a| a.word_size = Some(8),
        ),
        ("No hits are being saved", |a| a.max_target_seqs = Some(-1)),
        (
            "the task blastp is not supported by LOSAT's BLASTX (use blastx or blastx-fast)",
            |a| a.task = "blastp".into(),
        ),
        ("'blastz' is not a supported task", |a| {
            a.task = "BLASTZ".into()
        }),
        ("Argument \"strand\". Illegal value", |a| {
            a.strand = "up".into()
        }),
        // An infinite -evalue with the composition-based redo (the default mode 2; decision D12).
        (
            "an infinite -evalue (inf) with composition-based statistics (-comp_based_stats 1 to 3), with which NCBI BLAST+'s blastx crashes on some inputs, is not supported by LOSAT's BLASTX",
            |a| a.evalue = f64::INFINITY,
        ),
        ("Invalid number of arguments to filtering option", |a| {
            a.seg = "12 2.2".into()
        }),
        // The filtering handler comes before the query options handler.
        ("Invalid number of arguments to filtering option", |a| {
            a.seg = "12 2.2".into();
            a.query_loc = Some("5-1".into());
        }),
    ];
    for (message, set) in cases {
        let mut args = blastx_args(&inputs.query, &inputs.subject, &[]);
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
            run_local_blastx(
                args,
                &queries,
                &crate::api::QueryEnd::Input,
                &subjects,
                &mut outputs,
            )
        };
        let error = format!("{:#}", result.expect_err(message));
        assert!(error.contains(message), "{message}: {error}");
        assert!(sink.is_empty(), "{message}");
    }
    // The database entry checks the task first too (before the database is opened).
    let mut args = blastx_args(&inputs.query, &inputs.subject, &[]);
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
            crate::cli::Commands::Blastx(args),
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

/// NCBI's posts of the bytes that a Seq-annot's stream replaces (outfmt 8 and 9: a `-parse_deflines`
/// subject id with DEL, `#` in every Seq-align) reach the diagnostics at the first format of a
/// search, as its run alone writes them, and a later format's are its receiver's alone (none here:
/// `OWNER_DECISIONS.d/2285.md`, the row of `ReportOutputs::call_posts`; review F1 of line NP
/// M4a-1b2; NCBI 2.17.0 `blastx -subject -parse_deflines -outfmt 8`: `Error: (803.7) [blastx]
/// Seq-annot.data.align.E.segs.std.E.ids.E.local.str` / `Bad char [0x7F] in string at line N`).
#[test]
fn the_first_seq_annot_format_posts_the_bytes_its_stream_replaces() {
    // The unit of tests/db_search/seqannot/q2n_del.fa and the protein of its repeats.
    let query_path = temp_path("blastx_seqannot_query.fna");
    let subject_path = temp_path("blastx_seqannot_subject.faa");
    let crate_dir = crate_dir();
    let query = std::fs::read(crate_dir.join("tests/db_search/seqannot/q2n_del.fa")).unwrap();
    let first = query[1..].iter().position(|&byte| byte == b'>').unwrap() + 1;
    std::fs::write(&query_path, &query[..first]).unwrap();
    std::fs::copy(
        crate_dir.join("tests/db_search/seqannot/pdel.faa"),
        &subject_path,
    )
    .unwrap();
    let inputs = Inputs::new(&query_path, &subject_path);
    let queries = reader_records(
        &query_path,
        ReaderConfig::query("BLASTX", false, true).with_parse_deflines(true),
    );
    let subjects = reader_records(
        &subject_path,
        ReaderConfig::subject("BLASTX", true, true).with_parse_deflines(true),
    );
    let run = |formats: &[&str]| {
        let (result, outputs, diagnostics) =
            try_run(&inputs, &queries, &subjects, formats, &["-parse_deflines"]);
        result.expect("searched");
        (outputs, diagnostics)
    };
    let (text, text_posts) = run(&["8"]);
    let (binary, binary_posts) = run(&["9"]);
    let (both, both_posts) = run(&["8", "9"]);
    let (_, turned_posts) = run(&["9", "8"]);
    let has = |posts: &[u8], what: &[u8]| posts.windows(what.len()).any(|window| window == what);
    assert!(has(&text_posts, b"Error: (803.7) [blastx] Seq-annot.data.align.E.segs.std.E.ids.E.local.str\nBad char [0x7F] in string at line "));
    assert!(has(&binary_posts, b"Bad char [0x7F] in string at byte "));
    assert_eq!(both, [text[0].clone(), binary[0].clone()]);
    assert_eq!((both_posts, turned_posts), (text_posts, binary_posts));
    let _ = std::fs::remove_file(&query_path);
    let _ = std::fs::remove_file(&subject_path);
}

/// A query whose first batch ends on its first record only when the batch counts the whole record:
/// 10,050 letters (9,950 in the range `101-20000`), then 200 (100 in the range) and 50 (skipped).
/// Counting the cut letters would put the first two in one batch and leave the third alone, an
/// empty last batch.
fn whole_record_batch_query() -> PathBuf {
    let genome = fixture_sequence("MjeNMV.fasta");
    let mut query = Vec::new();
    for (name, letters) in [
        ("long", &genome[0..10_050]),
        ("middle", &genome[20_000..20_200]),
        ("short", &genome[30_000..30_050]),
    ] {
        query.extend_from_slice(format!(">{name}\n").as_bytes());
        for line in letters.chunks(70) {
            query.extend_from_slice(line);
            query.push(b'\n');
        }
    }
    let path = temp_path("blastx_whole_record_batch.fna");
    std::fs::write(&path, query).expect("write query");
    path
}

/// A subject file of records with the reader's warnings (`batch_late_warn.prot.faa`) and a record
/// of 10 letters between them, after the first warning.
fn short_subject_between_warnings() -> PathBuf {
    let text = std::fs::read_to_string(Inputs::path(
        "tests/fixtures/fasta_input/batch_late_warn.prot.faa",
    ))
    .expect("fixture");
    let at = text.find(">q5").expect("q5");
    let subject = format!("{}>short subject\nMLCRIFKDHL\n{}", &text[..at], &text[at..]);
    let path = temp_path("blastx_short_subject.faa");
    std::fs::write(&path, subject).expect("write subject");
    path
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:138-170
/// The half of the test of this name in `LOSAT/tests/run_local_blastx.rs` that the api does not
/// reach: the observer's ranges are exact for the records cut by `-query_loc` and `-subject_loc`
/// (queries skipped or without letters in the range, subjects without letters, lower-case masks,
/// the minus strand and queries of several batches, at 1, 2 and 4 threads). The CLI half there
/// compares the reports and the warnings with the CLI runs.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn ranges_cut_the_records_as_the_command_line_does() {
    let batches = Batches::new();
    let whole_record_batch = whole_record_batch_query();
    let bslice = || Inputs::new("tests/db_search/bslice_q.fna", "tests/db_search/bslice.faa");
    let lowercase_subjects = || {
        Inputs::new(
            "tests/fasta/outfmt0/sml_bx_subj_q.fna",
            "tests/fasta/outfmt0/sml_bx_subj_s.faa",
        )
    };
    // (inputs, ranges and options, whether they have hits)
    let cases = [
        (bslice(), &["-query_loc", "1001-3000"][..], true),
        // The first record ends before the range: it is not searched.
        (bslice(), &["-query_loc", "5200-5600"][..], true),
        // The first record has no letters in the range.
        (bslice(), &["-query_loc", "5001-5600"][..], true),
        (
            bslice(),
            &["-query_loc", "1002-3000", "-strand", "minus"][..],
            true,
        ),
        (bslice(), &["-subject_loc", "10-70"][..], true),
        // Subjects without letters in the range.
        (bslice(), &["-subject_loc", "77-300"][..], true),
        (
            bslice(),
            &["-query_loc", "1001-3000", "-subject_loc", "10-70"][..],
            true,
        ),
        (
            Inputs::new(
                "tests/fasta/outfmt0/x5_bx_q_lc_mix.fna",
                "tests/db_search/bslice.faa",
            ),
            &["-lcase_masking", "-query_loc", "501-2800"][..],
            true,
        ),
        // Several reader batches: the records without letters and the short query are skipped,
        // the batch counts the long record whole.
        (batches.inputs(), &["-query_loc", "50-10050"][..], true),
        // The batch counts the whole record: the first record fills the first batch.
        (
            Inputs::new(&whole_record_batch, "tests/fasta/MjeNMV.faa"),
            &["-query_loc", "101-20000"][..],
            true,
        ),
        // Lower-case runs in the subjects, cut by the subject range.
        (
            lowercase_subjects(),
            &["-lcase_masking", "-subject_loc", "50-150"][..],
            true,
        ),
        (
            lowercase_subjects(),
            &[
                "-lcase_masking",
                "-subject_loc",
                "100-300",
                "-query_loc",
                "1-900",
            ][..],
            true,
        ),
        (
            batches.inputs(),
            &["-query_loc", "50-10050", "-lcase_masking"][..],
            true,
        ),
    ];
    for (inputs, ranges, hits) in &cases {
        for threads in ["1", "2", "4"] {
            let extra = [ranges, &["-num_threads", threads][..]].concat();
            let context = format!("{} {extra:?}", inputs.query);
            assert_observer_ranges_of(inputs, &extra, *hits, &context);
        }
    }
    let _ = std::fs::remove_file(&whole_record_batch);
}

/// The half of the test of this name in `LOSAT/tests/run_local_blastx.rs` that the api does not
/// reach: the entry's error for the ranges and the records is NCBI's typed `NativeError` with the
/// command line's message (the other half compares the output, the warnings and the message with
/// the CLI runs).
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn errors_of_the_ranges_follow_the_command_line() {
    let batches = Batches::new();
    let short_subject = short_subject_between_warnings();
    let cases = [
        (
            Inputs::new("tests/db_search/bslice_q.fna", &short_subject),
            &["-subject_loc", "30-50"][..],
            "Invalid from coordinate",
        ),
        (
            Inputs::new("tests/db_search/bslice_q.fna", "tests/db_search/bslice.faa"),
            &["-query_loc", "6000-7000"][..],
            "Empty CBlastQueryVector",
        ),
        // The long record fills the first batch; the later records are all skipped.
        (
            batches.inputs(),
            &["-query_loc", "10001-10050"][..],
            "Empty CBlastQueryVector",
        ),
    ];
    for (inputs, ranges, message) in &cases {
        for threads in ["1", "2", "4"] {
            let extra = [ranges, &["-num_threads", threads][..]].concat();
            let context = format!("{} {extra:?}", inputs.query);
            let queries = queries(&Inputs::path(&inputs.query));
            let subjects = subjects(&Inputs::path(&inputs.subject));
            let (result, _, _) = try_run(inputs, &queries, &subjects, &FORMATS, &extra);
            let error = result.expect_err(&context);
            let native = error
                .downcast_ref::<crate::cli::NativeError>()
                .unwrap_or_else(|| panic!("{context}: {error:#}"));
            assert!(
                String::from_utf8_lossy(&native.message).contains(message),
                "{context}: {error:#}"
            );
        }
    }
    let _ = std::fs::remove_file(&short_subject);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2500-2503
// `x_OutputSeq` shows a mask on a row only when the mask's sequence and frame are the row's.
// The rows of the hit records that the library API hands out (`HspRecord::query_aligned`,
// `subject_aligned`) show the masks in lower case as outfmt 0 shows them (`HspMasks::lower_row`
// with the masks that `x_OutputSeq` reads): with `-lcase_masking`, a query row shows the residues
// of the codons of its frame's lowercase run (plus and minus strand), a subject row its record's
// lowercase.
#[test]
fn hit_record_rows_show_the_lowercase_masks() {
    let protein = fixture_sequence("AP027078.faa");
    let (p1, p2) = (&protein[0..150], &protein[200..350]);
    let codon = |residue: u8| -> &'static [u8] {
        match residue {
            b'A' => b"GCT",
            b'R' => b"CGT",
            b'N' => b"AAT",
            b'D' => b"GAT",
            b'C' => b"TGT",
            b'Q' => b"CAA",
            b'E' => b"GAA",
            b'G' => b"GGT",
            b'H' => b"CAT",
            b'I' => b"ATT",
            b'L' => b"CTG",
            b'K' => b"AAA",
            b'M' => b"ATG",
            b'F' => b"TTT",
            b'P' => b"CCG",
            b'S' => b"TCT",
            b'T' => b"ACT",
            b'W' => b"TGG",
            b'Y' => b"TAT",
            b'V' => b"GTT",
            other => panic!("no codon for {}", other as char),
        }
    };
    let back_translated = |protein: &[u8]| -> Vec<u8> {
        protein
            .iter()
            .flat_map(|&residue| codon(residue))
            .copied()
            .collect()
    };
    let lower_run = |seq: &[u8], run: std::ops::Range<usize>| -> Vec<u8> {
        let mut seq = seq.to_vec();
        seq[run].make_ascii_lowercase();
        seq
    };
    let reverse_complement = |seq: &[u8]| -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&base| match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => panic!("no complement for {}", other as char),
            })
            .collect()
    };
    // The query: `p1` on the plus strand (frame 1), then `p2` on the minus strand (frame -1); a
    // lowercase run of 10 codons in each (residues 30..40 of `p1`, 50..60 of `p2`).
    let plus = lower_run(&back_translated(p1), 90..120);
    let minus = reverse_complement(&back_translated(p2));
    let minus = lower_run(&minus, minus.len() - 180..minus.len() - 150);
    let query = [plus, minus].concat();
    // The subjects: `p1` and `p2` with lowercase runs of their own.
    let (s1, s2) = (lower_run(p1, 60..76), lower_run(p2, 100..112));
    let fasta = |records: &[(&str, &[u8])]| -> Vec<u8> {
        let mut bytes = Vec::new();
        for (id, seq) in records {
            bytes.extend_from_slice(format!(">{id}\n").as_bytes());
            bytes.extend_from_slice(seq);
            bytes.push(b'\n');
        }
        bytes
    };
    use crate::api::{read_fasta, run_collect, validate, Inputs as ApiInputs, Program, Role};
    let queries = read_fasta(Program::Blastx, Role::Query, &fasta(&[("q", &query)])).unwrap();
    let subjects = read_fasta(
        Program::Blastx,
        Role::Subject,
        &fasta(&[("s1", &s1), ("s2", &s2)]),
    )
    .unwrap();
    let search = validate(Program::Blastx, &["-lcase_masking", "-seg", "no"]).unwrap();
    let outcome = run_collect(&search, ApiInputs::new(&queries, &subjects), &["6", "0"]).unwrap();
    let text = |row: &[u8]| String::from_utf8(row.to_vec()).unwrap();
    for (s_idx, query_row, subject_row, frame) in [
        (0, lower_run(p1, 30..40), &s1, 1),
        // The minus frame's mask comes back from its residues 50..=59 as nucleotides 723..=749
        // (`common::masks::protein_to_dna_masks`, `BlastMaskLocProteinToDNA`), which leaves the
        // codon of residue 59 (720..=722) out: its row shows 50..59 in lower case.
        (1, lower_run(p2, 50..59), &s2, -1),
    ] {
        let best = outcome
            .hsps
            .iter()
            .filter(|hsp| hsp.s_idx == s_idx)
            .max_by(|a, b| a.bit_score.total_cmp(&b.bit_score))
            .unwrap_or_else(|| panic!("subject {s_idx}: no HSP"));
        assert_eq!(best.query_frame, Some(frame), "subject {s_idx}");
        let residues = best.s_start - 1..best.s_end;
        assert!(
            residues.start < 30 && residues.end > 112,
            "subject {s_idx}: {residues:?}"
        );
        assert_eq!(
            best.query_aligned.as_deref(),
            Some(&text(&query_row[residues.clone()])[..]),
            "subject {s_idx}"
        );
        assert_eq!(
            best.subject_aligned.as_deref(),
            Some(&text(&subject_row[residues])[..]),
            "subject {s_idx}"
        );
    }
}

/// The records of the database `kb12c/kcp`, and of the `-subject` file `x76/kcp.fa`.
const KCP: &str = "tests/db_search/x76/kcp.fa";

// A database sequence whose Seq-id is an earlier batch's query's under `-parse_deflines`: lcl|kco1,
// padded past BLASTX's query batch of 10002 nucleotides, fills the first batch alone and has no hit
// (its letters are lcl|qa's reversed), and lcl|qa of the second batch hits the database sequence
// lcl|kco1. NCBI BLAST+ 2.17.0 writes the database sequence in outfmt 0 and 6, whose scope holds one
// batch; its outfmt 5, whose scope holds the run's, finds the query lcl|kco1 and leaves the hit out
// with an error (`CreateTranslatedDensegFromNADenseg(): Widths already exist`). LOSAT writes the
// database sequence in each, alone and in one call.
#[test]
fn a_hit_with_an_earlier_batchs_query_seq_id_is_itself_in_every_format() {
    let fasta = with_padded_first_record("tests/db_search/x76/qpn_batch_rev.fna", b'N', 10_002);
    let query = fasta.0.display().to_string();
    let argv = [
        "losat",
        "blastx",
        "-query",
        &query,
        "-db",
        "tests/db_search/kb12c/kcp",
        "-parse_deflines",
        "-evalue",
        "1e-10",
    ];
    for formats in [["5", "6"], ["0", "5"]] {
        assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
    }
    assert_rows_show_their_records(&argv, &fasta_own_records(&[KCP]), &["lcl|kco1"]);
    let xml = search_refusing(&argv, &[("5", false)]).1.remove(0);
    let xml = String::from_utf8_lossy(&xml);
    for line in [
        "<Hit_def>kc12c own_lcl subject</Hit_def>",
        "<Hit_len>120</Hit_len>",
    ] {
        assert!(xml.contains(line), "outfmt 5: {line}");
    }
}

// `-subject` records that NCBI's scope finds as the query under `-parse_deflines`: by the query's own
// id (lcl|kco1), weakly (gb|KCW91004| for gb|KCW91004.1|, pir|KCPIR7| for pir||KCPIR7) or by the
// display id (gi|91008|lcl|kcd8 for lcl|kcd8). NCBI BLAST+ 2.17.0 ends the run with an exception, leaves
// the hit out or writes the query's record, as the id and the format have it (rows `db.x76.blastx.*`).
// BLASTX writes the record itself, with its own title, length and letters, in every format, alone and
// in one call, where the call takes the hits (LOSAT Web's) too.
#[test]
fn a_subject_record_with_the_querys_id_is_itself_in_every_format() {
    for (query, id, title) in [
        ("own_lcl_1", "lcl|kco1", "own_lcl"),
        ("weak_unver_2", "gb|KCW91004|", "weak_unver"),
        ("weak_pir_1", "pir|KCPIR7|", "weak_pir"),
        ("disp_1", "gi|91008|lcl|kcd8", "disp"),
    ] {
        let query = format!("tests/db_search/x76/qpn_{query}.fna");
        let argv = [
            "losat",
            "blastx",
            "-query",
            &query,
            "-subject",
            KCP,
            "-evalue",
            "1e-10",
            "-parse_deflines",
        ];
        for hits in [false, true] {
            let formats = ["0", "6", "2", "5", "18", "11"].map(|outfmt| (outfmt, false));
            super::support::assert_formats_as_alone_with(&argv, &formats, hits);
        }
        assert_rows_show_their_records(&argv, &fasta_own_records(&[KCP]), &[id]);
        assert_pairwise_title(&argv, &format!(" kc12c {title} subject "));
        let xml = search_refusing(&argv, &[("5", false)]).1.remove(0);
        let xml = String::from_utf8_lossy(&xml);
        let hit = format!("<Hit_def>kc12c {title} subject</Hit_def>");
        assert_eq!(xml.matches(&hit).count(), 1, "{query}: {xml}");
        assert!(!xml.contains("<Hit_def>q "), "{query}: {xml}");
    }
}

// Under `-subject_loc 13-100` the record `gb|KCW91004|`, which NCBI's scope finds weakly as the query
// `gb|KCW91004.1|`, is shown as itself at its own coordinates, inside the searched interval, in the
// reports and in the caller's hit records (LOSAT Web's).
#[test]
fn a_weak_find_is_shown_as_itself_at_its_own_coordinates() {
    let query = "tests/db_search/x76/qpn_weak_unver_2.fna";
    let argv = [
        "losat",
        "blastx",
        "-query",
        query,
        "-subject",
        KCP,
        "-parse_deflines",
        "-subject_loc",
        "13-100",
        "-evalue",
        "1e-10",
    ];
    assert_rows_show_their_records(&argv, &fasta_own_records(&[KCP]), &["gb|KCW91004|"]);
    assert_pairwise_title(&argv, " kc12c weak_unver subject ");
    super::support::assert_hit_records_as_table("blastx", &[query], KCP, "13-100");
}

// A database sequence whose Seq-id is a query's generated id: `x7r/pq2x`'s `lcl|Query_2`, which the
// first query hits, whether the second query is of its batch or (the first record padded past
// BLASTX's query batch, as `BATCH_SIZE=1` splits row `db.x7.bx.q2x.b1.f5`) of a later one. NCBI
// BLAST+ 2.17.0 takes the second query for the sequence where the format's scope holds it (its
// outfmt 5 ends with an exception). LOSAT writes the sequence in both, the same fields, and each
// format as its command line alone.
#[test]
fn a_hit_with_a_querys_generated_id_is_itself_in_every_format() {
    let fixture = "tests/db_search/x7r/bx2.fa";
    let database = "tests/db_search/x7r/pq2x";
    let padded = with_padded_first_record(fixture, b'N', 10_002);
    let padded = padded.0.display().to_string();
    let own = database_own_records(database);
    let mut fields = Vec::new();
    for query in [fixture, &padded] {
        let argv = [
            "losat", "blastx", "-query", query, "-db", database, "-evalue", "0.01",
        ];
        assert_rows_show_their_records(&argv, &own, &["lcl|Query_2"]);
        for formats in [["6", "5"], ["5", "6"]] {
            assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
        }
        let shown = [("6 qseqid sseqid slen sseq", false)];
        let (result, mut sinks, _) = search_refusing(&argv, &shown);
        assert_eq!(result, Ok(()), "{query}");
        fields.push(sinks.remove(0));
    }
    assert!(!fields[0].is_empty() && fields[0] == fields[1]);
}

// The pairwise and query-anchored reports of a `-db` call whose hit has a query's Seq-id: lcl|kcm1,
// the query's own (NCBI BLAST+ 2.17.0 ends outfmt 1 and 3 with an exception of the query-anchored
// section's merge, rows db.x73.bx.v_minus.*); gnl|PIG|x001, the second query's, whose lookup NCBI's
// loader throws on (row db.x73.bx.thr.f0); and gi|91008|lcl|kcd8, hit by lcl|kcz2, whose display id
// is the record lcl|kcd8 that `-query_loc` skips (NCBI's outfmt 0 writes that record's title, rows
// db.x73.bx.disp.skip.ql.*). LOSAT writes the database sequence in every format, and each format of a
// call as its command line alone, in the engine's own call and in the library's.
#[test]
fn a_hit_with_a_querys_seq_id_is_itself_in_the_pairwise_reports() {
    let search = |database: &'static str, query: &'static str, evalue: &'static str| {
        [
            "losat",
            "blastx",
            "-db",
            database,
            "-query",
            query,
            "-evalue",
            evalue,
            "-parse_deflines",
        ]
    };
    let own = search(
        "tests/db_search/kbx73/kcm_p",
        "tests/db_search/kbx73/kcm1_n.fna",
        "1e-10",
    );
    assert_formats_as_alone(
        &own,
        &["8", "1", "0", "3", "6"].map(|outfmt| (outfmt, false)),
    );
    assert_owned_formats_as_alone(
        &own,
        &["11", "1", "0", "3", "8", "6", "5"].map(|outfmt| (outfmt, false)),
    );
    let records = fasta_own_records(&["tests/db_search/kbx73/kcm_p.fa"]);
    assert_rows_show_their_records(&own, &records, &["lcl|kcm1"]);
    assert_pairwise_title(&own, "\nkcm1 kcm protein subject ");

    let throws = search(
        "tests/db_search/t5/ppig1",
        "tests/db_search/kbx73/thr_nqy.fna",
        "1e-5",
    );
    assert_formats_as_alone(&throws, &["8", "0", "6"].map(|outfmt| (outfmt, false)));
    assert_owned_formats_as_alone(&throws, &["8", "0", "6"].map(|outfmt| (outfmt, false)));
    let letters = fixture_letters("tests/db_search/t5/hd_q1.faa");
    let record = OwnRecord::new("gnl|PIG|x001 throwing record", &letters);
    assert_rows_show_their_records(&throws, &[record], &["gnl|PIG|x001"]);
    assert_pairwise_title(&throws, "x001 throwing record ");

    let skipped = search(
        "tests/db_search/kb12c/kcp",
        "tests/db_search/kb12c/qnn_skip_1.fna",
        "1e-10",
    );
    let skipped = [&skipped[..], &["-query_loc", "41-400"]].concat();
    assert_formats_as_alone(&skipped, &["6", "0", "7"].map(|outfmt| (outfmt, false)));
    let records = fasta_own_records(&[KCP]);
    assert_rows_show_their_records(&skipped, &records, &["gi|91008|lcl|kcd8"]);
    assert_pairwise_title(&skipped, "\nkcd8 kc12c disp subject ");
}

// Two database sequences that follow each other in the hits and whose Seq-align ids match
// (`gb|DDD00004|` and `gb|DDD00004.1|` of `ids/pfound_v5`) are two hits, each with its own record, in
// every format (NCBI BLAST+ 2.17.0's outfmt 0 and 5 show them as one, row `db.id.blastx.joined.5`).
#[test]
fn two_sequences_whose_ids_match_are_two_hits() {
    let argv = [
        "losat",
        "blastx",
        "-db",
        "tests/db_search/ids/pfound_v5",
        "-query",
        "tests/db_search/ids/pfound_q4.fna",
        "-evalue",
        "1e-20",
    ];
    for formats in [["5", "0"], ["0", "5"], ["6", "16"]] {
        assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
    }
    let own = fasta_own_records(&["tests/db_search/ids/pfound.faa"]);
    assert_rows_show_their_records(&argv, &own, &["gb|DDD00004|", "gb|DDD00004.1|"]);
    for (outfmt, hit) in [("5", "<Hit_num>"), ("0", "\n>")] {
        let report = search_refusing(&argv, &[(outfmt, false)]).1.remove(0);
        let report = String::from_utf8_lossy(&report);
        assert_eq!(report.matches(hit).count(), 2, "outfmt {outfmt}: {report}");
    }
}

// BLASTX: a call whose formats all failed alone ends the run, as each format's run alone ended with
// its refusal (line RG item X7-2h PR 1, F7h): no later batch is read or searched, also where the call
// takes the hits (LOSAT Web's). (Until the hits were shown as their own records the case was outfmt 0
// of `pdbnorm`'s 1AB8, `support::assert_all_failed_call_ends_run`, which LOSAT's BLASTX now writes:
// the test below.)
#[test]
fn a_call_whose_formats_all_failed_alone_ends_the_run() {
    for hits in [false, true] {
        assert_failing_first_batch_ends_the_run("blastx", 10_002, hits);
    }
}

// The pdb records that NCBI's lookup by the Seq-align id does not give: `pdbnorm`'s 1AB8, of a chain
// number past 126, for which the scope finds no Bioseq, and `pdbdualx`'s record of the Seq-id of its
// record of two chains, whose Bioseq's build throws (`oid headers do not contain target gi/seq_id`).
// BLASTX writes each hit with its own title and letters, under `-show_gis` too, and the call goes on
// to the second batch.
#[test]
fn a_hit_that_no_lookup_gives_is_shown_as_itself() {
    let argv = [
        "losat",
        "blastx",
        "-query",
        "tests/db_search/pdbchain/q_dualx.fna",
        "-db",
        "tests/db_search/pdbchain/pdbdualx",
        "-evalue",
        "1e-10",
        "-show_gis",
    ];
    assert_formats_as_alone(&argv, &["0", "6", "5"].map(|outfmt| (outfmt, false)));
    // The letters of the database's third record.
    let letters = fixture_letters("tests/db_search/pdbchain/q_dualx.faa");
    let own = OwnRecord::new("pdb|1AB1|A other", &letters);
    assert_rows_show_their_records(&argv, &[own], &["pdb|1AB1|A"]);
    let (_file, argv) = super::support::all_failed_call_argv("blastx", (b'N', 10_002));
    let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
    let (result, sinks, _) = search_refusing(&argv, &[("0", false)]);
    assert_eq!(result, Ok(()), "outfmt 0");
    let report = String::from_utf8_lossy(&sinks[0]);
    assert!(!report.contains("Unknown"), "{report}");
    assert_eq!(report.matches("\nQuery= ").count(), 2, "{report}");
}

// The query `gb|AB600001.1|` read with `-parse_deflines` and `-query_loc` against `pdbdualx`, whose
// first record has that Seq-id and whose second one's load throws in NCBI BLAST+ 2.17.0 (rows
// `db.pdbchain.pf9.*`): every hit is written with its own title and letters. Until the hits were
// shown as their own records LOSAT refused the first one at the batch's check of its found queries
// (`support::assert_all_failed_at_the_found_check_ends_there`, a refusal that BLASTX no longer has).
// Each record differs from the query's protein in one letter (`record_letters` of
// `make_pdbchain.py`).
#[test]
fn hits_beside_the_querys_own_id_are_each_their_own_record() {
    let letters = fixture_letters("tests/db_search/pdbchain/q_pdb1ab1.fna");
    let protein = fixture_letters("tests/db_search/pdbchain/q_pdb1ab1.faa");
    let changed = |at: usize| {
        let mut letters = protein.clone();
        letters[at] = if letters[at] == b'W' { b'Y' } else { b'W' };
        letters
    };
    let own = [
        OwnRecord::new("gb|AB600001.1| first", &changed(10)),
        OwnRecord::new("pdb|1AB1|A|pdb|1AB1|B dual", &changed(20)),
    ];
    let query = TempFasta::new("own_id_beside.fna", &[("gb|AB600001.1| q1", &letters)]);
    let query = query.0.display().to_string();
    let argv = [
        "losat",
        "blastx",
        "-db",
        "tests/db_search/pdbchain/pdbdualx",
        "-query",
        &query,
        "-parse_deflines",
        "-query_loc",
        "1-600",
        "-evalue",
        "1e-10",
    ];
    assert_formats_as_alone(&argv, &["0", "6", "5"].map(|outfmt| (outfmt, false)));
    let reported = ["gb|AB600001.1|", "pdb|1AB1|A|pdb|1AB1|B"];
    assert_rows_show_their_records(&argv, &own, &reported);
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
    " EEE00005  duplicated record                                                           466   2e-174  \n",
    "\n",
    "                                   Homo sapiens (human) [primates]                                   \n",
    " EEE00005  duplicated record                                                           466   2e-174  \n",
);

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:989-993, 1031-1034
// BLASTX: two copies of one record with other taxids, and between them in the hit list a sequence
// without a taxid, of which the organism report writes nothing: both copies are written, each under its
// own organism. The report is NCBI BLAST+ 2.17.0's of the same search with another id for the last copy.
#[test]
fn a_copy_after_a_hit_without_an_organism_stays_in_the_organism_report() {
    let test = "a_copy_after_a_hit_without_an_organism_stays_in_the_organism_report";
    let taxdb = crate_dir().join("tests/seqdb/taxdb/good");
    let vars = [("BLASTDB", taxdb.to_str().expect("a UTF-8 path"))];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    // Outfmt 1 to 4 keep the rows of the copies together, so they are not among these.
    let formats = ["18", "0", "5", "15", "16"];
    let taxids = [Some("9606"), None, Some("99990")];
    let reports = super::support::reports_of_copies_around_another_hit("blastx", taxids, &formats);
    assert_eq!(reports[0], ORGANISMS_OF_TWO_COPIES);
}

/// [`a_querys_masks_are_not_read_in_a_subject_with_its_seq_id`] for the subjects `subjects` of
/// `option`.
fn assert_querys_masks_are_its_own(option: &str, subjects: &str) {
    let argv = [
        "losat",
        "blastx",
        option,
        subjects,
        "-evalue",
        "1e-5",
        "-lcase_masking",
    ];
    let query = "tests/db_search/kb12d/q_blastx_V_ap_lc.fa";
    let ids = ("KCW92061", "KCW92095");
    let report = super::support::assert_pairwise_reports_as_of_another_id(&argv, query, ids);
    // The query's rows without a letter in lower case.
    let rows: Vec<&str> = report
        .lines()
        .filter(|line| line.starts_with("Query  "))
        .collect();
    assert!(!rows.is_empty(), "{option}: {report}");
    for row in rows {
        let letters = row.split_whitespace().nth(2).expect("the row's letters");
        assert_eq!(letters, letters.to_uppercase(), "{option}: {report}");
    }
}

// BLASTX: a query's masks lie on its own letters. The query's lower-case nucleotides 301 to 360 lie
// past its alignment (1 to 300 with residues 281 to 380 of the subject of its Seq-id); NCBI BLAST+ 2.17.0
// reads them in the subject's record there and writes the query's residues 21 to 78 in lower case (row
// db.kb12d.blastx.V.ap.lc.f0), but not where the ids differ.
#[test]
fn a_querys_masks_are_not_read_in_a_subject_with_its_seq_id() {
    assert_querys_masks_are_its_own("-db", "tests/db_search/kb12d/db_blastx");
}

// The same of a `-subject` record.
#[test]
fn a_querys_masks_are_not_read_in_a_subject_record_with_its_seq_id() {
    assert_querys_masks_are_its_own("-subject", "tests/db_search/kb12d/db_blastx.fa");
}

// `-db_soft_mask` and `-db_hard_mask`: two databases with one Seq-id, of other letters and other
// stored masks. Each hit's rows show the masks that its own database stores for it. NCBI BLAST+
// 2.17.0 shows the last sequence's masks in the rows of both, but not where the ids differ (2027-01-01,
// all of outfmt 0 to 4).
#[test]
fn a_hit_shows_its_own_stored_masks_where_another_sequence_has_its_seq_id() {
    let folder = temp_path("own_db_masks");
    std::fs::create_dir_all(&folder).expect("database folder");
    let path = |name: &str| folder.join(name).display().to_string();
    let first = fixture_letters("tests/db_search/ids/pdup.faa");
    let mut second = first.clone();
    for at in [40, 150] {
        second[at] = if second[at] == b'W' { b'Y' } else { b'W' };
    }
    let lower = |letters: &[u8], range: std::ops::Range<usize>| {
        let mut letters = letters.to_vec();
        letters[range].make_ascii_lowercase();
        String::from_utf8(letters).expect("ASCII letters")
    };
    let records = [lower(&first, 10..30), lower(&second, 60..85)];
    let made = |name: &str, id: &str, letters: &str| -> String {
        let (fasta, masks, database) = (path("in.faa"), path("masks.asnb"), path(name));
        std::fs::write(&fasta, format!(">gb|{id}.1| record\n{letters}\n")).expect("the record");
        let masked = "-parse_seqids -masking_algorithm repeat -masking_options x \
                      -outfmt maskinfo_asn1_bin";
        let mut argv = vec!["-in", &fasta, "-out", &masks];
        argv.extend(masked.split_whitespace());
        let (mut out, mut err) = (Vec::new(), Vec::new());
        crate::api::run_convert2blastmask(&argv, &mut std::io::empty(), &mut out, &mut err)
            .unwrap_or_else(|error| panic!("convert2blastmask: {error}"));
        let mut argv = vec!["-in", &fasta, "-out", &database, "-mask_data", &masks];
        argv.extend(["-dbtype", "prot", "-parse_seqids", "-title", "masked"]);
        crate::api::run_makeblastdb(&argv, &mut std::io::empty(), &mut out, &mut err)
            .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
        database
    };
    let first = made("m", "AAA00001", &records[0]);
    // The names of the databases, not their places in `-db`, give the ordinal ids: the second record
    // comes after the first one, then before it.
    let seconds = ["n", "b"].map(|name| {
        [("same", "AAA00001"), ("other", "AAA00002")]
            .map(|(kind, id)| made(&format!("{name}_{kind}"), id, &records[1]))
    });
    for option in ["-db_soft_mask", "-db_hard_mask"] {
        for second in &seconds {
            let reports = second.each_ref().map(|second| {
                let database = format!("{first} {second}");
                let argv = [
                    "losat",
                    "blastx",
                    "-query",
                    "tests/db_search/ids/ndup_q.fna",
                    "-db",
                    &database,
                    option,
                    "40",
                    "-seg",
                    "no",
                    "-evalue",
                    "1e-10",
                ];
                let formats = ["0", "1", "2", "3", "4"].map(|outfmt| (outfmt, false));
                let (result, sinks, _) = search_refusing(&argv, &formats);
                assert_eq!(result, Ok(()), "{argv:?}");
                sinks
                    .into_iter()
                    .map(|sink| {
                        String::from_utf8(sink)
                            .expect("UTF-8 report")
                            .replace("AAA00002", "AAA00001")
                    })
                    .collect::<Vec<_>>()
            });
            let [shown, expected] = reports;
            for (outfmt, (report, expected)) in shown.iter().zip(&expected).enumerate() {
                assert_eq!(report, expected, "{option}: outfmt {outfmt}");
            }
            assert_rows_have_the_stored_masks(&shown[0], &records);
        }
    }
    let _ = std::fs::remove_dir_all(&folder);
}

/// The subject rows of each of the two hits of the outfmt 0 report `report` are letters of one of
/// `records`, in lower case where the record is, each record once.
fn assert_rows_have_the_stored_masks(report: &str, records: &[String; 2]) {
    let mut found: Vec<usize> = report
        .split("\n>")
        .skip(1)
        .map(|hit| {
            let mut start = None;
            let letters: String = hit
                .lines()
                .filter(|line| line.starts_with("Sbjct  "))
                .map(|line| {
                    let words: Vec<&str> = line.split_whitespace().collect();
                    start.get_or_insert(words[1].parse::<usize>().expect("a coordinate"));
                    words[2].replace('-', "")
                })
                .collect();
            let start = start.expect("a subject row") - 1;
            records
                .iter()
                .position(|record| record[start..].starts_with(&letters))
                .unwrap_or_else(|| panic!("no record has the rows {letters}: {report}"))
        })
        .collect();
    found.sort_unstable();
    assert_eq!(found, [0, 1], "{report}");
}

// BLASTX: three copies of one record in three databases, another record's hit between the second and
// the third (`JHA00006.1`), have their rows together in the query-anchored formats: NCBI BLAST+
// 2.17.0's default run writes the bytes of the rows db.sortjoin.blastx.pf1.join.{1,3}, which have
// PRE_FETCH_SEQS_LIMIT=1.
#[test]
fn copies_of_a_record_apart_from_each_other_have_their_query_anchored_rows_together() {
    let argv = [
        "losat",
        "blastx",
        "-query",
        "tests/db_search/ids/njoin_q.fna",
        "-db",
        "tests/db_search/ids/pjoin_abc",
    ];
    for outfmt in ["1", "3"] {
        let row = format!("tests/fixtures/db_search/db.sortjoin.blastx.pf1.join.{outfmt}.out");
        let section = |report: &[u8]| {
            let report = String::from_utf8(report.to_vec()).unwrap();
            let start = report.find("\nQuery_1 ").expect("a query row");
            let end = report.find("\nLambda ").expect("the statistics");
            report[start..end].to_string()
        };
        let report = search_refusing(&argv, &[(outfmt, false)]).1.remove(0);
        let ncbi = std::fs::read(row).unwrap();
        assert_eq!(section(&report), section(&ncbi), "outfmt {outfmt}");
    }
}

// BLASTX: two databases hold one record without a title, of the same letters, and one of them gives it a
// taxid. The joined hit has the names of the copy with the lowest ordinal id in the description line
// and in the alignment heading: the title that is made of the organism is there where the copy
// has the taxid, and only there. The ordinal ids follow the names of the databases, not their places in
// `-db`. The headings are NCBI BLAST+ 2.17.0's of two such databases, in both orders (2027-01-01).
#[test]
fn joined_copies_without_a_title_have_the_organism_of_the_first_copy_in_their_heading() {
    let test = "joined_copies_without_a_title_have_the_organism_of_the_first_copy_in_their_heading";
    let taxdb = crate_dir().join("tests/seqdb/taxdb/good");
    let vars = [("BLASTDB", taxdb.to_str().expect("a UTF-8 path"))];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let folder = temp_path("untitled_copies");
    std::fs::create_dir_all(&folder).expect("database folder");
    let path = |name: &str| folder.join(name).display().to_string();
    let letters = fixture_letters("tests/db_search/ids/pdupe.faa");
    let letters = String::from_utf8(letters).expect("ASCII letters");
    let fasta = path("record.faa");
    std::fs::write(&fasta, format!(">gb|AAA70001.1|\n{letters}\n")).expect("the record");
    let made = |name: &str, taxid: &[&str]| {
        let database = path(name);
        let mut argv = vec!["-in", &fasta, "-dbtype", "prot", "-parse_seqids"];
        argv.extend(["-title", name, "-out", &database]);
        argv.extend(taxid);
        let (mut out, mut err) = (Vec::new(), Vec::new());
        crate::api::run_makeblastdb(&argv, &mut std::io::empty(), &mut out, &mut err)
            .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
        database
    };
    let human = made("m", &["-taxid", "9606"]);
    let (after, before) = (made("n", &[]), made("b", &[]));
    for (none, name) in [
        (after, "AAA70001.1 unnamed protein product [Homo sapiens]"),
        (before, "AAA70001.1 unnamed protein product"),
    ] {
        let database = format!("{human} {none}");
        let argv = [
            "losat",
            "blastx",
            "-query",
            "tests/db_search/ids/ndup_q.fna",
            "-db",
            &database,
            "-evalue",
            "1e-10",
        ];
        let report = search_refusing(&argv, &[("0", false)]).1.remove(0);
        let report = String::from_utf8(report).expect("UTF-8 report");
        let headings: Vec<&str> = report
            .lines()
            .filter_map(|line| line.strip_prefix('>'))
            .map(str::trim_end)
            .collect();
        assert_eq!(headings, [name], "{report}");
        // The description line: the name, then the score.
        let described: Vec<&str> = report
            .lines()
            .filter(|line| line.starts_with("AAA70001.1 "))
            .collect();
        assert_eq!(described.len(), 1, "{report}");
        let rest = described[0].strip_prefix(name).expect("the name");
        assert!(!rest.contains('['), "{report}");
    }
    let _ = std::fs::remove_dir_all(&folder);
}

// q0 (`t5/hd_q0.fna`) hits `gb|DUP00001.1|`, which `pdo_same` (of a UTF8String title) and `pds` both
// hold. NCBI BLAST+ 2.17.0 looks a hit of `pds` up by its Seq-id and reads `pdo_same`'s copy, with
// the warning of its title. BLASTX looks no hit up, so no format has a line of its own.
#[test]
fn no_format_reads_another_copy_of_its_hit() {
    let database = super::support::db_search_volumes(&["t5/pdo_same", "t5/pds"]);
    let argv = [
        "losat",
        "blastx",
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
        let (refused, receivers) = super::support::assert_receivers_as_alone(&argv, &formats);
        assert_eq!(refused, [None, None], "{formats:?}");
        assert!(
            receivers.iter().all(Vec::is_empty),
            "{formats:?}: {receivers:?}"
        );
    }
    let letters = fixture_letters("tests/db_search/t5/hd_q0.faa");
    let own = OwnRecord::new("gb|DUP00001.1| subject record", &letters);
    assert_rows_show_their_records(&argv, &[own], &["gb|DUP00001.1|"]);
}

// BLASTX: with one query a batch and the prefetch off, NCBI BLAST+ 2.17.0 ends the run at a load in the
// second query's report (`multidb/mix2_qcx.fna`: the lookup of `pa`'s subject walks `put`, which has no
// accession table). LOSAT writes the hits' own records and goes on to a third batch, `tchar/tc_v5z_p`'s
// z1, which it refuses: the call's refusal as the run's alone.
#[test]
fn a_run_goes_on_past_a_lookup_that_throws_to_a_refused_batch() {
    let test = "a_run_goes_on_past_a_lookup_that_throws_to_a_refused_batch";
    let vars = [("BATCH_SIZE", "1"), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if !crate::lib_child_support::in_child(module_path!(), test, &vars) {
        return;
    }
    let fixtures = crate_dir().join("tests/db_search");
    let read = |name: &str| std::fs::read_to_string(fixtures.join(name)).expect(name);
    let (mut text, qv5z) = (read("multidb/mix2_qcx.fna"), read("tchar/tc_qv5z.fna"));
    text.push_str(&qv5z[qv5z.find(">qz ").expect("z1's query")..]);
    let file = TempFasta(temp_path("run_end_refused_batch.fna"));
    std::fs::write(&file.0, text).expect("the query file");
    let refused = file.0.display().to_string();
    let database =
        super::support::db_search_volumes(&["multidb/pa", "multidb/put", "tchar/tc_v5z_p"]);
    let argv = |query| {
        [
            "losat",
            "blastx",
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
    super::several_formats::assert_mix2_rows(&argv("tests/db_search/multidb/mix2_qcx.fna"));
    let argv = argv(refused.as_str());
    let outfmt = "6 qseqid slen";
    let alone = search_refusing(&argv, &[(outfmt, false)])
        .0
        .expect_err("the run alone refuses z1's batch");
    assert!(
        alone.contains("has a stored Seq-id with a byte outside"),
        "the run alone: {alone}"
    );
    let (call, _, format) = search_refusing(&argv, &[(outfmt, true)]);
    assert_eq!(call.err().or(format[0].clone()), Some(alone), "the call");
}

// BLASTX: a call whose formats all failed alone at the `-db` list's sums check ends there, before
// the search (`assert_all_failed_at_the_sums_check_ends_there`; line RG item X7-2h PR 1, docs check
// FC2H-7 3).
#[test]
fn a_call_whose_formats_all_failed_at_the_sums_check_ends_there() {
    super::support::assert_all_failed_at_the_sums_check_ends_there("blastx");
}

// BLASTX: a call whose formats all failed alone at the run's checks of the `-subject` records
// (`RecordsParsed::of`: outfmt 0 refuses a protein title that NCBI's outfmt 0 reads past the end
// of) ends there, as the format's run alone (line RG item X7-2h PR 1, F7h, write 3): no outfmt 0
// prolog, and the first batch is neither read (its records' reader messages) nor searched.
#[test]
fn a_call_whose_formats_all_failed_at_the_subjects_checks_ends_there() {
    let subject = TempFasta::new(
        "all_failed_head_subject.faa",
        &[("s1 , ,", &pdbnorm_1ab8_letters())],
    );
    let subject = subject.0.display().to_string();
    let argv = [
        "losat",
        "blastx",
        "-query",
        "tests/fixtures/fasta_input/batch_late_warn.nuc.fa",
        "-subject",
        &subject,
        "-parse_deflines",
    ];
    assert_failed_alone_as_alone(&argv, "0", &[]);
}

// Two copies of one record, `lcl|Subject_N`, of which the second in the order of the ordinal ids has
// a taxid. A table prints the first word of each copy's title as its id, which hangs on the taxonomy
// database where the title is made with the organism's name (TBLASTX, no title: `Homo` with a good
// database) or ends in ']' (BLASTX). So with a damaged database the message that says why the id is
// another one is there, once, with the prefetch and without it; a table without an id reads the
// first copy alone and has no message. NCBI BLAST+ 2.17.0 writes the first copy's id twice and no message
// (probe of review 3 of #2707, 2027-01-01).
fn assert_a_copys_named_id_has_its_message() {
    let folder = temp_path("named_copies");
    std::fs::create_dir_all(&folder).expect("database folder");
    let path = |name: &str| folder.join(name).display().to_string();
    let query = "tests/db_search/ids/ndup_q.fna";
    let letters = String::from_utf8(fixture_letters(query)).expect("ASCII letters");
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
    let untitled = format!("{} {}", made("an", &[]), made("bt", &["-taxid", "9606"]));
    let bracket = super::support::db_search_volumes(&["ids/psubjb_at"]);
    for (program, database, ids) in [
        ("tblastx", &untitled, ["Subject_1", "Subject_1"]),
        ("blastx", &bracket, ["alpha,", "alpha,"]),
    ] {
        for (outfmt, messages) in [("6", 1), ("6 sseqid evalue", 1), ("6 evalue", 0)] {
            let argv = [
                "losat",
                program,
                "-query",
                query,
                "-db",
                database,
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
            let column = usize::from(outfmt == "6");
            let shown: Vec<&str> = (rows.lines())
                .filter_map(|row| row.split('\t').nth(column))
                .collect();
            assert_eq!(shown.len(), 2, "{program} {outfmt}: {rows}");
            if messages > 0 {
                assert_eq!(shown, ids, "{program} {outfmt}");
            }
        }
    }
    let _ = std::fs::remove_dir_all(&folder);
}

#[test]
fn a_copys_named_id_has_its_message_with_the_prefetch() {
    let test = "a_copys_named_id_has_its_message_with_the_prefetch";
    let taxdb = crate_dir().join("tests/seqdb/taxdb/bad_magic");
    let vars = [("BLASTDB", taxdb.to_str().expect("a UTF-8 path"))];
    if crate::lib_child_support::in_child(module_path!(), test, &vars) {
        assert_a_copys_named_id_has_its_message();
    }
}

#[test]
fn a_copys_named_id_has_its_message_without_the_prefetch() {
    let test = "a_copys_named_id_has_its_message_without_the_prefetch";
    let taxdb = crate_dir().join("tests/seqdb/taxdb/bad_magic");
    let taxdb = taxdb.to_str().expect("a UTF-8 path");
    let vars = [("BLASTDB", taxdb), ("PRE_FETCH_SEQS_LIMIT", "0")];
    if crate::lib_child_support::in_child(module_path!(), test, &vars) {
        assert_a_copys_named_id_has_its_message();
    }
}
