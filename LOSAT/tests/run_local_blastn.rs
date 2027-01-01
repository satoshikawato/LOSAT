//! The BLASTN search of `losat::api` (which calls the shared entry `run_local`) writes several
//! output formats from one search. Every format must be byte-identical to the CLI run that
//! requests only that format, and the warnings must equal that run's standard error. (Identity of
//! outfmt 0 with NCBI is checked by docs/evidence/losat_web_e2a/check_losat.py over the frozen
//! fixtures.) (Identity with the previous release over the regression manifests is checked by
//! docs/evidence/losat_web_e1a/capture_outputs.py.) The entry's own contract (its observer, its
//! refusals, its errors) is checked in the crate, `LOSAT/src/api/local_blast_tests/blastn.rs`.

use crate::support::run_local::{cli_out_path, fixture_sequence, Files, TempFasta};
use crate::support::run_local_bodies::{self as bodies, cli_format, cli_raw};
use losat::api::{Outcome, Program};

const FORMATS: [&str; 12] = [
    "0", "6", "7", "8", "9", "12", "5", "15", "16", "11", "17", "17 SQ SR",
];

/// The SAM document of BLASTN without the CL tag of its @PG line (`bodies::without_sam_cl`).
fn without_sam_cl(document: &[u8]) -> Vec<u8> {
    bodies::without_sam_cl(document, "blastn")
}

#[test]
fn the_sam_cl_rule_hides_the_command_line_and_nothing_else() {
    let with: &[u8] = concat!(
        "@HD\tVN:1.2\n@SQ\tSN:Query_1\tLN:3\n@PG\tID:0\tVN:LOSAT ",
        env!("CARGO_PKG_VERSION"),
        "\tCL:/x/blastn -a \tPN:blastn\nr\t0\n"
    )
    .as_bytes();
    let without: &[u8] = concat!(
        "@HD\tVN:1.2\n@SQ\tSN:Query_1\tLN:3\n@PG\tID:0\tVN:LOSAT ",
        env!("CARGO_PKG_VERSION"),
        "\tPN:blastn\nr\t0\n"
    )
    .as_bytes();
    let other_cl: &[u8] = concat!(
        "@HD\tVN:1.2\n@SQ\tSN:Query_1\tLN:3\n@PG\tID:0\tVN:LOSAT ",
        env!("CARGO_PKG_VERSION"),
        "\tCL:losat blastn -b \tPN:blastn\nr\t0\n"
    )
    .as_bytes();
    assert_eq!(without_sam_cl(with), without);
    assert_eq!(without_sam_cl(other_cl), without);
    assert_eq!(without_sam_cl(without), without);
    // Any other byte is compared: a record, the header, the program name.
    let changed_record = with
        .iter()
        .map(|&b| if b == b'r' { b's' } else { b })
        .collect::<Vec<u8>>();
    assert_ne!(without_sam_cl(&changed_record), without);
    let changed_sq = String::from_utf8(with.to_vec())
        .unwrap()
        .replace("LN:3", "LN:4");
    assert_ne!(without_sam_cl(changed_sq.as_bytes()), without);
    let changed_pn = String::from_utf8(with.to_vec())
        .unwrap()
        .replace("PN:blastn", "PN:blastx");
    assert_ne!(without_sam_cl(changed_pn.as_bytes()), without);
}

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

    /// The library's search of `formats` with the options `extra`, with the files' paths as the
    /// names that the reports show, as the CLI shows them.
    fn collect(&self, formats: &[&str], extra: &[&str]) -> Outcome {
        Files::new(Program::Blastn, &self.query.0, &self.subject.0).collect(formats, extra)
    }

    /// The CLI output file and standard error of one single-format run, with a SAM document's
    /// CL tag removed (`without_sam_cl`).
    fn cli(&self, outfmt: &str, extra: &[&str]) -> (Vec<u8>, Vec<u8>) {
        cli_format("blastn", &self.query.0, &self.subject.0, outfmt, extra)
    }
}

/// The frozen fixtures and the oracle compare a SAM document without its CL tag (both sides), so
/// they cannot see a CLI that drops the tag or a library that writes one: the CLI document has
/// `CL:` with its own command line (the program path first), a `run_local` document has none.
#[test]
fn the_cli_writes_a_cl_tag_and_the_library_none() {
    let inputs = Inputs::new();
    let head: &[u8] = concat!("\n@PG\tID:0\tVN:LOSAT ", env!("CARGO_PKG_VERSION")).as_bytes();
    let tag = |document: &[u8]| -> Option<String> {
        let at = document
            .windows(head.len())
            .position(|window| window == head)?
            + head.len();
        let line = document[at..].split(|&byte| byte == b'\n').next()?;
        line.starts_with(b"\tCL:")
            .then(|| String::from_utf8_lossy(line).into_owned())
    };
    for outfmt in ["17", "17 SQ SR"] {
        let (cli, _) = cli_raw("blastn", &inputs.query.0, &inputs.subject.0, outfmt, &[]);
        let line =
            tag(&cli).unwrap_or_else(|| panic!("the CLI document of {outfmt} has no CL tag"));
        let query = inputs.query.0.display().to_string();
        assert!(
            line.starts_with(&format!(
                "\tCL:{} blastn -query {query} -subject ",
                env!("CARGO_BIN_EXE_losat")
            )) && line.ends_with(&format!(
                " -outfmt {outfmt} -out {} \tPN:blastn",
                cli_out_path(&inputs.query.0, outfmt).display()
            )),
            "{line}"
        );
        let library = inputs.collect(&[outfmt], &[]).reports.remove(0).bytes;
        assert!(
            tag(&library).is_none()
                && library
                    .windows(head.len() + 11)
                    .any(|window| window == [head, b"\tPN:blastn\n"].concat()),
            "the library document of {outfmt} has a CL tag or no @PG line"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-467
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2894-2978
#[test]
fn every_format_of_one_search_matches_the_cli_run_of_that_format() {
    let inputs = Inputs::new();
    let searches = bodies::every_format(
        Program::Blastn,
        "blastn",
        &inputs.query.0,
        &inputs.subject.0,
        &FORMATS,
        &[
            &[],
            &["-max_target_seqs", "1"],
            &["-task", "blastn"],
            &["-num_threads", "2"],
            // The culling writer and pipe (`-culling_limit`) act on every path of the shared entry.
            &["-culling_limit", "1"],
        ],
    );
    let row_counts: Vec<usize> = searches.iter().map(|search| search.hsps.len()).collect();
    assert!(
        row_counts[1] < row_counts[0],
        "-max_target_seqs 1 must drop a subject of this fixture: {row_counts:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:770-786
// The tabular reports with a field list or a delimiter, and outfmt 10 and 20 (line CLI C2), of
// one search: each equals its run alone and the CLI run of that format, beside the default 6.
#[test]
fn custom_tabular_formats_of_one_search_match_the_cli_run_of_that_format() {
    const CUSTOM: [&str; 5] = [
        "6",
        "7 std qcovs qcovus qcovhsp sstrand staxid slen",
        "10 qseqid sseqid qseq sseq btop nident positive ppos",
        "20 delim=| qseqid sallseqid sacc stitle frames qlen",
        "6 delim=, std",
    ];
    let inputs = Inputs::new();
    bodies::custom_tabular(
        Program::Blastn,
        "blastn",
        &inputs.query.0,
        &inputs.subject.0,
        &CUSTOM,
        &[&[], &["-task", "blastn"], &["-num_threads", "2"]],
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-274,299-300
// LOSAT searches NCBI's query batches, so an invalid query after the first batch is
// reported with the batch that holds it: every format succeeds, as the CLI run does (the
// bytes against NCBI are checked by docs/evidence/losat_web_e2f/check_inputs.py).
#[test]
fn an_invalid_query_after_the_first_batch_is_reported_with_its_batch() {
    let genome = fixture_sequence("LC738884.fasta");
    for n_residues in [40, 150] {
        let all_n = vec![b'N'; n_residues];
        let query = TempFasta::new(
            "blastn_batches.fna",
            &[
                ("first_batch", &genome[0..6_000]),
                ("all_n", &all_n),
                ("valid", &genome[10_000..12_000]),
            ],
        );
        let subject = TempFasta::new("blastn_batches_subject.fna", &[("s", &genome[0..20_000])]);
        let inputs = Inputs { query, subject };
        for outfmt in FORMATS {
            let result = Files::new(Program::Blastn, &inputs.query.0, &inputs.subject.0)
                .try_collect(&[outfmt], &[]);
            let outcome = result.unwrap_or_else(|error| {
                panic!("{n_residues} N, outfmt {outfmt}: {error}");
            });
            let (cli_output, cli_stderr) = inputs.cli(outfmt, &[]);
            assert_eq!(
                outcome.reports[0].bytes, cli_output,
                "{n_residues} N, outfmt {outfmt}"
            );
            assert_eq!(
                outcome.diagnostics, cli_stderr,
                "{n_residues} N, outfmt {outfmt}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:773-788
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-636
// A record without residues stays in its role (oracle BI e01, e02, e06, e10): a subject
// gets its warning before the search, counts in the database statistics and never hits; a
// query gets its warning before its report, which has no hits, and is counted.
#[test]
fn records_without_residues_are_kept_with_ncbis_warnings() {
    bodies::records_without_residues(Program::Blastn, "blastn", &FORMATS);
}
