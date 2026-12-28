//! The search strategy file of a run (`-export_search_strategy`, line RG item F1w): a file of the
//! run (stream 8) under the name as typed, with the bytes that the command line writes to the file
//! for the argv, which are NCBI BLAST+ 2.17.0's (`LOSAT/tests/fixtures/strategy`, the rows of
//! `LOSAT/tests/export_search_strategy.rs`, in LOSAT's words: `losat_output_bytes`), and the command
//! line's errors and refusals of the name.

use super::*;
use std::collections::BTreeMap;

fn fasta(name: &str) -> Vec<u8> {
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../LOSAT/tests/fasta");
    std::fs::read(format!("{root}/{name}")).unwrap()
}

/// NCBI's strategy file of the row `name` of `LOSAT/tests/fixtures/strategy/cases.tsv`, in LOSAT's
/// words.
fn frozen(name: &str) -> Vec<u8> {
    let root = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../LOSAT/tests/fixtures/strategy"
    );
    losat::web_adapter::losat_output_bytes(&std::fs::read(format!("{root}/{name}.ss")).unwrap())
        .into_owned()
}

/// The result of `run` of `words` (program name first) on the FASTA files `query` and `subject`
/// (of `LOSAT/tests/fasta`), and the bytes of each stream that it emitted, joined.
fn run_files_of(
    words: &[&str],
    query: &str,
    subject: &str,
) -> (Result<(), String>, BTreeMap<u32, Vec<u8>>) {
    run_inputs_of(words, &fasta(query), &fasta(subject))
}

/// `run_files_of` with the FASTA bytes `query` and `subject`.
fn run_inputs_of(
    words: &[&str],
    query: &[u8],
    subject: &[u8],
) -> (Result<(), String>, BTreeMap<u32, Vec<u8>>) {
    let program = Program::parse(words[0]).unwrap();
    let (query, _) = crate::store::register(words[0], 0, true, false, query).unwrap();
    let (subject, _) = crate::store::register(words[0], 1, true, false, subject).unwrap();
    crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
    let result = crate::store::with_inputs(
        program,
        query,
        subject,
        words,
        Some(true),
        |queries, end, subjects, ids| run_with_ids(words, queries, end, subjects, ids),
    );
    crate::store::release(query).unwrap();
    crate::store::release(subject).unwrap();
    let mut streams = BTreeMap::new();
    crate::emit::EMITTED.with(|emitted| {
        for (stream, bytes) in emitted.borrow().iter() {
            streams
                .entry(*stream)
                .or_insert_with(Vec::new)
                .extend_from_slice(bytes);
        }
    });
    (result.unwrap(), streams)
}

/// The files of the run (stream 8), by name.
fn files(streams: &BTreeMap<u32, Vec<u8>>) -> Vec<(String, Vec<u8>)> {
    streams
        .get(&STREAM_RUN_FILES)
        .map(|archive| {
            crate::zip::read(archive)
                .into_iter()
                .map(|(name, bytes)| (String::from_utf8(name).unwrap(), bytes))
                .collect()
        })
        .unwrap_or_default()
}

/// The rows of `cases.tsv` with `-subject` that a browser's run takes as it is (no environment):
/// the row, the program, its query and subject (of `LOSAT/tests/fasta`) and its other words.
const ROWS: [(&str, &str, &str, &str, &[&str]); 8] = [
    (
        "blastp.sub",
        "blastp",
        "outfmt11/arch_bp_q.faa",
        "outfmt11/arch_bp_s.faa",
        &["-outfmt", "6"],
    ),
    (
        "blastp.sub.nd",
        "blastp",
        "outfmt11/arch_bp_q.faa",
        "outfmt11/arch_bp_s.faa",
        &["-num_descriptions", "3", "-num_alignments", "2"],
    ),
    (
        "blastp.sub.qloc",
        "blastp",
        "outfmt11/arch_bp_q.faa",
        "outfmt11/arch_bp_s.faa",
        &["-query_loc", "10-100", "-outfmt", "6"],
    ),
    (
        "blastn.sub",
        "blastn",
        "outfmt11/arch_q.fna",
        "outfmt11/arch_s.fna",
        &["-outfmt", "6"],
    ),
    (
        "blastn.sub.lcase",
        "blastn",
        "outfmt11/arch_lcout.fna",
        "outfmt11/arch_s.fna",
        &["-lcase_masking", "-outfmt", "6"],
    ),
    (
        "blastx.sub",
        "blastx",
        "outfmt11/arch_bx_q.fna",
        "outfmt11/arch_bx_s.faa",
        &["-outfmt", "6"],
    ),
    (
        "tblastn.sub",
        "tblastn",
        "outfmt11/arch_tbn_q.faa",
        "outfmt11/arch_tbn_s.fna",
        &["-outfmt", "6"],
    ),
    (
        "tblastx.sub",
        "tblastx",
        "outfmt11/arch_tbx_q.fna",
        "outfmt11/arch_tbx_s.fna",
        &["-outfmt", "6"],
    ),
];

/// The argv of a row with `-export_search_strategy NAME`.
fn row_argv<'a>(
    row: &(&'a str, &'a str, &'a str, &'a str, &[&'a str]),
    name: &'a str,
) -> Vec<&'a str> {
    let (_, program, query, subject, words) = *row;
    let mut argv = vec![program, "-query", query, "-subject", subject];
    argv.extend_from_slice(words);
    argv.extend(["-export_search_strategy", name]);
    argv
}

/// Each row's file is a file of the run under the command line's name of it (line RG item
/// F1w-r2: `s.asn` for `./s.asn`, `outfmt11/../s.asn` and `/proc/self/cwd/s.asn`), with NCBI's
/// bytes, whatever other searches the run makes (`blastp.sub.nd`: outfmt 0's hit list of 3 and
/// outfmt 6's of 500 are two searches, and the file is the argv's, outfmt 0's), next to the file of
/// `-logfile`, and the outputs are those of the run without the option, also in the folder of the
/// query (`outfmt11/s.asn` next to `-query outfmt11/...`: a folder of the run's files). The start's
/// JSON names the file as the run does (`strategy_file`).
#[test]
fn the_strategy_file_is_a_file_of_the_run_with_the_command_lines_bytes() {
    for row in &ROWS {
        let (name, _, query, subject, _) = *row;
        for (typed, file) in [
            ("s.asn", "s.asn"),
            ("./s.asn", "s.asn"),
            ("outfmt11/s.asn", "outfmt11/s.asn"),
            ("outfmt11/./s.asn", "outfmt11/s.asn"),
            ("outfmt11/../s.asn", "s.asn"),
            ("/proc/self/cwd/s.asn", "s.asn"),
            ("/tmp/s.asn", "/tmp/s.asn"),
            ("/tmp//s.asn", "/tmp/s.asn"),
        ] {
            let words = row_argv(row, typed);
            validate(&words).unwrap();
            assert!(
                start_json(&words)
                    .unwrap()
                    .contains(&format!("\"strategy_file\":\"{file}\"")),
                "{name} {typed}"
            );
            let (result, streams) = run_files_of(&words, query, subject);
            result.unwrap();
            assert_eq!(
                files(&streams),
                [(file.to_string(), frozen(name))],
                "{name} {typed}"
            );
            let plain: Vec<&str> = words[..words.len() - 2].to_vec();
            let (_, without) = run_files_of(&plain, query, subject);
            for stream in [0, 6, 7, 1, STREAM_DIAGNOSTICS] {
                assert_eq!(
                    streams.get(&stream),
                    without.get(&stream),
                    "{name} {stream}"
                );
            }
        }
        let mut words = row_argv(row, "s.asn");
        words.extend(["-logfile", "run.log"]);
        let (result, streams) = run_files_of(&words, query, subject);
        result.unwrap();
        let named: Vec<String> = files(&streams).into_iter().map(|(name, _)| name).collect();
        assert_eq!(named, ["s.asn", "run.log"], "{name}");
    }
}

/// The files of the run (stream 8), each with the option that its entry's comment names.
fn labeled(streams: &BTreeMap<u32, Vec<u8>>) -> Vec<(String, String)> {
    streams
        .get(&STREAM_RUN_FILES)
        .map(|archive| {
            crate::zip::read_with_comments(archive)
                .into_iter()
                .map(|(name, _, comment)| {
                    (
                        String::from_utf8(name).unwrap(),
                        String::from_utf8(comment).unwrap(),
                    )
                })
                .collect()
        })
        .unwrap_or_default()
}

/// Each file of the run carries the option that names it, its entry's comment, by which the host
/// labels it (line RG item F1w-r2, review 3 S1). Where the `-logfile` name and another option's
/// name have one host name but the run opens only the other option's file (the log's directory
/// as written, `/data/..` or `sub/..`, is missing, so the messages stay on the standard error),
/// the one file is that option's: NCBI 2.17.0 blastp makes only the strategy file, and psiblast
/// only the PSSM file. The *start* names both alike (`log_file_name` names a log that a run with
/// those folders makes), so its names cannot tell the files apart.
#[test]
fn each_file_of_the_run_carries_the_option_that_names_it() {
    let row = &ROWS[0];
    let (name, _, query, subject, _) = *row;
    for (log, strategy) in [("/data/../tmp/X", "/tmp/X"), ("sub/../X", "X")] {
        let mut words = row_argv(row, strategy);
        words.extend(["-logfile", log]);
        let start = start_json(&words).unwrap();
        assert!(
            start.contains(&format!(
                "\"log_file_name\":\"{strategy}\",\"strategy_file\":\"{strategy}\""
            )),
            "{start}"
        );
        let (result, streams) = run_files_of(&words, query, subject);
        result.unwrap();
        assert_eq!(files(&streams), [(strategy.to_string(), frozen(name))]);
        assert_eq!(
            labeled(&streams),
            [(strategy.to_string(), "export_search_strategy".to_string())]
        );
    }
    // Both files: each with its own option.
    let mut words = row_argv(row, "s.asn");
    words.extend(["-logfile", "run.log"]);
    let (result, streams) = run_files_of(&words, query, subject);
    result.unwrap();
    assert_eq!(
        labeled(&streams),
        [
            ("s.asn".to_string(), "export_search_strategy".to_string()),
            ("run.log".to_string(), "logfile".to_string()),
        ]
    );
    // psiblast's PSSM files (the PSSM of the last round, `-save_pssm_after_last_round`).
    let psiblast = [
        "psiblast",
        "-query",
        "psiblast/q1b_gi.faa",
        "-subject",
        "psiblast/q1_subj_ids.faa",
        "-num_iterations",
        "2",
        "-save_pssm_after_last_round",
        "-num_descriptions",
        "3",
        "-num_alignments",
        "2",
    ];
    for (log, option, file) in [
        ("/data/../tmp/P", "-out_pssm", "/tmp/P"),
        ("sub/../P", "-out_ascii_pssm", "P"),
    ] {
        let mut words = psiblast.to_vec();
        words.extend([option, file, "-logfile", log]);
        let (result, streams) = run_files_of(&words, words[2], words[4]);
        result.unwrap();
        assert_eq!(
            labeled(&streams),
            [(file.to_string(), option[1..].to_string())],
            "{option}"
        );
    }
}

/// A run that fails after the file is made has what the command line's file has then: empty for an
/// error of the options (`blastp.sub.ungapped`), the request of the batch whose search fails
/// (`blastp.sub.ee`: a query without letters).
#[test]
fn a_run_that_fails_after_the_file_is_made_keeps_the_command_lines_file() {
    for (name, query, words) in [
        (
            "blastp.sub.ungapped",
            "outfmt11/arch_bp_q.faa",
            &["-ungapped", "-outfmt", "6"][..],
        ),
        (
            "blastp.sub.ee",
            "strategy/ee_blastp.faa",
            &["-outfmt", "6"][..],
        ),
    ] {
        let row = (name, "blastp", query, "outfmt11/arch_bp_s.faa", words);
        let argv = row_argv(&row, "s.asn");
        let (result, streams) = run_files_of(&argv, query, "outfmt11/arch_bp_s.faa");
        assert!(result.is_err(), "{name}");
        assert_eq!(
            files(&streams),
            [("s.asn".to_string(), frozen(name))],
            "{name}"
        );
    }
}

/// A run that writes the strategy file writes a record whose first word has a range under
/// `-parse_deflines` with its generated id and the Seq-hist alignment to the defline's id, as the
/// command line's run and NCBI BLAST+ 2.17.0 do (line RG-XT unit U11; LOSAT refused it before).
#[test]
fn a_strategy_run_writes_a_ranged_seq_id_s_seq_hist() {
    use super::tests::registered_streams;
    let words = [
        "blastn",
        "-query",
        "q",
        "-subject",
        "s",
        "-parse_deflines",
        "-outfmt",
        "6",
        "-export_search_strategy",
        "s.asn",
    ];
    let good: &[u8] = b">s1 x\nACGTACGTACGTAAACCCGGGTTTACGTACGTACGTAAACCCGGGTTT\n";
    let ranged: &[u8] = b">rs:3-20 ranged\nACGTACGTACGTAAACCCGGGTTTACGTACGTACGTAAACCCGGGTTT\n";
    for (query, subject, role) in [(ranged, good, "query"), (good, ranged, "subject")] {
        let streams = registered_streams(&words, query, subject);
        let files = files(&streams);
        assert_eq!(files.len(), 1, "{role}");
        let strategy = String::from_utf8_lossy(&files[0].1);
        assert!(
            strategy.contains("hist {") && strategy.contains("local str \"rs\""),
            "{role}: {strategy}"
        );
    }
}

/// SHA-256 of `bytes`, in hex.
fn sha256(bytes: &[u8]) -> String {
    use sha2::{Digest, Sha256};
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

/// The files of the run (stream 8): each name, the option of its entry's comment, its bytes' size
/// and SHA-256.
fn labeled_files(streams: &BTreeMap<u32, Vec<u8>>) -> Vec<(String, String, usize, String)> {
    streams
        .get(&STREAM_RUN_FILES)
        .map(|archive| {
            crate::zip::read_with_comments(archive)
                .into_iter()
                .map(|(name, bytes, comment)| {
                    (
                        String::from_utf8(name).unwrap(),
                        String::from_utf8(comment).unwrap(),
                        bytes.len(),
                        sha256(&bytes),
                    )
                })
                .collect()
        })
        .unwrap_or_default()
}

/// psiblast's PSSM files of `tests/fasta/psiblast/q1b_gi.faa` against `q1_subj_ids.faa` (the last
/// of 2 rounds, `-save_pssm_after_last_round`; line RG item F1w-r3's probes): NCBI
/// BLAST+ 2.17.0's and LOSAT's command line's, size and SHA-256. The ASN.1 PSSM; the ASCII PSSM
/// of round 2, and of round 1 (also the second query's of `PSSM_TWO_QUERIES` runs of 1 round).
const PSSM: (usize, &str) = (
    39_579,
    "6f6879f8f1c6bbf7b67dbb38f940fd0c88bafb5932dd83e5f61b8b2bc1d788f3",
);
const ASCII_ROUND_2: (usize, &str) = (
    6_005,
    "641993a472c6fafe5c1a5f561e032262157bf0ae94b9e8050f0f5cc8b4dc8f24",
);
const ASCII_ROUND_1: (usize, &str) = (
    6_005,
    "0f0bf9804c7d1c1aa7d17aa374c7dcf70b83dfb212f792e37fd9b052433a3330",
);
/// The ASN.1 PSSM of the second query of `two_queries` (1 round).
const PSSM_TWO_QUERIES: (usize, &str) = (
    39_523,
    "e6f063a1f650e7e5e6131e24ed7840c9a8d7eb18e1ea27f742efd2c13bcb824d",
);

/// The argv of psiblast's PSSM probes (line RG item F1w-r3) with `words` after it.
fn psiblast_argv<'a>(two_queries: bool, words: &[&'a str]) -> Vec<&'a str> {
    let mut argv = vec![
        "psiblast",
        "-query",
        "psiblast/q1b_gi.faa",
        "-subject",
        "psiblast/q1_subj_ids.faa",
    ];
    if two_queries {
        argv.extend(["-num_iterations", "1"]);
    } else {
        argv.extend(["-num_iterations", "2"]);
    }
    argv.extend([
        "-save_pssm_after_last_round",
        "-num_descriptions",
        "3",
        "-num_alignments",
        "2",
    ]);
    argv.extend_from_slice(words);
    argv.extend(["-num_threads", "1"]);
    argv
}

/// The query of `psiblast_argv`: `q1b_gi.faa`, and for two queries that protein again under the
/// id `second`.
fn psiblast_query(two_queries: bool) -> Vec<u8> {
    let one = fasta("psiblast/q1b_gi.faa");
    if !two_queries {
        return one;
    }
    let body = &one[one.iter().position(|&byte| byte == b'\n').unwrap()..];
    let mut two = one.clone();
    two.extend_from_slice(b">second query");
    two.extend_from_slice(body);
    two
}

/// Two options that name one file (line RG item F1w-r3; review of F1w-r2): the run's file is the
/// command line's, which is NCBI BLAST+ 2.17.0's (the item's probes), labeled by the option
/// whose opening made it or last emptied it. The log is opened first and appends; a PSSM file
/// (version 0) removes the file of its name and makes another, so the log's file is no file of the
/// run; a numbered PSSM file (`-save_each_pssm`) empties the file of its name. Before F1w-r3 the
/// Web's file was the log's (`L` 0 bytes labeled `logfile`).
#[test]
fn a_file_that_two_options_name_is_the_command_lines_file() {
    let row = |name: &str, option: &str, (size, sha): (usize, &str)| {
        (name.to_string(), option.to_string(), size, sha.to_string())
    };
    for (two_queries, words, expected) in [
        (
            false,
            &["-logfile", "L", "-out_pssm", "L"][..],
            vec![row("L", "out_pssm", PSSM)],
        ),
        (
            false,
            &["-logfile", "L", "-out_ascii_pssm", "L"],
            vec![row("L", "out_ascii_pssm", ASCII_ROUND_2)],
        ),
        (
            false,
            &["-logfile", "E.1", "-out_pssm", "E", "-save_each_pssm"],
            vec![row("E.1", "out_pssm", PSSM), row("E.2", "out_pssm", PSSM)],
        ),
        (
            false,
            &["-logfile", "E.2", "-out_ascii_pssm", "E", "-save_each_pssm"],
            vec![
                row("E.1", "out_ascii_pssm", ASCII_ROUND_1),
                row("E.2", "out_ascii_pssm", ASCII_ROUND_2),
            ],
        ),
        (
            false,
            &["-out_pssm", "F", "-out_ascii_pssm", "F"],
            vec![row("F", "out_ascii_pssm", ASCII_ROUND_2)],
        ),
        (
            false,
            &["-out_pssm", "F", "-out_ascii_pssm", "F", "-save_each_pssm"],
            vec![
                row("F.1", "out_ascii_pssm", ASCII_ROUND_1),
                row("F.2", "out_ascii_pssm", ASCII_ROUND_2),
            ],
        ),
        (
            true,
            &["-logfile", "L", "-out_pssm", "L"],
            vec![row("L", "out_pssm", PSSM_TWO_QUERIES)],
        ),
        (
            true,
            &["-out_pssm", "F", "-out_ascii_pssm", "F"],
            vec![row("F", "out_ascii_pssm", ASCII_ROUND_1)],
        ),
        // Distinct names: each file its own (the run's order: the PSSM file when written, the log
        // at the run's end).
        (
            false,
            &["-logfile", "L", "-out_pssm", "P"],
            vec![
                row("P", "out_pssm", PSSM),
                row(
                    "L",
                    "logfile",
                    (
                        0,
                        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
                    ),
                ),
            ],
        ),
    ] {
        let argv = psiblast_argv(two_queries, words);
        let (result, streams) = run_inputs_of(
            &argv,
            &psiblast_query(two_queries),
            &fasta("psiblast/q1_subj_ids.faa"),
        );
        result.unwrap_or_else(|error| panic!("{words:?}: {error}"));
        assert_eq!(labeled_files(&streams), expected, "{words:?}");
    }
    // An argument error after the log opened: the file is the log's, with the command line's posts
    // (NCBI's 210 bytes, in LOSAT's words: LOSAT's command line's 185 bytes).
    let argv = psiblast_argv(
        false,
        &["-logfile", "L", "-out_pssm", "L", "-evalue", "abc"],
    );
    let (result, streams) = run_inputs_of(
        &argv,
        &psiblast_query(false),
        &fasta("psiblast/q1_subj_ids.faa"),
    );
    assert!(result.is_err());
    assert_eq!(
        labeled_files(&streams),
        [row(
            "L",
            "logfile",
            (
                185,
                "03e7c3b31a6f937e490da81fe8a2a79af98283d2a060d52dc67183249ecef410"
            )
        )]
    );
}

/// The strategy files of line RG item F1w-r3's probes (NCBI BLAST+ 2.17.0's and LOSAT's command
/// line's, size and SHA-256): blastp of `tests/fasta/psiblast/q1b_gi.faa` against
/// `q1_subj_ids.faa`; tblastx `-max_target_seqs 1` of the first 6,000 bytes of
/// `tests/fasta/LC738868.fasta` against those of `LC738869.fasta` (`tblastx_inputs`).
const STRATEGY_BLASTP: (usize, &str) = (
    8_919,
    "679aa21890ad9e448b5aaf39bdd8ca7cafd544c42537cc3021d6368e2cae8197",
);
const STRATEGY_TBLASTX: (usize, &str) = (
    8_221,
    "d9fec1c1d7c453c0a2d8b4acbb7abcc4cb0174bf21dfae85a9615532a828ca22",
);
/// tblastx `-evalue 0`'s file: NCBI's error that ends the run, written after the strategy file
/// emptied the log's file (NCBI's 122 bytes, in LOSAT's words: LOSAT's command line's 121).
const TBLASTX_EVALUE_0: (usize, &str) = (
    121,
    "e2486618dc6391256614e57ca4745a2ccb83ac89975d40c48a3d5b28b1904986",
);
/// What psiblast's PSSM probes (`psiblast_argv`) write to the standard error: the command line's two warnings (the
/// second ends with NCBI's space), and the Web's own third, as its runs write outfmt 6 and 7 too.
const PSIBLAST_WARNINGS: &str = "Warning: [psiblast] Examining 5 or more matches is recommended\n\
    Warning: [psiblast] Query_1 gi|4504347|ref|NP.. : Composition-based score adjustment conditioned \
    on sequence properties and unconditional composition-based score adjustment is not supported \
    with PSSMs, resetting to default value of standard composition-based statistics \n\
    Warning: [psiblast] The parameter -num_descriptions is ignored for output formats > 4 . Use \
    -max_target_seqs to control output\n";
/// NCBI's error of psiblast's `-outfmt 11` with `-subject` and `-num_iterations 2` (frozen
/// db.ps15b.subj.tk.it2.11): round 2 is a PSSM search, whose archive NCBI does not write. The Web's
/// runs of `psiblast_argv` write the archive too (stream 13, line WUX's WUX-3 W1): it is discarded,
/// and stream 3 adds this error after `PSIBLAST_WARNINGS`, as it adds the lines of 6 and 7.
const ARCHIVE_ROUND_2_ERR: &str =
    include_str!("../../../LOSAT/tests/fixtures/db_search/db.ps15b.subj.tk.it2.11.err");
/// NCBI's error of tblastx `-evalue 0`, in LOSAT's words, as the run ends with it.
const EVALUE_0: &str =
    "LOSAT query/options error: expect value or cutoff score must be greater than zero\n\
    Please refer to the LOSAT user manual.\n";

/// The query and the subject of the tblastx probes: the first 6,000 bytes of
/// `tests/fasta/LC738868.fasta` and of `LC738869.fasta`.
fn tblastx_inputs() -> (Vec<u8>, Vec<u8>) {
    let head = |name: &str| fasta(name)[..6_000].to_vec();
    (head("LC738868.fasta"), head("LC738869.fasta"))
}

/// `-export_search_strategy` on the file of `-logfile`, `-out_pssm` or `-out_ascii_pssm` (line WQA
/// D37, line RG item F1w-r3's probes): one file of the run, the command line's (NCBI BLAST+
/// 2.17.0's, in LOSAT's words), labeled by the option whose opening made it or last emptied it,
/// with the command line's standard error on stream 3 and its error as the run's. The log, opened
/// first, appends; the strategy file empties it and writes from its start (a tblastx warning
/// appended before the strategy's first write is written over; NCBI's error of `-evalue 0`, after
/// it, is the file's only bytes, which the strategy file still labels); a PSSM file of version 0
/// removes the strategy's file and makes another, a numbered PSSM file empties it. Before, LOSAT
/// Web refused each of them as the file of the other option.
#[test]
fn a_strategy_file_that_another_run_file_names_is_the_command_lines_file() {
    let row = |name: &str, option: &str, (size, sha): (usize, &str)| {
        (name.to_string(), option.to_string(), size, sha.to_string())
    };
    let (n1, n2) = tblastx_inputs();
    let protein = |words: &[&'static str]| {
        let mut argv = vec![
            "blastp",
            "-query",
            "q1b_gi.faa",
            "-subject",
            "q1_subj_ids.faa",
        ];
        argv.extend_from_slice(words);
        argv.extend(["-num_threads", "1"]);
        argv
    };
    let nucleotide = |words: &[&'static str]| {
        let mut argv = vec!["tblastx", "-query", "n1.fna", "-subject", "n2.fna"];
        argv.extend_from_slice(words);
        argv.extend(["-num_threads", "1"]);
        argv
    };
    let psiblast = format!(
        "{PSIBLAST_WARNINGS}{}",
        losat::web_adapter::losat_text(ARCHIVE_ROUND_2_ERR)
    );
    let cases: Vec<(Vec<&str>, Option<&str>, Vec<_>, &str)> = vec![
        (
            protein(&["-logfile", "L", "-export_search_strategy", "L"]),
            None,
            vec![row("L", "export_search_strategy", STRATEGY_BLASTP)],
            "",
        ),
        (
            nucleotide(&[
                "-max_target_seqs",
                "1",
                "-logfile",
                "L",
                "-export_search_strategy",
                "L",
            ]),
            None,
            vec![row("L", "export_search_strategy", STRATEGY_TBLASTX)],
            "",
        ),
        (
            nucleotide(&[
                "-evalue",
                "0",
                "-logfile",
                "L",
                "-export_search_strategy",
                "L",
            ]),
            Some(EVALUE_0),
            vec![row("L", "export_search_strategy", TBLASTX_EVALUE_0)],
            "",
        ),
        (
            psiblast_argv(false, &["-export_search_strategy", "S", "-out_pssm", "S"]),
            None,
            vec![row("S", "out_pssm", PSSM)],
            psiblast.as_str(),
        ),
        (
            psiblast_argv(
                false,
                &["-export_search_strategy", "S", "-out_ascii_pssm", "S"],
            ),
            None,
            vec![row("S", "out_ascii_pssm", ASCII_ROUND_2)],
            psiblast.as_str(),
        ),
        (
            psiblast_argv(
                false,
                &[
                    "-export_search_strategy",
                    "E.1",
                    "-out_pssm",
                    "E",
                    "-save_each_pssm",
                ],
            ),
            None,
            vec![row("E.1", "out_pssm", PSSM), row("E.2", "out_pssm", PSSM)],
            psiblast.as_str(),
        ),
    ];
    for (argv, error, expected, diagnostics) in cases {
        // The checks of the words come before NCBI writes its first request: an argv that the run
        // ends with an error fails its check with it.
        assert_eq!(validate(&argv).err().as_deref(), error, "{argv:?}");
        let (query, subject) = match argv[0] {
            "tblastx" => (n1.clone(), n2.clone()),
            _ => (psiblast_query(false), fasta("psiblast/q1_subj_ids.faa")),
        };
        let (result, streams) = run_inputs_of(&argv, &query, &subject);
        assert_eq!(result.err().as_deref(), error, "{argv:?}");
        assert_eq!(labeled_files(&streams), expected, "{argv:?}");
        assert_eq!(
            String::from_utf8_lossy(
                streams
                    .get(&STREAM_DIAGNOSTICS)
                    .map_or(&[][..], Vec::as_slice)
            ),
            diagnostics,
            "{argv:?}"
        );
    }
}

/// The strategy files of line RG-XT U1b's probes (`first_batch_inputs`; NCBI BLAST+ 2.17.0's and
/// LOSAT's command line's, size and SHA-256): tblastx `-outfmt 14 -max_target_seqs 1 -num_threads 1
/// -out o -export_search_strategy L`, whose XML2 report ends the run at the first batch's first hit
/// (the subject title's UTF-8 bytes, NCBI's exception): the first batch's request alone, of two
/// batches of queries as of one. With `-logfile L` too, the run's error comes after the request,
/// which covers the log's posts before it (NCBI's 14,950 bytes, the same up to its exception, which
/// LOSAT's command line gives in its own words: 12,144 bytes).
const STRATEGY_FIRST_BATCH: (usize, &str) = (
    11_607,
    "01c33596848b0b3b8fb1894b6039a26cadd27f956ad031f1df23018b9d82e4b4",
);
const LOGFILE_FIRST_BATCH: (usize, &str) = (
    12_144,
    "462759dd2d03d2916d843287119e9851216f3838517de24610140d37e45381ae",
);

/// The queries `q1` to `q<count>` of line RG-XT U1b's probes, each the first 6,000 letters of
/// `tests/fasta/LC738868.fasta` (tblastx's first batch takes two of them, the third is a batch of
/// its own), and the subject `s1 café subject` of the first 6,000 letters of `LC738869.fasta`, in
/// lines of 60 letters.
fn first_batch_inputs(count: usize) -> (Vec<u8>, Vec<u8>) {
    let letters = |name: &str| -> Vec<u8> {
        fasta(name)
            .split(|&byte| byte == b'\n')
            .filter(|line| !line.starts_with(b">"))
            .flat_map(|line| line.iter().copied().filter(u8::is_ascii_alphabetic))
            .take(6_000)
            .collect()
    };
    let record = |title: &[u8], letters: &[u8]| {
        let mut record = [b">", title, b"\n"].concat();
        for line in letters.chunks(60) {
            record.extend_from_slice(line);
            record.push(b'\n');
        }
        record
    };
    let query = letters("LC738868.fasta");
    let queries = (1..=count)
        .flat_map(|number| record(format!("q{number}").as_bytes(), &query))
        .collect();
    let subject = record("s1 café subject".as_bytes(), &letters("LC738869.fasta"));
    (queries, subject)
}

/// A run whose own format ends it in the first query batch (tblastx's XML2, `-outfmt 14`, at a hit
/// whose subject title holds UTF-8 bytes) writes the command line's strategy file, whatever the
/// run's other formats would search after that batch (line RG-XT U1b: the call's strategy file is
/// what its first format's command line writes): the first batch's request alone, where the queries
/// make two batches as where they make one (NCBI BLAST+ 2.17.0's file, `STRATEGY_FIRST_BATCH`), and
/// with `-logfile` naming the file too, the run's error after that request (`LOGFILE_FIRST_BATCH`).
/// The run's error and its standard error are those of the run of one batch.
#[test]
fn a_run_that_its_own_format_ends_in_the_first_batch_writes_that_batchs_request_alone() {
    let row = |option: &str, (size, sha): (usize, &str)| {
        vec![("L".to_string(), option.to_string(), size, sha.to_string())]
    };
    let cases = [
        (
            &["-export_search_strategy", "L"][..],
            row("export_search_strategy", STRATEGY_FIRST_BATCH),
        ),
        (
            &["-logfile", "L", "-export_search_strategy", "L"][..],
            row("export_search_strategy", LOGFILE_FIRST_BATCH),
        ),
    ];
    for (words, expected) in cases {
        let argv = [
            &[
                "tblastx", "-query", "q.fna", "-subject", "s.fna", "-outfmt", "14",
            ][..],
            &["-max_target_seqs", "1", "-num_threads", "1"],
            words,
        ]
        .concat();
        // The error comes after NCBI's first request: the check of the words takes the argv.
        validate(&argv).unwrap();
        let runs: Vec<(String, Vec<u8>)> = [2, 3]
            .into_iter()
            .map(|count| {
                let (query, subject) = first_batch_inputs(count);
                let (result, streams) = run_inputs_of(&argv, &query, &subject);
                let error = result.unwrap_err();
                assert!(
                    error.contains("Failed to convert symbol to requested encoding"),
                    "{argv:?} of {count} queries: {error}"
                );
                assert_eq!(
                    labeled_files(&streams),
                    expected,
                    "{argv:?} of {count} queries"
                );
                let diagnostics = streams.get(&STREAM_DIAGNOSTICS).cloned();
                (error, diagnostics.unwrap_or_default())
            })
            .collect();
        assert_eq!(runs[0], runs[1], "{argv:?}");
    }
}

/// The names that the command line cannot open are NCBI's error, at once (no file): also, read
/// against the run's files as `-logfile` is (line RG item F1w-r2), a name in a folder that they do
/// not have (`out/s.asn`, `a/b/../s.asn`) or in a file of them, and a folder of them (the query's
/// `outfmt11`; `src` of the run's directory, this test's working directory); `-` and the standard
/// output, which the run does not have (the command line writes the requests there; line RG
/// decision F1c-3), are LOSAT Web's refusals at NCBI's first request, and the outputs hold nothing;
/// the null device gives no file and the run goes on; the standard error, the file of another
/// option of the run and another file of the run's directory (`Cargo.toml` of this test's) are
/// LOSAT Web's refusals at the same point. A run with an empty query ends before that request:
/// NCBI's run, with no file for `-`.
#[test]
fn the_names_the_run_has_no_file_for() {
    let row = &ROWS[0];
    let (_, _, query, subject, _) = *row;
    for name in [
        "/etc/s.asn",
        ".",
        "out/",
        "",
        "out/s.asn",
        "a/b/../s.asn",
        "outfmt11",
        "outfmt11/arch_bp_q.faa/s.asn",
        "src",
    ] {
        let words = row_argv(row, name);
        let message = validate(&words).unwrap_err();
        assert_eq!(
            message,
            format!(
                "Command line argument error: Argument \"export_search_strategy\". File is not accessible{}\n",
                match name {
                    "" => String::new(),
                    name => format!(":  `{name}'"),
                }
            ),
            "{name:?}"
        );
        let (result, streams) = run_files_of(&words, query, subject);
        assert_eq!(result.unwrap_err(), message, "{name:?}");
        assert!(files(&streams).is_empty(), "{name:?}");
    }
    for (name, refusal) in [
        ("-", "-export_search_strategy - (the search strategy on the standard output, between the parts of the report) is not supported by LOSAT's BLASTP; give a file name"),
        ("/dev/stdout", "an -export_search_strategy file that is also the output (-out or the standard output) is not supported by LOSAT's BLASTP: NCBI writes both through separate streams and the file's bytes follow the order of their flushes"),
        ("/dev/stderr", "-export_search_strategy /dev/stderr (a device or a file of the system, where the run has no file) is not supported in the browser; give a file name of the run's own"),
        ("outfmt11/arch_bp_q.faa", "-export_search_strategy outfmt11/arch_bp_q.faa (the file of -query too, which the command line's strategy file empties before the search reads it) is not supported in the browser; give a file name of the run's own"),
        ("Cargo.toml", "-export_search_strategy Cargo.toml (a file of the run's directory: LOSAT Web reads the run's files and writes none of them) is not supported in the browser; give a file name of the run's own"),
    ] {
        let words = row_argv(row, name);
        validate(&words).unwrap();
        let (result, streams) = run_files_of(&words, query, subject);
        assert_eq!(result.unwrap_err(), refusal, "{name}");
        assert!(files(&streams).is_empty(), "{name}");
        for stream in [0, 6, 7] {
            assert!(streams.get(&stream).is_none_or(Vec::is_empty), "{name} {stream}");
        }
    }
    let words = row_argv(row, "/dev/null");
    // No file in any run's files: the start names none.
    assert!(start_json(&words)
        .unwrap()
        .contains("\"strategy_file\":null"));
    let (result, streams) = run_files_of(&words, query, subject);
    result.unwrap();
    assert!(files(&streams).is_empty(), "/dev/null");
    assert!(!streams[&6].is_empty());
    let words = row_argv(row, "-");
    let (result, streams) = run_files_of(&words, "outfmt11/arch_bp_empty.faa", subject);
    result.unwrap();
    assert!(files(&streams).is_empty());
    assert_eq!(
        String::from_utf8_lossy(&streams[&STREAM_DIAGNOSTICS]),
        "Warning: [blastp] Query is Empty!\n"
    );
}

/// The query and subject of each program's rows of `cases.tsv` (of `LOSAT/tests/fasta`).
fn program_inputs(program: &str) -> (&'static str, &'static str) {
    match program {
        "blastp" => ("outfmt11/arch_bp_q.faa", "outfmt11/arch_bp_s.faa"),
        "blastn" => ("outfmt11/arch_q.fna", "outfmt11/arch_s.fna"),
        "blastx" => ("outfmt11/arch_q.fna", "outfmt11/arch_bp_s.faa"),
        "tblastn" => ("outfmt11/arch_tbn_q.faa", "outfmt11/arch_tbn_s.fna"),
        "tblastx" => ("outfmt11/arch_tbx_q.fna", "outfmt11/arch_tbx_s.fna"),
        other => panic!("no rows of {other}"),
    }
}

/// NCBI's standard error (`ext` "err") or output ("out") of the row `name` of `cases.tsv`, in
/// LOSAT's words; empty where NCBI wrote none.
fn frozen_text(name: &str, ext: &str) -> String {
    let root = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../LOSAT/tests/fixtures/strategy"
    );
    let bytes = std::fs::read(format!("{root}/{name}.{ext}")).unwrap_or_default();
    String::from_utf8(losat::web_adapter::losat_output_bytes(&bytes).into_owned()).unwrap()
}

/// A run that NCBI ends after its prolog and before its first request (`-query_loc` past the
/// query's end: `Empty CBlastQueryVector`), with a name that LOSAT refuses at that request: each of
/// the run's formats (the argv's, then outfmt 6, 7 and 0) keeps the bytes written to it, as the
/// command line's report stream keeps NCBI's writes (line RG T6a), so every stream is that of the
/// run without the option, the argv's own output and its signals too (review 1 B1: one hold for
/// every format put outfmt 0's prolog into the argv's tabular or XML output), for each program
/// (review 2 N-c: BLASTX's report stream and the stops of BLASTN, TBLASTN and TBLASTX had no
/// test). The argv's outfmt 0 and the run's error are
/// NCBI's (`<program>.sub.qlocbig.stdout` of `cases.tsv`, whose argv names the inputs from
/// `LOSAT/`, as the prolog shows the subject's name).
#[test]
fn a_run_that_ends_before_its_first_request_keeps_each_formats_bytes() {
    for program in ["blastp", "blastn", "blastx", "tblastn", "tblastx"] {
        let (query, subject) = program_inputs(program);
        let (query_name, subject_name) = (
            format!("tests/fasta/{query}"),
            format!("tests/fasta/{subject}"),
        );
        for outfmt in ["6", "5", "0", "7"] {
            let plain = [
                program,
                "-query",
                query_name.as_str(),
                "-subject",
                subject_name.as_str(),
                "-query_loc",
                "100000-100100",
                "-outfmt",
                outfmt,
            ];
            let (plain_result, without) = run_files_of(&plain, query, subject);
            let row = format!("{program}.sub.qlocbig.stdout");
            assert_eq!(
                plain_result.as_ref().unwrap_err(),
                &frozen_text(&row, "err"),
                "{program} outfmt {outfmt}"
            );
            if outfmt == "0" {
                assert_eq!(
                    String::from_utf8_lossy(&without[&0]),
                    frozen_text(&row, "out"),
                    "{program}: NCBI's prolog"
                );
            }
            for name in ["-", "/dev/stdout", "/dev/stderr", query_name.as_str()] {
                let mut words = plain.to_vec();
                words.extend(["-export_search_strategy", name]);
                let (result, streams) = run_files_of(&words, query, subject);
                assert_eq!(result, plain_result, "{program} outfmt {outfmt} {name}");
                assert_eq!(streams, without, "{program} outfmt {outfmt} {name}");
            }
        }
    }
}

/// A run that LOSAT Web refuses at NCBI's first request (`-`, which the command line writes to its
/// standard output; line RG decision F1c-3) writes to its outfmt 0 output what NCBI's report stream
/// holds at that request (line RG T6a, `strategy::check_report_stream`): NCBI's prolog, which NCBI
/// writes before its request, and so
/// the start of the run without the option up to its first query's report (`prolog_of`); the
/// refusal is the run's error, for each program.
#[test]
fn a_refused_run_writes_outfmt_0s_prolog_before_the_refusal() {
    for program in ["blastp", "blastn", "blastx", "tblastn", "tblastx"] {
        let (query, subject) = program_inputs(program);
        let (query_name, subject_name) = (
            format!("tests/fasta/{query}"),
            format!("tests/fasta/{subject}"),
        );
        let plain = [
            program,
            "-query",
            query_name.as_str(),
            "-subject",
            subject_name.as_str(),
            "-outfmt",
            "0",
        ];
        let (plain_result, without) = run_files_of(&plain, query, subject);
        plain_result.unwrap();
        let mut words = plain.to_vec();
        words.extend(["-export_search_strategy", "-"]);
        let (result, streams) = run_files_of(&words, query, subject);
        assert_eq!(
            result.unwrap_err(),
            format!(
                "-export_search_strategy - (the search strategy on the standard output, between the parts of the report) is not supported by LOSAT's {}; give a file name",
                program.to_ascii_uppercase()
            ),
            "{program}"
        );
        assert!(files(&streams).is_empty(), "{program}");
        assert_eq!(
            String::from_utf8_lossy(&streams[&0]),
            String::from_utf8_lossy(prolog_of(&without[&0])),
            "{program}: NCBI's prolog"
        );
    }
}

/// The prolog of the outfmt 0 report `report`: its bytes before the two newlines that start the
/// first query's report (`Query=`), which NCBI writes before its first request (`PrintProlog`; the
/// command line's run of the argv with `-export_search_strategy -` writes that request after these
/// bytes, where LOSAT Web refuses `-`, line RG decision F1c-3).
fn prolog_of(report: &[u8]) -> &[u8] {
    let first_query = report
        .windows(b"\n\nQuery=".len())
        .position(|window| window == b"\n\nQuery=")
        .expect("a query's report");
    &report[..first_query]
}

/// A `-outfmt` value that does not parse, of an argv that names a search strategy file, is read
/// where the command line reads it (`losat::web_adapter::early_format_choice`, the one reading of
/// the command line and the Web): at the program's formatting handler, after the arguments' own
/// errors (`-subject_loc`, `-query_loc`), so the error of `validate` and of the run is NCBI's for
/// the argv (`<row>.err` of `cases.tsv`, in LOSAT's words) and the file is NCBI's, empty; without
/// the option the value's error comes first, as on the command line (the `.plain` rows). Line RG
/// F1w review 2, S-a: the Web read the value first with the option too.
#[test]
fn an_outfmt_that_does_not_parse_fails_where_the_command_line_fails() {
    let mut rows: Vec<(String, &str, Vec<&str>, bool)> = Vec::new();
    for program in ["blastp", "blastn", "blastx", "tblastn", "tblastx"] {
        let words = vec!["-query_loc", "abc", "-outfmt", "abc"];
        rows.push((format!("{program}.sub.qloc.fabc"), program, words, true));
        for (tag, outfmt) in [("fx", "x"), ("f99", "99")] {
            for strategy in [true, false] {
                let plain = if strategy { "" } else { ".plain" };
                let name = format!("{program}.sub.qlocrev.{tag}{plain}");
                let words = vec!["-query_loc", "10-5", "-outfmt", outfmt];
                rows.push((name, program, words, strategy));
            }
        }
    }
    let words = vec!["-subject_loc", "abc", "-outfmt", "99"];
    rows.push(("blastn.sub.sloc.f99".to_string(), "blastn", words, true));
    rows.push((
        "blastp.sub.badfmt".to_string(),
        "blastp",
        vec!["-outfmt", "99"],
        true,
    ));
    for (name, program, words, strategy) in &rows {
        let (query, subject) = program_inputs(program);
        let mut argv = vec![*program, "-query", query, "-subject", subject];
        argv.extend(words);
        if *strategy {
            argv.extend(["-export_search_strategy", "s.asn"]);
        }
        let want = frozen_text(name, "err");
        assert!(!want.is_empty(), "{name}: NCBI's error");
        assert_eq!(validate(&argv).unwrap_err(), want, "{name}: validate");
        let (result, streams) = run_files_of(&argv, query, subject);
        assert_eq!(result.unwrap_err(), want, "{name}: run");
        let file = strategy.then(|| ("s.asn".to_string(), frozen(name)));
        assert_eq!(files(&streams), Vec::from_iter(file), "{name}: files");
        for stream in [0, 6, 7, STREAM_CUSTOM] {
            assert!(
                streams.get(&stream).is_none_or(Vec::is_empty),
                "{name}: stream {stream}"
            );
        }
    }
}

/// A run of two searches (`-num_descriptions 3 -num_alignments 2`: outfmt 0's hit list of 3, the
/// tabular formats' of 500; the argv's outfmt 0 is the second search) with a name that LOSAT Web
/// refuses at NCBI's first request (`-`, line RG decision F1c-3): each search has the export of the
/// command line's run of its formats (decision F1w-5; the other search's receiver keeps nothing),
/// so the other search, which runs first, stops at its own first request with its outputs holding
/// nothing, and the run fails with the refusal of the argv's own search, its outfmt 0 output
/// holding NCBI's prolog and the tabular outputs nothing, as NCBI's prolog comes before its first
/// request (`PrintProlog`; line RG T6a; `ROWS[1]`, whose run with a file the first test checks;
/// without the other search's export the outcome here is the same, and the next test tells them
/// apart).
#[test]
fn a_two_search_run_refuses_a_name_at_ncbis_first_request() {
    let (_, _, query, subject, _) = ROWS[1];
    let words = row_argv(&ROWS[1], "-");
    let groups = {
        let (program, command, requested) = parse_run(&words).unwrap();
        search_groups(&outputs(program, &requested), &command)
    };
    assert_eq!(groups.len(), 2, "two searches");
    assert_eq!(own_search(&groups), 1, "the argv's search is the second");
    let (plain_result, without) = run_files_of(&words[..words.len() - 2], query, subject);
    plain_result.unwrap();
    let (result, streams) = run_files_of(&words, query, subject);
    assert_eq!(result.unwrap_err(), BLASTP_STANDARD_OUTPUT);
    assert!(files(&streams).is_empty());
    assert_eq!(
        String::from_utf8_lossy(&streams[&0]),
        String::from_utf8_lossy(prolog_of(&without[&0])),
        "NCBI's prolog"
    );
    for stream in [6, 7] {
        assert!(streams.get(&stream).is_none_or(Vec::is_empty), "{stream}");
    }
}

/// The other search of a run of two searches reads the names of the run's files against the same
/// run's files as the argv's own search (line RG item F1w-r2, `kept_by_no_one`). For the strategy
/// file, `ROWS[1]` of the first test (`blastp.sub.nd`, `outfmt11/s.asn`) fails without it: the other
/// search read the name against no registered names, where the query's folder is missing, and gave
/// NCBI's error. psiblast's `-out_pssm` takes the same names in the other search: a name in the
/// query's folder is the run's file and the query's own file is LOSAT Web's refusal before any
/// query's report (after the prolog of format 0, `assert_run_refused`), as in a run of one search
/// (these hold before the change too: the other search's PSSM writes are not checked, and the
/// refusal comes from the argv's search).
#[test]
fn the_other_search_reads_names_against_the_runs_files() {
    // NCBI writes the PSSM of the last round with `-save_pssm_after_last_round` (V-ABI row
    // psiblast.subject.it2.pssm, web/adapter/tests/v_abi.js).
    let words = [
        "psiblast",
        "-query",
        "psiblast/q1b_gi.faa",
        "-subject",
        "psiblast/q1_subj_ids.faa",
        "-num_iterations",
        "2",
        "-save_pssm_after_last_round",
        "-num_descriptions",
        "3",
        "-num_alignments",
        "2",
        "-out_pssm",
        "psiblast/p.asn",
    ];
    let groups = {
        let (program, command, requested) = parse_run(&words).unwrap();
        search_groups(&outputs(program, &requested), &command)
    };
    // Two searches of the formats (sizes 3 and 2). The archive (stream 13, line WUX's WUX-3 W1)
    // joins the tabular formats' at rounds that write PSSM files too
    // (`losat::web_adapter::search_groups`; it had a search of its own until 2026-12-26).
    assert_eq!(groups.len(), 2, "two searches");
    validate(&words).unwrap();
    let (result, streams) = run_files_of(&words, words[2], words[4]);
    result.unwrap();
    let named: Vec<String> = files(&streams).into_iter().map(|(name, _)| name).collect();
    assert_eq!(named, ["psiblast/p.asn"]);
    // The query's own file is a file of the run (registered) for both searches: a PSSM file may have
    // its name, and one that a numbered file (`-save_each_pssm`) would be is LOSAT Web's refusal
    // before either search writes a query's report.
    let mut same = words;
    same[13] = "psiblast/q1b_gi.faa";
    let (result, of_same) = run_files_of(&same, words[2], words[4]);
    result.unwrap();
    assert_eq!(
        files(&of_same),
        [(same[13].to_string(), files(&streams)[0].1.clone())]
    );
    let mut refused = words.to_vec();
    refused[2] = "psiblast/p.asn.2";
    refused.push("-save_each_pssm");
    let (result, of_refused) = run_files_of(&refused, words[2], words[4]);
    assert_eq!(
        result.unwrap_err(),
        numbered_query_refusal("out_pssm", "psiblast/p.asn", 2)
    );
    assert!(files(&of_refused).is_empty());
    for stream in [6, 7] {
        assert!(
            of_refused.get(&stream).is_none_or(Vec::is_empty),
            "{stream}"
        );
    }
    // Of format 0 the refused run wrote the prolog of the first run (`assert_run_refused`).
    let prolog = of_refused.get(&0).cloned().unwrap_or_default();
    assert_no_report(&prolog, &refused);
    assert_prolog_of(&prolog, &streams, &refused);
}

/// LOSAT Web's refusal of the file `name` of `option` whose numbered file `number`
/// (`-save_each_pssm`) is the `-query` file.
fn numbered_query_refusal(option: &str, name: &str, number: u32) -> String {
    format!(
        "an -{option} file '{name}' with -save_each_pssm, whose file '{name}.{number}' is the \
         -query file (the command line writes it while it still reads the queries from it); give \
         another -{option} name"
    )
}

/// The working directory of the adapter's tests with a folder of the test's own in it, whose files
/// are files of the run's folder; removed at the end.
struct RunFolder(String);

impl RunFolder {
    fn new(name: &str) -> Self {
        let folder = Self(format!("{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&folder.0);
        std::fs::create_dir(&folder.0).unwrap();
        folder
    }

    /// The name in the run's folder of a copy of the file `file` of `LOSAT/tests`.
    fn copy(&self, file: &str) -> String {
        let name = format!("{}/{}", self.0, file.rsplit('/').next().unwrap());
        std::fs::copy(format!("{DB_ROOT}/tests/{file}"), &name).unwrap();
        name
    }
}

impl RunFolder {
    /// The names of the files of a copy of the protein database `tfp` (of `LOSAT/tests/db_search/taxfilter`),
    /// `tfp.phr` first.
    fn database(&self) -> Vec<String> {
        [
            "phr", "pin", "psq", "pdb", "pos", "pog", "pot", "ptf", "pto",
        ]
        .iter()
        .map(|extension| self.copy(&format!("db_search/taxfilter/tfp.{extension}")))
        .collect()
    }

    /// The name of a file for `-in_pssm`: the PSSM of a run (`psiblast_argv`).
    fn pssm(&self) -> String {
        let name = format!("{}/in.asn", self.0);
        let (result, streams) = psiblast_run(
            &psiblast_argv(false, &["-out_pssm", "p.asn"]),
            Some(&psiblast_query(false)),
            Some(&fasta("psiblast/q1_subj_ids.faa")),
        );
        result.unwrap();
        std::fs::write(&name, &files(&streams)[0].1).unwrap();
        name
    }
}

impl Drop for RunFolder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// The bytes of a psiblast run's `-query` and `-subject`, as `psiblast_run` takes them.
type PsiblastInputs<'a> = (Option<&'a [u8]>, Option<&'a [u8]>);

/// The result of `run` of the psiblast argv `words` and the bytes of each stream that it emitted,
/// joined: `query` the bytes of its `-query` (`None`: `-in_pssm` or `-in_msa`), `subject` of its
/// `-subject` (`None`: `-db`).
fn psiblast_run(
    words: &[&str],
    query: Option<&[u8]>,
    subject: Option<&[u8]>,
) -> (Result<(), String>, BTreeMap<u32, Vec<u8>>) {
    let loaders = data_loaders(words).unwrap();
    let register = |kind: u32, bytes: Option<&[u8]>| {
        bytes.map_or(0, |bytes| {
            crate::store::register(words[0], kind, loaders, false, bytes)
                .unwrap()
                .0
        })
    };
    let (query, subject) = (register(0, query), register(1, subject));
    crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
    let result = crate::store::with_inputs(
        Program::parse(words[0]).unwrap(),
        query,
        subject,
        words,
        Some(loaders),
        |queries, end, subjects, ids| run_with_ids(words, queries, end, subjects, ids),
    );
    for handle in [query, subject] {
        if handle != 0 {
            crate::store::release(handle).unwrap();
        }
    }
    let mut streams = BTreeMap::new();
    crate::emit::EMITTED.with(|emitted| {
        for (stream, bytes) in emitted.borrow().iter() {
            streams
                .entry(*stream)
                .or_insert_with(Vec::new)
                .extend_from_slice(bytes);
        }
    });
    (result.unwrap(), streams)
}

/// psiblast's `-out_pssm` and `-out_ascii_pssm` with the name of a file that the run reads, but for
/// those of its database and of the taxonomy database (the next tests): NCBI BLAST+ 2.17.0 removes
/// the file and makes a new one, and reads what it has open on from the removed file, so its report
/// and its PSSM are those of the run with another name (line WPUB's probes `eng1_probe.py` and
/// `eng1b_probe.py`: the query, the subject, `-in_pssm`, `-in_msa`, `-conffile` and an ID list; exit
/// status, standard output and error and the PSSM's bytes). LOSAT Web's run is that run too, its
/// check of the argv accepts it, and the PSSM is the run's file (stream 8) under the command line's
/// name; the input that the run was given stays as it is.
#[test]
fn a_pssm_file_named_as_an_input_is_the_run_of_another_name() {
    let folder = RunFolder::new("pssm-name");
    let in_msa = folder.copy("fixtures/msa/ps6_b_db_0.aln");
    let list = folder.copy("db_search/seqidlist/sl_tfp.txt");
    let database = folder.database();
    let db = database[0].strip_suffix(".phr").unwrap();
    // A file of the folder that the run does not read.
    let unrelated = format!("{}/old.pssm", folder.0);
    std::fs::write(&unrelated, b"old").unwrap();
    let conffile = format!("{}/losat.ini", folder.0);
    let _registered = start_tests::Registered::new(&conffile, b"[BLAST]\n");
    let query = fasta("psiblast/q1b_gi.faa");
    let subject = fasta("psiblast/q1_subj_ids.faa");
    let db_query = std::fs::read(format!("{DB_ROOT}/tests/db_search/taxfilter/q.faa")).unwrap();
    let in_pssm = folder.pssm();

    let rounds = ["-num_iterations", "2", "-save_pssm_after_last_round"];
    let one_round = ["-num_iterations", "1", "-save_pssm_after_last_round"];
    let of = |words: &[&str], rounds: &[&str]| -> Vec<String> {
        [&["psiblast"], words, rounds, &["-num_threads", "1"]]
            .concat()
            .iter()
            .map(|word| word.to_string())
            .collect()
    };
    let subjects = ["-subject", "in/s.faa"];
    let fasta_argv = [&["-query", "in/q.faa"][..], &subjects].concat();
    let db_argv = ["-query", "q.faa", "-db", db, "-seqidlist", &list];
    let mut cases: Vec<(Vec<String>, PsiblastInputs, String)> = Vec::new();
    for name in ["in/q.faa", "./in/q.faa", "in/../in/q.faa", "in/s.faa"] {
        for rounds in [&rounds, &one_round] {
            cases.push((
                of(&fasta_argv, rounds),
                (Some(&query), Some(&subject)),
                name.to_string(),
            ));
        }
    }
    let conf_argv = [&fasta_argv[..], &["-conffile", &conffile]].concat();
    cases.push((
        of(&conf_argv, &rounds),
        (Some(&query), Some(&subject)),
        conffile.clone(),
    ));
    // A subject that the alignment finds: one of its own sequences.
    let aligned = std::fs::read_to_string(&in_msa).unwrap();
    let residues: String = aligned
        .lines()
        .filter_map(|line| line.strip_prefix("s1 "))
        .flat_map(|row| row.chars().filter(char::is_ascii_uppercase))
        .collect();
    let msa_subject = format!(">s1\n{residues}\n").into_bytes();
    for (option, name, subject) in [
        ("-in_pssm", &in_pssm, &subject),
        ("-in_msa", &in_msa, &msa_subject),
    ] {
        cases.push((
            of(&[&[option, name][..], &subjects].concat(), &rounds),
            (None, Some(subject)),
            name.clone(),
        ));
    }
    // Names of database files that no file has are those of new files.
    let missing = [
        format!("{db}.pal"),
        format!("{db}.00.phr"),
        format!("{db}.pjs"),
        "taxonomy4blast.sqlite3".to_string(),
    ];
    for name in [&list, &unrelated].into_iter().chain(&missing) {
        cases.push((of(&db_argv, &rounds), (Some(&db_query), None), name.clone()));
    }
    // The ID list of an alias file, read before the search.
    let all = format!("{}/all", folder.0);
    std::fs::write(
        format!("{all}.pal"),
        b"TITLE all\nDBLIST tfp\nSEQIDLIST sl_tfp.txt\n",
    )
    .unwrap();
    let alias_argv = ["-query", "q.faa", "-db", &all];
    cases.push((
        of(&alias_argv, &rounds),
        (Some(&db_query), None),
        list.clone(),
    ));
    // A database's file is another file of the folder in a run without `-db`.
    cases.push((
        of(&fasta_argv, &rounds),
        (Some(&query), Some(&subject)),
        database[0].clone(),
    ));
    for (argv, (query, subject), name) in &cases {
        for option in ["-out_pssm", "-out_ascii_pssm"] {
            let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
            let on_disk = std::fs::read(name).ok();
            let of_name = |name: &str| {
                let words = [&argv[..], &[option, name]].concat();
                validate(&words).unwrap_or_else(|error| panic!("{words:?}: {error}"));
                let (result, mut streams) = psiblast_run(&words, *query, *subject);
                result.unwrap_or_else(|error| panic!("{words:?}: {error}"));
                let files = files(&streams);
                streams.remove(&STREAM_RUN_FILES);
                (files, streams)
            };
            let (other_files, other) = of_name("other.pssm");
            let (same_files, same) = of_name(name);
            let [(other_name, pssm)] = &other_files[..] else {
                panic!("{argv:?} {option}: {} files", other_files.len());
            };
            assert_eq!(other_name, "other.pssm");
            // The searches find hits, so their outputs depend on the inputs.
            let has_hits = other.get(&6).is_some_and(|rows| !rows.is_empty());
            assert!(!pssm.is_empty() && has_hits, "{argv:?}: no hits");
            let plain = name.rsplit("./").next().unwrap();
            assert!(
                same_files == [(plain.to_string(), pssm.clone())],
                "{argv:?} {option} {name}: the PSSM"
            );
            assert!(same == other, "{argv:?} {option} {name}: the outputs");
            assert_eq!(std::fs::read(name).ok(), on_disk, "{name}");
        }
    }
}

/// LOSAT Web's refusal of the file `name` of `option`, which has the name of a file of the run's
/// database or of the taxonomy database.
fn database_file_refusal(option: &str, name: &str) -> String {
    format!(
        "an {option} file '{name}' with the name of a file of the run's database or of the taxonomy \
         database (the command line may read the PSSM as that database); give another {option} name"
    )
}

/// The two options of a psiblast PSSM file.
const PSSM_OPTIONS: [&str; 2] = ["-out_pssm", "-out_ascii_pssm"];

/// Asserts that the run of the psiblast argv `words` ends with `refusal` before it writes a byte of
/// a query's report or of a file, and leaves the file `name` of the folder as it is; returns what
/// it wrote of format 0 (stream 0): the prolog of the search of that format, or nothing where no
/// search of format 0 came before the refusal. A run with `-query` and one of a PSSM (`-in_pssm`,
/// `-in_msa`) check their PSSM files where the command line does, after the searches' prologs and
/// before their first query's search: NCBI BLAST+ 2.17.0, which goes on with these names, writes
/// its prolog (psiblast_app.cpp:506) before it reads a query (`GetNextSeqBatch` 515) or adds a
/// PSSM's query to its scope (537), and before `DoIterations` (517 and 548) writes a PSSM
/// (`SavePssmToFile` 248, 320). Formats 6 and 7 have no prolog.
fn assert_run_refused(words: &[&str], query: Option<&[u8]>, name: &str, refusal: &str) -> Vec<u8> {
    let on_disk = std::fs::read(name).ok();
    let subject = words
        .contains(&"-subject")
        .then(|| fasta("psiblast/q1_subj_ids.faa"));
    let (result, streams) = psiblast_run(words, query, subject.as_deref());
    assert_eq!(result.err().as_deref(), Some(refusal), "{words:?}: run");
    assert!(files(&streams).is_empty(), "{words:?}: a file");
    for stream in [6, 7] {
        assert!(
            streams.get(&stream).is_none_or(Vec::is_empty),
            "{words:?}: stream {stream}"
        );
    }
    let prolog = streams.get(&0).cloned().unwrap_or_default();
    assert_no_report(&prolog, words);
    assert_eq!(std::fs::read(name).ok(), on_disk, "{name}");
    prolog
}

/// Asserts that `bytes`, what a refused psiblast run wrote of format 0, hold no query's report
/// (which starts with its round, `Results from round`, or with `Query=`).
fn assert_no_report(bytes: &[u8], words: &[&str]) {
    let text = String::from_utf8_lossy(bytes);
    assert!(
        !text.contains("Query=") && !text.contains("Results from round"),
        "{words:?}: a report in stream 0"
    );
}

/// Asserts that `prolog`, what a refused psiblast run wrote of format 0, is the prolog of the same
/// argv's run with an accepted PSSM name (`accepted`'s streams): their format 0 starts with it, and
/// its reports follow.
fn assert_prolog_of(prolog: &[u8], accepted: &BTreeMap<u32, Vec<u8>>, words: &[&str]) {
    let all = accepted.get(&0).map(Vec::as_slice).unwrap_or_default();
    assert!(
        !prolog.is_empty() && all.len() > prolog.len() && all.starts_with(prolog),
        "{words:?}: the prolog of format 0"
    );
}

/// A PSSM file named as a file that the run has of its database is refused by the run before its
/// search: NCBI BLAST+ 2.17.0 replaces that file and then may open the PSSM as its database
/// (`-in_pssm`, whose PSSM it writes before the search: exit status 255 or 2, or signal 11; line
/// WPUB's probes). The check of the argv, which sees the files here, refuses it in the same words.
/// The run refuses it after format 0's prolog, with `-query` and with `-in_pssm`
/// (`assert_run_refused`).
#[test]
fn a_pssm_file_named_as_a_database_file_is_refused() {
    let folder = RunFolder::new("pssm-db-name");
    let database = folder.database();
    let db = database[0].strip_suffix(".phr").unwrap();
    let in_pssm = folder.pssm();
    let query = std::fs::read(format!("{DB_ROOT}/tests/db_search/taxfilter/q.faa")).unwrap();
    let from_query = ["-query", "q.faa", "-num_iterations", "2"];
    let from_pssm = ["-in_pssm", &in_pssm, "-num_iterations", "1"];
    let mut names = database.clone();
    names.extend([
        format!("./{db}.phr"),
        format!("{0}/../{0}/tfp.psq", folder.0),
    ]);
    for (source, query) in [(from_query, Some(&query[..])), (from_pssm, None)] {
        // What the first refused run wrote of format 0: its prolog (`assert_run_refused`).
        let mut first_prolog = None;
        for name in &names {
            for option in PSSM_OPTIONS {
                let words = [
                    &["psiblast"],
                    &source[..],
                    &["-db", db, option, name, "-save_pssm_after_last_round"],
                    &["-num_threads", "1"],
                ]
                .concat();
                let refusal = database_file_refusal(option, name);
                assert_eq!(validate(&words).err(), Some(refusal.clone()), "{words:?}");
                let prolog = assert_run_refused(&words, query, name, &refusal);
                first_prolog.get_or_insert(prolog);
            }
        }
        // The other search of a run of two (`kept_by_no_one`) writes no report either.
        for outfmt in ["0", "5", "6", "7", "11", "13", "14"] {
            let words = [
                &["psiblast"],
                &source[..],
                &["-db", db, "-out_pssm", &names[0], "-outfmt", outfmt],
                &["-save_pssm_after_last_round", "-num_threads", "1"],
            ]
            .concat();
            let refusal = database_file_refusal("-out_pssm", &names[0]);
            assert_eq!(validate(&words).err(), Some(refusal.clone()), "{words:?}");
            assert_run_refused(&words, query, &names[0], &refusal);
        }
        // The files `<name>.N` of `-save_each_pssm` are none of the database's. This run is the
        // first refused run's with `-save_each_pssm`: its format 0 starts with that run's prolog.
        let words = [
            &["psiblast"],
            &source[..],
            &["-db", db, "-out_pssm", &names[0], "-save_each_pssm"],
            &["-save_pssm_after_last_round", "-num_threads", "1"],
        ]
        .concat();
        validate(&words).unwrap();
        let (result, streams) = psiblast_run(&words, query, None);
        result.unwrap();
        assert_prolog_of(&first_prolog.unwrap(), &streams, &words);
        let written = files(&streams);
        assert!(!written.is_empty(), "{words:?}");
        for (file, _) in written {
            let number = file.strip_prefix(&format!("{}.", names[0]));
            assert!(number.is_some_and(|n| n.parse::<u32>().is_ok()), "{file}");
        }
    }
    // A run that writes no PSSM reads no name of one.
    let words = [
        "psiblast",
        "-query",
        "q.faa",
        "-num_iterations",
        "1",
        "-db",
        db,
        "-out_pssm",
        &names[0],
        "-num_threads",
        "1",
    ];
    validate(&words).unwrap();
    let (result, streams) = psiblast_run(&words, Some(&query), None);
    result.unwrap();
    assert!(files(&streams).is_empty());
}

/// A PSSM file named `taxdb.bti` or `taxdb.btd` is refused by the check of the argv and by the run,
/// where the file is there and where it is not, with `-db` and with `-subject`, whatever `-outfmt`
/// is: NCBI BLAST+ 2.17.0 can read the PSSM as its taxonomy database (line WPUB's probes), which ends
/// its run with an error or changes its report, by the format. The check takes the same argv with
/// another name. The names are those of the working directory and of the folder that `[BLAST]
/// BLASTDB` names. The runs refuse them after the prolog of the search that makes the check
/// (`assert_run_refused`).
#[test]
fn a_pssm_file_with_a_name_of_the_taxonomy_database_is_refused_in_every_run() {
    let folder = RunFolder::new("pssm-taxdb-name");
    let database = folder.database();
    let db = database[0].strip_suffix(".phr").unwrap();
    let in_pssm = folder.pssm();
    let conffile = format!("{}/losat.ini", folder.0);
    let settings = format!("[BLAST]\nBLASTDB={}\n", folder.0);
    let _registered = start_tests::Registered::new(&conffile, settings.as_bytes());
    let query = std::fs::read(format!("{DB_ROOT}/tests/db_search/taxfilter/q.faa")).unwrap();
    let there = ["taxdb.bti", "taxdb.btd"].map(|file| format!("{}/{file}", folder.0));
    let sources = [
        (["-query", "q.faa"], Some(&query[..])),
        (["-in_pssm", &in_pssm], None),
    ];
    let mut refused = 0;
    for present in [false, true] {
        if present {
            for name in &there {
                std::fs::write(name, b"taxonomy").unwrap();
            }
        }
        let names = [&there[0][..], &there[1], "taxdb.bti", "./taxdb.btd"];
        for ((source, query), searched) in sources
            .iter()
            .flat_map(|source| [["-db", db], ["-subject", "s.faa"]].map(|last| (source, last)))
        {
            for outfmt in ["0", "6 std staxids sscinames", "8", "11", "13", "18"] {
                let argv = |option, name| {
                    [
                        &["psiblast"],
                        &source[..],
                        &searched[..],
                        &["-conffile", &conffile, "-num_iterations", "2"],
                        &["-outfmt", outfmt, option, name, "-num_threads", "1"],
                    ]
                    .concat()
                };
                assert_eq!(validate(&argv("-out_pssm", "other.pssm")).err(), None);
                // The run of that argv, once for each source, with `-db` and format 0 where the
                // taxonomy database's files are not there: its format 0 starts with the prolog of
                // each refused run of the same argv (`assert_run_refused`).
                let compared = !present && searched[0] == "-db" && outfmt == "0";
                let accepted = compared.then(|| {
                    let words = argv("-out_pssm", "other.pssm");
                    let (result, streams) = psiblast_run(&words, *query, None);
                    result.unwrap_or_else(|error| panic!("{words:?}: {error}"));
                    streams
                });
                for (option, name) in PSSM_OPTIONS
                    .iter()
                    .flat_map(|&option| names.map(|name| (option, name)))
                {
                    let words = argv(option, name);
                    let refusal = database_file_refusal(option, name);
                    assert_eq!(validate(&words).err(), Some(refusal.clone()), "{words:?}");
                    let prolog = assert_run_refused(&words, *query, name, &refusal);
                    if let Some(accepted) = &accepted {
                        assert_prolog_of(&prolog, accepted, &words);
                    }
                    refused += 1;
                }
            }
        }
    }
    assert_eq!(refused, 2 * 4 * 6 * 8);
}

/// The check of an argv takes the name of a database file that is not there, as on the page, whose
/// check has none of the run's files: in the working directory, in the directories of the registry's
/// `[BLAST] BLASTDB`, of each database of a list.
#[test]
fn the_check_takes_the_names_of_database_files_that_are_not_there() {
    let folder = RunFolder::new("pssm-no-db");
    let conffile = format!("{}/losat.ini", folder.0);
    let settings = format!("[BLAST]\nBLASTDB={}\n", folder.0);
    let _registered = start_tests::Registered::new(&conffile, settings.as_bytes());
    for (db, name) in [
        ("nodb", "nodb.phr"),
        ("nodb", "nodb.007.psq"),
        ("nodb", "nodb.pal"),
        ("nodb", &format!("{}/nodb.pin", folder.0)),
        ("nodb", "taxonomy4blast.sqlite3"),
        ("nodb \"with space\"", "with space.pal"),
        ("nodb.00", "nodb.00.phr"),
    ] {
        let words = [
            "psiblast",
            "-query",
            "q.faa",
            "-conffile",
            &conffile,
            "-db",
            db,
            "-num_iterations",
            "2",
            "-out_pssm",
            name,
            "-num_threads",
            "1",
        ];
        assert_eq!(validate(&words).err(), None, "{db}: {name}");
    }
}

/// A database that only an alias file names: the page's check has no files, so it takes the name,
/// and the run, which reads the alias file, refuses it in the words of the other refusals.
#[test]
fn the_run_refuses_a_database_file_that_only_an_alias_file_names() {
    let folder = RunFolder::new("pssm-alias");
    let database = folder.database();
    let query = std::fs::read(format!("{DB_ROOT}/tests/db_search/taxfilter/q.faa")).unwrap();
    let all = format!("{}/all", folder.0);
    let argv = |option, name| {
        [
            "psiblast",
            "-query",
            "q.faa",
            "-num_iterations",
            "2",
            "-db",
            &all,
            option,
            name,
            "-num_threads",
            "1",
        ]
        .map(str::to_string)
    };
    let cases: Vec<(&str, &String, [String; 11])> = database
        .iter()
        .flat_map(|name| PSSM_OPTIONS.map(|option| (option, name, argv(option, name))))
        .collect();
    for (_, _, argv) in &cases {
        let words: Vec<&str> = argv.iter().map(String::as_str).collect();
        validate(&words).unwrap_or_else(|error| panic!("{words:?}: {error}"));
    }
    std::fs::write(format!("{all}.pal"), b"TITLE all\nDBLIST tfp\n").unwrap();
    let prologs: Vec<Vec<u8>> = cases
        .iter()
        .map(|(option, name, argv)| {
            let words: Vec<&str> = argv.iter().map(String::as_str).collect();
            assert_run_refused(
                &words,
                Some(&query),
                name,
                &database_file_refusal(option, name),
            )
        })
        .collect();
    // The run finds the alias file's database: another name's run writes its PSSM, and its format
    // 0 starts with the prolog of the refused runs (`assert_run_refused`).
    let other = argv("-out_pssm", "p.asn");
    let words: Vec<&str> = other.iter().map(String::as_str).collect();
    let (result, streams) = psiblast_run(&words, Some(&query), None);
    result.unwrap();
    assert_eq!(files(&streams).len(), 1);
    for prolog in &prologs {
        assert_prolog_of(prolog, &streams, &words);
    }
}

/// LOSAT Web's check of a psiblast argv (`validate`) refuses the PSSM names that its run refuses,
/// with the run's words, and no others: with `-save_each_pssm` one whose numbered file is the
/// `-query` file (NCBI writes it while it still reads the queries: the probes' runs of 3 and 33
/// queries searched others than those of the file), any number of queries and rounds; a file of
/// procfs. A run that writes no PSSM (one round without `-save_pssm_after_last_round`) reads no
/// name. Each holds for `-outfmt` 6 and for 13 and 14, whose files LOSAT Web writes without `-out`.
#[test]
fn the_check_of_an_argv_refuses_the_pssm_names_that_its_run_refuses() {
    let query = fasta("psiblast/q1b_gi.faa");
    let subject = fasta("psiblast/q1_subj_ids.faa");
    let last = "-save_pssm_after_last_round";
    let each = "-save_each_pssm";
    let procfs = |option: &str| {
        Some(format!(
            "an -{option} file '/proc/self/comm' that is a device or a file of procfs (LOSAT Web \
             writes no such file)"
        ))
    };
    let numbered = |option, name, number| Some(numbered_query_refusal(option, name, number));
    for (query_name, words, refusal) in [
        (
            "p.1",
            &["-num_iterations", "2", "-out_pssm", "p", each][..],
            numbered("out_pssm", "p", 1),
        ),
        (
            "p.7",
            &["-num_iterations", "2", "-out_pssm", "p", each],
            numbered("out_pssm", "p", 7),
        ),
        (
            "p.2",
            &["-out_ascii_pssm", "p", each, last],
            numbered("out_ascii_pssm", "p", 2),
        ),
        (
            "p.2",
            &["-out_pssm", "x", "-out_ascii_pssm", "p", each, last],
            numbered("out_ascii_pssm", "p", 2),
        ),
        ("p.1", &["-num_iterations", "2", "-out_pssm", "p"], None),
        (
            "p.1",
            &["-num_iterations", "2", "-out_pssm", "p.1", each],
            None,
        ),
        ("p.1", &["-out_pssm", "p", each], None),
        (
            "q",
            &["-out_pssm", "/proc/self/comm", last],
            procfs("out_pssm"),
        ),
        (
            "q",
            &["-num_iterations", "2", "-out_ascii_pssm", "/proc/self/comm"],
            procfs("out_ascii_pssm"),
        ),
        ("q", &["-out_pssm", "/proc/self/comm"], None),
    ] {
        for outfmt in ["6", "13", "14"] {
            let argv = [
                &["psiblast", "-query", query_name, "-subject", "s"],
                words,
                &["-outfmt", outfmt, "-num_threads", "1"],
            ]
            .concat();
            let checked = validate(&argv).err();
            let (result, streams) = psiblast_run(&argv, Some(&query), Some(&subject));
            assert_eq!(checked, refusal, "{argv:?}: validate");
            assert_eq!(result.err(), refusal, "{argv:?}: run");
            if refusal.is_some() {
                assert!(files(&streams).is_empty(), "{argv:?}");
                for stream in [0, 6, 7] {
                    assert!(streams.get(&stream).is_none_or(Vec::is_empty), "{argv:?}");
                }
            }
        }
    }
}

/// LOSAT Web's refusal of `-export_search_strategy -` in BLASTP (line RG decision F1c-3).
const BLASTP_STANDARD_OUTPUT: &str = "-export_search_strategy - (the search strategy on the standard output, between the parts of the report) is not supported by LOSAT's BLASTP; give a file name";

/// The two-search run of `a_two_search_run_refuses_a_name_at_ncbis_first_request` on 700 queries
/// whose outfmt 7 report is longer than a chunk, which the adapter sends as the search writes it
/// (`emit::CHUNK`): the run without the option sends that much of stream 7, and the run with `-`
/// sends no byte of the other search's outputs and only NCBI's prolog of outfmt 0 (as the first
/// test), as its other search, which runs first, stops at its first request (decision F1w-5). Without that search's export it would run to its end and send its chunks
/// before the argv's own search fails (review 2 of line RG F1w, N-c, mutation M4).
#[test]
fn a_two_search_run_that_refuses_a_name_sends_nothing_of_the_other_search() {
    let title = "t".repeat(1600);
    let query: Vec<u8> = (0..700)
        .flat_map(|index| format!(">q{index} {title}\nMKTAYIAKQRQISFVKSHFS\n").into_bytes())
        .collect();
    let subject = fasta(ROWS[1].3);
    let refused = row_argv(&ROWS[1], "-");
    let (result, without) = run_inputs_of(&refused[..refused.len() - 2], &query, &subject);
    result.unwrap();
    let sent = without.get(&7).map_or(0, Vec::len);
    assert!(
        sent > crate::emit::CHUNK,
        "stream 7 of the run without the option: {sent} bytes"
    );
    let (result, streams) = run_inputs_of(&refused, &query, &subject);
    assert_eq!(result.unwrap_err(), BLASTP_STANDARD_OUTPUT);
    assert!(files(&streams).is_empty());
    assert_eq!(
        String::from_utf8_lossy(&streams[&0]),
        String::from_utf8_lossy(prolog_of(&without[&0])),
        "NCBI's prolog"
    );
    for stream in [6, 7] {
        assert!(streams.get(&stream).is_none_or(Vec::is_empty), "{stream}");
    }
}

/// The result of `run` of `words` (program name first), a search of `-db` (line WQA D12a), on the
/// query file `query` (of `LOSAT/`), and the bytes of each stream that it emitted, joined. The
/// names of the argv that start with `tests/` are files of `LOSAT/`, given from the adapter's
/// directory, where its tests run (`../../LOSAT/tests/...`): a relative name, as the command line's
/// run from `LOSAT/` gives it to the strategy's request (`db_frozen`).
fn database_run(words: &[&str], query: &str) -> (Result<(), String>, BTreeMap<u32, Vec<u8>>) {
    let words: Vec<String> = words
        .iter()
        .map(|word| match word.strip_prefix("tests/") {
            Some(name) => format!("{DB_ROOT}/tests/{name}"),
            None => word.to_string(),
        })
        .collect();
    let words: Vec<&str> = words.iter().map(String::as_str).collect();
    let bytes = std::fs::read(format!("{DB_ROOT}/{query}")).unwrap();
    let loaders = data_loaders(&words).unwrap();
    let (handle, _) = crate::store::register(words[0], 0, loaders, false, &bytes).unwrap();
    crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
    let program = Program::parse(words[0]).unwrap();
    let result = crate::store::with_inputs(
        program,
        handle,
        0,
        &words,
        Some(loaders),
        |queries, end, subjects, _| {
            assert!(subjects.is_empty());
            run(&words, queries, end, subjects)
        },
    );
    crate::store::release(handle).unwrap();
    let mut streams = BTreeMap::new();
    crate::emit::EMITTED.with(|emitted| {
        for (stream, bytes) in emitted.borrow().iter() {
            streams
                .entry(*stream)
                .or_insert_with(Vec::new)
                .extend_from_slice(bytes);
        }
    });
    (result.unwrap(), streams)
}

/// `LOSAT/` from the adapter's directory, the current directory of its tests.
const DB_ROOT: &str = "../../LOSAT";

/// NCBI's strategy file of the `-db` row `name` (`frozen`) as the run from the adapter's directory
/// writes it: the request names the database as the argv does (`subject database "..."`), here
/// `../../LOSAT/tests/...` for NCBI's `tests/...` (`database_run`); nothing else of the file names
/// a file (the lists of the filters are in it as their ids).
fn db_frozen(name: &str) -> Vec<u8> {
    let text = String::from_utf8(frozen(name)).unwrap();
    text.replace("\"tests/", &format!("\"{DB_ROOT}/tests/"))
        .into_bytes()
}

/// The rows of `cases.tsv` with `-db` that a browser's run takes as it is (no environment), one
/// of the lower case of the query's records and one of a filter of the database (a list of ids, a
/// list or a set of taxids) for each program: the row, its query (of `LOSAT/`) and its argv without
/// `-query` and the option.
const DB_ROWS: [(&str, &str, &[&str]); 10] = [
    (
        "blastp.db.lcase",
        "tests/fasta/outfmt11/arch_bp_lcase.faa",
        &[
            "blastp",
            "-db",
            "tests/db_search/arch_sprot",
            "-lcase_masking",
            "-outfmt",
            "6",
        ],
    ),
    (
        "blastp.db.list",
        "tests/db_search/taxfilter/q.faa",
        &[
            "blastp",
            "-db",
            "tests/db_search/taxfilter/tfp",
            "-seqidlist",
            "tests/db_search/seqidlist/sl_tfp.txt",
            "-outfmt",
            "6",
        ],
    ),
    (
        "blastn.db.lcase",
        "tests/fasta/outfmt11/arch_lcout.fna",
        &[
            "blastn",
            "-db",
            "tests/db_search/arch_snucl",
            "-lcase_masking",
            "-outfmt",
            "6",
        ],
    ),
    (
        "blastn.db.list",
        "tests/db_search/taxfilter/q.fna",
        &[
            "blastn",
            "-db",
            "tests/db_search/taxfilter/tfn",
            "-taxids",
            "9606",
            "-no_taxid_expansion",
            "-outfmt",
            "6",
        ],
    ),
    (
        "blastx.db.lcase",
        "tests/fasta/outfmt11/arch_bx_lc.fna",
        &[
            "blastx",
            "-db",
            "tests/db_search/arch_sprot",
            "-lcase_masking",
            "-outfmt",
            "6",
        ],
    ),
    (
        "blastx.db.list",
        "tests/db_search/taxfilter/q.fna",
        &[
            "blastx",
            "-db",
            "tests/db_search/taxfilter/tfp",
            "-negative_taxids",
            "9606",
            "-no_taxid_expansion",
            "-outfmt",
            "6",
        ],
    ),
    (
        "tblastn.db.lcase",
        "tests/fasta/outfmt11/arch_tbn_lc.faa",
        &[
            "tblastn",
            "-db",
            "tests/db_search/arch_tbn_snucl",
            "-lcase_masking",
            "-outfmt",
            "6",
        ],
    ),
    (
        "tblastn.db.list",
        "tests/db_search/taxfilter/q.faa",
        &[
            "tblastn",
            "-db",
            "tests/db_search/taxfilter/tfn",
            "-negative_seqidlist",
            "tests/db_search/seqidlist/sl_tfn.txt",
            "-outfmt",
            "6",
        ],
    ),
    (
        "tblastx.db.lcase",
        "tests/fasta/outfmt11/arch_bx_lc.fna",
        &[
            "tblastx",
            "-db",
            "tests/db_search/arch_tbx_snucl",
            "-lcase_masking",
            "-outfmt",
            "6",
        ],
    ),
    (
        "tblastx.db.list",
        "tests/db_search/taxfilter/q.fna",
        &[
            "tblastx",
            "-db",
            "tests/db_search/taxfilter/tfn",
            "-negative_taxidlist",
            "tests/db_search/taxfilter/tl_neg.txt",
            "-no_taxid_expansion",
            "-outfmt",
            "6",
        ],
    ),
];

/// A search of `-db` (line WQA D12a) writes its strategy file as the command line does, with the
/// database in its request: each row's file is a file of the run with NCBI's bytes, and the outputs
/// are those of the run without the option. A database that is not there is NCBI's error, after
/// which the file stays empty, as the command line leaves it (`*.db.nodb`).
#[test]
fn a_database_search_writes_the_command_lines_strategy_file() {
    for (name, query, words) in DB_ROWS {
        let mut argv = vec![words[0], "-query", "q"];
        argv.extend_from_slice(&words[1..]);
        let plain = argv.clone();
        argv.extend(["-export_search_strategy", "s.asn"]);
        let (result, streams) = database_run(&argv, query);
        result.unwrap_or_else(|error| panic!("{name}: {error}"));
        assert_eq!(
            files(&streams),
            [("s.asn".to_string(), db_frozen(name))],
            "{name}"
        );
        let (_, without) = database_run(&plain, query);
        for stream in [0, 6, 7, 1, STREAM_DIAGNOSTICS] {
            assert_eq!(
                streams.get(&stream),
                without.get(&stream),
                "{name} {stream}"
            );
        }
    }
    for (name, program, query) in [
        (
            "blastp.db.nodb",
            "blastp",
            "tests/fasta/outfmt11/arch_bp_q.faa",
        ),
        (
            "blastn.db.nodb",
            "blastn",
            "tests/fasta/outfmt11/arch_q.fna",
        ),
    ] {
        let argv = [
            program,
            "-query",
            "q",
            "-db",
            "tests/db_search/none",
            "-outfmt",
            "6",
            "-export_search_strategy",
            "s.asn",
        ];
        let (result, streams) = database_run(&argv, query);
        let error = result.unwrap_err();
        // NCBI's error in LOSAT's words (the search path is the run's own).
        let start = losat::web_adapter::losat_output_bytes(
            b"BLAST Database error: No alias or index file found",
        );
        assert!(error.as_bytes().starts_with(&start), "{name}: {error}");
        assert_eq!(frozen(name), b"");
        assert_eq!(
            files(&streams),
            [("s.asn".to_string(), Vec::new())],
            "{name}"
        );
    }
}

/// The files that a search reads from the run's working directory (a file of the database of `-db`,
/// a list of its filter, a file of BLASTN's `-filtering_db`) are the files of another option of the
/// run: LOSAT Web's refusal, at NCBI's first request (the command line's strategy file would replace
/// the bytes that the search reads).
#[test]
fn the_files_of_a_database_search_are_no_strategy_file() {
    let query = "tests/db_search/taxfilter/q.faa";
    for (name, option) in [
        ("tests/db_search/taxfilter/tfp.pin", "db"),
        ("tests/db_search/seqidlist/sl_tfp.txt", "seqidlist"),
    ] {
        let argv = [
            "blastp",
            "-query",
            "q",
            "-db",
            "tests/db_search/taxfilter/tfp",
            "-seqidlist",
            "tests/db_search/seqidlist/sl_tfp.txt",
            "-outfmt",
            "6",
            "-export_search_strategy",
            name,
        ];
        let (result, streams) = database_run(&argv, query);
        assert_eq!(
            result.unwrap_err(),
            format!(
                "-export_search_strategy {DB_ROOT}/{name} (the file of -{option} too, which the command line's strategy file empties before the search reads it) is not supported in the browser; give a file name of the run's own"
            ),
            "{name}"
        );
        assert!(files(&streams).is_empty(), "{name}");
        assert!(streams.get(&6).is_none_or(Vec::is_empty), "{name}");
    }
    // BLASTN's `-filtering_db` (line RG item D4) reads its database of repeats from the run's
    // working directory in a search of `-subject` too.
    let name = format!("{DB_ROOT}/tests/db_search/rpt_d4.nin");
    let repeats = format!("{DB_ROOT}/tests/db_search/rpt_d4");
    let words = [
        "blastn",
        "-query",
        "outfmt11/arch_q.fna",
        "-subject",
        "outfmt11/arch_s.fna",
        "-filtering_db",
        &repeats,
        "-outfmt",
        "6",
        "-export_search_strategy",
        &name,
    ];
    let (result, streams) = run_files_of(&words, "outfmt11/arch_q.fna", "outfmt11/arch_s.fna");
    assert_eq!(
        result.unwrap_err(),
        format!(
            "-export_search_strategy {name} (the file of -filtering_db too, which the command line's strategy file empties before the search reads it) is not supported in the browser; give a file name of the run's own"
        )
    );
    assert!(files(&streams).is_empty());
}

/// psiblast's PHI-BLAST pattern file (`-phi_pattern`) is a file that the search reads, as the PSSM
/// inputs are: the command line's strategy file of its name empties it before the search reads it
/// (LOSAT's command line and NCBI BLAST+ 2.17.0 then fail with `PHI pattern not read`, exit status
/// 1), and LOSAT Web refuses that name under the option, at NCBI's first request, as it refuses the
/// file of `-in_pssm` or `-in_msa`.
#[test]
fn a_pattern_file_is_no_strategy_file() {
    let pattern = "tests/fixtures/phi/ploop.pat";
    let argv = [
        "psiblast",
        "-db",
        "tests/db_search/paja",
        "-query",
        "q",
        "-num_iterations",
        "1",
        "-outfmt",
        "6",
        "-phi_pattern",
        pattern,
        "-export_search_strategy",
        pattern,
    ];
    let (result, streams) = database_run(&argv, "tests/fasta/psiblast/tk.faa");
    assert_eq!(
        result.unwrap_err(),
        format!(
            "-export_search_strategy {DB_ROOT}/{pattern} (the file of -phi_pattern too, which the command line's strategy file empties before the search reads it) is not supported in the browser; give a file name of the run's own"
        )
    );
    assert!(files(&streams).is_empty());
    assert!(streams.get(&6).is_none_or(Vec::is_empty));
}

/// The run's files go to the host once, after the run (`RunFileArchive::close`): a file handed over
/// after that is refused, so that a file that the engine hands over late is its error and not a
/// file lost without one (review 2 of line RG F1w, N-a). Each file comes with the option that
/// names it, which its entry's comment carries; one without is LOSAT's internal error (line RG item
/// F1w-r2, review 3 S1), and so is a name that comes twice: the run's table gives each path's file
/// once (line RG item F1w-r3), where an archive that replaced a name's bytes hid the file of
/// `-out_pssm L` behind the log's `L`.
#[test]
fn a_file_handed_over_after_the_runs_files_went_out_is_refused() {
    use losat::web_adapter::{FileReceiver as _, RunFileOption};
    crate::emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
    let archive = RunFileArchive::default();
    archive
        .receive_run_file(RunFileOption::ExportSearchStrategy, b"s.asn", b"requests")
        .unwrap();
    assert_eq!(
        archive
            .receive(b"x.asn", b"unlabeled")
            .unwrap_err()
            .to_string(),
        "LOSAT's internal error: the run's file x.asn came without the option that names it"
    );
    assert_eq!(
        archive
            .receive_run_file(RunFileOption::Logfile, b"s.asn", b"log")
            .unwrap_err()
            .to_string(),
        "LOSAT's internal error: the run's file s.asn came twice"
    );
    RunFileArchive::emit(archive.close()).unwrap();
    let late = archive
        .receive_run_file(RunFileOption::ExportSearchStrategy, b"late.asn", b"more")
        .unwrap_err();
    assert_eq!(
        late.to_string(),
        "late.asn came after the run's files were emitted"
    );
    assert!(archive.close().is_empty());
    let mut streams = BTreeMap::new();
    crate::emit::EMITTED.with(|emitted| {
        for (stream, bytes) in emitted.borrow().iter() {
            streams
                .entry(*stream)
                .or_insert_with(Vec::new)
                .extend_from_slice(bytes);
        }
    });
    assert_eq!(
        files(&streams),
        [("s.asn".to_string(), b"requests".to_vec())]
    );
    assert_eq!(
        crate::zip::read_with_comments(&streams[&crate::emit::STREAM_RUN_FILES]),
        [(
            b"s.asn".to_vec(),
            b"requests".to_vec(),
            b"export_search_strategy".to_vec()
        )]
    );
}

/// What the run's BLAST archive (stream 13) adds to stream 3 is what the CLI's `-outfmt 11` of the
/// argv writes beyond the CLI's standard error of the argv, each line counted on top of the lines
/// that every format's run writes: the strategy file's `Bad char` posts of a subject title that is
/// not ASCII end with the title's line, which the archive's posts of the title end with too, so
/// the argv's own `-outfmt 0` holds the title's line as many times as the strategy's posts, and the
/// archive adds its posts whole, as the CLI's `-outfmt 11` writes them after the strategy's posts
/// (line WQA's walk F2: the full random walk of PR #2177, walk 7 step 36, 2026-12-24, where the
/// archive's lines of the title were dropped as copies of the strategy's).
#[test]
fn the_archive_adds_its_posts_on_top_of_the_lines_that_the_strategy_file_posts() {
    const CODING: &str = "ATGAAAACCGCGTATATTGCGAAACAGCGTCAGATTAGCTTTGTGAAAAGCCATTTTAGCCGTCAGCTGGAAGAACGTCTGGGCCTGATTGAAGTGCAGGCGCCGATTCTGAGCCGTGTGGGCGATGGCACCCAGGATAACCTGAGCGGCGCGGAAAAAGCGGTGCAGGTGAAAGTGAAAGCGCTGCCGGATGCGCAG";
    let query = format!(">q\n{CODING}\n").into_bytes();
    let subject = format!(">s1 x\u{e9}y title\n{CODING}\n").into_bytes();
    let words = [
        "tblastx",
        "-query",
        "q",
        "-subject",
        "s",
        "-export_search_strategy",
        "st.asn",
        "-num_threads",
        "1",
    ];
    let stream_3 = |streams: &BTreeMap<u32, Vec<u8>>| {
        String::from_utf8_lossy(
            streams
                .get(&STREAM_DIAGNOSTICS)
                .map_or(&[][..], Vec::as_slice),
        )
        .into_owned()
    };
    // The CLI's `-outfmt 11` of the argv: the strategy's posts, then the archive's (its 0, 6 and
    // 7 add nothing: the query has residues).
    let (result, own_11) =
        run_inputs_of(&[&words[..], &["-outfmt", "11"]].concat(), &query, &subject);
    result.unwrap();
    let own_11 = stream_3(&own_11);
    let title = own_11
        .lines()
        .find(|line| line.contains("title"))
        .unwrap_or_else(|| panic!("{own_11}"))
        .to_string();
    let archive = own_11
        .find("Blast4-archive")
        .unwrap_or_else(|| panic!("{own_11}"));
    assert!(own_11[..archive].contains(&title), "{own_11}");
    let (result, streams) = run_inputs_of(&words, &query, &subject);
    result.unwrap();
    assert!(!streams[&STREAM_ARCHIVE].is_empty());
    assert_eq!(stream_3(&streams), own_11);
}
