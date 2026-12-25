//! Two options of a run that name one file, with a `.ncbirc` of the byte 0xEF (line RG item
//! F1w-r3; line WQA D37 for `-export_search_strategy`): NCBI's start posts `Error: (110.4) Error
//! reading the registry after line 1:` to the file of `-logfile`, which NCBI opens first, so the
//! log has bytes before the other option opens the file. The run's file is the command line's,
//! which is NCBI BLAST+ 2.17.0's (the items' probes): the PSSM file (version 0) removes the log's
//! file and makes another, a numbered PSSM file and the strategy file empty it, so the start's
//! message is gone. A test process of its own: a registered `.ncbirc` is read by every run of the
//! process.

use losat_web_adapter::{emit, files, run, store, zip};
use sha2::{Digest, Sha256};

fn fasta(name: &str) -> Vec<u8> {
    let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../LOSAT/tests/fasta");
    std::fs::read(format!("{root}/{name}")).unwrap()
}

fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

/// Registers the `.ncbirc` of the byte 0xEF, once for the process: every run of the process reads
/// it, also those of the tests that run beside each other.
fn bad_registry() {
    static REGISTERED: std::sync::Once = std::sync::Once::new();
    REGISTERED.call_once(|| {
        let ncbirc = files::begin(files::KIND_REGISTRY, ".ncbirc", 1).unwrap();
        files::chunk(ncbirc, &[0xef]).unwrap();
        files::end(ncbirc).unwrap();
    });
}

/// The files of a run (stream 8): each name, the option of its entry's comment, its size and
/// SHA-256.
type Files = Vec<(String, String, usize, String)>;

/// The files of the run (stream 8) of psiblast's PSSM probe with `words`, on `query`.
fn run_files(words: &[&str], query: &[u8]) -> Files {
    let mut argv = vec![
        "psiblast",
        "-query",
        "psiblast/q1b_gi.faa",
        "-subject",
        "psiblast/q1_subj_ids.faa",
        "-save_pssm_after_last_round",
        "-num_descriptions",
        "3",
        "-num_alignments",
        "2",
    ];
    argv.extend_from_slice(words);
    let (result, files, _) = run_of(&argv, query, &fasta("psiblast/q1_subj_ids.faa"));
    result.unwrap_or_else(|error| panic!("{words:?}: {error}"));
    files
}

/// The run of `argv` (program first; `-num_threads 1` added) on the FASTA bytes `query` and
/// `subject`: its result, its files (stream 8) and its diagnostics (stream 3).
fn run_of(argv: &[&str], query: &[u8], subject: &[u8]) -> (Result<(), String>, Files, String) {
    let mut argv = argv.to_vec();
    argv.extend(["-num_threads", "1"]);
    let program = run::Program::parse(argv[0]).unwrap();
    let (query, _) = store::register(argv[0], 0, true, false, false, query).unwrap();
    let (subject, _) = store::register(argv[0], 1, true, false, false, subject).unwrap();
    emit::EMITTED.with(|emitted| emitted.borrow_mut().clear());
    let result = store::with_inputs(
        program,
        query,
        subject,
        &argv,
        Some(true),
        |queries, end, subjects, ids| run::run_with_ids(&argv, queries, end, subjects, ids),
    );
    store::release(query).unwrap();
    store::release(subject).unwrap();
    let mut archive = Vec::new();
    let mut diagnostics = Vec::new();
    emit::EMITTED.with(|emitted| {
        for (stream, bytes) in emitted.borrow().iter() {
            match *stream {
                emit::STREAM_RUN_FILES => archive.extend_from_slice(bytes),
                emit::STREAM_DIAGNOSTICS => diagnostics.extend_from_slice(bytes),
                _ => {}
            }
        }
    });
    let files = zip::read_with_comments(&archive)
        .into_iter()
        .map(|(name, bytes, comment)| {
            (
                String::from_utf8(name).unwrap(),
                String::from_utf8(comment).unwrap(),
                bytes.len(),
                sha256(&bytes),
            )
        })
        .collect();
    (
        result.unwrap(),
        files,
        String::from_utf8(diagnostics).unwrap(),
    )
}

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
const PSSM_TWO_QUERIES: (usize, &str) = (
    39_523,
    "e6f063a1f650e7e5e6131e24ed7840c9a8d7eb18e1ea27f742efd2c13bcb824d",
);
/// The log of the start's post alone (`Error: (110.4) Error reading the registry after line 1: `).
const START_POST: (usize, &str) = (
    57,
    "eb0e621d721702ff333211f96cf83cf390e719b998a0ba67d3ea574cc77a925c",
);
/// The strategy files of the probes: blastp of `psiblast/q1b_gi.faa` against `q1_subj_ids.faa`,
/// tblastx `-max_target_seqs 1` of the first 6,000 bytes of `LC738868.fasta` against those of
/// `LC738869.fasta` (the tblastx warning that the log took before is written over).
const STRATEGY_BLASTP: (usize, &str) = (
    8_919,
    "679aa21890ad9e448b5aaf39bdd8ca7cafd544c42537cc3021d6368e2cae8197",
);
const STRATEGY_TBLASTX: (usize, &str) = (
    8_221,
    "d9fec1c1d7c453c0a2d8b4acbb7abcc4cb0174bf21dfae85a9615532a828ca22",
);
/// tblastx `-max_target_seqs 1 -evalue 0`'s file: the warning and NCBI's error, written after the
/// strategy file emptied the start's post (NCBI's 184 bytes, in LOSAT's words: LOSAT's command
/// line's 183).
const TBLASTX_WARNING_AND_ERROR: (usize, &str) = (
    183,
    "9901abd1da4038a9a01d0fb820a9c440b2833e7dc09062bf3e58b1c44f2a5f80",
);
const EMPTY: (usize, &str) = (
    0,
    "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
);

#[test]
fn a_file_that_the_log_and_a_pssm_option_name_is_the_command_lines_file() {
    bad_registry();
    let row = |name: &str, option: &str, (size, sha): (usize, &str)| {
        (name.to_string(), option.to_string(), size, sha.to_string())
    };
    let one = fasta("psiblast/q1b_gi.faa");
    let mut two = one.clone();
    two.extend_from_slice(b">second query");
    two.extend_from_slice(&one[one.iter().position(|&byte| byte == b'\n').unwrap()..]);
    for (query, words, expected) in [
        // The control: distinct names, the log with the start's post.
        (
            &one,
            &["-num_iterations", "2", "-logfile", "L", "-out_pssm", "P"][..],
            vec![row("P", "out_pssm", PSSM), row("L", "logfile", START_POST)],
        ),
        (
            &one,
            &["-num_iterations", "2", "-logfile", "L", "-out_pssm", "L"],
            vec![row("L", "out_pssm", PSSM)],
        ),
        (
            &one,
            &[
                "-num_iterations",
                "2",
                "-logfile",
                "L",
                "-out_ascii_pssm",
                "L",
            ],
            vec![row("L", "out_ascii_pssm", ASCII_ROUND_2)],
        ),
        (
            &one,
            &[
                "-num_iterations",
                "2",
                "-logfile",
                "E.1",
                "-out_pssm",
                "E",
                "-save_each_pssm",
            ],
            vec![row("E.1", "out_pssm", PSSM), row("E.2", "out_pssm", PSSM)],
        ),
        (
            &one,
            &[
                "-num_iterations",
                "2",
                "-logfile",
                "E.2",
                "-out_ascii_pssm",
                "E",
                "-save_each_pssm",
            ],
            vec![
                row("E.1", "out_ascii_pssm", ASCII_ROUND_1),
                row("E.2", "out_ascii_pssm", ASCII_ROUND_2),
            ],
        ),
        (
            &two,
            &["-num_iterations", "1", "-logfile", "L", "-out_pssm", "L"],
            vec![row("L", "out_pssm", PSSM_TWO_QUERIES)],
        ),
    ] {
        assert_eq!(run_files(words, query), expected, "{words:?}");
    }
}

/// `-export_search_strategy` on the file of `-logfile` (line WQA D37, line RG item F1w-r3's
/// probes), with the start's post in the log before the strategy file opens: one file of the run,
/// the command line's (NCBI BLAST+ 2.17.0's, in LOSAT's words), labeled by the option whose
/// opening made it or last emptied it; the run's error is the command line's. Before, LOSAT Web
/// refused each as the file of `-logfile`.
///
/// Stream 3 is NCBI BLAST+ 2.17.0's standard error with `BLAST_USAGE_REPORT=false` (probed
/// 2026-11-30, `.ncbirc` of the byte 0xEF, every case of this test: the start's post is then in
/// the file of `-logfile` alone, and the standard error has the run's warnings and error only).
/// NCBI's default run also writes the post to the standard error before its application starts
/// (its usage report reads `.ncbirc`); LOSAT does not do that read (Owner decision of 2026-11-28,
/// PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 15). PSIBLAST's column with `-out_pssm` is NCBI's
/// two warnings (the second ends with NCBI's space) and the Web's own third, which its runs write
/// for their other formats (docs/web/abi_v2.md §5, stream 3); without `-out_pssm` it is the one
/// warning before NCBI's option error, which is the run's error.
#[test]
fn a_strategy_file_on_the_log_s_file_is_the_command_lines_file() {
    bad_registry();
    let row = |name: &str, option: &str, (size, sha): (usize, &str)| {
        (name.to_string(), option.to_string(), size, sha.to_string())
    };
    let protein = fasta("psiblast/q1b_gi.faa");
    let proteins = fasta("psiblast/q1_subj_ids.faa");
    let n1 = fasta("LC738868.fasta")[..6_000].to_vec();
    let n2 = fasta("LC738869.fasta")[..6_000].to_vec();
    let blastp = [
        "blastp",
        "-query",
        "q1b_gi.faa",
        "-subject",
        "q1_subj_ids.faa",
    ];
    let tblastx = ["tblastx", "-query", "n1.fna", "-subject", "n2.fna"];
    let psiblast = [
        "psiblast",
        "-query",
        "q1b_gi.faa",
        "-subject",
        "q1_subj_ids.faa",
        "-num_iterations",
        "2",
        "-save_pssm_after_last_round",
        "-num_descriptions",
        "3",
        "-num_alignments",
        "2",
    ];
    let warnings = "Warning: [psiblast] Examining 5 or more matches is recommended\n\
        Warning: [psiblast] Query_1 gi|4504347|ref|NP.. : Composition-based score adjustment \
        conditioned on sequence properties and unconditional composition-based score adjustment \
        is not supported with PSSMs, resetting to default value of standard composition-based \
        statistics \n\
        Warning: [psiblast] The parameter -num_descriptions is ignored for output formats > 4 . \
        Use -max_target_seqs to control output\n";
    let examining = "Warning: [psiblast] Examining 5 or more matches is recommended\n";
    // The run's archive (stream 13, line WUX's WUX-3 W1): with `-subject`, round 2 is a PSSM
    // search, whose `-outfmt 11` NCBI ends with its engine error (frozen
    // db.ps15b.subj.tk.it2.11), which stream 3 adds after the warnings, as it adds those of 6 and 7.
    let archive_error = losat::web_adapter::losat_text(include_str!(
        "../../../LOSAT/tests/fixtures/db_search/db.ps15b.subj.tk.it2.11.err"
    ));
    let words = |program: &[&'static str], more: &[&'static str]| [program, more].concat();
    for (argv, inputs, error, expected, diagnostics) in [
        (
            words(&blastp, &["-logfile", "L", "-export_search_strategy", "L"]),
            (&protein, &proteins),
            None,
            vec![row("L", "export_search_strategy", STRATEGY_BLASTP)],
            String::new(),
        ),
        (
            words(
                &tblastx,
                &[
                    "-max_target_seqs",
                    "1",
                    "-logfile",
                    "L",
                    "-export_search_strategy",
                    "L",
                ],
            ),
            (&n1, &n2),
            None,
            vec![row("L", "export_search_strategy", STRATEGY_TBLASTX)],
            String::new(),
        ),
        (
            words(
                &tblastx,
                &[
                    "-max_target_seqs",
                    "1",
                    "-evalue",
                    "0",
                    "-logfile",
                    "L",
                    "-export_search_strategy",
                    "L",
                ],
            ),
            (&n1, &n2),
            Some(
                "LOSAT query/options error: expect value or cutoff score must be greater than \
                 zero\nPlease refer to the LOSAT user manual.\n",
            ),
            vec![row(
                "L",
                "export_search_strategy",
                TBLASTX_WARNING_AND_ERROR,
            )],
            String::new(),
        ),
        (
            words(
                &psiblast,
                &[
                    "-logfile",
                    "X",
                    "-export_search_strategy",
                    "X",
                    "-out_pssm",
                    "X",
                ],
            ),
            (&protein, &proteins),
            None,
            vec![row("X", "out_pssm", PSSM)],
            format!("{warnings}{archive_error}"),
        ),
        // NCBI's own error (`-save_pssm_after_last_round` without a PSSM option), after the
        // strategy file emptied the log's file: the file stays, empty.
        (
            words(
                &psiblast,
                &["-logfile", "X", "-export_search_strategy", "X"],
            ),
            (&protein, &proteins),
            Some(
                "LOSAT query/options error: save_pssm_after_last_round option requires out_pssm \
                 or out_ascii_pssm\nPlease refer to the LOSAT user manual.\n",
            ),
            vec![row("X", "export_search_strategy", EMPTY)],
            examining.to_string(),
        ),
    ] {
        let (result, files, stream_3) = run_of(&argv, inputs.0, inputs.1);
        assert_eq!(result.err().as_deref(), error, "{argv:?}");
        assert_eq!(files, expected, "{argv:?}");
        assert_eq!(stream_3, diagnostics, "{argv:?}");
    }
}
