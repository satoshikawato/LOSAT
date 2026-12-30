//! The taxonomy database of a `-subject` search's tabular reports and the `-out` file of the
//! library's `run_to_file`, against NCBI BLAST+ 2.17.0 and the command line (line RG item E1w-2b,
//! `remaining-gaps-20261112/E/SURVEY_E1w2b.md`).
//!
//! The same words go to the command line and, through `examples/library_command_line`
//! (`losat::api::run`, `run_to_file` with `-out`), to the library, in the same directory and
//! environment; a failure of the library ends the example with exit status 1 and the error's
//! message after the call's diagnostics.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1093-1104 (cited at
//! `common::database::subject_taxonomy`) and c++/src/algo/blast/blastinput/blast_args.cpp:3478-3480
//! (cited at `cli::create_out_file`).
#![cfg(unix)]

use std::ffi::{OsStr, OsString};
use std::fs;
use std::os::unix::ffi::OsStrExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use crate::library_examples::example_binary;

mod temp_support;
use temp_support::empty_home;

const BIN: &str = env!("CARGO_BIN_EXE_losat");

/// Each program's query, subject, and a subject whose reader warns (`w2 hyphens`).
const SEARCHES: [(&str, &str, &str, &str); 6] = [
    (
        "blastn",
        "arch_tbx_q.fna",
        "arch_tbx_s.fna",
        "arch_tbx_warn.fna",
    ),
    (
        "blastp",
        "arch_bp_q.faa",
        "arch_bp_s.faa",
        "arch_bp_warn.faa",
    ),
    (
        "blastx",
        "arch_bx_q.fna",
        "arch_bx_s.faa",
        "arch_bp_warn.faa",
    ),
    (
        "tblastn",
        "arch_tbn_q.faa",
        "arch_tbn_s.fna",
        "arch_tbx_warn.fna",
    ),
    (
        "tblastx",
        "arch_tbx_q.fna",
        "arch_tbx_s.fna",
        "arch_tbx_warn.fna",
    ),
    (
        "psiblast",
        "arch_bp_q.faa",
        "arch_bp_s.faa",
        "arch_bp_warn.faa",
    ),
];

/// A fresh directory with the inputs of `SEARCHES` and the taxonomy database `taxdb/`.
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("losat-out-taxdb-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(dir.join("taxdb")).unwrap();
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    for (_, query, subject, warned) in SEARCHES {
        for name in [query, subject, warned] {
            fs::copy(root.join("tests/fasta/outfmt11").join(name), dir.join(name)).unwrap();
        }
    }
    for name in ["taxdb.bti", "taxdb.btd"] {
        fs::copy(
            root.join("tests/seqdb/taxdb/good").join(name),
            dir.join("taxdb").join(name),
        )
        .unwrap();
    }
    dir
}

/// `binary words` in `dir` with an environment of NCBI's probes (`env -i PATH HOME`) and `envs`.
fn run_binary_in(
    binary: &Path,
    dir: &Path,
    words: &[OsString],
    envs: &[(&str, OsString)],
) -> Output {
    let mut command = Command::new(binary);
    command.env_clear().env("PATH", "/usr/bin:/bin");
    empty_home(&mut command, "/nonexistent");
    command
        .envs(envs.iter().map(|(name, value)| (name, value)))
        .current_dir(dir)
        .args(words)
        .stdin(std::process::Stdio::null());
    // The `--all-features` build's BLASTX diagnostic probe needs its log (as in CI).
    if let Some(log) = std::env::var_os("LOSAT_BLASTX_WORKER_LOG") {
        command.env("LOSAT_BLASTX_WORKER_LOG", log);
    }
    command.output().unwrap()
}

fn words(words: &[&str]) -> Vec<OsString> {
    words.iter().map(OsString::from).collect()
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

/// The command line's and the library's runs of `words`: the same standard output and error, and
/// exit status 0 where the command line's is 0 (1, the example's, for a failure).
fn both(dir: &Path, words: &[OsString], envs: &[(&str, OsString)]) -> Output {
    let cli = run_binary_in(Path::new(BIN), dir, words, envs);
    let library = run_binary_in(&example_binary("library_command_line"), dir, words, envs);
    let status = cli.status.code().map(|code| i32::from(code != 0));
    assert_eq!(
        (
            library.status.code(),
            text(&library.stdout),
            text(&library.stderr)
        ),
        (status, text(&cli.stdout), text(&cli.stderr)),
        "{words:?} {envs:?}: the library"
    );
    cli
}

/// NCBI BLAST+ 2.17.0 (`tests/fixtures/subject_taxdb`): the plural names warn once per formatter
/// unless `taxdb.bti` is on the search path (outfmt 20 once more, for its line of field names); the
/// singular names look nothing up for subjects without a taxid. A `BLASTDB` setting that is not
/// UTF-8 is a directory of those bytes, where no `taxdb.bti` is: the plural names warn as without
/// a setting (NCBI BLAST+ 2.17.0 with `NCBI_CONFIG__BLAST__BLASTDB` of the bytes `x\xffy`, the
/// six programs: the bytes of `<program>.plur.none.*`; line RG item K10a). The library's searches
/// of records look `taxdb.bti` up as the command line does (they wrote the warning whatever the
/// path held before line RG item E1w-2b).
#[test]
fn subject_taxonomy_is_ncbis_in_the_command_line_and_the_library() {
    let dir = scratch("taxdb");
    let fixtures = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/subject_taxdb");
    let taxdb = dir.join("taxdb").into_os_string();
    let unreadable = OsStr::from_bytes(b"x\xffy").to_os_string();
    for (program, query, subject, _) in SEARCHES {
        for (format, outfmt) in [
            (
                "sing",
                "6 qseqid sseqid ssciname scomname sblastname sskingdom",
            ),
            ("plur", "6 qseqid sseqid sscinames"),
            ("csv20", "20 qseqid sscinames"),
        ] {
            for environment in ["none", "taxdb", "badenv"] {
                if (format == "sing") != (environment == "badenv") {
                    continue;
                }
                let envs: Vec<(&str, OsString)> = match environment {
                    "taxdb" => vec![("BLASTDB", taxdb.clone())],
                    "badenv" => vec![("NCBI_CONFIG__BLAST__BLASTDB", unreadable.clone())],
                    _ => Vec::new(),
                };
                let words = words(&[
                    program, "-query", query, "-subject", subject, "-outfmt", outfmt,
                ]);
                let key = format!("{program}.{format}.{environment}");
                let cli = both(&dir, &words, &envs);
                assert_eq!(cli.status.code(), Some(0), "{key}: {cli:?}");
                assert_eq!(
                    (text(&cli.stdout), text(&cli.stderr)),
                    (
                        fs::read_to_string(fixtures.join(format!("{key}.out"))).unwrap(),
                        fs::read_to_string(fixtures.join(format!("{key}.err"))).unwrap()
                    ),
                    "{key}"
                );
            }
        }
        // The plural names with a setting that is not UTF-8: NCBI's output without a setting, in
        // the command line and the library.
        let words = words(&[
            program,
            "-query",
            query,
            "-subject",
            subject,
            "-outfmt",
            "6 qseqid sseqid sscinames",
        ]);
        let envs = [("NCBI_CONFIG__BLAST__BLASTDB", unreadable.clone())];
        let cli = both(&dir, &words, &envs);
        assert_eq!(cli.status.code(), Some(0), "{program}: {cli:?}");
        assert_eq!(
            (text(&cli.stdout), text(&cli.stderr)),
            (
                fs::read_to_string(fixtures.join(format!("{program}.plur.none.out"))).unwrap(),
                fs::read_to_string(fixtures.join(format!("{program}.plur.none.err"))).unwrap()
            ),
            "{program}: plural names, a setting that is not UTF-8"
        );
    }
    let _ = fs::remove_dir_all(&dir);
}

/// The library's `run_to_file` makes `-out` where the command line does (after the subjects are
/// read, before the options are processed): the subjects' warnings come before the error of a
/// file that cannot be made (in tblastx's `-logfile` file too), an error of the options after it
/// leaves an empty file, an error of the subjects before it no file; and the parser checks its
/// name as NCBI's `-out` (a name of 256 bytes or more), dry run or not.
#[test]
fn run_to_file_makes_out_where_the_command_line_does() {
    let dir = scratch("out");
    fs::write(dir.join("empty.fa"), "").unwrap();
    let long = "a".repeat(300);
    for (program, query, _, warned) in SEARCHES {
        // The subjects' warnings, then the error of `-out` (a missing directory).
        let mut search = vec![program, "-query", query, "-subject", warned];
        let mut missing = search.clone();
        missing.extend(["-out", "nodir/out.txt"]);
        let cli = both(&dir, &words(&missing), &[]);
        assert_ne!(cli.status.code(), Some(0), "{program}");
        assert!(
            text(&cli.stderr).ends_with(
                "Command line argument error: Argument \"out\". File is not accessible:  `nodir/out.txt'\n"
            ) && text(&cli.stderr).contains("Hyphens are invalid"),
            "{program}: {cli:?}"
        );
        // tblastx's run messages go to `-logfile`: the same file from both.
        if program == "tblastx" {
            let mut logged = missing.clone();
            logged.extend(["-logfile", "log.txt"]);
            let mut logs = Vec::new();
            for binary in [PathBuf::from(BIN), example_binary("library_command_line")] {
                let _ = fs::remove_file(dir.join("log.txt"));
                run_binary_in(&binary, &dir, &words(&logged), &[]);
                logs.push(fs::read_to_string(dir.join("log.txt")).unwrap());
            }
            assert_eq!(logs[1], logs[0], "{program} -logfile");
            assert!(
                logs[0].contains("Hyphens are invalid")
                    && logs[0].contains("File is not accessible")
            );
        }
        // An error of the formatting handler (AIRR, outfmt 19) after `-out` is made: an empty file
        // from both.
        search.extend(["-out", "out.txt", "-outfmt", "19"]);
        for binary in [PathBuf::from(BIN), example_binary("library_command_line")] {
            let _ = fs::remove_file(dir.join("out.txt"));
            let run = run_binary_in(&binary, &dir, &words(&search), &[]);
            assert_ne!(run.status.code(), Some(0), "{program} {binary:?}");
            assert_eq!(
                fs::metadata(dir.join("out.txt"))
                    .map(|meta| meta.len())
                    .ok(),
                Some(0),
                "{program} {binary:?}: outfmt 19"
            );
        }
        // An error of the subjects before it: no file from either.
        let empty = words(&[
            program, "-query", query, "-subject", "empty.fa", "-out", "out.txt",
        ]);
        for binary in [PathBuf::from(BIN), example_binary("library_command_line")] {
            let _ = fs::remove_file(dir.join("out.txt"));
            let run = run_binary_in(&binary, &dir, &empty, &[]);
            assert_ne!(run.status.code(), Some(0), "{program} {binary:?}");
            assert!(
                !dir.join("out.txt").exists(),
                "{program} {binary:?}: empty subjects"
            );
        }
        // A file name of 256 bytes or more: the parser's error, with `-dryrun` too.
        for dry in [false, true] {
            let mut long_out = vec![program, "-query", query, "-subject", warned, "-out", &long];
            if dry {
                long_out.push("-dryrun");
            }
            let library = run_binary_in(
                &example_binary("library_command_line"),
                &dir,
                &words(&long_out),
                &[],
            );
            assert_eq!(library.status.code(), Some(1), "{program} {dry}");
            assert!(
                text(&library.stderr).contains("Illegal value, expected file name length < 256"),
                "{program} {dry}: {library:?}"
            );
        }
        // The BLAST archive (outfmt 11) of an error before `-out` is made (the empty subjects):
        // NCBI's `PrintErrorArchive` makes the file and writes the error archive, also when
        // `ARCHIVE_FORMAT` names no encoding (an empty file then). The same file from both.
        let archive = words(&[
            program, "-query", query, "-subject", "empty.fa", "-out", "out.asn", "-outfmt", "11",
        ]);
        for envs in [vec![], vec![("ARCHIVE_FORMAT", OsString::from("foo"))]] {
            let mut files = Vec::new();
            for binary in [PathBuf::from(BIN), example_binary("library_command_line")] {
                let _ = fs::remove_file(dir.join("out.asn"));
                let run = run_binary_in(&binary, &dir, &archive, &envs);
                assert_ne!(run.status.code(), Some(0), "{program} {binary:?} {envs:?}");
                files.push(fs::read(dir.join("out.asn")).ok());
            }
            // psiblast too (line PS item PS15b-1: its error archive, the subjects' engine error).
            assert!(
                files[0].is_some(),
                "{program} {envs:?}: the command line's file"
            );
            assert_eq!(files[1], files[0], "{program} {envs:?}: outfmt 11");
        }
    }
    let _ = fs::remove_dir_all(&dir);
}

const MULTI_FORMAT_CHILD: &str = "LOSAT_TEST_MULTI_FORMAT_TAXDB_CHILD";

fn run_multi_format_child(case: &str, taxdb_variant: &str, extra_envs: &[(&str, &str)]) {
    let dir = std::env::temp_dir().join(format!("losat-multi-taxdb-{case}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let taxdb = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/seqdb/taxdb")
        .join(taxdb_variant);
    let mut cmd = Command::new(std::env::current_exe().unwrap());
    cmd.env_clear().env("PATH", "/usr/bin:/bin");
    empty_home(&mut cmd, "/nonexistent");
    cmd.env("BLASTDB", &taxdb)
        .env(MULTI_FORMAT_CHILD, case)
        .current_dir(&dir)
        .args([
            "library_out_taxdb::multi_format_taxdb_child",
            "--exact",
            "--nocapture",
            "--test-threads",
            "1",
        ]);
    for &(name, value) in extra_envs {
        cmd.env(name, value);
    }
    if let Some(log) = std::env::var_os("LOSAT_BLASTX_WORKER_LOG") {
        cmd.env("LOSAT_BLASTX_WORKER_LOG", log);
    }
    let output = cmd.output().unwrap();
    let _ = fs::remove_dir_all(&dir);
    let stdout = text(&output.stdout);
    assert!(
        output.status.success() && stdout.contains("1 passed; 0 failed"),
        "{case} ({taxdb_variant}):\nstdout:\n{stdout}\nstderr:\n{}",
        text(&output.stderr)
    );
}

/// Multi-format `losat::api::run_collect` with secondary XML2/JSON (`["6", "16"]`, `["5", "16"]`)
/// and primary XML2/JSON (`["16", "6"]`, `["16", "5"]`):
/// - opening-texts taxdb (`bad_magic`): opening texts are written once, not repeated for format 1;
/// - non-collision `offset_last_past_end` (`tm_cache151`): volume offset error is not repeated;
/// - cache-collision `offset_last_past_end` (`tm_cache_gi` / `tm_cache_ngi`): the call's search
///   refuses the secondary XML2/JSON (`["6", "16"]`, `["5", "16"]`) across `blastx`, `blastn`, and
///   `blastp` (both 1-query and 2-query `BATCH_SIZE=1`), which is then its run alone (line RG-XT
///   X7-2h unit U1b, `api::alone`; the call was refused until then): the call is each format's call
///   alone (each report that of the format alone and the diagnostics those of the first format
///   alone, or, where a format's call alone refuses, the call's error that of its first such
///   format); primary XML2/JSON (`["16", "6"]`, `["16", "5"]`) succeeds with stdout matching
///   single-format runs and the same 12 diagnostics lines as single `["16"]`.
#[test]
fn multi_format_library_secondary_xml2_shares_open_and_runs_a_collision_alone() {
    run_multi_format_child("bad_magic", "bad_magic", &[]);
    run_multi_format_child("tm_cache151", "offset_last_past_end", &[]);
    run_multi_format_child("r1_placement_off", "offset_last_past_end", &[]);
    run_multi_format_child("r1_placement_magic", "bad_magic", &[]);
    run_multi_format_child("collision_q1", "offset_last_past_end", &[]);
    run_multi_format_child(
        "collision_q2_b1",
        "offset_last_past_end",
        &[("BATCH_SIZE", "1")],
    );
}

/// A library call of several formats with the BLAST archive after another one (`[6, 11]`,
/// `[0, 11]`) saves in the archive the messages that `["11"]` alone saves, byte for byte: the
/// reader's posts of its queries (hyphens, a protein query's digits), which the first format
/// writes, and none of the posts that exist only because the first format reads the subjects
/// (its batch prefetch's taxonomy texts, its reads one by one: line WUX, review rvP1b H1, M3),
/// on databases whose taxonomy reads post (`offset_last_past_end`, `bad_magic`), with reads one
/// by one (`PRE_FETCH_SEQS_LIMIT=0`; BLASTP, BLASTN and TBLASTX) and with a batch per query
/// (`BATCH_SIZE=1`); and NCBI's posts of the titles that each batch's Seq-aligns read (`803.7`,
/// rows `db.tchar.*.11`), which the archive alone makes too, after the Seq-annots (`[8, 11]`,
/// `[9, 11]`, `[12, 11]`; the five programs: reviews AP1 H-A, AP2 L-C). The first format's report
/// and the diagnostics are those of the first format alone.
#[test]
fn an_archive_after_other_formats_saves_the_messages_of_the_archive_alone() {
    run_multi_format_child("archive_offset", "offset_last_past_end", &[]);
    run_multi_format_child("archive_magic", "bad_magic", &[]);
    run_multi_format_child(
        "archive_one_by_one",
        "offset_last_past_end",
        &[("PRE_FETCH_SEQS_LIMIT", "0")],
    );
    run_multi_format_child("archive_batches", "bad_magic", &[("BATCH_SIZE", "1")]);
    run_multi_format_child("archive_titles", "good", &[]);
}

/// The archive as a later search of a library call (line LIB-SESSION): psiblast's `[5, 11]` at two
/// rounds is two searches (outfmt 5 cuts the lists before the PSSM, the archive keeps them whole),
/// which read one taxonomy database. Where its files write a text as they open (`bad_magic`), the
/// later search's archive saves it as the command line's run of `-outfmt 11` does, and the call's
/// diagnostics hold it once, as the run of `-outfmt 5`. It pins that a search that stands for a
/// run of its own takes the opening's texts again; the openings are counted in
/// `api/local_blast_tests/scope_spans.rs`.
#[test]
fn an_archive_searched_apart_saves_the_text_of_the_opening() {
    run_multi_format_child("archive_apart", "bad_magic", &[]);
}

/// Two searches of a library call of which one alone looks its subjects' names up (line
/// LIB-SESSION; `TaxNameReads::of_format`: outfmt 5 does, the archive does not): BLASTN's outfmt 5
/// is searched apart from the archive where two queries of one id are in two batches
/// (`BATCH_SIZE=1`, `-parse_deflines`), and both searches read the call's one database. The
/// report of each and the call's texts of the damaged taxonomy database (`bad_magic`) are those of
/// the format alone and of the first format alone: one text for outfmt 5, none for the archive. A
/// call without receivers does not show what outfmt 5 writes after the archive; the receivers of
/// `api/local_blast_tests/scope_spans.rs`
/// (`a_later_search_looks_names_up_by_its_own_formats`) hold it.
#[test]
fn a_search_apart_looks_names_up_by_its_own_formats() {
    run_multi_format_child("names_apart", "bad_magic", &[("BATCH_SIZE", "1")]);
}

/// `left` and `right` from their first line that differs, a few lines of each.
fn first_difference(left: &[u8], right: &[u8]) -> String {
    let (left, right) = (text(left), text(right));
    let at = left
        .lines()
        .zip(right.lines())
        .position(|(l, r)| l != r)
        .unwrap_or(left.lines().count().min(right.lines().count()));
    let from = |side: &str| side.lines().skip(at).take(8).collect::<Vec<_>>().join("\n");
    format!("line {at}:\n{}\n--- vs ---\n{}", from(&left), from(&right))
}

/// The archive of `[first, "11"]` on `db` against `["11"]` alone (the same bytes) and the first
/// format's report and the diagnostics against `[first]` alone (the same bytes), also with two
/// archives (`[first, "11", "11"]`): the archive alone and the first format alone.
fn assert_archive_after(
    program: losat::api::Program,
    db: &Path,
    query: &[u8],
    first: &str,
) -> (losat::api::Outcome, losat::api::Outcome) {
    let alone = run_db_formats(program, db, query, &["11"]).unwrap();
    let single_first = run_db_formats(program, db, query, &[first]).unwrap();
    let both = run_db_formats(program, db, query, &[first, "11"]).unwrap();
    assert!(
        both.reports[1].bytes == alone.reports[0].bytes,
        "{program:?} [{first}, 11] archive vs [11]: {}",
        first_difference(&both.reports[1].bytes, &alone.reports[0].bytes)
    );
    assert!(
        both.reports[0].bytes == single_first.reports[0].bytes,
        "{program:?} [{first}, 11] report 0 vs [{first}]"
    );
    assert!(
        both.diagnostics == single_first.diagnostics,
        "{program:?} [{first}, 11] diagnostics vs [{first}]: {}",
        first_difference(&both.diagnostics, &single_first.diagnostics)
    );
    // Two archives of one search: each is the archive alone.
    let two = run_db_formats(program, db, query, &[first, "11", "11"]).unwrap();
    for (index, report) in two.reports.iter().enumerate().skip(1) {
        assert!(
            report.bytes == alone.reports[0].bytes,
            "{program:?} [{first}, 11, 11] archive {index} vs [11]: {}",
            first_difference(&report.bytes, &alone.reports[0].bytes)
        );
    }
    assert!(
        two.reports[0].bytes == single_first.reports[0].bytes
            && two.diagnostics == single_first.diagnostics,
        "{program:?} [{first}, 11, 11] report 0 and diagnostics vs [{first}]: {}",
        first_difference(&two.diagnostics, &single_first.diagnostics)
    );
    (alone, single_first)
}

/// `query`'s records, read for `program`, of which one at least posts on read.
fn assert_reader_posts(program: losat::api::Program, query: &[u8]) {
    let search = losat::api::validate(program, &[]).unwrap();
    let (queries, _) = losat::api::read_inputs(&search, query, b"").unwrap();
    assert!(
        queries.iter().any(|query| !query.warnings.is_empty()),
        "{program:?}: the reader's posts"
    );
}

fn first_fasta_record(path: &Path) -> Vec<u8> {
    let raw = fs::read(path).unwrap();
    let second = raw
        .iter()
        .enumerate()
        .skip(1)
        .find(|&(i, &b)| b == b'>' && raw[i - 1] == b'\n')
        .map(|(i, _)| i)
        .unwrap_or(raw.len());
    raw[..second].to_vec()
}

fn run_db_formats(
    program: losat::api::Program,
    db: &Path,
    query: &[u8],
    formats: &[&str],
) -> Result<losat::api::Outcome, losat::api::Error> {
    use losat::api::{read_inputs, run_collect, validate, Inputs};
    let search = validate(program, &["-num_threads", "1"]).unwrap();
    let (queries, _) = read_inputs(&search, query, b"").unwrap();
    run_collect(
        &search,
        Inputs::database(&queries, db.to_str().unwrap()),
        formats,
    )
}

fn assert_pair_reports_match(
    program: losat::api::Program,
    db: &Path,
    query: &[u8],
    first: &str,
    single_16: &losat::api::Outcome,
) -> (losat::api::Outcome, losat::api::Outcome) {
    let single_first = run_db_formats(program, db, query, &[first]).unwrap();
    let both = run_db_formats(program, db, query, &[first, "16"]).unwrap();
    assert_eq!(
        both.reports[0].bytes, single_first.reports[0].bytes,
        "{program:?} {first}"
    );
    assert_eq!(
        both.reports[1].bytes, single_16.reports[0].bytes,
        "{program:?} {first} 16"
    );
    (single_first, both)
}

/// The call `[first, "16"]` on a cache-colliding volume, whose search refuses the secondary XML2
/// or JSON report (`256-slot taxonomy cache`): that report is its run alone (`api::alone`), so the
/// call is each format's call alone. Where one of them refuses (2 queries with `BATCH_SIZE=1`:
/// `6` and `16` alone refuse the second batch's load again, `5`, whose scope is the run's, does
/// not), the library's call, whose formats all fail it, fails with the error of its first format
/// whose call alone fails. Else each report is that of a call of its format alone, and the
/// diagnostics are those of the first format alone (the refused report posted nothing in the call's
/// search; its run alone's posts are its own, which the library's call does not take).
fn assert_secondary_alone(
    program: losat::api::Program,
    db: &Path,
    query: &[u8],
    first: &str,
    label: &str,
) {
    let formats = [first, "16"];
    let both = run_db_formats(program, db, query, &formats);
    let single_first = run_db_formats(program, db, query, &[first]);
    let single_16 = run_db_formats(program, db, query, &["16"]);
    let alone_error = [&single_first, &single_16]
        .into_iter()
        .find_map(|alone| alone.as_ref().err().map(ToString::to_string));
    let (both, single_first, single_16) = match (both, alone_error) {
        (Err(error), Some(alone)) => {
            assert_eq!(
                error.to_string(),
                alone,
                "{label} ({program:?} {formats:?}): the call's error vs its first format's alone"
            );
            return;
        }
        (Ok(both), None) => (both, single_first.unwrap(), single_16.unwrap()),
        (both, alone) => panic!(
            "{label} ({program:?} {formats:?}): the call {:?}, its formats alone {alone:?}",
            both.map(|_| ()).map_err(|error| error.to_string())
        ),
    };
    assert!(
        both.reports[0].bytes == single_first.reports[0].bytes,
        "{label} ({program:?} {formats:?}): report 0 vs [{first}]"
    );
    assert!(
        both.reports[1].bytes == single_16.reports[0].bytes,
        "{label} ({program:?} {formats:?}): report 1 vs [16]: {}",
        first_difference(&both.reports[1].bytes, &single_16.reports[0].bytes)
    );
    assert_eq!(
        text(&both.diagnostics),
        text(&single_first.diagnostics),
        "{label} ({program:?} {formats:?}): diagnostics vs [{first}]"
    );
}

#[test]
fn multi_format_taxdb_child() {
    use losat::api::Program;
    let Ok(case) = std::env::var(MULTI_FORMAT_CHILD) else {
        return;
    };
    let db_dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let prot_q = fs::read(db_dir.join("tm_cache_q.faa")).unwrap();
    let nucl_q = first_fasta_record(&db_dir.join("tm_cache_ngi.fna"));
    let offset_msg = "Offset error at end of taxdb file.";
    let bad_magic_msg = "Tax database file has wrong magic number.";

    match case.as_str() {
        "bad_magic" => {
            for (program, db_name, query) in [
                (Program::Blastp, "tm_cache_gi", prot_q.as_slice()),
                (Program::Blastn, "tm_cache_ngi", nucl_q.as_slice()),
            ] {
                let db = db_dir.join(db_name);
                let single_16 = run_db_formats(program, &db, query, &["16"]).unwrap();
                for first in ["6", "5"] {
                    let (single_first, both) =
                        assert_pair_reports_match(program, &db, query, first, &single_16);
                    let diag = text(&both.diagnostics);
                    assert_eq!(
                        diag,
                        text(&single_first.diagnostics),
                        "{program:?} [{first}, 16] bad_magic diag vs single:\n{diag}"
                    );
                    assert_eq!(
                        diag.matches(bad_magic_msg).count(),
                        1,
                        "{program:?} [{first}, 16] bad_magic diag:\n{diag}"
                    );
                }
            }
        }
        "tm_cache151" => {
            // `tm_cache151` has 3 sequences: st1 (99990), st2 (151), st3 (99990) — no cache
            // collision. Outfmt 16 alone posts 3 errors: its prefetch's volume load and 2 of its
            // `Hit`s (st1, st3). After another format those 2 are a later format's own lines, which
            // the diagnostics of the call, its first format's, do not hold.
            let db = db_dir.join("tm_cache151");
            let single_16 = run_db_formats(Program::Blastp, &db, &prot_q, &["16"]).unwrap();
            assert_eq!(text(&single_16.diagnostics).matches(offset_msg).count(), 3);
            for first in ["6", "5"] {
                let (single_first, both) =
                    assert_pair_reports_match(Program::Blastp, &db, &prot_q, first, &single_16);
                let diag = text(&both.diagnostics);
                assert_eq!(
                    diag,
                    text(&single_first.diagnostics),
                    "blastp [{first}, 16] tm_cache151 diag vs single {first}:\n{diag}"
                );
                assert_eq!(
                    diag.matches(offset_msg).count(),
                    1,
                    "blastp [{first}, 16] tm_cache151 diag:\n{diag}"
                );
            }
        }
        "r1_placement_off" | "r1_placement_magic" => {
            // R1 (O4b2-9): non-colliding `nz_p` with `o4b2_9_r1_q.faa` (q0 `\x80` title posts
            // XML2's UTF-8 error, q1 hits `sN_nz_p` taxid 99990). Primary XML2 (`["16","6"]`)
            // emits the prefetch taxdb line BEFORE q0's UTF-8 error (matching single `["16"]`);
            // secondary XML2 (`["6","16"]`) shares primary `TaxdbRun` open/volume state, and its
            // own lines are not in the diagnostics, which are the first format's run alone's. For
            // `["16","5"]` and `["5","16"]`, BLAST XML outfmt 5 fails fatally on non-UTF-8
            // `query-def`, so verify shared open/volume state on the UTF-8 `q1` record alone.
            let db = db_dir.join("nz_p");
            let r1_q = fs::read(db_dir.join("o4b2_9_r1_q.faa")).unwrap();
            let q1_start = r1_q
                .windows(4)
                .position(|w| w == b"\n>q1")
                .expect("o4b2_9_r1_q.faa must contain >q1")
                + 1;
            let q1_only = &r1_q[q1_start..];
            let is_magic = case == "r1_placement_magic";
            let needle = if is_magic { bad_magic_msg } else { offset_msg };
            let utf8_err = "Source string is not in UTF8 format";
            let expected_count = if is_magic { 1 } else { 2 };

            let single_16 = run_db_formats(Program::Blastp, &db, &r1_q, &["16"]).unwrap();
            let single_16_diag = text(&single_16.diagnostics);
            let taxdb_pos = single_16_diag
                .find(needle)
                .expect("single [16] must contain taxdb text");
            let exc_pos = single_16_diag
                .find(utf8_err)
                .expect("single [16] must contain UTF-8 query-title error");
            assert!(
                taxdb_pos < exc_pos,
                "{case} single [16] must place taxdb text before UTF-8 error:\n{single_16_diag}"
            );
            let single_6 = run_db_formats(Program::Blastp, &db, &r1_q, &["6"]).unwrap();
            let prim_6 = run_db_formats(Program::Blastp, &db, &r1_q, &["16", "6"]).unwrap();
            assert_eq!(prim_6.reports[0].bytes, single_16.reports[0].bytes);
            assert_eq!(prim_6.reports[1].bytes, single_6.reports[0].bytes);
            let prim_6_diag = text(&prim_6.diagnostics);
            assert_eq!(
                prim_6_diag.matches(needle).count(),
                expected_count,
                "{case} [16, 6] diag:\n{prim_6_diag}"
            );
            assert!(
                prim_6_diag.find(needle).unwrap() < prim_6_diag.find(utf8_err).unwrap(),
                "{case} [16, 6] must place taxdb text before UTF-8 error:\n{prim_6_diag}"
            );
            let (first_6, sec_6) =
                assert_pair_reports_match(Program::Blastp, &db, &r1_q, "6", &single_16);
            let sec_6_diag = text(&sec_6.diagnostics);
            assert_eq!(
                sec_6_diag,
                text(&first_6.diagnostics),
                "{case} [6, 16] diag vs single 6:\n{sec_6_diag}"
            );
            assert_eq!(sec_6_diag.matches(needle).count(), 1, "{case} [6, 16]");

            let single_16_q1 = run_db_formats(Program::Blastp, &db, q1_only, &["16"]).unwrap();
            let single_5_q1 = run_db_formats(Program::Blastp, &db, q1_only, &["5"]).unwrap();
            let prim_5 = run_db_formats(Program::Blastp, &db, q1_only, &["16", "5"]).unwrap();
            assert_eq!(prim_5.reports[0].bytes, single_16_q1.reports[0].bytes);
            assert_eq!(prim_5.reports[1].bytes, single_5_q1.reports[0].bytes);
            assert_eq!(
                text(&prim_5.diagnostics).matches(needle).count(),
                expected_count,
                "{case} [16, 5] diag:\n{}",
                text(&prim_5.diagnostics)
            );
            let (first_5, sec_5) =
                assert_pair_reports_match(Program::Blastp, &db, q1_only, "5", &single_16_q1);
            let sec_5_diag = text(&sec_5.diagnostics);
            assert_eq!(
                sec_5_diag,
                text(&first_5.diagnostics),
                "{case} [5, 16] diag vs single 5:\n{sec_5_diag}"
            );
            assert_eq!(sec_5_diag.matches(needle).count(), 1, "{case} [5, 16]");
        }
        "collision_q1" => {
            // Cache-colliding volumes: the call's search refuses secondary XML2/JSON
            // (`["6","16"]`, `["5","16"]`) across blastx, blastn, and blastp, which is then its
            // run alone (`assert_secondary_alone`), while primary XML2/JSON (`["16","6"]`,
            // `["16","5"]`) succeeds with the same reports and 12 diagnostic lines as single
            // `["16"]`.
            for (program, db_name, query) in [
                (Program::Blastx, "tm_cache_gi", nucl_q.as_slice()),
                (Program::Blastn, "tm_cache_ngi", nucl_q.as_slice()),
                (Program::Blastp, "tm_cache_gi", prot_q.as_slice()),
            ] {
                let db = db_dir.join(db_name);
                let single_16 = run_db_formats(program, &db, query, &["16"]).unwrap();
                let single_16_diag = text(&single_16.diagnostics);
                assert_eq!(
                    single_16_diag.matches(offset_msg).count(),
                    12,
                    "{program:?} [16] {db_name} diag:\n{single_16_diag}"
                );
                for other in ["6", "5"] {
                    assert_secondary_alone(program, &db, query, other, db_name);
                    let single_other = run_db_formats(program, &db, query, &[other]).unwrap();
                    let both = run_db_formats(program, &db, query, &["16", other]).unwrap();
                    assert_eq!(
                        both.reports[0].bytes, single_16.reports[0].bytes,
                        "{program:?} [16, {other}] report 0"
                    );
                    assert_eq!(
                        both.reports[1].bytes, single_other.reports[0].bytes,
                        "{program:?} [16, {other}] report 1"
                    );
                    let diag = text(&both.diagnostics);
                    assert_eq!(
                        diag, single_16_diag,
                        "{program:?} [16, {other}] {db_name} diag vs single 16:\n{diag}"
                    );
                    assert_eq!(
                        diag.matches(offset_msg).count(),
                        12,
                        "{program:?} [16, {other}] {db_name} diag:\n{diag}"
                    );
                }
            }
        }
        "collision_q2_b1" => {
            // 2 identical queries with BATCH_SIZE=1: the call's search refuses secondary XML2/JSON
            // on a colliding volume for both `["6","16"]` and `["5","16"]`, which is then its run
            // alone (`assert_secondary_alone`): `6` and `16` alone refuse the second batch's load
            // of the colliding sequence again, so the call fails with `6`'s error and with `16`'s.
            let mut two_nucl = nucl_q.clone();
            two_nucl.extend_from_slice(b"\n");
            two_nucl.extend_from_slice(&nucl_q);
            for (program, db_name) in [
                (Program::Blastx, "tm_cache_gi"),
                (Program::Blastn, "tm_cache_ngi"),
            ] {
                let db = db_dir.join(db_name);
                for first in ["6", "5"] {
                    assert_secondary_alone(program, &db, &two_nucl, first, "2q BATCH_SIZE=1");
                }
            }
        }
        "archive_offset" | "archive_magic" | "archive_one_by_one" | "archive_batches" => {
            // The queries: the database's own and those whose reader posts
            // (`tests/fasta/outfmt11/arch_*_warn`: hyphens, a protein query's digits).
            let outfmt11 = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/outfmt11");
            let mut prot = prot_q.clone();
            prot.extend_from_slice(&fs::read(outfmt11.join("arch_bp_warn.faa")).unwrap());
            let mut nucl = nucl_q.clone();
            nucl.extend_from_slice(&fs::read(outfmt11.join("arch_tbx_warn.fna")).unwrap());
            assert_reader_posts(Program::Blastp, &prot);
            assert_reader_posts(Program::Blastn, &nucl);
            let searches: &[(Program, &str, &[u8])] = match case.as_str() {
                // The 6 prefetch's volume-load error (`tm_cache151`, above), which the archive
                // alone never reads (review rvP1b H1's case).
                "archive_offset" => &[(Program::Blastp, "tm_cache151", &prot)],
                // The first format's reads one by one (BLASTN's and TBLASTX's `query_fetches`
                // too: review AP1 L-A).
                "archive_one_by_one" => &[
                    (Program::Blastp, "tm_cache151", &prot),
                    (Program::Blastn, "tm_cache_ngi", &nucl),
                    (Program::Tblastx, "tm_cache_ngi", &nucl),
                ],
                _ => &[
                    (Program::Blastp, "tm_cache_gi", &prot),
                    (Program::Blastn, "tm_cache_ngi", &nucl),
                    (Program::Tblastn, "tm_cache_ngi", &prot),
                    (Program::Tblastx, "tm_cache_ngi", &nucl),
                    (Program::Blastx, "tm_cache_gi", &nucl),
                ],
            };
            let needle = match case.as_str() {
                "archive_magic" | "archive_batches" => bad_magic_msg,
                _ => offset_msg,
            };
            for &(program, db_name, query) in searches {
                let db = db_dir.join(db_name);
                for first in ["6", "0"] {
                    let (alone, single_first) = assert_archive_after(program, &db, query, first);
                    let archive = text(&alone.reports[0].bytes);
                    assert!(
                        !archive.contains(needle),
                        "{program:?} [11] {db_name}: the archive alone reads no taxonomy"
                    );
                    // The first format's taxonomy texts, which the archive after it must not
                    // save (blastp's and blastn's prefetches, and every read one by one; the
                    // others' prefetches may read none).
                    if matches!(program, Program::Blastp | Program::Blastn)
                        || case == "archive_one_by_one"
                    {
                        assert!(
                            text(&single_first.diagnostics).contains(needle),
                            "{program:?} [{first}] {db_name}: the first format's taxonomy texts"
                        );
                    }
                    if case == "archive_batches" {
                        assert!(
                            archive.matches("Blast4-archive ::=").count() > 1,
                            "{program:?} [11] {db_name}: an archive per batch"
                        );
                    }
                }
            }
        }
        "names_apart" => {
            let db = db_dir.join("tm_cache_ngi");
            let letters = nucl_q.splitn(2, |&byte| byte == b'\n').nth(1).unwrap();
            let query = [b">lcl|dup2 a\n", letters, b">lcl|dup2 b\n", letters].concat();
            // `-parse_deflines`: without it a query has a generated id, and the call is one search.
            let options = ["-num_threads", "1", "-parse_deflines"];
            let search = losat::api::validate(Program::Blastn, &options).unwrap();
            let (queries, _) = losat::api::read_inputs(&search, &query, b"").unwrap();
            let run = |formats: &[&str]| {
                let inputs = losat::api::Inputs::database(&queries, db.to_str().unwrap());
                losat::api::run_collect(&search, inputs, formats)
                    .unwrap_or_else(|error| panic!("{formats:?}: {error}"))
            };
            let (archive, xml) = (run(&["11"]), run(&["5"]));
            let texts = |posts: &[u8]| text(posts).matches(bad_magic_msg).count();
            assert_eq!(
                (texts(&archive.diagnostics), texts(&xml.diagnostics)),
                (0, 1)
            );
            for formats in [["11", "5"], ["5", "11"]] {
                let both = run(&formats);
                for (format, report) in formats.iter().zip(&both.reports) {
                    let alone = if *format == "11" { &archive } else { &xml };
                    assert!(
                        report.bytes == alone.reports[0].bytes,
                        "{formats:?}, outfmt {format}: {}",
                        first_difference(&report.bytes, &alone.reports[0].bytes)
                    );
                }
                let first = if formats[0] == "11" { &archive } else { &xml };
                assert_eq!(
                    text(&both.diagnostics),
                    text(&first.diagnostics),
                    "{formats:?}: the diagnostics are the first format's"
                );
            }
        }
        "archive_apart" => {
            // Against the command line's own runs: the archive names LOSAT's version and the
            // `-db` path, so its bytes cannot be frozen.
            use losat::api::{read_inputs, run_collect, validate, Inputs};
            let db = db_dir.join("x16_taxid");
            let query_file = db_dir.join("x16_taxid_q2.faa");
            let options = ["-num_iterations", "2", "-num_threads", "1"];
            let alone = |outfmt: &str| {
                let mut argv = words(&["psiblast", "-query"]);
                argv.extend([query_file.clone().into(), "-db".into(), db.clone().into()]);
                argv.extend(words(&options));
                argv.extend(words(&["-outfmt", outfmt]));
                let taxdb = std::env::var_os("BLASTDB").unwrap();
                let here = std::env::current_dir().unwrap();
                let run = run_binary_in(Path::new(BIN), &here, &argv, &[("BLASTDB", taxdb)]);
                assert_eq!(
                    run.status.code(),
                    Some(0),
                    "{argv:?}: {}",
                    text(&run.stderr)
                );
                run
            };
            let (xml, archive) = (alone("5"), alone("11"));
            // The archive breaks the message's string over two lines.
            let saved = |archive: &[u8]| {
                text(archive)
                    .replace('\n', "")
                    .matches(bad_magic_msg)
                    .count()
            };
            assert_eq!(saved(&archive.stdout), 1, "the command line's archive");
            assert_eq!(text(&xml.stderr).matches(bad_magic_msg).count(), 1);

            let search = validate(Program::Psiblast, &options).unwrap();
            let (queries, _) = read_inputs(&search, &fs::read(&query_file).unwrap(), b"").unwrap();
            let inputs = Inputs::database(&queries, db.to_str().unwrap());
            let call = run_collect(&search, inputs, &["5", "11"]).unwrap();
            assert!(
                call.reports[0].bytes == xml.stdout,
                "[5, 11] outfmt 5 vs the command line's: {}",
                first_difference(&call.reports[0].bytes, &xml.stdout)
            );
            assert!(
                call.reports[1].bytes == archive.stdout,
                "[5, 11] archive vs the command line's: {}",
                first_difference(&call.reports[1].bytes, &archive.stdout)
            );
            assert_eq!(text(&call.diagnostics), text(&xml.stderr));
        }
        "archive_titles" => {
            // Rows `db.tchar.*.11` of the five programs: two queries, one batch, whose Seq-aligns
            // read titles that post (`803.7`) in every format that writes them.
            let tchar = db_dir.join("tchar");
            for (program, db_name, query_name) in [
                (Program::Blastp, "tc_p", "tc_q2.faa"),
                (Program::Blastn, "tc_n", "tc_q2.fna"),
                (Program::Tblastn, "tc_n", "tc_q2.faa"),
                (Program::Tblastx, "tc_n", "tc_q2.fna"),
                (Program::Blastx, "tc_p", "tc_q2.fna"),
            ] {
                let db = tchar.join(db_name);
                let query = fs::read(tchar.join(query_name)).unwrap();
                for first in ["8", "9", "12"] {
                    let (alone, single_first) = assert_archive_after(program, &db, &query, first);
                    let title = "Blast-def-line-set.E.title";
                    assert!(
                        text(&alone.reports[0].bytes).contains(title),
                        "{program:?} [11] {db_name}: the archive alone saves the title posts"
                    );
                    assert!(
                        text(&single_first.diagnostics).contains(title),
                        "{program:?} [{first}] {db_name}: the first format's title posts"
                    );
                }
            }
        }
        other => panic!("unknown case {other}"),
    }
}
