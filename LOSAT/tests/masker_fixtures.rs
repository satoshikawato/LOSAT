//! `losat dustmasker`, `losat segmasker`, `losat windowmasker`, `losat convert2blastmask` and
//! `losat blast_formatter` against NCBI BLAST+ 2.17.0 dustmasker 1.0.0, segmasker 1.0.0,
//! windowmasker 1.0.0, convert2blastmask and blast_formatter: each row of the table
//! `tests/<program>/cases.tsv` and of the files `tests/<program>/cases.d/*.tsv` after it (in the
//! byte order of their names, `case_table_support`: a pull request adds its rows in a file of its
//! own there) gives, its arguments as shell words run in `tests/<program>` (`< file` is the
//! standard input), NCBI's standard output, standard error and exit status, frozen in
//! `tests/<program>/ncbi/<name>.{out,err,rc}` (probes of line RG, items K1, K2 and K3, 2026-11-12
//! and 11-13, on ws and the local official release; windowmasker's of line NP item M5a, 2026-11-20
//! on ws, `tests/windowmasker/make_fixtures.py`; blast_formatter's of line RG item F3, 2026-11-20
//! on ws and 2026-11-23 on the local official release). Each row has a name of its own; a name
//! given again fails the test (`case_table_support`). NCBI is not run here. Every row runs through the library
//! API too (`losat::api::run_dustmasker`, `run_segmasker`, `run_windowmasker`,
//! `run_convert2blastmask`, `run_blast_formatter`, by `examples/library_command_line`), with the
//! same bytes.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use crate::library_examples::example_binary;
use crate::ncbi_windows_paths::{
    alias_list_path_on_windows, canonical, mapped_file_paths_on_platform, ncbi_paths_on_windows,
    search_path_on_platform,
};

mod case_table_support;
mod windows_text_mode_support;
use windows_text_mode_support::{
    refused_on_this_platform, windows_text_mode_refuses, NCBI_INVALID_ARCHIVE_STATUS,
    NCBI_INVALID_ARCHIVE_STDERR,
};

/// The fixtures of `program`.
fn fixtures(program: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join(program)
}

/// One row of the table: its name, the words after the program's name, the file of `< file`,
/// and the variables of its first `NAME=value` words.
struct Case {
    name: String,
    words: Vec<String>,
    stdin: Option<String>,
    variables: Vec<(String, String)>,
}

/// The variables of the first words of `words` of the form `NAME=value` (`NAME` in upper case,
/// digits and `_`, not starting with a digit, such as `BLASTDB`, where the taxonomy database is,
/// or `BL2SEQ_LEGACY`), taken out of `words`: the shell's assignments before the command. A
/// search path (`BLASTDB`) of the Linux probe is written as NCBI's code on the platform of the
/// run splits it (`search_path_on_platform`).
pub(crate) fn take_variables(words: &mut Vec<String>) -> Vec<(String, String)> {
    let mut variables = Vec::new();
    while let Some((name, value)) = words.first().and_then(|word| word.split_once('=')) {
        if name.is_empty()
            || name.as_bytes()[0].is_ascii_digit()
            || !name
                .bytes()
                .all(|byte| byte.is_ascii_uppercase() || byte.is_ascii_digit() || byte == b'_')
        {
            break;
        }
        let value = if name == "BLASTDB" {
            search_path_on_platform(value)
        } else {
            value.to_string()
        };
        variables.push((name.to_string(), value));
        words.remove(0);
    }
    variables
}

/// The words of `line` as the probe's shell split them: blanks between words, double quotes
/// around a word with blanks or none, and `<` before the file of the standard input (no other
/// shell syntax is in the table).
pub(crate) fn shell_words(line: &str) -> (Vec<String>, Option<String>) {
    let mut words = Vec::new();
    let mut word: Option<String> = None;
    // The open quote: inside `"..."` a `'` is a letter, inside `'...'` a `"`.
    let mut quote: Option<char> = None;
    for c in line.chars() {
        match (quote, c) {
            (None, '"' | '\'') => {
                quote = Some(c);
                word.get_or_insert_with(String::new);
            }
            (Some(open), _) if c == open => quote = None,
            (None, ' ' | '\t') => {
                if let Some(done) = word.take() {
                    words.push(done);
                }
            }
            _ => word.get_or_insert_with(String::new).push(c),
        }
    }
    assert!(quote.is_none(), "unbalanced quotes: {line}");
    words.extend(word);
    let mut stdin = None;
    if let Some(at) = words.iter().position(|word| word == "<") {
        stdin = Some(words[at + 1].clone());
        words.drain(at..at + 2);
    }
    (words, stdin)
}

/// The rows of `program`'s table (`cases_in`).
fn cases(program: &str) -> Vec<Case> {
    cases_in(&fixtures(program))
}

/// The rows of the table in `dir`: those of `cases.tsv`, then those of each `cases.d/*.tsv` in the
/// byte order of the file names, each with a name of its own (`case_table_support::rows`).
fn cases_in(dir: &Path) -> Vec<Case> {
    case_table_support::rows(dir)
        .into_iter()
        .map(|(name, arguments)| {
            let (mut words, stdin) = shell_words(&arguments);
            let variables = take_variables(&mut words);
            Case {
                name,
                words,
                stdin,
                variables,
            }
        })
        .collect()
}

/// Stdout, stderr and exit status of a run.
type Streams = (Vec<u8>, Vec<u8>, i32);

/// One run of `losat <program>` for `case` in `tests/<program>`: stdout, stderr, exit status.
/// No LOSAT, NCBI or BLAST variable, no registry file (`NCBI_CONFIG_PATH` names the fixture
/// directory, which has none).
fn run(program: &str, case: &Case) -> Streams {
    run_binary(Path::new(env!("CARGO_BIN_EXE_losat")), program, case)
}

/// `run` of `binary <program>` (the command line, or the library's example). A row whose words
/// name `@OUT@` (windowmasker's counts files) runs with a directory of its own there; the files
/// the run leaves in it follow the standard output (`with_files`), and its path in the standard
/// error is written `@OUT@`.
fn run_binary(binary: &Path, program: &str, case: &Case) -> Streams {
    let Some(dir) = out_directory(program, case) else {
        let output = command(binary, program, case).output().unwrap();
        return (output.stdout, output.stderr, output.status.code().unwrap());
    };
    let path = dir.to_string_lossy().into_owned();
    let words = case
        .words
        .iter()
        .map(|word| word.replace(OUT, &path))
        .collect();
    let named = Case {
        name: case.name.clone(),
        words,
        stdin: case.stdin.clone(),
        variables: case.variables.clone(),
    };
    let output = command(binary, program, &named).output().unwrap();
    let stdout = with_files(output.stdout, &dir);
    fs::remove_dir_all(&dir).unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr)
        .replace(&path, OUT)
        .into_bytes();
    (stdout, stderr, output.status.code().unwrap())
}

/// The word of a row that names the directory of its output files.
const OUT: &str = "@OUT@";

/// A new empty directory for a run of `case`, when its words name `OUT`.
fn out_directory(program: &str, case: &Case) -> Option<PathBuf> {
    static RUNS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    if !case.words.iter().any(|word| word.contains(OUT)) {
        return None;
    }
    let run = RUNS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!(
        "masker-out-{program}-{}-{}-{run}",
        case.name,
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    Some(dir)
}

/// `stdout` followed by each file of `dir` in the order of the names: a line `@OUT@/<name>
/// <length>` after a newline, then the bytes of the file, the path of `dir` in them written
/// `@OUT@` (`make_fixtures.py` writes NCBI's runs the same way).
fn with_files(mut stdout: Vec<u8>, dir: &Path) -> Vec<u8> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    // A SAM report's `@PG` command line names the file (`-out @OUT@/o.sam`).
    let path = dir.to_string_lossy();
    for name in names {
        let bytes = replaced(
            &fs::read(dir.join(&name)).unwrap(),
            path.as_bytes(),
            OUT.as_bytes(),
        );
        stdout.extend_from_slice(format!("\n{OUT}/{name} {}\n", bytes.len()).as_bytes());
        stdout.extend_from_slice(&bytes);
    }
    stdout
}

/// The command of `run_binary`.
fn command(binary: &Path, program: &str, case: &Case) -> Command {
    let dir = fixtures(program);
    let mut command = Command::new(binary);
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_")
            || text.starts_with("NCBI_")
            || text.starts_with("BLAST")
            || matches!(
                text.as_ref(),
                "ARCHIVE_FORMAT" | "PRE_FETCH_SEQS_LIMIT" | "BL2SEQ_LEGACY"
            )
        {
            command.env_remove(&name);
        }
    }
    let stdin = match &case.stdin {
        Some(file) => Stdio::from(fs::File::open(dir.join(file)).unwrap()),
        None => Stdio::null(),
    };
    command
        .env("NCBI_CONFIG_PATH", &dir)
        .envs(case.variables.iter().map(|(name, value)| (name, value)))
        .current_dir(&dir)
        .arg(program)
        .args(&case.words)
        .stdin(stdin);
    command
}

/// NCBI's stdout, stderr and exit status for `case` of `program`; a row of an approved exception
/// expects what its table names (`EMPTY_ID_ROWS`, `NESTED_QUERY_ROWS`, `TRUE_LENGTH_ROWS`). NCBI's
/// bytes come from Linux. Where NCBI's code does otherwise on Windows, the row expects what it does
/// there (the rest of the text is the Linux build's, which LOSAT writes on every platform):
/// - a directory does not open as a file (`CArg_InputFile::x_Open`: the `ifstream::open` of
///   MSVC's library fails on a directory, `is_open()` is false, the exception
///   `CArgException::eNoFile`), so `-in` naming one is "File is not accessible" as a file that
///   does not exist: the row `MISSING_INPUT` of the program with the name of `case`
///   (segmasker and convert2blastmask open `-in` first; dustmasker opens `-out` first, and the
///   interval writer of its directory row writes nothing before a record; windowmasker opens
///   `-in` itself, `CWinMaskConfig`'s `ifstream`, whose failure names the file after ` - `; the test
///   `the_rows_that_read_a_directory_are_the_ones_ncbi_read_as_one` checks that the standard
///   output is the same); windowmasker's `-mk_counts` opens each file of `-in` itself
///   (`CWinMaskUtil::CInputBioseq_CI`), whose failed stream gives the read error of
///   `MK_COUNTS_MISSING_INPUT`; on Linux the directory opens and its first read fails;
/// - the paths of the database messages and the search path (`ncbi_paths_on_windows`);
/// - blast_formatter's `-archive` is read in text mode, which on Windows ends at the first Ctrl-Z:
///   inside the first object of each binary (BER) archive of the table, which NCBI refuses
///   (`archive_refused_here`).
fn expected(program: &str, case: &Case) -> Streams {
    if archive_refused_here(program, case) {
        return (
            Vec::new(),
            losat::wording::losat_bytes(NCBI_INVALID_ARCHIVE_STDERR).into_owned(),
            NCBI_INVALID_ARCHIVE_STATUS,
        );
    }
    if let Some((_, near, posts)) = empty_id_row(program, &case.name) {
        let (out, err, status) = expected_row(program, near);
        let mut posted: Vec<u8> = posts
            .iter()
            .flat_map(|row| expected_row(program, row).1)
            .collect();
        posted.extend(err);
        return (out, posted, status);
    }
    if let Some((_, flat)) = nested_query_row(program, &case.name) {
        let (mut out, err, status) = expected_row(program, flat);
        // In SAM (`-outfmt 17`), the `@PG` line's `CL:` tag records the archive name passed on
        // the command line (`in/nest_*.asn` instead of `in/*.asn`).
        if case
            .words
            .windows(2)
            .any(|pair| pair[0] == "-outfmt" && pair[1] == "17")
        {
            let at = case
                .words
                .iter()
                .position(|word| word == "-archive")
                .expect("a nested row's -archive");
            let nested_file = &case.words[at + 1];
            let flat_file = format!("in/{}", nested_file.strip_prefix("in/nest_").unwrap());
            out = replaced(
                &out,
                format!(" -archive {flat_file} ").as_bytes(),
                format!(" -archive {nested_file} ").as_bytes(),
            );
        }
        return (out, err, status);
    }
    if cfg!(windows) {
        if let Some(directory) = input_directory(program, case) {
            let (missing, missing_name) = missing_input(program, case);
            let named = |bytes: Vec<u8>| -> Vec<u8> {
                String::from_utf8(bytes)
                    .unwrap()
                    .replace(&format!("`{missing_name}'"), &format!("`{directory}'"))
                    .replace(
                        &format!(" - {missing_name}\n"),
                        &format!(" - {directory}\n"),
                    )
                    .replace(&format!(": {missing_name}\n"), &format!(": {directory}\n"))
                    .into_bytes()
            };
            let (out, err, status) = expected_row(program, missing);
            return (named(out), named(err), status);
        }
    }
    if program == "blast_formatter" && WRITE_FAILURE_ROWS.contains(&case.name.as_str()) {
        let (out, mut err, status) = expected_row(program, &case.name);
        assert_eq!(
            status, 0,
            "{}: NCBI's exit status of a write-failure row",
            case.name
        );
        err.extend_from_slice(b"BLAST failed to write output\n");
        return (out, err, 6);
    }
    let (out, err, status) = expected_row(program, &case.name);
    let out = with_true_length(program, &case.name, out);
    failed_write_end(program, case, (out, err, status))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:506-526
// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:744-752
/// Whether `case` is a blast_formatter row whose archive NCBI's build for this platform refuses
/// before it writes anything (`windows_text_mode_support::refused_on_this_platform`): NCBI opens
/// `-archive` in text mode, and on Windows that read ends at the first Ctrl-Z, inside the first
/// object of a binary archive (`the_binary_archive_rows_are_the_ones_ncbi_refuses_on_windows`).
/// `-out` is opened only when an object is formatted (`CArg_OutputFile` without `fPreOpen`), so
/// such a run leaves no file either.
fn archive_refused_here(program: &str, case: &Case) -> bool {
    archive(program, case).is_some_and(|archive| refused_on_this_platform(&archive))
}

/// The bytes of the archive of a blast_formatter row: the file of `-archive <file>`, or of the
/// standard input for `-archive -`; none for another program, or for a file that does not open (a
/// missing name, a directory).
fn archive(program: &str, case: &Case) -> Option<Vec<u8>> {
    if program != "blast_formatter" {
        return None;
    }
    let name = case
        .words
        .windows(2)
        .find(|pair| pair[0] == "-archive")
        .map(|pair| pair[1].as_str())?;
    let file = if name == "-" {
        case.stdin.as_deref()?
    } else {
        name
    };
    fs::read(fixtures(program).join(file)).ok()
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:252-255 (cited at
// `cli::NativeError::write_failure`)
/// NCBI's frozen streams `ncbi` of a row of `program` that writes its output to `/dev/full`, in
/// the end that LOSAT gives such a run: where NCBI's tool ends with exit status 0 after the failed
/// write (its later writes dropped, or a `maskinfo_*` object's `Close` that posts its failed
/// flush), LOSAT writes the same bytes and texts and ends with "BLAST failed to write output",
/// exit status 6 (line RG's RGCUT-1, Owner 2026-12-04 Q-RGCUT=A: a failed run ends with an exit
/// status other than 0; `PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 10, version 1.50). A row
/// that NCBI ends otherwise is NCBI's; blast_formatter's write-failure rows are ended by the
/// caller (`WRITE_FAILURE_ROWS`).
fn failed_write_end(program: &str, case: &Case, ncbi: Streams) -> Streams {
    let to_full = case
        .words
        .windows(2)
        .any(|pair| pair[0] == "-out" && pair[1] == "/dev/full");
    match ncbi {
        (out, mut err, 0) if to_full && program != "blast_formatter" => {
            err.extend_from_slice(b"BLAST failed to write output\n");
            (out, err, 6)
        }
        ncbi => ncbi,
    }
}

/// windowmasker's rows of `PD-LOSAT-NCBI-DEFECTS` approved exception 22: an `-ids` or
/// `-exclude_ids` list matched as text with lines that give an empty id (`in/ids_e_*.txt`,
/// make_inputs.py). NCBI BLAST+ 2.17.0 posts its `bad id` error for the first such line and then
/// crashes (SIGSEGV, exit status 139: the row's own freeze); LOSAT posts the error for each and goes
/// on. Each entry: the row, the row of its near input (the list without those lines, which NCBI
/// completes), and the rows of one such line each whose errors LOSAT posts, in the order of the
/// row's list. LOSAT's bytes are the near row's, its standard error after those errors as NCBI
/// posts them (`expected`; `the_empty_id_rows_are_ncbis_crash_and_near_input`).
const EMPTY_ID_ROWS: [EmptyIdRow; 14] = [
    ("e_ids_gt", "i_ids_a", &["e_ids_gt"]),
    ("e_ids_gtsp", "i_ids_a", &["e_ids_gtsp"]),
    ("e_ids_tab", "i_ids_a", &["e_ids_tab"]),
    ("e_ids_sp", "i_ids_a", &["e_ids_sp"]),
    ("e_ids_pipe", "i_ids_a", &["e_ids_pipe"]),
    ("e_ids_gtpipe", "i_ids_a", &["e_ids_gtpipe"]),
    ("e_ids_gtgt", "i_ids_a", &["e_ids_gtgt"]),
    ("e_ids_gtgtpipe", "i_ids_a", &["e_ids_gtgtpipe"]),
    ("e_ids_all", "i_ids_a", EVERY_EMPTY_ID),
    ("e_ids_only", "i_ids_emptyfile", EVERY_EMPTY_ID),
    ("e_excl_gt", "i_excl_a", &["e_excl_gt"]),
    ("e_excl_all", "i_excl_a", EVERY_EMPTY_ID),
    ("e_k_gt", "k_ids", &["e_k_gt"]),
    ("e_k_all", "k_ids", EVERY_EMPTY_ID),
];

/// An entry of `EMPTY_ID_ROWS`: the row, its near row, the rows of its errors.
type EmptyIdRow = (&'static str, &'static str, &'static [&'static str]);

/// The rows of one line each of `in/ids_e_all.txt` and `in/ids_e_only.txt`, in their order.
const EVERY_EMPTY_ID: &[&str] = &[
    "e_ids_gt",
    "e_ids_gtsp",
    "e_ids_tab",
    "e_ids_sp",
    "e_ids_pipe",
    "e_ids_gtpipe",
    "e_ids_gtgt",
    "e_ids_gtgtpipe",
];

/// The entry of `EMPTY_ID_ROWS` for the row `name` of `program`.
fn empty_id_row(program: &str, name: &str) -> Option<&'static EmptyIdRow> {
    EMPTY_ID_ROWS
        .iter()
        .find(|(row, _, _)| program == "windowmasker" && *row == name)
}

/// blast_formatter's rows whose report fails to reach `-out /dev/full` where NCBI BLAST+ 2.17.0
/// ends with exit status 0: the report stays in NCBI's buffer to the end, whose failed flush the
/// serial stream's `Close` posts and the run goes on (`Error: (802.4)`, `-outfmt 8`, `9`, `11`
/// and `12`), or no one reports (the organism report of `in/db.asn`, `-outfmt 18`). LOSAT's run
/// ends with exit status 6 and "BLAST failed to write output" after NCBI's standard error
/// (`cli::NativeError::write_failure`; Owner decision RGCUT-1, 2026-12-04), its standard output
/// NCBI's (`expected`).
const WRITE_FAILURE_ROWS: [&str; 8] = [
    "out_full_bn_8",
    "out_full_bn_9",
    "out_full_bn_12",
    "out_full_rtn_9",
    "out_full_bn_11",
    "out_full_db_11",
    "out_full_bin_11",
    "out_full_db_18",
];

/// blast_formatter's rows of `PD-LOSAT-NCBI-DEFECTS` approved exception 41: an archive whose
/// query Bioseq-set holds more Bioseqs than top-level entries, where the masks name no more
/// queries than the top-level entries: `in/nest_db.asn` (the two queries of `in/db.asn`, no
/// masks, in one `set { seq-set { .. } }`, its one top-level entry) and `in/nest_mask_n.asn` (the
/// two queries of `in/mask_n.asn`, only the first masked, in one set), and `in/nest_title_db.asn` (the
/// queries of `in/nest_db.asn` in a set with a title, which no report reads). NCBI BLAST+ 2.17.0 crashes
/// on each (SIGSEGV, exit status 139: the row's own freeze); LOSAT writes the result of the flat
/// archive (at `-outfmt 17`, with the nested archive's name in the `@PG` `CL:` tag). Each entry:
/// the row and its flat row (the same words with the flat archive), whose bytes LOSAT writes
/// (`expected`; `the_nested_query_rows_are_ncbis_crash_and_the_flat_rows`).
const NESTED_QUERY_ROWS: [(&str, &str); 42] = [
    ("nest_pw_default_db", "pw_default_db"),
    ("nest_qa1_db", "qa1_db"),
    ("nest_qa2_db", "qa2_db"),
    ("nest_qa3_db", "qa3_db"),
    ("nest_qa4_db", "qa4_db"),
    ("nest_of5_db", "of5_db"),
    ("nest_of6_db", "of6_db"),
    ("nest_of7_db", "of7_db"),
    ("nest_of8_db", "of8_db"),
    ("nest_of9_db", "of9_db"),
    ("nest_of10_db", "of10_db"),
    ("nest_of11_db", "of11_db"),
    ("nest_of12_db", "of12_db"),
    ("nest_of13_out_ext", "of13_out_ext"),
    ("nest_of14_out_ext", "of14_out_ext"),
    ("nest_of15_db", "of15_db"),
    ("nest_of16_db", "of16_db"),
    ("nest_of17_db", "of17_db"),
    ("nest_of18_db", "of18_db"),
    ("nest_of20_db", "of20_db"),
    ("nest_pw0_mask_n", "pw0_mask_n"),
    ("nest_qa1_mask_n", "qa1_mask_n"),
    ("nest_qa2_mask_n", "qa2_mask_n"),
    ("nest_qa3_mask_n", "qa3_mask_n"),
    ("nest_qa4_mask_n", "qa4_mask_n"),
    ("nest_of5_mask_n", "of5_mask_n"),
    ("nest_of6_mask_n", "of6_mask_n"),
    ("nest_of7_mask_n", "of7_mask_n"),
    ("nest_of8_mask_n", "of8_mask_n"),
    ("nest_of9_mask_n", "of9_mask_n"),
    ("nest_of10_mask_n", "of10_mask_n"),
    ("nest_of11_mask_n", "of11_mask_n"),
    ("nest_of12_mask_n", "of12_mask_n"),
    ("nest_of13_mask_n_out_ext", "of13_mask_n_out_ext"),
    ("nest_of14_mask_n_out_ext", "of14_mask_n_out_ext"),
    ("nest_of15_mask_n", "of15_mask_n"),
    ("nest_of16_mask_n", "of16_mask_n"),
    ("nest_of17_mask_n", "of17_mask_n"),
    ("nest_of18_mask_n", "of18_mask_n"),
    ("nest_of20_mask_n", "of20_mask_n"),
    ("nest_title_pw_db", "pw_default_db"),
    ("nest_title_of6_db", "of6_db"),
];

/// The entry of `NESTED_QUERY_ROWS` for the row `name` of `program`.
fn nested_query_row(program: &str, name: &str) -> Option<&'static (&'static str, &'static str)> {
    NESTED_QUERY_ROWS
        .iter()
        .find(|(row, _)| program == "blast_formatter" && *row == name)
}

/// blast_formatter's rows of an archive of that shape with masks that name more queries than its
/// top-level entries, `in/nest_mask_n2.asn` (the two queries of `in/mask_n2.asn`, each with a
/// DUST mask, in one set): LOSAT refuses them (`REFUSED_ROWS`, rule 3), as NCBI's `GetMasks`
/// stores the second query's masks after the end of its vector of one entry. One row per site of
/// LOSAT that reads the masks (the pairwise report, the structured reports, the tabular reports,
/// `-outfmt 11`); each entry: the row and its flat row, which NCBI completes.
const NESTED_MASKED_ROWS: [(&str, &str); 4] = [
    ("refused_nest_mask_n2_0", "pw0_mask_n2"),
    ("refused_nest_mask_n2_5", "of5_mask_n2"),
    ("refused_nest_mask_n2_6", "of6_mask_n2"),
    ("refused_nest_mask_n2_11", "of11_mask_n2"),
];

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:398-399
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:410-411
/// blast_formatter's rows of `PD-LOSAT-NCBI-DEFECTS` approved exception 40, as
/// `PD-LOSAT-NCBI-DEFECTS #2066` extends it (Owner 2026-12-10): the XML (`-outfmt 5`) and JSON
/// (`-outfmt 15`) reports of the `-subject` archives `in/sh_tx_d1f.asn` and `in/sh_tn_d1.asn`,
/// whose nucleotide subject `s1` declares 4294967295 letters, and `in/sh_bx_d1.asn`, whose protein
/// subject `p1` does (Owner 2026-12-22: protein subjects alike), with the prefetch off
/// (`PRE_FETCH_SEQS_LIMIT=0`), so that its `Hit` reads the declared length. NCBI writes that length
/// as its `int`, -1; LOSAT writes the true length, as its searches' reports write a subject's
/// length and as NCBI's own table writes it for the subject's first HSP (`slen` of the row
/// `of6_sh_tn_d1_nopf`, line 3). Each entry: the row, the line of its standard output (from 1)
/// and that line in NCBI's bytes and in LOSAT's; every other byte is NCBI's (`expected`;
/// `the_true_length_rows_are_ncbis_bytes_with_the_hit_length_true`).
const TRUE_LENGTH_ROWS: [(&str, usize, &str, &str); 6] = [
    (
        "of5_sh_tx_d1f_pf0",
        32,
        "  <Hit_len>-1</Hit_len>",
        "  <Hit_len>4294967295</Hit_len>",
    ),
    (
        "of5_sh_tn_d1_pf0",
        79,
        "  <Hit_len>-1</Hit_len>",
        "  <Hit_len>4294967295</Hit_len>",
    ),
    (
        "of15_sh_tx_d1f_pf0",
        37,
        r#"                "len": -1,"#,
        r#"                "len": 4294967295,"#,
    ),
    (
        "of15_sh_tn_d1_pf0",
        87,
        r#"                "len": -1,"#,
        r#"                "len": 4294967295,"#,
    ),
    (
        "of5_sh_bx_d1_pf0",
        32,
        "  <Hit_len>-1</Hit_len>",
        "  <Hit_len>4294967295</Hit_len>",
    ),
    (
        "of15_sh_bx_d1_pf0",
        53,
        r#"                "len": -1,"#,
        r#"                "len": 4294967295,"#,
    ),
];

/// `out`, the standard output of NCBI's row `name` of `program`, with the line of
/// `TRUE_LENGTH_ROWS` that names the row in LOSAT's form; any other row's `out` as it is.
fn with_true_length(program: &str, name: &str, out: Vec<u8>) -> Vec<u8> {
    let Some(&(_, line, ncbi, losat)) = TRUE_LENGTH_ROWS
        .iter()
        .find(|(row, ..)| program == "blast_formatter" && *row == name)
    else {
        return out;
    };
    let mut lines: Vec<&[u8]> = out.split(|&byte| byte == b'\n').collect();
    assert_eq!(
        lines.get(line - 1).copied(),
        Some(ncbi.as_bytes()),
        "{name}: line {line} of NCBI's standard output"
    );
    lines[line - 1] = losat.as_bytes();
    lines.join(&b'\n')
}

/// The row of each program's table whose `-in` names a file that does not exist.
const MISSING_INPUT: [(&str, &str); 4] = [
    ("dustmasker", "noin_file"),
    ("segmasker", "noin_file"),
    ("windowmasker", "m_in_missing"),
    ("convert2blastmask", "in_missing"),
];

/// windowmasker's `-mk_counts` row whose `-in` names a file that does not exist, with the
/// settings of its directory row.
const MK_COUNTS_MISSING_INPUT: &str = "k_in_missing";

/// Whether `case` is a row of windowmasker's `-mk_counts`.
fn makes_counts(program: &str, case: &Case) -> bool {
    program == "windowmasker" && case.words.iter().any(|word| word == "-mk_counts")
}

/// The name of the row of `program` whose `-in` names a missing file in the mode of `case`
/// (`MISSING_INPUT`, `MK_COUNTS_MISSING_INPUT`) and the file its `-in` names.
fn missing_input(program: &str, case: &Case) -> (&'static str, String) {
    let (_, row) = MISSING_INPUT
        .into_iter()
        .find(|(name, _)| *name == program)
        .expect("a masking program of MISSING_INPUT");
    let row = if makes_counts(program, case) {
        MK_COUNTS_MISSING_INPUT
    } else {
        row
    };
    let case = cases(program)
        .into_iter()
        .find(|case| case.name == row)
        .expect("the row of MISSING_INPUT in the table");
    let name = input(&case).expect("the -in of the row").to_string();
    (row, name)
}

/// The value of `-in` in `case`.
fn input(case: &Case) -> Option<&str> {
    let at = case.words.iter().position(|word| word == "-in")?;
    case.words.get(at + 1).map(String::as_str)
}

/// The value of `-in` in `case` when it names a directory that the program opens as a file: the
/// FASTA input (`-infmt blastdb` opens no file of that name, windowmasker's `-convert` reads
/// `-in` as a counts file: `counts_directory`), a name that is not blank (an empty name joins
/// to the fixture directory itself, and so does `" "` on Windows).
fn input_directory<'a>(program: &str, case: &'a Case) -> Option<&'a str> {
    let database = case
        .words
        .windows(2)
        .any(|pair| pair[0] == "-infmt" && pair[1] == "blastdb");
    input(case).filter(|name| {
        !database
            && !converts_counts(program, case)
            && !name.trim().is_empty()
            && fixtures(program).join(name).is_dir()
    })
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbistre.cpp:196-208
// NCBI reference (598d8ae6): c++/src/algo/winmask/win_mask_config.cpp:467-482
// NCBI reference (598d8ae6): c++/src/algo/winmask/win_mask_gen_counts.cpp:237
// `FillIdList` reads the `-ids` and `-exclude_ids` lists with `NcbiGetlineEOL`, whose line ends
// are the platform's: `\n` with a last `\r` dropped on Windows, `\r` or `\n` on macOS
// (`NCBI_OS_DARWIN`), `\n` elsewhere. The `-fa_list` list is read with `std::getline` (`\n`).
/// Whether `case` of windowmasker names a list whose lines NCBI's build for this platform reads
/// otherwise than its Linux build, whose bytes are frozen (on Linux a `\r` stays in the line): on
/// Windows a list (`-ids`, `-exclude_ids`, and `-in` with `-fa_list`) with a `\r\n`, which the
/// text mode of the stream reads as `\n`; on macOS an id list (`-ids`, `-exclude_ids`) with a
/// `\r`, where `NcbiGetlineEOL` ends a line (`ncbi_app::files::LineEnds`, whose
/// `input_lines` tests pin each platform's lines on every host).
fn list_read_otherwise_than_on_linux(program: &str, case: &Case) -> bool {
    let fa_list = case.words.windows(2).any(|pair| {
        pair[0] == "-fa_list" && ["t", "true", "1"].contains(&pair[1].to_ascii_lowercase().as_str())
    });
    program == "windowmasker"
        && case.words.windows(2).any(|pair| {
            let id_list = matches!(pair[0].as_str(), "-ids" | "-exclude_ids");
            let list = id_list || (fa_list && pair[0] == "-in");
            list && fs::read(fixtures(program).join(&pair[1])).is_ok_and(|bytes| {
                let crlf = bytes.windows(2).any(|two| two == b"\r\n");
                let cr = bytes.contains(&b'\r');
                (cfg!(windows) && crlf) || (cfg!(target_os = "macos") && id_list && cr)
            })
        })
}

/// Whether `case` is a row of windowmasker's `-convert`.
fn converts_counts(program: &str, case: &Case) -> bool {
    program == "windowmasker" && case.words.iter().any(|word| word == "-convert")
}

/// Whether `case` is a `-convert` row whose `-in` names a directory: NCBI's counts reader
/// (`CSeqMaskerIstatFactory`) opens it on Linux and finds no format in it; what its build for
/// Windows, whose library opens no directory, says was not probed, so the row runs on Unix.
fn counts_directory(program: &str, case: &Case) -> bool {
    converts_counts(program, case)
        && input(case)
            .is_some_and(|name| !name.trim().is_empty() && fixtures(program).join(name).is_dir())
}

/// The rows whose error quotes an `OIDLIST` value that starts with `/`, which NCBI joins to a
/// directory on Windows (`alias_list_path_on_windows`): the program, the row, that directory
/// relative to the program's fixtures and the value. The directory is the alias file's, or, where
/// the first name of its `DBLIST` is a volume, that volume's (`seqdb::alias::compute_masks`):
/// `n_miss` and `n_missl` name the alias `tfn`, `p_miss` and `p_missl` the volume `tfp`.
const OIDLIST_ROWS: &[(&str, &str, &str, &str)] = &[
    (
        "dustmasker",
        "db_oidlist_miss_interval",
        "../db_search/oidlist",
        MISSING_OIDLIST,
    ),
    (
        "dustmasker",
        "db_oidlist_missl_interval",
        "../db_search/oidlist",
        MISSING_OIDLIST,
    ),
    (
        "segmasker",
        "db_oidlist_miss_interval",
        "../db_search/taxfilter",
        MISSING_OIDLIST,
    ),
    (
        "segmasker",
        "db_oidlist_missl_interval",
        "../db_search/taxfilter",
        MISSING_OIDLIST,
    ),
];

/// The `OIDLIST` value of `tests/db_search/oidlist/{n,p}_miss{,l}` (make_oidlist.py `MISSING`).
const MISSING_OIDLIST: &str = "/losat-oidlist-fixture-missing/none.msk";

/// NCBI's stdout, stderr and exit status for the row `name` of `program`, as frozen; the standard
/// output and error in LOSAT's words (NCBI's bytes through `losat::wording`, AGENTS.md rule 8:
/// `-xmlhelp`'s version of the program, the prefixes). A row that LOSAT refuses by name has its
/// message in `refused/<name>.err` (exit status 1; standard output: `refused/<name>.out`, else
/// none), and a row of `REFUSED_ROWS` that says what NCBI's record of it must show; NCBI's bytes
/// of that row stay in `ncbi/` as that record (none where NCBI's run has no end, `WITHOUT_END`).
fn expected_row(program: &str, name: &str) -> Streams {
    let refused_file = |extension: &str| {
        fs::read(
            fixtures(program)
                .join("refused")
                .join(format!("{name}.{extension}")),
        )
    };
    if let Ok(err) = refused_file("err") {
        let out = map_sections(&refused_file("out").unwrap_or_default(), with_losat_command);
        let refused = refused_row(program, name);
        assert!(
            refused.fits(&fixtures(program), &out, &err),
            "{program} {name}: NCBI's record or LOSAT's bytes are not those of a refusal of {}",
            refused.kind
        );
        return (out, err, 1);
    }
    let file = |extension: &str| {
        fixtures(program)
            .join("ncbi")
            .join(format!("{name}.{extension}"))
    };
    let status = fs::read_to_string(file("rc")).unwrap();
    // The database rows name the probe's directory in NCBI's search path; here it is this one.
    let here = |bytes: Vec<u8>| -> Vec<u8> {
        let text = String::from_utf8_lossy(&bytes);
        let text = if cfg!(windows) {
            ncbi_paths_on_windows(&text, &["@CWD@"])
        } else {
            text.into_owned()
        };
        let dir = fixtures(program);
        text.replace("@CWD@", &dir.to_string_lossy()).into_bytes()
    };
    let err = fs::read(file("err")).unwrap();
    let err = if err.windows(5).any(|w| w == b"@CWD@") {
        here(err)
    } else {
        err
    };
    let err = match OIDLIST_ROWS
        .iter()
        .find(|(each, row, ..)| *each == program && *row == name)
    {
        Some(&(_, _, dir, value)) if cfg!(windows) => {
            let dir = canonical(&fixtures(program).join(dir));
            let text = String::from_utf8(err).unwrap();
            alias_list_path_on_windows(&text, &dir.to_string_lossy(), value).into_bytes()
        }
        _ => err,
    };
    let err = mapped_file_paths_on_platform(err);
    let out = fs::read(file("out")).unwrap();
    (
        map_output_with_files(&out),
        losat::wording::losat_bytes(&err).into_owned(),
        status.trim().parse().unwrap(),
    )
}

/// [`losat::wording::losat_output_bytes`] of a frozen `.out` file, NCBI's program in a SAM
/// report's `@PG` command line mapped to LOSAT's ([`with_losat_command`]), each part on its own
/// (`map_sections`).
fn map_output_with_files(bytes: &[u8]) -> Vec<u8> {
    map_sections(bytes, |part| {
        losat::wording::losat_output_bytes(&with_losat_command(part)).into_owned()
    })
}

/// `part` with the program that a frozen SAM report's `@PG` command line names as
/// `CL:@BLAST_FORMATTER@ ` written `CL:<losat> blast_formatter `: the process's arguments, each
/// followed by a space, as LOSAT's run writes them. NCBI's record (`ncbi/`) and LOSAT's own bytes
/// before a refusal (`refused/<name>.out`) name it so.
fn with_losat_command(part: &[u8]) -> Vec<u8> {
    let losat = format!("\tCL:{} blast_formatter ", env!("CARGO_BIN_EXE_losat"));
    replaced(part, b"\tCL:@BLAST_FORMATTER@ ", losat.as_bytes())
}

/// `map` of the standard output of `bytes` (a frozen `.out` file or a run's `with_files`) and of
/// each `@OUT@/<name> <length>\n<bytes>` section written by [`with_files`] on its own, the
/// recorded length that of the mapped bytes (archive wording and BER length updates, a command
/// line of another length).
fn map_sections(bytes: &[u8], map: impl Fn(&[u8]) -> Vec<u8>) -> Vec<u8> {
    let Some((stdout, files)) = sections(bytes) else {
        return map(bytes);
    };
    let mut out = map(stdout);
    for (name, body) in files {
        let mapped = map(body);
        out.extend_from_slice(FILE_MARK);
        out.extend_from_slice(name);
        out.extend_from_slice(format!(" {}\n", mapped.len()).as_bytes());
        out.extend_from_slice(&mapped);
    }
    out
}

/// What comes before the name of a file in the bytes of [`with_files`].
const FILE_MARK: &[u8] = b"\n@OUT@/";

/// The name and the bytes of a file.
type NamedFile<'a> = (&'a [u8], &'a [u8]);

/// The standard output in `bytes`, and the name and the bytes of each file that [`with_files`]
/// wrote after it; `None` where a file's length does not fit.
fn sections(bytes: &[u8]) -> Option<(&[u8], Vec<NamedFile<'_>>)> {
    let first = (bytes.windows(FILE_MARK.len()))
        .position(|w| w == FILE_MARK)
        .unwrap_or(bytes.len());
    let (stdout, mut rest) = bytes.split_at(first);
    let mut files = Vec::new();
    while !rest.is_empty() {
        rest = rest.strip_prefix(FILE_MARK)?;
        let header = &rest[..rest.iter().position(|&b| b == b'\n')?];
        let space = header.iter().rposition(|&b| b == b' ')?;
        let len: usize = (std::str::from_utf8(&header[space + 1..]).ok()?)
            .parse()
            .ok()?;
        let body = &rest[header.len() + 1..];
        files.push((&header[..space], body.get(..len)?));
        rest = &body[len..];
    }
    Some((stdout, files))
}

/// Whether the bytes `out` of a run that ended early are the beginning of those of the whole run
/// `whole`: its standard output, and each file that it wrote (`-outfmt 13` and 14 write the list
/// of their files last, so that an early end leaves the first file empty).
fn begins(whole: &[u8], out: &[u8]) -> bool {
    let (Some((whole, whole_files)), Some((out, files))) = (sections(whole), sections(out)) else {
        return whole.starts_with(out);
    };
    whole.starts_with(out)
        && files.iter().all(|(name, body)| {
            (whole_files.iter()).any(|(each, whole)| each == name && whole.starts_with(body))
        })
}

/// `bytes` with each `from` replaced by `to`.
fn replaced(bytes: &[u8], from: &[u8], to: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i..].starts_with(from) {
            out.extend_from_slice(to);
            i += from.len();
        } else {
            out.push(bytes[i]);
            i += 1;
        }
    }
    out
}

/// `bytes` without the command line of each SAM `@PG` line (the `\tCL:` tag up to the `\tPN:`
/// after it): a library run has no process command line to write
/// (`rows_that_differ_through_the_library`).
fn without_command_lines(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i..].starts_with(b"\tCL:") {
            if let Some(pn) = bytes[i..].windows(4).position(|w| w == b"\tPN:") {
                i += pn;
                continue;
            }
        }
        out.push(bytes[i]);
        i += 1;
    }
    out
}

/// A row that LOSAT refuses by name (`refused/<name>.err`): the kind of its refusal, the exit
/// status and a text of NCBI's frozen record that show what NCBI's run depends on there, and a
/// text of LOSAT's message. A row cannot move to `refused/` over a result of NCBI's that LOSAT
/// should reproduce without a row here that says why. A refusal that comes after LOSAT wrote a
/// part of the report (the structured reports refuse an object after the earlier objects'
/// reports) has that part in `refused/<name>.out`: NCBI's standard output in LOSAT's words up to
/// the refused site.
struct RefusedRow {
    program: &'static str,
    name: &'static str,
    kind: &'static str,
    ncbi_status: i32,
    ncbi_err: &'static str,
    losat_err: &'static str,
}

/// The `ncbi_status` of a row whose NCBI run has no end (`-sorthits` columns that NCBI pads with
/// spaces without end, `SortColumn`): no record of it is frozen in `ncbi/` (one run of each, cut,
/// is the line's evidence), so the row shows LOSAT's message alone, with nothing before it.
const WITHOUT_END: i32 = -1;

/// The rows that LOSAT refuses by name.
static REFUSED_ROWS: &[RefusedRow] = &[
    // A Seq-id of the archive's alignments that the database lacks (a subject's, or a row's
    // query): NCBI asks its servers, which fails here (`unshare -rn`) with posts; its exit status
    // is the row's.
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_a_0",
        kind: "NotInDatabase",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_a_0h",
        kind: "NotInDatabase",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_a_0p0",
        kind: "NotInDatabase",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_a_1",
        kind: "NotInDatabase",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_a_2",
        kind: "NotInDatabase",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_a_3",
        kind: "NotInDatabase",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_a_4",
        kind: "NotInDatabase",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_a_6",
        kind: "NotInDatabase",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_c_0",
        kind: "NotInDatabase",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_c_0h",
        kind: "NotInDatabase",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_c_0p0",
        kind: "NotInDatabase",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_c_1",
        kind: "NotInDatabase",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_c_2",
        kind: "NotInDatabase",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_c_3",
        kind: "NotInDatabase",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_c_4",
        kind: "NotInDatabase",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_unr_c_6",
        kind: "NotInDatabase",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    // NCBI's database reader does not open it: NCBI then asks its servers (its remote loader's
    // failure under `unshare -rn`).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_database",
        kind: "Database",
        ncbi_status: 255,
        ncbi_err: "s_InitializeSubject",
        losat_err: "asks NCBI's servers",
    },
    // A stored Fatal message: NCBI's post carries a stack trace of its own binary.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_fatal_message",
        kind: "FatalMessage",
        ncbi_status: 255,
        ncbi_err: "Note[F]",
        losat_err: "severity Fatal",
    },
    // Queries given as locations that neither the database nor the subjects hold (a protein
    // query's Seq-id in a nucleotide database, an accession that it lacks): NCBI asks its servers
    // for their sequences (its remote loader's failure under `unshare -rnu`, or `-rn`).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_tabular_locations",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_tabular_locations_bx",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_tabular_locations_tn",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    // Line RG-F3 item WKF's R2s: a query location whose id only a -subject Bioseq's name-only id
    // (pir||AB12) would hold, where a -subject handle holds a pir accession (pir|ABXY|): NCBI's
    // scope finds none and asks its servers (offline here, rc 255).
    RefusedRow {
        program: "blast_formatter",
        name: "wkf_r2s_6",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    // Line RG-F3 item WKF-L3: a subject id that matches two query Bioseqs alike in the archive's
    // second object, where NCBI takes one by the memory addresses of its records of their Seq-ids
    // (records made in memory that the first object freed).
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_M2_c",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    // The same tie, and two or more query Bioseqs with one Seq-id, in a later object of XML2/JSON's
    // one scope, where no earlier lookup settled which is meant (D108-2): NCBI's pick changes with
    // the format and the allocator's settings.
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_M2_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_M2_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_T2_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_T2_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_p05_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_p05_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    // Ties at the ends of the walk over the held handles, of query or -subject Bioseqs that the
    // report shows differently (cases.d/wkfl3_t.tsv): NCBI's pick changes with the allocator's
    // settings, or with more queries in the archive.
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hZ4_12_22_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hZ4_12_22_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Z4_13",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Z4_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Z4_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Z4r_13",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Z4r_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Z4r_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hZ5_11_13_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hZ5_11_13_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Z5_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Z5_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_4_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_4_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_4_3",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_4_4",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_4_6s",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_4_7",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_4_10s",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_6_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_6_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_6_3",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_6_4",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_6_6s",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_6_7",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_6_10s",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_9_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_9_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_9_3",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_9_4",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_9_6s",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_9_7",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_hS2_14_9_10s",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_na0_len_17",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_na3_len_17",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_na2_len_17SR",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_na0_let_17SR",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_na1_let_17",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_acc0_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_acc0_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_acc0_m6_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_acc0_m6_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_fp1_m6_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_fp1_m6_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c4a_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c4c_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c4h_15p0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c1ap_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c3l_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c3lb_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c4a_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c4c_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c4h_16p0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c1ap_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c1a_15p0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c1b_15p0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c3l_6",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c3lb_6",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c11l_11",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_c11m_11",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_idhS2_14_6_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_idhS2_14_6_6",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_idhS2_14_6_7",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    // The same tie in the second object after a first object that LOSAT writes as NCBI does: the
    // refusal comes after the first object's rows (`refused/wkfl3_M8_c.out`, NCBI's first lines).
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_M8_c",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    // Line RG-F3 item WKF-L3, design check C2: without a database, a Seq-align subject id that no
    // Bioseq of the request holds, neither local nor SRA: NCBI's prefetch asks its servers for it
    // (offline here, with posts; its exit status is the row's).
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Pa2_m2",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "whose sequences NCBI BLAST+ asks its servers for",
    },
    // Line RG-F3 item WKF-L3, merge m121: a hit that NCBI splits by the order of the Seq-aligns
    // after a sort, and one that it heads by its first Seq-align not skipped.
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Uhc_p1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "where NCBI BLAST+ shows two hits",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Uhs_d0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "heads the hit by another",
    },
    // Review 15 of the same item: the title of the Bioseq that names a hit after a sort.
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Utk_p1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "whose title LOSAT's makeblastdb does not make either",
    },
    // Review 16 of the same item.
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Vu_18",
        kind: "NotCovered",
        ncbi_status: 1,
        ncbi_err: "Invalid input format for BLAST Archive",
        losat_err: "Seq-aligns of one subject under ids that do not match",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Vds_5",
        kind: "UnreadArchive",
        ncbi_status: 255,
        ncbi_err: "duplicate Bioseq id gb|AB000001.1|",
        losat_err: "two Seq-ids that NCBI BLAST+ takes as one",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Vf_5",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "with the type of an earlier Bioseq's accession",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Vt_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a Bioseq without a title of its own, a Seq-id of which",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Vt_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a Bioseq without a title of its own, a Seq-id of which",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_WD1_6",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "picks one by the memory addresses of its records of those Seq-ids",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_bx_0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_bx_0p0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_bx_1",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_bx_3",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_tbn_0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_tbn_0p0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_tbn_1",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "e6_tbn_3",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    // A Seq-align subject of a local id that neither the request nor the database holds, at
    // -outfmt 6: NCBI asks no server and throws a null-pointer exception at the subject's
    // accession (a stack trace of its own binary), after the rows before it and the row's first
    // field (item 6j: LOSAT writes those and refuses at the field).
    RefusedRow {
        program: "blast_formatter",
        name: "r_bn_subjlcl_6",
        kind: "FailedLookup",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "at the sacc or saccver of its row",
    },
    // A Seq-align subject whose lookup in the database throws on the id itself (gnl|PIG|abc, a
    // general id of a string tag), at -outfmt 6 (line DBID pig-bf-throws): NCBI's prefetch warns,
    // its scope gets no Bioseq, and it stops with the same null-pointer exception at the first
    // row's subject accession, after the row's first field.
    RefusedRow {
        program: "blast_formatter",
        name: "pig_rps_6",
        kind: "FailedLookup",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "whose lookup in the database throws on the id itself",
    },
    // The same with the prefetch off (`PRE_FETCH_SEQS_LIMIT=0`): no warning before it.
    RefusedRow {
        program: "blast_formatter",
        name: "piglim_rps_0_6",
        kind: "FailedLookup",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "whose lookup in the database throws on the id itself",
    },
    // Such a subject at -outfmt 0 with -show_gis: its description line prints a GI that NCBI never
    // sets, as that of a subject that nothing holds (`r_bn_subjlcl_gis0`).
    RefusedRow {
        program: "blast_formatter",
        name: "pigo_aaa_qm_0_gis",
        kind: "Undecided",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "of a subject Seq-id whose lookup in the database throws on the id itself",
    },
    // An object after one with such a subject, where the database sequences that NCBI's prefetch
    // loaded before the throw decide what it does (review 2 S1): NCBI posts the bad bytes of a
    // definition line in the wrong place only where such a sequence was read.
    RefusedRow {
        program: "blast_formatter",
        name: "pigl_dl_6e",
        kind: "NotCovered",
        ncbi_status: 1,
        ncbi_err: "Bad char [0xC3] in string",
        losat_err: "the database sequences that NCBI BLAST+'s prefetch loads before the throw",
    },
    // The same where the object's subject has a second id of such a sequence: NCBI's data loader
    // gives the sequence for it only if it was loaded (here it was not: a second warning).
    RefusedRow {
        program: "blast_formatter",
        name: "pigl_ids_6e",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Warning: Error pre-fetching sequence data\nWarning: Error pre-fetching sequence data",
        losat_err: "data loader gives that sequence for the id only if it was loaded",
    },
    // The second id in a report where NCBI's order of loads decides, which LOSAT does not follow:
    // only the row's own query id loads its sequence (`pigl_rowac_*`); the description table reads
    // the id before a later hit's load gives it to the alignments (`pigl_late_0_fmt0`; a sort that
    // puts that hit first is NCBI's report, `pigl_late_0_sh3`).
    RefusedRow {
        program: "blast_formatter",
        name: "pigl_rowac_fmt0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Warning: Error pre-fetching sequence data",
        losat_err: "NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "pigl_rowac_fmt5",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Warning: Error pre-fetching sequence data",
        losat_err: "NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "pigl_late_0_fmt0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    // The same second id where a sort changes the order of the reads: SAM's (`pigl_sam_*`); where
    // `-sorthits` puts it before the hit whose load gives it to the alignments (`pigl_unr_*`); and
    // with more descriptions than alignments (`pigl_axl_*`).
    RefusedRow {
        program: "blast_formatter",
        name: "pigl_sam_ac_0_17",
        kind: "NotCovered",
        ncbi_status: 1,
        ncbi_err: "Invalid choice selection",
        losat_err: "NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "pigl_sam_late_0_17",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "pigl_unr_0_sh3",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "pigl_axl_0_d3a2",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    // The archive of `r_bn_subjlcl_6` at -outfmt 0 and 3 with -show_gis (item 6h, review R-6H-1 H-4): the description
    // line of that subject prints a GI that NCBI never sets (blastn: both runs agree here; blastp,
    // tblastn and tblastx archives differ from run to run).
    RefusedRow {
        program: "blast_formatter",
        name: "r_bn_subjlcl_gis0",
        kind: "Undecided",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "the -show_gis GI of the outfmt 0 to 4 description line of a local or SRA subject Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "r_bn_subjlcl_gis3",
        kind: "Undecided",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "the -show_gis GI of the outfmt 0 to 4 description line of a local or SRA subject Seq-id",
    },
    // An SRA Seq-id that neither holds, at -outfmt 7: NCBI follows the null Bioseq handle of the
    // query (its exception with a stack trace of its own binary), as for a local id.
    RefusedRow {
        program: "blast_formatter",
        name: "loc_sra_c_7",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "x_PrintTabularReport",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    // The same archive at -outfmt 11: NCBI follows the null Bioseq handle as for a local id.
    RefusedRow {
        program: "blast_formatter",
        name: "loc_sra_c_11",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "GetBioseqCore",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    // A Seq-align subject of an SRA Seq-id that neither the request nor the database holds, at
    // -outfmt 6: NCBI asks no server and throws a null-pointer exception at the subject's
    // accession (a stack trace of its own binary), after the rows before it and the row's first
    // field (item 6j: LOSAT writes those and refuses at the field).
    RefusedRow {
        program: "blast_formatter",
        name: "r_bn_subjsra_6",
        kind: "FailedLookup",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "at the sacc or saccver of its row",
    },
    // The archive of NCBI's own blastn search with a database rebuilt without the hit subjects
    // (item 6h), at -outfmt 6: the table follows the null pointer at the subject's accession
    // (a stack trace that differs from run to run) after the rows before it and the row's first
    // field (item 6j: LOSAT writes those and refuses at the field).
    RefusedRow {
        program: "blast_formatter",
        name: "6h_bn_6",
        kind: "FailedLookup",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "at the sacc or saccver of its row",
    },
    // The archive of NCBI's own blastn search with a database rebuilt without the hit subjects
    // (item 6h), at -outfmt 7: the table follows the null pointer at the subject's accession
    // (a stack trace that differs from run to run) after the rows before it and the row's first
    // field (item 6j: LOSAT writes those and refuses at the field).
    RefusedRow {
        program: "blast_formatter",
        name: "6h_bn_7",
        kind: "FailedLookup",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "at the sacc or saccver of its row",
    },
    // Review 18 H-1: `-outfmt "17 SR"` of an archive with a hit of a subject that no Bioseq
    // holds: NCBI reads that reference's length from a null handle, after the records of the
    // queries before. LOSAT writes those records and refuses.
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_Vl_17",
        kind: "FailedLookup",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "at the @SQ line of the subject as a SAM reference",
    },
    // Item 6j: the tables of the item 6h archives where NCBI has no result at a row of a subject
    // that no Bioseq holds: the accession (sacc; the default -outfmt 10's saccver), the frame of
    // a minus-strand tblastx subject row whose alignment block opens (a null pointer with a stack
    // trace of run addresses), and the staxid of a query's first row (an uninitialised taxid, a
    // different number in each run). LOSAT writes NCBI's bytes up to that field and refuses.
    RefusedRow {
        program: "blast_formatter",
        name: "6j_bn_acc",
        kind: "FailedLookup",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "at the sacc or saccver of its row",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "6j_bnf_10",
        kind: "FailedLookup",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "at the sacc or saccver of its row",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "6j_tx_nframe",
        kind: "FailedLookup",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "when reading the minus-strand subject frame in its row",
    },
    // The same frame of a TBLASTN row (a Std-seg) of a BLASTN archive's file (in/6j_bn_tn.asn):
    // the row's form, not the report's program, reads the subject's empty Bioseq handle.
    RefusedRow {
        program: "blast_formatter",
        name: "6j_bn_tn_frs",
        kind: "FailedLookup",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "when reading the minus-strand subject frame in its row",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "6j_bp_tax",
        kind: "FailedLookup",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "uninitialised staxid in the row when it is the first row of a query",
    },
    // The same staxid in a TBLASTX archive's first row, of a subject that no Bioseq holds
    // (in/btx_txsnb.asn, Subject_9).
    RefusedRow {
        program: "blast_formatter",
        name: "btx_txsnb_tax",
        kind: "FailedLookup",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "uninitialised staxid in the row when it is the first row of a query",
    },
    // A query location of a general Seq-id of another database than SRA that neither holds:
    // NCBI asks its servers (no network here).
    RefusedRow {
        program: "blast_formatter",
        name: "r_ps_gnlx_0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "queries given as locations that neither the database nor the subjects hold",
    },
    // A location `gnl|BL_ORD_ID|0` that the database does not hold under that id: NCBI asks its
    // servers; LOSAT names the sequence's definition line, which does not hold it.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_tabular_locations_ord",
        kind: "ParsedHeader",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "has no definition line that holds its Seq-align id",
    },
    // A local id that neither holds: NCBI follows the null Bioseq handle of the query (its
    // exception with a stack trace of its own binary) in outfmt 7's header, where it computes
    // qcovs or qcovus, and where it reads the query frame on the minus strand of a translated
    // alignment (qframe; frames with the alignment's fields).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_tabular_locations_lcl7",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "x_PrintTabularReport",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    // The same query with a subject that no Bioseq of the archive holds, and fields that read
    // sequence letters (rows of review rvdocbtx2 I4).
    RefusedRow {
        program: "blast_formatter",
        name: "btx_lcsnb_7",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "x_PrintTabularReport",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_tabular_locations_lcl_qcovs",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "InsertSubjectScores",
        losat_err: "qcovs and qcovus of a query location of a local or SRA Seq-id",
    },
    // The same local id in SAM (17) and the organism report (18): NCBI follows the null Bioseq
    // handle of the query (rows of item 5l).
    RefusedRow {
        program: "blast_formatter",
        name: "l5_e6_rl9_a_17",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "eNullPtr",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l5_e6_rl9_a_18",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "eNullPtr",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l5_lcl_w_17",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "eNullPtr",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l5_lcl_w_18",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "eNullPtr",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l5_loc_lcl_c_17",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "eNullPtr",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l5_loc_lcl_c_18",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "eNullPtr",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l5_loc_ps1_lcl_c_18",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "eNullPtr",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l5_loc_subjl_lcl_c_17",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "eNullPtr",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l5_loc_subjl_lcl_c_18",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "eNullPtr",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_tabular_locations_lcl_qframe",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "GetFrame",
        losat_err: "the query frame on the minus strand of a query location of a local or SRA Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_tabular_locations_lcl_frames",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "GetFrame",
        losat_err: "the query frame on the minus strand of a query location of a local or SRA Seq-id",
    },
    // One Bioseq the subject of two hits of a query (ids of it that do not match, NCBI's archive of
    // a search of subject records it takes for one sequence): NCBI's query-anchored rows are per
<<<<<<< ours
    // Bioseq (`CAlnMix`); LOSAT's hits stay the runs of the Seq-aligns (line DBID s7wk-a11 fix 3).
||||||| base
    // Bioseq (`CAlnMix`), and after a sort it joins hits whose ids match where they follow each
    // other; LOSAT's hits stay the runs of the Seq-aligns (line DBID s7wk-a11 fix 3).
=======
    // Bioseq (`CAlnMix`); LOSAT's rows are per hit (line DBID s7wk-a11 fix 3). Its pairwise rows,
    // sorted too, are NCBI's (a11_x9_0s4, line WQA D63-sh1).
>>>>>>> theirs
    RefusedRow {
        program: "blast_formatter",
        name: "a11_x9_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits",
    },
    // NCBI's own archive of `blastp -subject -parse_deflines -outfmt 11` whose -subject records
    // `lcl|AB12|gb||AB12` and `pir|AB12|` NCBI takes for one Bioseq (the packed accession finds
    // gb||AB12 by its name): its two hits name that Bioseq under the Seq-ids pir|AB12| and
    // gb||AB12, which do not match. NCBI writes -outfmt 1 to 4 and 18 (exit status 0, its bytes
    // stay in `ncbi/`); LOSAT refuses 1 to 4 as it does a11_x9_1 (`refuse_bioseq_in_rows`) and 18
    // by the organism report's `check_skips` (line RG-KB item 12i-d; lifting is line RG-F3's item
    // F-2HIT, one Bioseq under two Seq-ids). Its other formats give NCBI's bytes.
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id_n_s1_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id_n_s1_2",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id_n_s1_3",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id_n_s1_4",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits",
    },
    // NCBI's own archive of `blastp -db ../db_search/kb12ic/al3 -outfmt 11` whose hits pir|AB12|
<<<<<<< ours
    // and lcl|AB12 name one database sequence (aAh's, which holds both ids): NCBI writes each
    // hit's description line by its own Seq-align id (`CShowBlastDefline`), LOSAT one subject per
    // sequence (`Subjects`). NCBI writes every row (exit status 0, its bytes stay in `ncbi/`);
    // LOSAT refuses -outfmt 0 to 4 by `refuse_hit_of_another_line` (line RG-KB item 12i-d2) and 18 by
    // the organism report's `check_skips`, as kb12id_n_s1.
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "another id of a database sequence",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_0h",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "another id of a database sequence",
    },
||||||| base
    // and lcl|AB12 name one database sequence (aAh's, which holds both ids): NCBI writes each
    // hit's description line by its own Seq-align id (`CShowBlastDefline`), LOSAT one subject per
    // sequence (`Subjects`). NCBI writes every row (exit status 0, its bytes stay in `ncbi/`);
    // LOSAT refuses -outfmt 0 by `refuse_hit_of_another_line` (line RG-KB item 12i-d2), 1 to 4 by
    // `refuse_bioseq_in_hits` and 18 by the organism report's `check_skips`, as kb12id_n_s1.
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "another id of a database sequence",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_0h",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "another id of a database sequence",
    },
=======
    // and lcl|AB12 name one database sequence (aAh's, which holds both ids), without the prefetch:
    // the second id finds the Bioseq that the first loaded, and NCBI writes each hit's description
    // line by its own Seq-align id (`CShowBlastDefline`). LOSAT refuses it (`Subjects::hit_title`):
    // the first id's load shows another definition line than the one that holds the id
    // (`ParsedSubject::unfetchable`), of which it does not know another id's lookup (line RG-KB
    // item 12i-d2). With the prefetch each id is a load of its own, and LOSAT writes the rows as
    // NCBI (#2271).
>>>>>>> theirs
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_np0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
<<<<<<< ours
        losat_err: "another id of a database sequence",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "another id of a database sequence",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_2",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "another id of a database sequence",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_3",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "another id of a database sequence",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_4",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "another id of a database sequence",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_18",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "Seq-aligns of one subject under ids that do not match",
||||||| base
        losat_err: "another id of a database sequence",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_2",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_3",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_4",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al3_18",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "Seq-aligns of one subject under ids that do not match",
=======
        losat_err: "whose description line has the title of the sequence",
>>>>>>> theirs
    },
    // NCBI's own archives of `blastp -db ../db_search/kb12ic/al2 -outfmt 11` and `-db al8` whose hit
    // pir|AB12| NCBI BLAST+ 2.17.0 does not load from the database: it asks its servers, which fails
    // here (`unshare -rnu`) with posts (line RG-KB item 12i-d2). al2: the handle of the other hit's
    // gb|AB34|NAMEX, noted before the lookups (`prefetch_object`) or at the first hit's load
    // (`index_of`), skips the name match of pir|AB12| on aA (`seqid::relation::loaded_find`); NCBI
    // writes its rows with exit status 0. al8: the lookup of pir|AB12| gives aAo (`lcl|AB12|gb||AB12`,
    // no `pir` line), which `x_GetOid` does not keep (`loader_keeps`); NCBI writes the description
    // line `pir|AB12| Unknown` and stops with exit status 255. LOSAT refuses the load
    // (`database_sequence_of`).
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al2_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a Seq-align id whose database sequence NCBI BLAST+'s scope does not get by that id (an empty Bioseq handle), for which NCBI BLAST+ then asks NCBI's servers",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al2_np0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a Seq-align id whose database sequence NCBI BLAST+'s scope does not get by that id (an empty Bioseq handle), for which NCBI BLAST+ then asks NCBI's servers",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al2_6",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a Seq-align id whose database sequence NCBI BLAST+'s scope does not get by that id (an empty Bioseq handle), for which NCBI BLAST+ then asks NCBI's servers",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al2_np6",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a Seq-align id whose database sequence NCBI BLAST+'s scope does not get by that id (an empty Bioseq handle), for which NCBI BLAST+ then asks NCBI's servers",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al8_0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al8_np0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al8_6",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al8_np6",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    // Rows kb12id2_al9_* (line RG-KB item 12i-d2, review rvi12d3 R3-1): the lookup of the hit
    // pir|ABCDE12| gives aNo, which NCBI's data loader does not keep for it (`x_GetOid`), so NCBI
    // asks its servers and stops (exit status 255). Rows kb12id2_al10_0, _6 and kb12id2_al11_0, _6:
    // with the prefetch NCBI's loader is asked for the second hit before the scope holds the first
    // hit's Bioseq, does not keep it and asks its servers (exit status 0; without the prefetch,
    // rows _np0 and _np6, LOSAT writes NCBI's bytes).
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al9_0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al9_6",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al9_np0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al9_np6",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al10_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al10_6",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al11_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al11_6",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al9_nd0_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al12_nd1_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12id2_al12_nd1_np0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is",
    },
<<<<<<< ours
    // Two hits of a query whose subject no sequence holds (the local id `nowhere`, apart in the
    // archive), which `-sorthits 1` puts next to each other: NCBI joins them in one hit after the
    // sort, LOSAT's hits stay the runs of the Seq-aligns (line DBID #1936 fix 15, review 15 B1).
||||||| base
    // The rows of #1987 (D63) whose one subject Bioseq is in two hits under `-sorthits 1` (and
    // `-sorthsps 1`): NCBI writes them (exit status 0, its bytes stay in `ncbi/`), LOSAT refuses
    // them since #1936's `refuse_bioseq_in_hits`; D63-sh1 lifts it with NCBI's join (WQA DECISIONS 204).
    RefusedRow {
        program: "blast_formatter",
        name: "pw0_l2_s3split_sh1_nd0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits under a sort of -sorthits or -sorthsps",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "pw0_l4_reg_s3split_sh1_nd0_html",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits under a sort of -sorthits or -sorthsps",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "pw0_r4_hsp_sh1_hs1_nd0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits under a sort of -sorthits or -sorthsps",
    },
    // The rows of #1995 (item 6h-D of line RG-F3) whose one subject Bioseq is in two hits under
    // `-sorthsps 1` or `-sorthits 1`, as the three above: NCBI writes them (exit status 0, its bytes
    // stay in `ncbi/`), LOSAT refuses them since #1936; D63-sh1 lifts it (WQA DECISIONS 204).
    RefusedRow {
        program: "blast_formatter",
        name: "6hd_subj_ctl_sp1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits under a sort of -sorthits or -sorthsps",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "6hd_gi_s_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits under a sort of -sorthits or -sorthsps",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "6hd_reg_gi_s_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "one subject Bioseq in two hits under a sort of -sorthits or -sorthsps",
    },
    // Two hits of a query whose subject no sequence holds (the local id `nowhere`, apart in the
    // archive), which `-sorthits 1` puts next to each other: NCBI joins them in one hit after the
    // sort, LOSAT's hits stay the runs of the Seq-aligns (line DBID #1936 fix 15, review 15 B1).
=======
    // A held subject (AB000013) in two hits of a query with only a hit of a subject that no
    // sequence holds (`nowhere`) between them, at -outfmt 1: NCBI's `CAlnMix` makes one sequence
    // of both hits, whose first row takes the segment that its sort by length puts first, where
    // LOSAT's rows are per hit. In nb_aba_x4_1 the later hit's segment is the longer (NCBI shows
    // its row first; LOSAT's rows differed); in nb_aba_dbctl_1 the two are of one length, where
    // they agree, refused all the same (line DBID #1936 fix 16, review 16 B1).
    RefusedRow {
        program: "blast_formatter",
        name: "nb_aba_dbctl_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "nb_aba_x4_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    // A `-subject` Bioseq (gb||LOCUSZ one) shown in the hit of another whose ids match (emb||LOCUSZ
    // two) and the first of a later hit, at -outfmt 1: NCBI's `CAlnMix` makes one sequence of it
    // whichever hit shows it, whose first row is its longer segment (the later hit's), where
    // LOSAT's rows are per hit (line DBID #1936 fix 17, review 17 B1).
    RefusedRow {
        program: "blast_formatter",
        name: "nb_aba_jh2_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    // Under -sorthits at -outfmt 1 to 4, a -subject Bioseq whose two hits apart in the archive the
    // sort puts next to each other, which NCBI joins in one hit (rows NCBI writes, which LOSAT
    // matched before the merge of #1936): the query-anchored per-Bioseq refusal (line DBID #1936
    // fix 16) holds, as it reads the runs before the sort; line DBID's bfmix item (1) lifts it
    // (line WQA D63-sh1, WQA DECISIONS 215 P1).
    RefusedRow {
        program: "blast_formatter",
        name: "qa1_l2_s3split_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa2_l2_s3split_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa3_l2_s3split_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
>>>>>>> theirs
    RefusedRow {
        program: "blast_formatter",
        name: "qa4_l2_s3split_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa1_l2_s3split_sh2",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa1_sh1_s3drop_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa2_sh1_s3drop_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa3_sh1_s3drop_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa4_sh1_s3drop_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa1_sh1_s3drop_sh2",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa1_sh1_mix_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa2_sh1_mix_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa3_sh1_mix_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa4_sh1_mix_sh1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa1_sh1_mix_sh2",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa3_sh1_mix_sh1_na2",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "qa1_rv_v1x_sh2",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "query-anchored rows NCBI BLAST+ makes per Bioseq",
    },
    // `-subject` sequences with `BL2SEQ_LEGACY` at outfmt 0: NCBI writes the legacy bl2seq
    // report, which LOSAT's search programs refuse too (decision O8 of PR 4).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_bl2seq_legacy",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "BL2SEQ_LEGACY set",
    },
    // The same refusal over NCBI's records of the archives of PR 5a's findings at outfmt 0: a
    // subject id that no Bioseq holds on a minus query row (NCBI's prefetch warning, then the
    // report), and a protein subject Bioseq on a minus row (its letters reversed).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_mf_legacy",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Error pre-fetching sequence data",
        losat_err: "BL2SEQ_LEGACY set",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_c_n_eaa_mp_legacy",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "BL2SEQ_LEGACY set",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_c_n_eaa_pm_legacy",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "BL2SEQ_LEGACY set",
    },
    // `PRE_FETCH_SEQS_LIMIT=2147483647` at outfmt 0: NCBI loads every subject sequence ahead,
    // from NCBI's servers where the database lacks one (here it has them all).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_prefetch_max",
        kind: "Prefetch",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "PRE_FETCH_SEQS_LIMIT=2147483647",
    },
    // `-subject` sequences with `BL2SEQ_LEGACY` at outfmt 3: NCBI writes the legacy bl2seq
    // report (decision O8 of PR 4).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_qa3_bl2seq_legacy",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "BL2SEQ_LEGACY set",
    },
    // A hand-made Dense-seg whose segments change strands (minus/minus, then plus/plus): NCBI
    // shows each segment where it lies; LOSAT's writers draw the rows from an edit script of
    // BLAST's (decision O1 of PR 4), as the search programs write them.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_strands_mp",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a Seq-align whose strands BLAST does not write",
    },
    // The same two refusals of the database and of a Fatal message with `-outfmt 11`.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_database_11",
        kind: "Database",
        ncbi_status: 255,
        ncbi_err: "s_InitializeSubject",
        losat_err: "asks NCBI's servers",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_fatal_message_11",
        kind: "FatalMessage",
        ncbi_status: 255,
        ncbi_err: "Note[F]",
        losat_err: "severity Fatal",
    },
    // A FilterString number that NCBI's `sscanf` does not store (`D abc 64 1`, `S 10 abc 2.5`), where
    // `-outfmt 11` records it and no later setter sets it again (a second FilterString `F` does
    // not, refused_filter_dust_abc_F_11): NCBI writes a variable it never set (its bytes,
    // `ncbi/<name>.out`, vary). A later setter of the value decides it (rows fs_*abc_*_11).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_filter_dust_abc_11",
        kind: "Undecided",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a FilterString number that NCBI's sscanf does not read",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_filter_seg_abc_11",
        kind: "Undecided",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a FilterString number that NCBI's sscanf does not read",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_filter_dust_abc_F_11",
        kind: "Undecided",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a FilterString number that NCBI's sscanf does not read",
    }, // `-outfmt 11` of queries given as locations that neither the database nor the subjects hold
    // (a protein query's Seq-id in a nucleotide database, an accession that the subjects lack,
    // `gnl|BL_ORD_ID|0`, which NCBI's database loader does not give for a database of parsed
    // ids): NCBI asks its servers for their sequences (`unshare -rnu`), also where
    // `ARCHIVE_FORMAT` writes nothing.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_located_11_tn",
        kind: "SeqLocQuery",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "is not in the local database or the subjects",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_located_11_bx",
        kind: "SeqLocQuery",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "is not in the local database or the subjects",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_located_11_subj",
        kind: "SeqLocQuery",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "is not in the local database or the subjects",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_located_11_af_other",
        kind: "SeqLocQuery",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "is not in the local database or the subjects",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_located_11_ord",
        kind: "ParsedHeader",
        ncbi_status: 255,
        ncbi_err: "www.ncbi.nlm.nih.gov",
        losat_err: "has no definition line that holds its Seq-align id",
    },
    // A local id that neither holds: NCBI follows the null Bioseq handle (its exception with a
    // stack trace of its own binary).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_located_11_lcl",
        kind: "Undecided",
        ncbi_status: 255,
        ncbi_err: "GetBioseqCore",
        losat_err: "a query location of a local or SRA Seq-id that neither the database nor the subjects hold",
    },
    // A GenBank, EMBL or DDBJ id that qseqid, sseqid or the sallseqid of a -subject Bioseq shows,
    // of a family that the run also meets under another of these types where LOSAT does not model
    // which one NCBI meets first (the request's Bioseqs): NCBI prints the first one's type.
    RefusedRow {
        program: "blast_formatter",
        name: "of6_bl2_mixalt_s1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "under another of these three types",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "of6_bl2_mixalt_s1_all",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "under another of these three types",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "of6_bl2_mixalt_s1_both",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "under another of these three types",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "of6_bl2_mixalt_s2",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "under another of these three types",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "of6_bl2_mixalt_s2_all",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "under another of these three types",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "of6_bl2_mixalt_s2_both",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "under another of these three types",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "of6_bl2_mixalt_s3",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "under another of these three types",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "of6_bl2_mixalt_s3_all",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "under another of these three types",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "of6_bl2_mixalt_s3_both",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "under another of these three types",
    },
    // A discontinuous Seq-align (Disc-seg) past the subjects of the description table
    // (`-num_descriptions 0`): only NCBI's alignment display reads it, and shows it.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_display",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a discontinuous Seq-align that NCBI BLAST+'s description table does not read",
    },
    // A Disc-seg under `-sorthits 1` with more subjects than `-num_descriptions`: the sort's order
    // decides whether NCBI's description table reads it (here it does: NCBI's error).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_sort_past_table",
        kind: "NotCovered",
        ncbi_status: 1,
        ncbi_err: "Invalid input format for BLAST Archive.",
        losat_err: "more subjects than -num_descriptions",
    },
    // A Disc-seg under blastn's matrix-only scoring (reward and penalty 0) or a first Seq-align of
    // `type global`, where NCBI writes no description table, and one whose subject's first
    // Seq-align has a `seq_hspnum` score other than 0, from which the table takes its values:
    // only NCBI's alignment display reads it, and shows it.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_matrix_only",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a discontinuous Seq-align that NCBI BLAST+'s description table does not read",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_matrix_only_sorthits1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a discontinuous Seq-align that NCBI BLAST+'s description table does not read",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_qa1_disc_matrix_only",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a discontinuous Seq-align that NCBI BLAST+'s description table does not read",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_global",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a discontinuous Seq-align that NCBI BLAST+'s description table does not read",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_global_sorthits1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a discontinuous Seq-align that NCBI BLAST+'s description table does not read",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_hspnum",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "a discontinuous Seq-align that NCBI BLAST+'s description table does not read",
    },
    // The same under `-sorthits 1`: a sort may put a Seq-align whose scores give the table its
    // values first.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_hspnum_sorthits1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "from which the table takes its values",
    },
    // A subject's Seq-align with a seq_hspnum score, another subject's, then the first subject's
    // in a Disc-seg: `-sorthits` puts the first subject's hits next to each other, and the sort's
    // order decides whether the seq_hspnum comes first in the table's run (NCBI writes the
    // report) or the Disc-seg does (NCBI's invalid archive).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_hspnum_apart_sorthits1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "may put first in the description table's run of its subject",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_hspnum_apart_sorthits2",
        kind: "NotCovered",
        ncbi_status: 1,
        ncbi_err: "Invalid input format for BLAST Archive.",
        losat_err: "may put first in the description table's run of its subject",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_hspnum_apart_sorthits3",
        kind: "NotCovered",
        ncbi_status: 1,
        ncbi_err: "Invalid input format for BLAST Archive.",
        losat_err: "may put first in the description table's run of its subject",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_hspnum_apart_sorthits4",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "may put first in the description table's run of its subject",
    },
    // A gi: score that NCBI cannot convert, in a Seq-align that the description table reads
    // before or with a Disc-seg: NCBI's exception names its own source file.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_gi_before",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Cannot convert string 'abc'",
        losat_err: "a gi: score whose name NCBI BLAST+ cannot convert to a GI",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_gi_before_sorthits1",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Cannot convert string 'abc'",
        losat_err: "a gi: score whose name NCBI BLAST+ cannot convert to a GI",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_gi_in_run",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Cannot convert string 'abc'",
        losat_err: "a gi: score whose name NCBI BLAST+ cannot convert to a GI",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_gi_in_run_sorthsps1",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Cannot convert string 'abc'",
        losat_err: "a gi: score whose name NCBI BLAST+ cannot convert to a GI",
    },
    // The same where the table reads the run when the Seq-ids of the next run's first Seq-align are
    // read, before a Seq-align whose Seq-ids do not read (with and without a Disc-seg).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_disc_gi_then_bad",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Cannot convert string 'abc'",
        losat_err: "a gi: score whose name NCBI BLAST+ cannot convert to a GI",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_pw_gi_then_bad",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Cannot convert string 'abc'",
        losat_err: "a gi: score whose name NCBI BLAST+ cannot convert to a GI",
    },
    // A database sequence whose display id names a query of the archive (line RG-KB X7-3 PR-A):
    // NCBI's description line takes the query's title `, ,`, which its definition line generator
    // reads past the end of, and crashes (SIGSEGV) in outfmt 0 to 4.
    RefusedRow {
        program: "blast_formatter",
        name: "kbx73_bp_t6w_pd_0",
        kind: "ParsedHeader",
        ncbi_status: -11,
        ncbi_err: "",
        losat_err: "the title of the query that its display id names, of punctuation",
    },
    // A query Bioseq among its own subjects in a BLASTP archive (line RG-KB item 12g): NCBI's merge
    // of the query-anchored section, which keeps each sequence's rows, leaves out the rows of the
    // query's own subject and aborts (SIGABRT) in outfmt 1 to 4.
    RefusedRow {
        program: "blast_formatter",
        name: "kb12g_bp_selfseg3_1",
        kind: "NotCovered",
        ncbi_status: -6,
        ncbi_err: "double free or corruption",
        losat_err: "whose merge leaves out the subject's rows and on which NCBI BLAST+ aborts",
    },
    // The same abort in a TBLASTN archive: the query p6's own record is a database sequence
    // (`-parse_seqids`, `-parse_deflines`) on one diagonal that SEG splits; NCBI's merge of the
    // query-anchored section keeps that record's rows apart from the query's and aborts (SIGABRT)
    // in outfmt 1 to 4.
    RefusedRow {
        program: "blast_formatter",
        name: "kb12h_tn_q6_db_1",
        kind: "NotCovered",
        ncbi_status: -6,
        ncbi_err: "double free or corruption",
        losat_err: "whose merge leaves out the subject's rows and on which NCBI BLAST+ aborts",
    },
    // The same abort in p2's own section of TBLASTN archives whose database sequence p2 names the
    // query p2's record: HSPs wholly past the record's end (NCBI's crash there is a SIGSEGV) and
    // minus-strand HSPs inside it.
    RefusedRow {
        program: "blast_formatter",
        name: "kb12h_tn_a700_db_1",
        kind: "NotCovered",
        ncbi_status: -11,
        ncbi_err: "",
        losat_err: "whose merge leaves out the subject's rows and on which NCBI BLAST+ aborts",
    },
    // The second query Bioseq of kb12h_tn_a700_db_1 and of kb12h_tn_o1_db_1 of the molecule other
    // (hand-made, review R-6IR-11): NCBI's merge crashes on both, on the first's own Bioseq among
    // its subjects as kb12h_tn_a700_db_1's, on the second's nucleotide query row alone.
    RefusedRow {
        program: "blast_formatter",
        name: "6i_tna700oth_1",
        kind: "NotCovered",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "whose merge leaves out the subject's rows and on which NCBI BLAST+ aborts",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "6i_tno1oth_1",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a nucleotide sequence where the program or the subjects call for a protein",
    },
    // A protein query against itself and then against a nucleotide query Bioseq with a subject
    // letter alone (hand-made, review R-6IR-12): NCBI's merge crashes on the second subject, not on
    // the query's own Bioseq among its subjects (the first alignment alone is written).
    RefusedRow {
        program: "blast_formatter",
        name: "6i_v_sA_1",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kb12h_tn_n900_db_1",
        kind: "NotCovered",
        ncbi_status: -6,
        ncbi_err: "double free or corruption",
        losat_err: "whose merge leaves out the subject's rows and on which NCBI BLAST+ aborts",
    },
    // An archive whose masks name more queries than the top-level entries of its query
    // Bioseq-set (`NESTED_MASKED_ROWS`): NCBI's `GetMasks` stores a mask after the end of its
    // vector of the queries and crashes.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_nest_mask_n2_0",
        kind: "Undecided",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a mask of a query after the last query",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_nest_mask_n2_5",
        kind: "Undecided",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a mask of a query after the last query",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_nest_mask_n2_6",
        kind: "Undecided",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a mask of a query after the last query",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_nest_mask_n2_11",
        kind: "Undecided",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a mask of a query after the last query",
    },
    // A TBLASTN archive whose second Seq-align's query row names another sequence than its
    // block's query (AB000011.2 in the block of AB000011.1, joined by an id without version; an
    // edited archive): NCBI's alignment merge throws after the query's preamble (exit status 255),
    // LOSAT refuses the query-anchored formats.
    RefusedRow {
        program: "blast_formatter",
        name: "kbd4c_tn_mix_1",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Proper row not found for the match",
        losat_err: "whose query Seq-id names another sequence than its block's query",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "kbd4c_tn_mix_3",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Proper row not found for the match",
        losat_err: "whose query Seq-id names another sequence than its block's query",
    },
    // A `-sorthits` row from `seq_` scores whose cover or identity is wider than its column
    // (line WQA D43, review r6a M1): NCBI writes spaces without end, so no record of its run.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_d43_cov10000_sh1",
        kind: "SortColumn",
        ncbi_status: WITHOUT_END,
        ncbi_err: "",
        losat_err: "the query cover of a subject of the description table",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_d43_covm1000_sh1",
        kind: "SortColumn",
        ncbi_status: WITHOUT_END,
        ncbi_err: "",
        losat_err: "the query cover of a subject of the description table",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_d43_idm100000001_sh1",
        kind: "SortColumn",
        ncbi_status: WITHOUT_END,
        ncbi_err: "",
        losat_err: "the max identity of a subject of the description table",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_d43_id3e9_sh1",
        kind: "SortColumn",
        ncbi_status: WITHOUT_END,
        ncbi_err: "",
        losat_err: "the max identity of a subject of the description table",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "refused_d43_idnan_sh1",
        kind: "SortColumn",
        ncbi_status: WITHOUT_END,
        ncbi_err: "",
        losat_err: "the max identity of a subject of the description table",
    },
    // A `seq_` score that does not read in a Seq-align that `-sorthits 3` reads as its hit's first
    // (line WQA D43, review r6a L1): NCBI ends with an invalid archive.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_d43_ev2nd_s2_sh3",
        kind: "NotCovered",
        ncbi_status: 1,
        ncbi_err: "Invalid input format for BLAST Archive.",
        losat_err: "with -sorthits or -sorthsps above 0 whose seq_ scores do not read",
    },
    // A `seq_` score that does not read in a Seq-align that `-sorthits 3` compares as its hit's first,
    // before the Std-seg converts (review r7b L1): NCBI ends with an invalid archive.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_d43_t231_ev_sh3",
        kind: "NotCovered",
        ncbi_status: 1,
        ncbi_err: "Invalid input format for BLAST Archive.",
        losat_err: "with -sorthits or -sorthsps above 0 whose seq_ scores do not read",
    },
    // A `seq_` score that does not read in the first Seq-align of a hit the description table shows
    // (review r7b L2): NCBI ends with an invalid archive.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_d43_ev1st_s1_sh1",
        kind: "NotCovered",
        ncbi_status: 1,
        ncbi_err: "Invalid input format for BLAST Archive.",
        losat_err: "with -sorthits or -sorthsps above 0 whose seq_ scores do not read",
    },
    // The same in a hit that `-num_descriptions 3` shows (with 2 it does not; the pw0_ row).
    RefusedRow {
        program: "blast_formatter",
        name: "refused_d43_ev1st_s3_sh1_nd3",
        kind: "NotCovered",
        ncbi_status: 1,
        ncbi_err: "Invalid input format for BLAST Archive.",
        losat_err: "with -sorthits or -sorthsps above 0 whose seq_ scores do not read",
    },
    // A `seq_` score that does not read in the first Seq-align of a hit that `-sorthits 3` compares,
    // with `-num_descriptions 0` (line WQA D64): NCBI sorts without the description table and ends
    // with an invalid archive.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_d64_ev1st_s1_sh3_nd0",
        kind: "NotCovered",
        ncbi_status: 1,
        ncbi_err: "Invalid input format for BLAST Archive.",
        losat_err: "with -sorthits or -sorthsps above 0 whose seq_ scores do not read",
    },
    // A score without an id in the only Seq-align of an archive, whose subject no sequence holds,
    // under `-sorthits 1` with the description table (line WQA D63 review r5m L1): NCBI's table
    // reads it and ends with an invalid archive.
    RefusedRow {
        program: "blast_formatter",
        name: "refused_r5_noid1_sh1",
        kind: "NotCovered",
        ncbi_status: 1,
        ncbi_err: "Invalid input format for BLAST Archive.",
        losat_err: "with -sorthits or -sorthsps above 0 whose seq_ scores do not read",
    },
    // The name that only a sequence of the first query's hit holds, which no table and no alignment
    // loads there (review r8 H1 of #2271).
    RefusedRow {
        program: "blast_formatter",
        name: "sh1_ids_name_np0",
        kind: "NotInDatabase",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "sh1_ids_name_np0sh3",
        kind: "NotInDatabase",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "is not in the database",
    },
    // An archive whose Seq-align's query id names a query sequence of the other molecule than
    // its subjects (line RG-F3 item L2Q, hand-made: a BLASTP Seq-align of a nucleotide query row
    // with a query letter alone, a BLASTN Seq-align of a protein query row with a subject letter
    // alone): NCBI's merge of the query-anchored section crashes (SIGSEGV) after the program line
    // that its stream flushed; LOSAT refuses before the object's first byte.
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bpng1_1",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a nucleotide sequence where the program or the subjects call for a protein",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bpng1_2",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a nucleotide sequence where the program or the subjects call for a protein",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bpng1_3",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a nucleotide sequence where the program or the subjects call for a protein",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bpng1_4",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a nucleotide sequence where the program or the subjects call for a protein",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bnpg2_1",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bnpg2_2",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bnpg2_3",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bnpg2_4",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    // An archive whose result's query id is no query's first Seq-id (line RG-F3 item L2Q, review
    // R-L2Q-1b M-2, hand-made: query 1 with the ids lcl|x and the result's, query 2 with another):
    // NCBI's XML and JSON reports take no query for that result and crash (SIGSEGV) before their
    // first byte (an -out file that they opened stays empty); LOSAT refuses before its first byte.
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_p6_5",
        kind: "NotCovered",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_p6_13",
        kind: "NotCovered",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_p6_14",
        kind: "NotCovered",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_p6_15",
        kind: "NotCovered",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_p6_16",
        kind: "NotCovered",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    // The same with a database (line RG-F3 item L2Q, review R-L2Q-2b M-B: in/l2q_p5.asn with query
    // 2's accession AB000055): NCBI crashes (SIGSEGV) at -outfmt 5, ends at 13 and 14 with exit
    // status 255 after a null-pointer exception (its -out files left empty) and at 15 and 16 with
    // exit status 0 after a partial report and that exception; LOSAT refuses before its first byte.
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_p5n_5",
        kind: "NotCovered",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_p5n_13",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_p5n_14",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_p5n_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_p5n_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    // Line RG-F3 item WKF-L3, WKFL3-17k4: of an XML2/JSON object 3 of two query Bioseqs, a result
    // that starts a report and whose query id is no query's first Seq-id (cases.d/wkfl3_l.tsv).
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_L2Ggip_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_L2Ggip_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_L2Ggxp_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_L2Ggxp_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_L2Rgip_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_L2Rgip_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_L2Rgxp_15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "wkfl3_L2Rgxp_16",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Attempt to access NULL pointer",
        losat_err: "a query Bioseq whose best Seq-id is no query's first Seq-id",
    },
    // Line RG-F3 item L2Q, fix round 3 (review R-L2Q-3b H-1): a general tag below 0 that one query
    // holds in its other form (in/l2q_gn5.asn, in/l2q_gn6.asn): NCBI does not link the two forms, so
    // no query holds the Seq-align's query id and NCBI asks GenBank's loader; LOSAT refuses.
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_gn5_0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a query id that names none of the request's queries",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_gn5_5",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a query id that names none of the request's queries",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_gn5_6c",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a query id that names none of the request's queries",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_gn6_0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a query id that names none of the request's queries",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_gn6_5",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a query id that names none of the request's queries",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_gn6_6c",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "a query id that names none of the request's queries",
    },
    // Review R-L2Q-3a M-1: the self-hit abort layout of a section that also holds a Seq-align of the
    // other molecule's query (in/l2q_t2c.asn, BLASTN) and the BLASTP layout alone (in/l2q_bt2a.asn):
    // NCBI's merge aborts (exit 134); LOSAT refuses before its first byte.
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_t2c_1",
        kind: "NotCovered",
        ncbi_status: 134,
        ncbi_err: "double free or corruption",
        losat_err: "a query Bioseq among its own subjects in the query-anchored output formats",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_t2c_2",
        kind: "NotCovered",
        ncbi_status: 134,
        ncbi_err: "double free or corruption",
        losat_err: "a query Bioseq among its own subjects in the query-anchored output formats",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_t2c_3",
        kind: "NotCovered",
        ncbi_status: 134,
        ncbi_err: "double free or corruption",
        losat_err: "a query Bioseq among its own subjects in the query-anchored output formats",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_t2c_4",
        kind: "NotCovered",
        ncbi_status: 134,
        ncbi_err: "double free or corruption",
        losat_err: "a query Bioseq among its own subjects in the query-anchored output formats",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bt2a_1",
        kind: "NotCovered",
        ncbi_status: 134,
        ncbi_err: "double free or corruption",
        losat_err: "a query Bioseq among its own subjects in the query-anchored output formats",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bt2a_2",
        kind: "NotCovered",
        ncbi_status: 134,
        ncbi_err: "double free or corruption",
        losat_err: "a query Bioseq among its own subjects in the query-anchored output formats",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bt2a_3",
        kind: "NotCovered",
        ncbi_status: 134,
        ncbi_err: "double free or corruption",
        losat_err: "a query Bioseq among its own subjects in the query-anchored output formats",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bt2a_4",
        kind: "NotCovered",
        ncbi_status: 134,
        ncbi_err: "double free or corruption",
        losat_err: "a query Bioseq among its own subjects in the query-anchored output formats",
    },
    // Review R-L2Q-4a H-1: a section with a self-hit or its query as the subject and a Seq-align of
    // the other molecule's query whose merge NCBI cannot finish (in/l2q_u5.asn and in/l2q_u1.asn,
    // BLASTN; in/l2q_bu5.asn, BLASTP): NCBI crashes (exit 139); LOSAT refuses before its first byte.
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_u5_1",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_u5_2",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_u5_3",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_u5_4",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bu5_1",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a nucleotide sequence where the program or the subjects call for a protein",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bu5_2",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a nucleotide sequence where the program or the subjects call for a protein",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bu5_3",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a nucleotide sequence where the program or the subjects call for a protein",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_bu5_4",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a nucleotide sequence where the program or the subjects call for a protein",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_u1_1",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_u1_2",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_u1_3",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "l2q_u1_4",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    // A subject Bioseq whose own definition lines (an `ASN1_BlastDefLine` user object) NCBI's
    // reader posts a message about (at each read for a title byte outside ' ' to '~', once per
    // process for a UTF8String title), and a subject that two Seq-aligns find by different ids
    // whose Hits NCBI names by each Hit's own id (unreadable lines; in XML2 and JSON also a taxid
    // that the taxonomy database lacks or a line without a Seq-id): NCBI's bytes, LOSAT's refusal.
    RefusedRow {
        program: "blast_formatter",
        name: "d74_r_bad_f5",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Bad char [0xE9] in string at byte 20",
        losat_err: "whose definition lines NCBI BLAST+'s reader posts a message about",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_r_bad_f6t",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Bad char [0xE9] in string at byte 20",
        losat_err: "whose definition lines NCBI BLAST+'s reader posts a message about",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_r_bad_f15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Bad char [0xE9] in string at byte 20",
        losat_err: "whose definition lines NCBI BLAST+'s reader posts a message about",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_r_utf_f5",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "UTF8String data for VisibleString member Blast-def-line-set.E.title",
        losat_err: "whose definition lines NCBI BLAST+'s reader posts a message about",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_r_utf_f6t",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "UTF8String data for VisibleString member Blast-def-line-set.E.title",
        losat_err: "whose definition lines NCBI BLAST+'s reader posts a message about",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_r_hit2_f5",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "found by more than one Seq-align id, whose definition lines NCBI BLAST+ names in each Hit by that Hit's id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_r_hit2_f15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "found by more than one Seq-align id, whose definition lines NCBI BLAST+ names in each Hit by that Hit's id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_h2ux_tax_f15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "found by more than one Seq-align id, whose definition lines NCBI BLAST+ names in each Hit by that Hit's id",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_h2lx_f15",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "found by more than one Seq-align id, whose definition lines NCBI BLAST+ names in each Hit by that Hit's id",
    },
    // A subject Bioseq's own set of definition lines that NCBI's reader throws on, where outfmt 0
    // writes NCBI's catch: NCBI's bytes, LOSAT's refusal.
    RefusedRow {
        program: "blast_formatter",
        name: "bl2_0_bad_bdl_def_line",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "whose definition lines NCBI BLAST+'s reader throws on",
    },
    // A use_this_seqid string that is no GI, on the second HSP of a hit (in/d74_lbh.asn): the
    // description table reads the scores of every HSP, which convert the string, and NCBI's
    // report ends there.
    RefusedRow {
        program: "blast_formatter",
        name: "d74_lbh_3",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Cannot convert string 'abc' to Int8",
        losat_err: "a use_this_seqid string that NCBI BLAST+ cannot convert to a GI",
    },
    // The same string where the sort of -sorthits compares two hits (in/d74_lbad.asn): the scores
    // that it reads convert the string.
    RefusedRow {
        program: "blast_formatter",
        name: "d74_lbad_3ds1",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "Cannot convert string 'abc' to Int8",
        losat_err: "a use_this_seqid string that NCBI BLAST+ cannot convert to a GI",
    },
    // A use_this_seqid list, written by hand, on a database sequence without parsed Seq-ids
    // (in/d74_lord.asn): NCBI drops its heading, whose id gnl|BL_ORD_ID|0 the list does not name.
    RefusedRow {
        program: "blast_formatter",
        name: "d74_lord_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "database sequence without parsed Seq-ids",
    },
    // A -subject Bioseq's own definition lines of which a part of the report writes other bytes
    // than of the Bioseq: outfmt 0's heading several lines (d74_otw, d74_ol2, d74_xe1) or one of
    // another title (d74_ti); the description line another id (d74_d1; d74_ol2o, by a use_this_seqid list),
    // whose title NCBI asks its servers for, another GI with -show_gis (d74_ogi), a link with the
    // line's taxid (d74_olt), or a set with a line without a Seq-id (d74_one).
    RefusedRow {
        program: "blast_formatter",
        name: "d74_otw_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "with definition lines of its own",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_ol2_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "with definition lines of its own",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_xe1_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "with definition lines of its own",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_ti_0",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "with definition lines of its own",
    },
    // A line without a Seq-id beside the one that the heading's list keeps, and the description
    // line of the Seq-align that -sorthsps puts first, whose id has no version (NCBI asks its
    // servers there).
    RefusedRow {
        program: "blast_formatter",
        name: "d74_n2_0nd",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "with definition lines of its own",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_cb_0s3na",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "with definition lines of its own",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_d1_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "with definition lines of its own",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_ol2o_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "Failed SOCK_gethostbyname",
        losat_err: "with definition lines of its own",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_ogi_1g",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "with definition lines of its own",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_olt_1hu",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "with definition lines of its own",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_one_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "with definition lines of its own",
    },
    // Such lines of a Bioseq whose title LOSAT does not make (d74_u1): refused for the title.
    RefusedRow {
        program: "blast_formatter",
        name: "d74_u1_1",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "features of a Seq-table",
    },
    // -outfmt 18 titles an untitled line by its Bioseq, whose Seq-table NCBI's generator reads: it
    // may throw there (in/d74_ot1.asn: the columns stay narrow) or not (in/d74_u1.asn,
    // in/d74_u5.asn).
    RefusedRow {
        program: "blast_formatter",
        name: "d74_u1_18",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "whose title NCBI BLAST+ may make with the features of a Seq-table in its annot",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_u5_18",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "whose title NCBI BLAST+ may make with the features of a Seq-table in its annot",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "d74_ot1_18",
        kind: "NotCovered",
        ncbi_status: 0,
        ncbi_err: "",
        losat_err: "whose title NCBI BLAST+ may make with the features of a Seq-table in its annot",
    },
    // Line RG-KB item X7-3 PR-D review D7 MEDIUM-D: a BLASTX archive's section without a self-hit
    // whose database subject s1 NCBI's scope finds as the nucleotide query q2 (in/kbd7_bx_fo.asn):
    // NCBI's merge crashes (exit 139 after the version line); LOSAT refuses before the object's
    // first byte (before, its writer refused after q1's description table).
    RefusedRow {
        program: "blast_formatter",
        name: "kbd7_bx_fo_1",
        kind: "MergeFoundSubject",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "(it reads that subject's rows as nucleotide rows there, and crashes)",
    },
    // Item aln-mix (line RG-KB): hand-made BLASTN sections whose query id names a protein query
    // and whose rows mix the widths 1 and 3 (in/alnmix_n458.asn, in/alnmix_n209.asn): NCBI's merge
    // reads a segment it has freed and crashes (exit 139); in/alnmix_nend.asn: its merge walks a
    // start that gives no letters again and again and never ends; in/alnmix_off53.asn: its merge
    // keeps a row's end() as a segment's start (a defined store) and goes on to a segment length
    // below zero (no end). LOSAT refuses before its first byte. (in/alnmix_off36.asn keeps an end()
    // in the same way and ends at Build's exception, which LOSAT gives: an ncbi/ row.)
    RefusedRow {
        program: "blast_formatter",
        name: "alnmix_n458_1",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "alnmix_n209_1",
        kind: "MergeQueryRow",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "alnmix_nend_1",
        kind: "MergeQueryRow",
        ncbi_status: WITHOUT_END,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "alnmix_off53_1",
        kind: "MergeQueryRow",
        ncbi_status: WITHOUT_END,
        ncbi_err: "",
        losat_err: "names a protein sequence where the program or the subjects call for a nucleotide",
    },
    // psiblast's archive of a PSSM query of the molecule other whose query letter against a gap
    // of the subject opens a row of its own (`in/ps_other_d10.asn`): NCBI's merge of the
    // query-anchored section, which reads the query as a nucleotide sequence, crashes (SIGSEGV)
    // after the program line that its stream flushed; LOSAT refuses before the object's first
    // byte.
    RefusedRow {
        program: "blast_formatter",
        name: "psotherd10_1",
        kind: "MergePssmOther",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "it reads such a query as a nucleotide sequence there, and crashes",
    },
    // A BLASTX archive (`-ungapped -window_size 0`, line WQA item D64-x5) whose query-anchored
    // section holds an HSP of length 0 among the aligned subjects whose segment NCBI's merge frees
    // while it still reads it (PD-LOSAT-NCBI-DEFECTS rule 3, 1.39): NCBI crashes (SIGSEGV) after
    // the program line that its stream flushed; LOSAT refuses before the object's first byte, in
    // the words of the search's refusal (`report::pairwise::unported_anchored_free`).
    RefusedRow {
        program: "blast_formatter",
        name: "x2g_p0127_1nd0",
        kind: "AnchoredFree",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a one-hit ungapped alignment of length 0 among the alignments shown",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "x2g_p0127_1nd0s3",
        kind: "AnchoredFree",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a one-hit ungapped alignment of length 0 among the alignments shown",
    },
    // The same free in the archive of a `-subject` search, which NCBI's blast_formatter reads
    // without that search's Seq-loc mapper, and in a query whose description table takes the
    // archive's own values (`seq_hspnum`), so that it reads no range before the merge.
    RefusedRow {
        program: "blast_formatter",
        name: "bx_es2_1nd0",
        kind: "AnchoredFree",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a one-hit ungapped alignment of length 0 among the alignments shown",
    },
    RefusedRow {
        program: "blast_formatter",
        name: "x2g_ord_h1_1n1a5",
        kind: "AnchoredFree",
        ncbi_status: 139,
        ncbi_err: "",
        losat_err: "a one-hit ungapped alignment of length 0 among the alignments shown",
    },
    // Line DBID item pdbblank: the pdb blank chain `pdb|1ABC|`, whose lookup gives `pdb|1ABC|A`
    // first, leaves NCBI's scope an empty Bioseq handle, after which blast_formatter's GenBank
    // loader asks NCBI's servers for the id (a GetRecords request; here it fails, exit 255).
    RefusedRow {
        program: "blast_formatter",
        name: "kb12i_pv4_0",
        kind: "NotCovered",
        ncbi_status: 255,
        ncbi_err: "GetRecords(pdb|1ABC| )",
        losat_err: "for which NCBI BLAST+ then asks NCBI's servers",
    },
];

/// The row of `REFUSED_ROWS` for `name` of `program`.
fn refused_row(program: &str, name: &str) -> &'static RefusedRow {
    REFUSED_ROWS
        .iter()
        .find(|row| row.program == program && row.name == name)
        .unwrap_or_else(|| panic!("{program} {name}: refused/ without a row of REFUSED_ROWS"))
}

impl RefusedRow {
    /// The beginning (after `Error: `) and a text of LOSAT's message of a refusal of the row's
    /// kind (blast_formatter's `refusals::Refusal::reason`, the database reader's refusal of a
    /// sequence header, `ParsedHeader`, the report's `SortColumnRefusal`, the query-anchored
    /// merge's refusals of a query row of the other molecule, `MergeQueryRow`, of a subject found
    /// of the other molecule, `MergeFoundSubject`, and of a PSSM query of the molecule other,
    /// `MergePssmOther`, and BLASTX's refusal of a section whose merge NCBI frees a segment in,
    /// `AnchoredFree`), which no message of another kind has.
    fn kind_words(&self) -> (&'static str, &'static str) {
        match self.kind {
            // `report::pairwise::unported_anchored_free`, the search's words.
            "AnchoredFree" => (
                "BLASTX -ungapped -window_size 0 with -outfmt 1 to 4: ",
                ", which LOSAT does not support",
            ),
            "Database" => (
                "the database '",
                "' of the BLAST archive cannot be opened here; NCBI BLAST+ then asks NCBI's servers",
            ),
            // A row where NCBI has no result (`report::tabular::row_stop_refusal`): its message
            // begins with the row's subject, in words of its own source.
            "FailedLookup" => ("", ", which is not supported by LOSAT's "),
            "FatalMessage" => (
                "a BLAST archive with a stored message of severity Fatal, ",
                " is not supported by LOSAT's ",
            ),
            "MergeQueryRow" => (
                "-outfmt 1 to 4 with a query id that names a ",
                " sequence is not supported by LOSAT where NCBI BLAST+ 2.17.0 cannot merge \
                 the query's alignments",
            ),
            "MergeFoundSubject" => (
                "-outfmt 1 to 4 with a subject whose Seq-id names a ",
                " query or database sequence is not supported by LOSAT where NCBI BLAST+ 2.17.0 \
                 cannot merge the query's alignments",
            ),
            "MergePssmOther" => (
                "-outfmt 1 to 4 with a PSSM query of the molecule other is not supported by \
                 LOSAT's BLAST_FORMATTER",
                " where NCBI BLAST+ 2.17.0 cannot merge the query's alignments",
            ),
            "NotInDatabase" => (
                "the Seq-id '",
                "' of the BLAST archive is not in the database '",
            ),
            "OutputFormat" => ("output format ", " (it writes "),
            "NotCovered" => ("the ", " not supported by LOSAT's "),
            "ParsedHeader" => (
                "database sequence ",
                "; this is not supported by LOSAT's ",
            ),
            "Prefetch" => (
                "PRE_FETCH_SEQS_LIMIT=2147483647, with which NCBI BLAST+ ",
                " is not supported by LOSAT's ",
            ),
            "SeqLocQuery" => (
                "output format 11 of a BLAST archive whose queries are a list of sequence \
                 locations (seq-loc-list), ",
                " is not supported by LOSAT's ",
            ),
            "SortColumn" => (
                "-sorthits: the ",
                ", where NCBI BLAST+ 2.17.0 writes spaces without end",
            ),
            "Undecided" => (
                "a BLAST archive on which NCBI BLAST+ has no defined result (",
                ") is not supported by LOSAT's ",
            ),
            "UnreadArchive" => (
                "a BLAST archive in a form that LOSAT does not read",
                " is not supported by LOSAT's ",
            ),
            "Unwritable" => ("output format ", " of a BLAST archive with "),
            kind => panic!("{} {}: no words of the kind {kind}", self.program, self.name),
        }
    }

    /// Whether NCBI's frozen record of the row in `dir`, LOSAT's standard output `out` (NCBI's in
    /// LOSAT's words up to the refused site) and LOSAT's message `err` are those of the refusal:
    /// LOSAT's message is from its line of `Error: ` on, and the lines before it are the first
    /// lines of NCBI's standard error, those NCBI writes before the refusal's place. A row whose
    /// NCBI run has no end (`WITHOUT_END`) has no record: its message has nothing before it.
    fn fits(&self, dir: &Path, out: &[u8], err: &[u8]) -> bool {
        let record = |extension: &str| dir.join("ncbi").join(format!("{}.{extension}", self.name));
        let err = String::from_utf8_lossy(err);
        let (start, words) = self.kind_words();
        let at = match err.starts_with("Error: ") {
            true => Some(0),
            false => err.find("\nError: ").map(|at| at + 1),
        };
        let Some((before, message)) = at.map(|at| err.split_at(at)) else {
            return false;
        };
        let message_fits = message
            .strip_prefix("Error: ")
            .is_some_and(|text| text.starts_with(start) && text.contains(words))
            && message.contains(self.losat_err);
        if self.ncbi_status == WITHOUT_END {
            return message_fits
                && before.is_empty()
                && ["out", "err", "rc"]
                    .iter()
                    .all(|extension| !record(extension).exists());
        }
        let ncbi = |extension: &str| fs::read(record(extension)).unwrap();
        let status: i32 = String::from_utf8(ncbi("rc"))
            .unwrap()
            .trim()
            .parse()
            .unwrap();
        let ncbi_err = String::from_utf8_lossy(&ncbi("err")).into_owned();
        status == self.ncbi_status
            && begins(&map_output_with_files(&ncbi("out")), out)
            && ncbi_err.contains(self.ncbi_err)
            && ncbi_err.starts_with(before)
            && message_fits
    }
}

#[test]
fn every_refused_row_names_its_refusal_and_ncbi_s_record_fits_it() {
    for program in [
        "dustmasker",
        "segmasker",
        "windowmasker",
        "convert2blastmask",
        "blast_formatter",
    ] {
        let Ok(entries) = fs::read_dir(fixtures(program).join("refused")) else {
            continue;
        };
        let refused = fixtures(program).join("refused");
        for entry in entries {
            let file = entry.unwrap().file_name().to_string_lossy().into_owned();
            let Some(name) = file.strip_suffix(".err") else {
                let name = file
                    .strip_suffix(".out")
                    .expect("refused/<name>.err or refused/<name>.out");
                assert!(
                    refused.join(format!("{name}.err")).is_file(),
                    "{program} {name}: refused/{file} without its message"
                );
                continue;
            };
            let err = fs::read(refused.join(&file)).unwrap();
            let out = fs::read(refused.join(format!("{name}.out"))).unwrap_or_default();
            let out = map_sections(&out, with_losat_command);
            let row = refused_row(program, name);
            assert!(row.fits(&fixtures(program), &out, &err), "{program} {name}");
        }
    }
    for row in REFUSED_ROWS {
        assert!(
            fixtures(row.program)
                .join("refused")
                .join(format!("{}.err", row.name))
                .is_file(),
            "{} {}: a row of REFUSED_ROWS without its refused/ file",
            row.program,
            row.name
        );
    }
}

/// Whether `case` of `program` runs on this platform: a row that writes its output to a device
/// file runs where the file is, `/dev/full` on Linux, `/dev/null` on Unix (`-logfile /dev/null`
/// means no log file on every platform: NCBI's `SetLogFile` compares the name,
/// corelib/ncbidiag.cpp:7594); a `counts_directory` row runs on Unix; a row whose list NCBI reads
/// here otherwise than on Linux (`list_read_otherwise_than_on_linux`) does not run.
fn runs_here(program: &str, case: &Case) -> bool {
    if counts_directory(program, case) && !cfg!(unix) {
        return false;
    }
    if list_read_otherwise_than_on_linux(program, case) {
        return false;
    }
    let out = case
        .words
        .iter()
        .position(|word| word == "-out")
        .and_then(|at| case.words.get(at + 1))
        .map(String::as_str);
    // A table, not a `match` or an `if` chain: the `cfg!` are constants, which clippy would read
    // as `matches!` (Windows) or as an `if` that is always true (Unix).
    let devices = [
        ("/dev/full", cfg!(target_os = "linux")),
        ("/dev/null", cfg!(unix)),
    ];
    devices
        .iter()
        .find(|(device, _)| out == Some(*device))
        .is_none_or(|&(_, here)| here)
}

/// The rows of `program` that run here (`runs_here`).
fn cases_here(program: &str) -> Vec<Case> {
    cases(program)
        .into_iter()
        .filter(|case| runs_here(program, case))
        .collect()
}

/// `rows`, the rows that differ, each with what LOSAT and NCBI wrote (the start of each stream),
/// for the message of a failed test.
fn describe(rows: &[(String, Streams, Streams)]) -> String {
    let start = |bytes: &[u8]| {
        let text = String::from_utf8_lossy(bytes);
        text.chars().take(600).collect::<String>()
    };
    let mut text = String::new();
    for (name, got, want) in rows {
        text.push_str(&format!(
            "\n--- {name}: LOSAT status {}, NCBI {}\nLOSAT stdout: {:?}\nNCBI stdout:  {:?}\n\
             LOSAT stderr: {:?}\nNCBI stderr:  {:?}\n",
            got.2,
            want.2,
            start(&got.0),
            start(&want.0),
            start(&got.1),
            start(&want.1),
        ));
    }
    text
}

/// The rows of `program`'s table whose run differs from NCBI's.
fn rows_that_differ(program: &str) -> Vec<String> {
    let mut differ = Vec::new();
    for case in cases_here(program) {
        let (got, want) = (run(program, &case), expected(program, &case));
        if got != want {
            differ.push((case.name.clone(), got, want));
        }
    }
    if !differ.is_empty() {
        eprintln!("{}", describe(&differ));
    }
    differ.into_iter().map(|(name, _, _)| name).collect()
}

#[test]
fn dustmasker_gives_ncbis_bytes() {
    let differ = rows_that_differ("dustmasker");
    assert!(differ.is_empty(), "rows that differ from NCBI: {differ:?}");
}

#[test]
fn segmasker_gives_ncbis_bytes() {
    let differ = rows_that_differ("segmasker");
    assert!(differ.is_empty(), "rows that differ from NCBI: {differ:?}");
}

#[test]
fn windowmasker_gives_ncbis_bytes() {
    let differ = rows_that_differ("windowmasker");
    assert!(differ.is_empty(), "rows that differ from NCBI: {differ:?}");
}

#[test]
fn windowmasker_empty_genome_reports_code_instead_of_blank_error() {
    let expected_err = concat!(
        "computing the genome length\n",
        "Error: empty genome\n",
        "Error: (106.16) Application's execution failed: empty genome\n",
    );
    // Run the exact reported command in an empty directory: `losat windowmasker -mk_counts
    // -fa_list true -in list.txt -out c.counts` (rc 3).
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("windowmasker-empty-genome-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .args([
            "windowmasker",
            "-mk_counts",
            "-fa_list",
            "true",
            "-in",
            "list.txt",
            "-out",
            "c.counts",
        ])
        .current_dir(&dir)
        .output()
        .unwrap();
    let _ = fs::remove_dir_all(&dir);
    assert_eq!(output.status.code(), Some(3));
    assert!(output.stdout.is_empty());
    let stderr = String::from_utf8(output.stderr).unwrap();
    assert_eq!(stderr, expected_err);
    assert!(!stderr.contains("Error: \n"));
    assert!(!stderr.contains("Application's execution failed: \n"));

    // Frozen NCBI 2.17.0 empty-genome rows map to the exact same non-blank stderr.
    let rows = cases("windowmasker");
    for name in ["k_falist_missing", "k_emptyfile", "k_ids_none"] {
        let case = rows.iter().find(|c| c.name == name).expect(name);
        let got = run("windowmasker", case);
        let want = expected("windowmasker", case);
        assert_eq!(got, want, "{name}");
        assert_eq!(String::from_utf8(got.1).unwrap(), expected_err, "{name}");
    }
}

/// A FASTA input whose gap lines quote NCBI's class names in their modifiers (a value of
/// `gap-type` and of `linkage-evidence`, and a modifier's name).
pub(crate) const GAP_MODIFIER_FASTA: &str = concat!(
    ">q\nACGTACGTACGTACGTACGTACGT\n>?5 [gap-type=CFastaReader: x]\n",
    ">?5 [gap-type=centromere] [linkage-evidence=CObjectOStream: z] [CFastaReader: y=1]\n",
    "ACGTACGTACGTACGTACGT\n",
);

/// NCBI BLAST+ 2.17.0's reader warnings for [`GAP_MODIFIER_FASTA`] (windowmasker and makembindex,
/// local oracle, 2026-12-05): three quote the input's value or name; the last is the reader's own.
pub(crate) const NCBI_GAP_MODIFIER_WARNINGS: &str = concat!(
    "Unknown gap-type: CFastaReader: x\n",
    "Unknown gap modifier name(s): CFastaReader: y\n",
    "Unknown linkage-evidence: CObjectOStream: z\n",
    "CFastaReader: Gap mods are ignored because gaps are becoming N's or X's in this case.\n",
);

/// The gap modifier's value or name that a reader's warning quotes stays as the input has it;
/// the reader's own text is LOSAT's (NCBI 2.17.0's `windowmasker -ustat
/// ../winmask/counts/dm2L_u9.binary -in g.fa -outfmt fasta` on [`GAP_MODIFIER_FASTA`]).
#[test]
fn windowmasker_keeps_the_gap_modifier_a_warning_quotes() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("windowmasker-gap-modifiers-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("g.fa"), GAP_MODIFIER_FASTA).unwrap();
    let counts = fixtures("windowmasker").join("../winmask/counts/dm2L_u9.binary");
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .args(["windowmasker", "-ustat"])
        .arg(&counts)
        .args(["-in", "g.fa", "-outfmt", "fasta"])
        .current_dir(&dir)
        .output()
        .unwrap();
    let _ = fs::remove_dir_all(&dir);
    assert_eq!(output.status.code(), Some(0));
    assert_eq!(
        String::from_utf8(output.stdout).unwrap(),
        ">q\nACGTACGTACGTACGTACGTACGTNNNNNNNNNNACGTACGTACGTACGTACGT\n"
    );
    let stderr = String::from_utf8(output.stderr).unwrap();
    // NCBI's text in LOSAT's words.
    assert_eq!(
        stderr,
        losat::wording::losat_text(NCBI_GAP_MODIFIER_WARNINGS)
    );
    let quoted = NCBI_GAP_MODIFIER_WARNINGS.split_inclusive('\n').take(3);
    assert!(stderr.starts_with(&quoted.collect::<String>()), "{stderr}");
}

/// The rows of `EMPTY_ID_ROWS` are what the table says: each row is NCBI's crash (exit status 139,
/// no output) after the error of its first such line, the one `bad id` error of a row of one line;
/// and each row is its near row with only its list changed, the list of the near row with the lines
/// of the rows whose errors it takes, in order, one line each.
#[test]
fn the_empty_id_rows_are_ncbis_crash_and_near_input() {
    let rows = cases("windowmasker");
    let row = |name: &str| rows.iter().find(|case| case.name == name).expect(name);
    let list = |case: &Case| {
        let at = case
            .words
            .iter()
            .position(|word| word == "-ids" || word == "-exclude_ids");
        let name = &case.words[at.expect("an id list") + 1];
        let text = fs::read_to_string(fixtures("windowmasker").join(name)).unwrap();
        text.lines().map(str::to_string).collect::<Vec<_>>()
    };
    // The lines of `case`'s list that are not those of `near`'s, which keeps them in order.
    let added = |case: &Case, near: &Case| {
        let (lines, kept) = (list(case), list(near));
        let mut next = kept.iter().peekable();
        let added: Vec<String> = lines
            .into_iter()
            .filter(|line| next.next_if(|kept| *kept == line).is_none())
            .collect();
        assert!(
            next.peek().is_none(),
            "{}: lines of {} missing",
            case.name,
            near.name
        );
        added
    };
    for (name, near, posts) in EMPTY_ID_ROWS {
        let (case, near) = (row(name), row(near));
        let changed: Vec<_> = case
            .words
            .iter()
            .zip(&near.words)
            .filter(|(a, b)| a != b)
            .collect();
        assert!(
            case.words.len() == near.words.len() && changed.len() == 1,
            "{name}"
        );
        let lines: Vec<String> = posts
            .iter()
            .flat_map(|&post| {
                let post = row(post);
                let &(_, near_of_post, _) = empty_id_row("windowmasker", &post.name).unwrap();
                added(post, row(near_of_post))
            })
            .collect();
        assert_eq!(added(case, near), lines, "{name}");
        assert_eq!(lines.len(), posts.len(), "{name}");
        // NCBI's own run: its crash after the error of the first such line.
        let (out, err, status) = expected_row("windowmasker", name);
        assert_eq!((out.len(), status), (0, 139), "{name}");
        assert_eq!(err, expected_row("windowmasker", posts[0]).1, "{name}");
        if *posts == [name] {
            let err = String::from_utf8(err).unwrap();
            assert_eq!(err.lines().count(), 1, "{name}");
            assert!(
                err.starts_with("Error: Id list: bad id: ") && err.ends_with(": ignoring\n"),
                "{name}: {err}"
            );
        }
    }
}

/// Where the query Bioseq-set of the archive text `text` (without white space) holds its
/// top-level entries (inside `queries bioseq-set { seq-set { .. } }`), and those entries.
fn query_entries(text: &str) -> (std::ops::Range<usize>, Vec<&str>) {
    let head = "queriesbioseq-set{seq-set{";
    let start = text.find(head).expect("a query Bioseq-set") + head.len();
    let (mut depth, mut quoted, mut from) = (0usize, false, start);
    let mut entries = Vec::new();
    for (at, c) in text[start..].char_indices() {
        let at = start + at;
        match c {
            '"' => quoted = !quoted,
            _ if quoted => {}
            '{' => depth += 1,
            '}' if depth == 0 => {
                entries.push(&text[from..at]);
                return (start..at, entries);
            }
            '}' => depth -= 1,
            ',' if depth == 0 => {
                entries.push(&text[from..at]);
                from = at + 1;
            }
            _ => {}
        }
    }
    panic!("a query Bioseq-set without its end");
}

/// The queries that the masks of the archive text `text` (without white space) name, a query
/// each time the id changes from one mask to the next (as NCBI's `GetMasks` counts them).
fn mask_queries(text: &str) -> Vec<&str> {
    let Some(start) = text.find("masks{") else {
        return Vec::new();
    };
    let section = &text[start..];
    let section = &section[..section.find("},ka-blocks{").expect("the masks' end")];
    let mut queries: Vec<&str> = Vec::new();
    for (at, _) in section.match_indices("str\"") {
        let id = &section[at + 4..];
        let id = &id[..id.find('"').unwrap()];
        if queries.last() != Some(&id) {
            queries.push(id);
        }
    }
    queries
}

/// The rows of `NESTED_QUERY_ROWS` (approved exception 41) and `NESTED_MASKED_ROWS`: each is its
/// flat row with the archive whose queries are in one set, NCBI's own run of it is its crash, and
/// NCBI completes the flat row.
#[test]
fn the_nested_query_rows_are_ncbis_crash_and_the_flat_rows() {
    let program = "blast_formatter";
    let dir = fixtures(program);
    let squeezed = |file: &str| -> String {
        fs::read_to_string(dir.join(file))
            .unwrap()
            .split_whitespace()
            .collect()
    };
    // Each nested archive is its flat archive with the flat one's two top-level entries (its two
    // queries, `seq { .. }`) in one `set { seq-set { .. } }` (in `in/nest_title_db.asn`, a set
    // with the title "query pair"): one top-level entry, two Bioseqs. Each entry: the nested
    // archive, its flat archive and the descriptors of the set (white space removed).
    let shapes = [
        ("in/nest_db.asn", "in/db.asn", ""),
        (
            "in/nest_title_db.asn",
            "in/db.asn",
            "descr{title\"querypair\"},",
        ),
        ("in/nest_mask_n.asn", "in/mask_n.asn", ""),
        ("in/nest_mask_n2.asn", "in/mask_n2.asn", ""),
    ];
    let mut masks = Vec::new();
    for (nested, flat, descr) in shapes {
        let (nested_text, flat_text) = (squeezed(nested), squeezed(flat));
        let (at, entries) = query_entries(&flat_text);
        assert!(
            entries.len() == 2 && entries.iter().all(|entry| entry.starts_with("seq{")),
            "{flat}: {entries:?}"
        );
        let wrapped = format!(
            "{}set{{{descr}seq-set{{{}}}}}{}",
            &flat_text[..at.start],
            &flat_text[at.clone()],
            &flat_text[at.end..]
        );
        assert!(
            nested_text == wrapped,
            "{nested}: not {flat} with its queries in one set"
        );
        assert_eq!(query_entries(&nested_text).1.len(), 1, "{nested}");
        masks.push(mask_queries(&flat_text).len());
    }
    // `in/db.asn` has no masks (0 <= 1) and `in/mask_n.asn` masks only one query (1 <= 1), both
    // within exception 41; the masks of `in/mask_n2.asn` name its two queries (2 > 1), more than
    // the one top-level entry of `in/nest_mask_n2.asn`.
    assert_eq!(masks, [0, 0, 1, 2]);
    let rows = cases(program);
    let row = |name: &str| rows.iter().find(|case| case.name == name).expect(name);
    // The words of `case` without its archive, and the archive.
    let archive = |case: &Case| {
        let mut words = case.words.clone();
        let at = words.iter().position(|word| word == "-archive");
        let file = words.remove(at.expect("-archive") + 1);
        assert!(
            case.stdin.is_none() && case.variables.is_empty(),
            "{}",
            case.name
        );
        (words, file)
    };
    for &(name, flat) in NESTED_QUERY_ROWS.iter().chain(&NESTED_MASKED_ROWS) {
        let ((words, file), (flat_words, flat_file)) = (archive(row(name)), archive(row(flat)));
        assert_eq!(words, flat_words, "{name}");
        assert!(
            shapes
                .iter()
                .any(|&(nested, flat, _)| (nested, flat) == (file.as_str(), flat_file.as_str())),
            "{name}: {file} is not {flat_file} nested"
        );
        // NCBI's own run: its crash before it writes a byte (an `-out` file that it opened stays
        // empty).
        let ncbi = |extension: &str| {
            fs::read_to_string(dir.join("ncbi").join(format!("{name}.{extension}"))).unwrap()
        };
        assert_eq!(ncbi("rc").trim(), "139", "{name}");
        let out = ncbi("out");
        assert!(
            out.split('\n')
                .all(|line| line.is_empty() || (line.starts_with("@OUT@/") && line.ends_with(" 0"))),
            "{name}: {out:?}"
        );
        // NCBI completes the flat row.
        assert_eq!(expected_row(program, flat).2, 0, "{flat}");
    }
}

/// The rows of `TRUE_LENGTH_ROWS` (approved exception 40, `PD-LOSAT-NCBI-DEFECTS #2066`), run
/// with the prefetch off: NCBI's record of each writes the subject's length as its `int`, -1, in
/// the named line and nowhere else, while NCBI's table of the same archive writes the true length,
/// 4294967295, for the subject's first HSP (`slen` of `of6_sh_tn_d1_nopf`, line 3; its later HSPs
/// get the length of the sequence map the first row made, 400); LOSAT writes NCBI's bytes with
/// that length true, in the XML and the JSON report alike, for a nucleotide and a protein subject.
#[test]
fn the_true_length_rows_are_ncbis_bytes_with_the_hit_length_true() {
    let program = "blast_formatter";
    let dir = fixtures(program);
    let table = fs::read_to_string(dir.join("ncbi").join("of6_sh_tn_d1_nopf.out")).unwrap();
    assert!(
        table
            .lines()
            .any(|row| row.split('\t').nth(1) == Some("s1") && row.ends_with("\t4294967295")),
        "of6_sh_tn_d1_nopf: {table}"
    );
    let rows = cases(program);
    let mut differ = Vec::new();
    for &(name, line, ncbi, _) in &TRUE_LENGTH_ROWS {
        let case = rows.iter().find(|case| case.name == name).expect(name);
        assert!(
            case.variables
                .iter()
                .any(|(variable, value)| variable == "PRE_FETCH_SEQS_LIMIT" && value == "0"),
            "{name}: the prefetch is on"
        );
        let record = fs::read_to_string(dir.join("ncbi").join(format!("{name}.out"))).unwrap();
        let at: Vec<usize> = record
            .split('\n')
            .enumerate()
            .filter(|(_, text)| *text == ncbi)
            .map(|(at, _)| at + 1)
            .collect();
        assert_eq!(at, [line], "{name}: NCBI's lines of the -1 length");
        let (got, want) = (run(program, case), expected(program, case));
        if got != want {
            // The first line of the standard output that differs, LOSAT's then the expected.
            let (got_out, want_out) = (
                String::from_utf8_lossy(&got.0),
                String::from_utf8_lossy(&want.0),
            );
            let first = got_out
                .split('\n')
                .zip(want_out.split('\n'))
                .enumerate()
                .find(|(_, (a, b))| a != b)
                .map(|(at, (a, b))| format!("line {}: {a:?}, expected {b:?}", at + 1));
            differ.push(format!(
                "{name}: status {} (expected {}), standard error {:?}, {}",
                got.2,
                want.2,
                String::from_utf8_lossy(&got.1),
                first.unwrap_or_else(|| "standard output of another length".to_string())
            ));
        }
    }
    assert!(differ.is_empty(), "{differ:#?}");
}

#[test]
fn convert2blastmask_gives_ncbis_bytes() {
    let differ = rows_that_differ("convert2blastmask");
    assert!(differ.is_empty(), "rows that differ from NCBI: {differ:?}");
}

/// dustmasker's `maskinfo_*` object on a standard output that is `/dev/full` (line WW item WW4f,
/// R2 part N, probe 4, 2026-11-29: NCBI BLAST+ 2.17.0 dustmasker 1.0.0, the official build, on ws,
/// `WW/ww4f/logs/r2n/p4/dustmasker.ncbi-stdout.jsonl`): an object that NCBI's buffer of the
/// standard output still holds at the serial stream's `Close` (ASN.1 binary up to 4,095 bytes,
/// ASN.1 text up to 4,096) gets the four posts of its failed flush and exit status 0, where LOSAT
/// ends with "BLAST failed to write output", exit status 6 (`failed_write_end`: RGCUT-1); one byte
/// more fails a write before the `Close` and NCBI aborts: LOSAT's refusal. The inputs are the
/// probe's (`in/stdout_full_*.fa`, 49 and 19 records, `-parse_seqids`).
#[cfg(target_os = "linux")]
#[test]
fn dustmasker_maskinfo_on_a_full_standard_output_gives_ncbis_results() {
    for (input, outfmt, length, aborts) in [
        ("stdout_full_bin_4095.fa", "maskinfo_asn1_bin", 4095, false),
        ("stdout_full_bin_4096.fa", "maskinfo_asn1_bin", 4096, true),
        (
            "stdout_full_text_4096.fa",
            "maskinfo_asn1_text",
            4096,
            false,
        ),
        ("stdout_full_text_4097.fa", "maskinfo_asn1_text", 4097, true),
    ] {
        let case = Case {
            name: format!("stdout_full_{outfmt}_{length}"),
            words: [
                "-in",
                &format!("in/{input}"),
                "-parse_seqids",
                "-outfmt",
                outfmt,
            ]
            .map(str::to_string)
            .to_vec(),
            stdin: None,
            variables: Vec::new(),
        };
        let full = fs::OpenOptions::new()
            .write(true)
            .open("/dev/full")
            .unwrap();
        let output = command(Path::new(env!("CARGO_BIN_EXE_losat")), "dustmasker", &case)
            .stdout(Stdio::from(full))
            .stderr(Stdio::piped())
            .output()
            .unwrap();
        let expected = if aborts {
            (
                Some(1),
                format!(
                    "Error: a failed write of the -outfmt {outfmt} output (NCBI's serial stream \
                     reports it) is not supported by LOSAT's DUSTMASKER\n"
                ),
            )
        } else {
            // NCBI's posts, in LOSAT's words (as the rows of the table).
            let ncbi = format!(
                "Error: (802.5) CObjectOStream: error at byte {length}: stack is empty: \
                 cannot close output stream\n\
                 Error: (CIOException::eFlush) COStreamBuffer::Flush: failed\n\
                 Error: (CSerialException::eIoError) byte {length}: cannot close output \
                 stream\n\
                 Error: (802.4) Cannot close serializing output stream \
                 (CSerialException::eIoError) byte {length}: cannot close output stream\n"
            );
            (
                Some(6),
                String::from_utf8(losat::wording::losat_bytes(ncbi.as_bytes()).into_owned())
                    .unwrap()
                    + "BLAST failed to write output\n",
            )
        };
        assert_eq!(
            (
                output.status.code(),
                String::from_utf8(output.stderr).unwrap()
            ),
            expected,
            "{}",
            case.name
        );
    }
}

#[test]
fn blast_formatter_gives_ncbis_bytes() {
    let differ = rows_that_differ("blast_formatter");
    assert!(differ.is_empty(), "rows that differ from NCBI: {differ:?}");
}

/// The blast_formatter rows that NCBI refuses on Windows for the text mode of `-archive`
/// (`archive_refused_here`) are the rows of the table's binary archives (`*.asnb`): the text mode
/// cuts each of them inside its first object (`windows_text_mode_refuses`, which panics for a cut
/// that it does not model) and reads every other archive whole. Checked on every platform, so the
/// rows that the Windows run expects refused are known here too.
#[test]
fn the_binary_archive_rows_are_the_ones_ncbi_refuses_on_windows() {
    let mut refused = Vec::new();
    let mut binary = Vec::new();
    for case in cases("blast_formatter") {
        if case.words.iter().any(|word| word.ends_with(".asnb")) {
            binary.push(case.name.clone());
        }
        if archive("blast_formatter", &case)
            .is_some_and(|archive| windows_text_mode_refuses(&archive))
        {
            refused.push(case.name);
        }
    }
    assert!(!binary.is_empty(), "no row of a binary archive");
    assert_eq!(refused, binary);
}

/// blast_formatter's standard output on a full device and on a closed pipe: NCBI's runtime
/// aborts (`std::terminate` inside the serial stream's destructor, its post's flush of `cout`
/// through `cerr`'s tie: exit status 134 by SIGABRT, the runtime's report on the standard error,
/// no post; probes of line RG item F3, agent C6, 2026-11-23, NCBI BLAST+ 2.17.0, the official
/// Linux x64 release: every archive of the table with outfmt 8, 9 and 12; the tabular formats 6,
/// 7, 10 and 20 of `bn`, `batch`, `warn`, `bad1` and `ps`, line RG item T8b merge 3, 2026-11-28;
/// the structured formats 5, 15 and 16 of `db`, each run twice identical, line RG item F3
/// review R5a-1d, 2026-11-30).
#[cfg(target_os = "linux")]
#[test]
fn blast_formatter_standard_output_failure_aborts() {
    use std::os::unix::process::ExitStatusExt;
    let want: &[u8] = b"terminate called after throwing an instance of 'std::__ios_failure'\n  \
        what():  basic_ios::clear: iostream error\n";
    let dir = fixtures("blast_formatter");
    // The tabular formats too: their every write is made while a `CBlastTabularInfo` lives, whose
    // destructor flushes the failed stream again (probes of line RG item T8b, merge 3).
    for (archive, outfmt) in [
        ("db", "8"),
        ("db", "11"),
        ("bn", "12"),
        ("bn", "6"),
        ("batch", "7"),
        ("bn", "10"),
        ("batch", "20"),
        ("db", "5"),
        ("db", "15"),
        ("db", "16"),
    ] {
        let words = format!("{archive}.asn -outfmt {outfmt}");
        let case = Case {
            name: "standard_output_failure".to_string(),
            words: vec![
                "-archive".to_string(),
                dir.join("in")
                    .join(format!("{archive}.asn"))
                    .display()
                    .to_string(),
                "-outfmt".to_string(),
                outfmt.to_string(),
            ],
            stdin: None,
            // The run is out of the fixtures: the archive's database `in/db/s3` from `BLASTDB`.
            variables: vec![("BLASTDB".to_string(), dir.display().to_string())],
        };
        let binary = Path::new(env!("CARGO_BIN_EXE_losat"));
        let full = fs::OpenOptions::new()
            .write(true)
            .open("/dev/full")
            .unwrap();
        for (what, stdout) in [
            ("/dev/full", Stdio::from(full)),
            ("a closed pipe", crate::closed_pipe::closed_pipe()),
        ] {
            // Out of the fixtures, where an abort may leave a core file.
            let output = command(binary, "blast_formatter", &case)
                .current_dir(env!("CARGO_TARGET_TMPDIR"))
                .stdout(stdout)
                .stderr(Stdio::piped())
                .output()
                .unwrap();
            assert_eq!(
                (output.status.signal(), output.stderr.as_slice()),
                (Some(6), losat::wording::losat_bytes(want).as_ref()),
                "{words} on {what}: {:?}",
                String::from_utf8_lossy(&output.stderr)
            );
        }
    }
}

/// blast_formatter's `-out /dev/full` on structured formats 5, 15, 16: NCBI BLAST+ 2.17.0 exits
/// with status 6 (`BLAST failed to write output`) after the writer's caught-exception post
/// (probes S5b.085 to S5b.087 of line RG item F3, the official Linux x64 release); LOSAT writes
/// NCBI's error text in LOSAT's words (`losat::wording`, as the frozen rows above).
#[cfg(target_os = "linux")]
#[test]
fn blast_formatter_structured_out_dev_full_matches_ncbi() {
    let binary = Path::new(env!("CARGO_BIN_EXE_losat"));
    let cases: [(&str, &[u8]); 3] = [
        (
            "5",
            b"Error: Failed s_BlastXMLAddIteration Q(0/1\nBLAST failed to write output\n",
        ),
        (
            "15",
            b"Error: (802.4) [Cannot close serializing output stream] Exception: basic_ios::clear: iostream error\nBLAST failed to write output\n",
        ),
        (
            "16",
            b"Error: (802.4) [Cannot close serializing output stream] Exception: basic_ios::clear: iostream error\nError: (802.4) [Cannot close serializing output stream] Exception: basic_ios::clear: iostream error\nError: XML format failed\nBLAST failed to write output\n",
        ),
    ];
    for (outfmt, want_err) in cases {
        let case = Case {
            name: format!("of{outfmt}_dev_full"),
            words: vec![
                "-archive".into(),
                "in/db.asn".into(),
                "-outfmt".into(),
                outfmt.into(),
                "-out".into(),
                "/dev/full".into(),
            ],
            stdin: None,
            variables: Vec::new(),
        };
        let output = command(binary, "blast_formatter", &case).output().unwrap();
        assert_eq!(output.status.code(), Some(6), "outfmt {outfmt}");
        assert!(output.stdout.is_empty(), "outfmt {outfmt}");
        assert_eq!(
            output.stderr.as_slice(),
            losat::wording::losat_bytes(want_err).as_ref(),
            "outfmt {outfmt}: {:?}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
}

/// blast_formatter where a stream of NCBI's fails: the rows of `tests/blast_formatter/streams.tsv`
/// give NCBI's exit status, standard output and error (in LOSAT's words) and the file of `-out`.
/// The file under a size limit fails where NCBI's buffer meets the limit (the pieces of the
/// serial stream's tokens: a Seq-annot's of `-outfmt 8`, the Blast4-archive's of `-outfmt 11`,
/// whose failed `Close` ends the run or, where only its flush fails, posts and goes on); a
/// standard error that failed before standard output flushes no tie,
/// so the failure ends the run as on a file, where a good one's tie aborts it
/// (`blast_formatter_standard_output_failure_aborts`). In the tabular formats every failed write
/// aborts (`std::terminate`: a `CBlastTabularInfo`'s destructor flushes the failed stream again),
/// `-out` and a failed standard error too; with `-logfile` the runtime's text goes to the standard
/// error, the posts to the file. SAM's records are written after each object's formatter ends,
/// unreported: the next formatter's start finds the stream bad (an archive of three objects; on
/// standard output its post's tie aborts). `-outfmt 12` at a value that is not a number or
/// infinite: the throw's flush fails unseen, then the 802.5 post and, on a file, the 802.4 of the
/// stream's `Close`; on standard output the post's flush aborts. Where NCBI's run ends with exit
/// status 0 although a write failed (a row's `write-failure`: SAM's unreported records, the end of
/// an archive held in NCBI's buffer), LOSAT's ends with exit status 6 (Owner decision RGCUT-1,
/// 2026-12-04). Needs `/dev/full`, `sh` and `prlimit`.
#[cfg(target_os = "linux")]
#[test]
fn blast_formatter_failed_streams_give_ncbis_results() {
    use std::os::unix::process::ExitStatusExt;
    let dir = fixtures("blast_formatter");
    let table = fs::read_to_string(dir.join("streams.tsv")).unwrap();
    let full = || {
        fs::OpenOptions::new()
            .write(true)
            .open("/dev/full")
            .unwrap()
    };
    let mut checked = 0;
    for row in table.lines().filter(|line| !line.starts_with('#')) {
        // A 6th column `write-failure`: NCBI's run ends with exit status 0 although the write of its
        // report failed (SAM's records, whose writer drops its write errors; the end of a report
        // held in NCBI's buffer to the exit); LOSAT's ends with exit status 6 and "BLAST failed to
        // write output" after NCBI's standard error (`cli::NativeError::write_failure`, Owner
        // decision RGCUT-1, 2026-12-04), the bytes that reached the device still NCBI's.
        let (name, stdout, stderr, limit, arguments, write_failure) =
            match row.split('\t').collect::<Vec<_>>()[..] {
                [name, stdout, stderr, limit, arguments] => {
                    (name, stdout, stderr, limit, arguments, false)
                }
                [name, stdout, stderr, limit, arguments, "write-failure"] => {
                    (name, stdout, stderr, limit, arguments, true)
                }
                _ => panic!("row {row:?}"),
            };
        let out = Path::new(env!("CARGO_TARGET_TMPDIR"))
            .join(format!("bf-streams-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&out);
        fs::create_dir_all(&out).unwrap();
        let (words, _) = shell_words(&arguments.replace(OUT, &out.to_string_lossy()));
        let case = Case {
            name: name.to_string(),
            words,
            stdin: None,
            variables: Vec::new(),
        };
        let plain = command(
            Path::new(env!("CARGO_BIN_EXE_losat")),
            "blast_formatter",
            &case,
        );
        // Each row in the fixtures directory, where an abort must leave no core (RLIMIT_CORE of 1
        // byte: core(5) pipes a core to a `|` core_pattern at a limit of 0 too, never at 1; `ulimit -c`
        // counts 512-byte blocks), under its size limit (`-`: none).
        let mut run = Command::new("sh");
        run.arg("-c")
            .arg(
                r#"trap '' XFSZ; l=$1; shift; [ "$l" = - ] && exec prlimit --core=1 -- "$@"; exec prlimit --core=1 --fsize="$l" -- "$@""#,
            )
            .arg("sh")
            .arg(limit)
            .arg(plain.get_program())
            .args(plain.get_args())
            .current_dir(plain.get_current_dir().unwrap())
            .stdin(Stdio::null());
        for (variable, value) in plain.get_envs() {
            match value {
                Some(value) => run.env(variable, value),
                None => run.env_remove(variable),
            };
        }
        match stdout {
            "piped" => run.stdout(Stdio::piped()),
            "full" => run.stdout(full()),
            "closed" => run.stdout(crate::closed_pipe::closed_pipe()),
            other => panic!("{name}: standard output {other}"),
        };
        match stderr {
            "piped" => run.stderr(Stdio::piped()),
            "full" => run.stderr(full()),
            other => panic!("{name}: standard error {other}"),
        };
        let output = run.output().unwrap();
        let ncbi =
            |extension: &str| fs::read(dir.join("streams").join(format!("{name}.{extension}")));
        let mut status: i32 = String::from_utf8(ncbi("rc").unwrap())
            .unwrap()
            .trim()
            .parse()
            .unwrap();
        if write_failure {
            assert_eq!(
                status, 0,
                "{name}: write-failure on NCBI's exit status {status}"
            );
            status = 6;
        }
        // A negative status is the signal that ended NCBI's run (SIGABRT of `std::terminate`).
        let ended = output
            .status
            .code()
            .or_else(|| output.status.signal().map(|signal| -signal));
        assert_eq!(ended, Some(status), "{name}: exit status");
        if stdout == "piped" {
            let want = losat::wording::losat_output_bytes(&ncbi("out").unwrap()).into_owned();
            assert_eq!(output.stdout, want, "{name}: standard output");
        }
        if stderr == "piped" {
            let mut want = losat::wording::losat_output_bytes(&ncbi("err").unwrap()).into_owned();
            if write_failure {
                want.extend_from_slice(b"BLAST failed to write output\n");
            }
            // An instrumented build's profile is a file too, which the row's size limit stops
            // (`llvm_profile`).
            let got = crate::llvm_profile::without_profile_errors(&output.stderr);
            assert_eq!(
                String::from_utf8_lossy(&got),
                String::from_utf8_lossy(&want),
                "{name}: standard error"
            );
        }
        // NCBI's file of `-out` in LOSAT's words (an archive's `ident`, exception 14), cut where
        // the row's size limit cut NCBI's.
        let file = fs::read(out.join("o.txt")).ok();
        let want = ncbi("o.txt").ok().map(|bytes| {
            let mut mapped = losat::wording::losat_output_bytes(&bytes).into_owned();
            if let Ok(limit) = limit.parse::<usize>() {
                mapped.truncate(limit);
            }
            mapped
        });
        assert_eq!(file, want, "{name}: the file of -out");
        fs::remove_dir_all(&out).unwrap();
        checked += 1;
    }
    assert_eq!(checked, 29);
}

// `run_dustmasker`, `run_segmasker`, `run_windowmasker`, `run_convert2blastmask` and
// `run_blast_formatter` run NCBI's application start as the command line does
// (`ncbi_app::run_with`, line RG item E1w-2): the rows of `-logfile`,
// `-conffile` and `-dryrun` give the command line's bytes through the library too. `-xmlhelp`,
// whose XML only the command line writes, is refused (line RG DECISIONS E2x-1). The example ends
// every failure with exit status 1. The rows of `program`'s table whose run through the library
// differs.
fn rows_that_differ_through_the_library(program: &str, refusal_name: &str) -> Vec<String> {
    let example = example_binary("library_command_line");
    let mut differ = Vec::new();
    let mut started = 0;
    let xmlhelp_refused: Streams = (
        Vec::new(),
        format!(
            "Error: the option -xmlhelp runs on the command line of \
             LOSAT's {refusal_name} only: the library API and the Web engine do not write \
             NCBI's XML description of the arguments\n"
        )
        .into_bytes(),
        1,
    );
    // `-xmlhelp` alone, also where the table has no row of it (blast_formatter's XML is not
    // NCBI's bytes: it lists no `-rid`).
    let xmlhelp = Case {
        name: "xmlhelp_through_the_library".to_string(),
        words: vec!["-xmlhelp".to_string()],
        stdin: None,
        variables: Vec::new(),
    };
    let got = run_binary(&example, program, &xmlhelp);
    if got != xmlhelp_refused {
        differ.push((xmlhelp.name.clone(), got, xmlhelp_refused.clone()));
    }
    for case in cases_here(program) {
        let (out, err, status) = run_binary(&example, program, &case);
        let help = case
            .words
            .iter()
            .find(|given| matches!(given.as_str(), "-h" | "-help" | "-help-full" | "-xmlhelp"));
        let expected = if help.is_some_and(|given| given == "-xmlhelp") {
            xmlhelp_refused.clone()
        } else {
            if ["-conffile", "-dryrun"].into_iter().any(|word| {
                case.words
                    .iter()
                    .any(|given| given == word || given.starts_with(&format!("{word}=")))
            }) {
                started += 1;
            }
            let (out, err, status) = expected(program, &case);
            (
                map_sections(&out, without_command_lines),
                err,
                i32::from(status != 0),
            )
        };
        let got = (out, err, status);
        if got != expected {
            differ.push((case.name.clone(), got, expected));
        }
    }
    assert!(started > 0, "{program}: no row of -conffile or -dryrun");
    if !differ.is_empty() {
        eprintln!("{}", describe(&differ));
    }
    differ.into_iter().map(|(name, _, _)| name).collect()
}

#[test]
fn dustmasker_through_the_library_gives_the_command_line_s_bytes() {
    let differ = rows_that_differ_through_the_library("dustmasker", "DUSTMASKER");
    assert!(
        differ.is_empty(),
        "rows that differ through the library: {differ:?}"
    );
}

#[test]
fn segmasker_through_the_library_gives_the_command_line_s_bytes() {
    let differ = rows_that_differ_through_the_library("segmasker", "SEGMASKER");
    assert!(
        differ.is_empty(),
        "rows that differ through the library: {differ:?}"
    );
}

#[test]
fn windowmasker_through_the_library_gives_the_command_line_s_bytes() {
    let differ = rows_that_differ_through_the_library("windowmasker", "WINDOWMASKER");
    assert!(
        differ.is_empty(),
        "rows that differ through the library: {differ:?}"
    );
}

#[test]
fn convert2blastmask_through_the_library_gives_the_command_line_s_bytes() {
    let differ = rows_that_differ_through_the_library("convert2blastmask", "CONVERT2BLASTMASK");
    assert!(
        differ.is_empty(),
        "rows that differ through the library: {differ:?}"
    );
}

#[test]
fn blast_formatter_through_the_library_gives_the_command_line_s_bytes() {
    let differ = rows_that_differ_through_the_library("blast_formatter", "BLAST_FORMATTER");
    assert!(
        differ.is_empty(),
        "rows that differ through the library: {differ:?}"
    );
}

/// NCBI posts a byte that its serial stream replaces when it writes it, its `cerr` tied to
/// `cout`: with the standard output and error in one file (`2>&1`) the post follows the bytes of
/// the document that NCBI's serial buffer (`COStreamBuffer`) had written by then. The rows of
/// `program` with `ncbi/<name>.merged` (NCBI's `2>&1` stream of a run of its own) whose run
/// through `binary` into one file differs, and the number of such rows.
fn merged_rows_that_differ(binary: &Path, program: &str) -> (usize, Vec<String>) {
    let ncbi = fixtures(program).join("ncbi");
    let mut ran = 0;
    let mut differ = Vec::new();
    for case in cases_here(program) {
        let Ok(want) = fs::read(ncbi.join(format!("{}.merged", case.name))) else {
            continue;
        };
        // NCBI's stream in LOSAT's words (`losat::wording`, AGENTS.md rule 8).
        let want = losat::wording::losat_output_bytes(&want).into_owned();
        ran += 1;
        let path = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!(
            "masker-merged-{program}-{}-{}",
            case.name,
            std::process::id()
        ));
        let one = fs::File::create(&path).unwrap();
        let status = command(binary, program, &case)
            .stdout(one.try_clone().unwrap())
            .stderr(one)
            .status()
            .unwrap();
        let got = fs::read(&path).unwrap();
        let _ = fs::remove_file(&path);
        if got != want || status.code() != Some(0) {
            eprintln!(
                "--- {}: status {status}\nLOSAT: {:?}\nNCBI:  {:?}",
                case.name,
                String::from_utf8_lossy(&got),
                String::from_utf8_lossy(&want)
            );
            differ.push(case.name.clone());
        }
    }
    (ran, differ)
}

#[test]
fn convert2blastmask_posts_where_ncbi_does_in_one_file() {
    for binary in [
        PathBuf::from(env!("CARGO_BIN_EXE_losat")),
        example_binary("library_command_line"),
    ] {
        let (ran, differ) = merged_rows_that_differ(&binary, "convert2blastmask");
        assert!(ran >= 5, "{ran} rows with a merged stream");
        assert!(
            differ.is_empty(),
            "{}: rows whose merged stream differs from NCBI's: {differ:?}",
            binary.display()
        );
    }
}

/// blast_formatter's texts on the standard error among the report's rows (the taxonomy
/// database's texts at a load or at a row's name, and an alias `SEQIDLIST`'s dropped-token
/// `WARNING:` line `aff_*` where the report first reads a subject): in one file (`2>&1`) each
/// text falls where NCBI's does (`ncbi/<name>.merged`).
#[test]
fn blast_formatter_posts_where_ncbi_does_in_one_file() {
    for binary in [
        PathBuf::from(env!("CARGO_BIN_EXE_losat")),
        example_binary("library_command_line"),
    ] {
        let (ran, differ) = merged_rows_that_differ(&binary, "blast_formatter");
        assert!(ran >= 98, "{ran} rows with a merged stream");
        assert!(
            differ.is_empty(),
            "{}: rows whose merged stream differs from NCBI's: {differ:?}",
            binary.display()
        );
    }
}

/// dustmasker's `seqloc_*` and `maskinfo_*` documents of a sequence whose id NCBI's stream writes
/// with `#` in each of its 300 Seq-locs (`order_*`): each post among the document's bytes.
#[test]
fn dustmasker_posts_where_ncbi_does_in_one_file() {
    for binary in [
        PathBuf::from(env!("CARGO_BIN_EXE_losat")),
        example_binary("library_command_line"),
    ] {
        let (ran, differ) = merged_rows_that_differ(&binary, "dustmasker");
        assert!(ran >= 4, "{ran} rows with a merged stream");
        assert!(
            differ.is_empty(),
            "{}: rows whose merged stream differs from NCBI's: {differ:?}",
            binary.display()
        );
    }
}

/// windowmasker's `-mk_counts` writes the counts files of `tests/winmask/counts` that NCBI BLAST+
/// 2.17.0 wrote (`tests/winmask/README.md`, 2026-10-19 and 11-12): the units of 9 letters of
/// `tests/fasta/MG1655.fna` (4.6 Mb) in the optimized binary, ascii and optimized ascii formats,
/// and the units of 2 letters of `dm2L_60k.fa` (optimized binary, a cache bit array of 0 words).
/// These formats write the same bytes to the standard output and to a file.
#[test]
fn windowmasker_writes_ncbis_counts_files_of_the_winmask_fixtures() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    for (input, unit, sformat, counts) in [
        ("fasta/MG1655.fna", "9", "obinary", "mg1655_u9.obinary"),
        ("fasta/MG1655.fna", "9", "ascii", "mg1655_u9.ascii"),
        ("fasta/MG1655.fna", "9", "oascii", "mg1655_u9.oascii"),
        ("winmask/fasta/dm2L_60k.fa", "2", "obinary", "dm_u2.obinary"),
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_losat"))
            .current_dir(&tests)
            .args(["windowmasker", "-mk_counts", "-in", input, "-unit", unit])
            .args(["-sformat", sformat])
            .env("BLAST_USAGE_REPORT", "false")
            .stdin(Stdio::null())
            .output()
            .unwrap();
        let want = fs::read(tests.join("winmask").join("counts").join(counts)).unwrap();
        assert_eq!(output.status.code(), Some(0), "{counts}");
        assert!(output.stdout == want, "{counts}: the bytes differ");
    }
}

/// windowmasker writes the FASTA reader's warnings between records (post level Warning) while
/// earlier records' output may still be in NCBI's stdout buffer: in one file (`2>&1`) each
/// warning falls where NCBI's does (`ncbi/<name>.merged`, make_fixtures.py's `MERGED`).
#[test]
fn windowmasker_posts_where_ncbi_does_in_one_file() {
    for binary in [
        PathBuf::from(env!("CARGO_BIN_EXE_losat")),
        example_binary("library_command_line"),
    ] {
        let (ran, differ) = merged_rows_that_differ(&binary, "windowmasker");
        assert!(ran >= 6, "{ran} rows with a merged stream");
        assert!(
            differ.is_empty(),
            "{}: rows whose merged stream differs from NCBI's: {differ:?}",
            binary.display()
        );
    }
}

// The rows that Windows answers as a missing file (`expected`) are the ones whose `-in` NCBI
// read as a directory on Linux, and their standard output on Linux is that of the missing file
// (a writer that wrote something before the failed read, or as the program ended, would write it
// on Windows too, where the row would need its own standard output).
#[test]
fn the_rows_that_read_a_directory_are_the_ones_ncbi_read_as_one() {
    for program in [
        "dustmasker",
        "segmasker",
        "windowmasker",
        "convert2blastmask",
    ] {
        for case in cases(program) {
            let (out, err, _) = expected_row(program, &case.name);
            let read_a_directory = String::from_utf8_lossy(&err).contains(
                losat::wording::losat_text(
                    "basic_filebuf::xsgetn error reading the file: Is a directory",
                )
                .as_ref(),
            );
            assert_eq!(
                input_directory(program, &case).is_some(),
                read_a_directory,
                "{program} {}",
                case.name
            );
            if read_a_directory {
                let (missing, _) = missing_input(program, &case);
                let (missing_out, _, _) = expected_row(program, missing);
                assert_eq!(out, missing_out, "{program} {}: standard output", case.name);
            }
        }
    }
}

#[test]
fn the_shell_words_of_the_table_are_read_as_the_shell_reads_them() {
    let words = |line: &str| shell_words(line);
    assert_eq!(
        words("-in in/basic.fa -window \" 5\""),
        (
            vec![
                "-in".to_string(),
                "in/basic.fa".into(),
                "-window".into(),
                " 5".into()
            ],
            None
        )
    );
    assert_eq!(
        words("-outfmt \"\""),
        (vec!["-outfmt".to_string(), String::new()], None)
    );
    assert_eq!(
        words("-masking_options 'a\"b' \"c'd\" ''"),
        (
            vec![
                "-masking_options".to_string(),
                "a\"b".into(),
                "c'd".into(),
                String::new()
            ],
            None
        )
    );
    assert_eq!(
        words("-in - < in/basic.fa"),
        (
            vec!["-in".to_string(), "-".into()],
            Some("in/basic.fa".into())
        )
    );
}

/// A new directory for the table of the test `test`, with an empty `cases.d/`.
fn table_directory(test: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("case-table-{test}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(dir.join("cases.d")).unwrap();
    dir
}

/// The rows of a table are those of `cases.tsv`, then those of each `cases.d/*.tsv` in the byte
/// order of the file names (`10.tsv` before `9.tsv`), of one form; a file of `cases.d/` that is not
/// `<name>.tsv` fails the test (its rows would be left out).
#[test]
fn the_rows_of_cases_d_follow_cases_tsv_in_the_byte_order_of_the_file_names() {
    let dir = table_directory("order");
    let write = |file: &str, text: &str| fs::write(dir.join(file), text).unwrap();
    write(
        "cases.tsv",
        "# rows\nkept\t-in in/basic.fa\nsecond\t-in in/basic.fa\n",
    );
    write("cases.d/9.tsv", "from_9\t-in - < in/basic.fa\n");
    write(
        "cases.d/10.tsv",
        "# rows of item 10\nfrom_10\t-in in/basic.fa\n",
    );
    // The last line without a line feed.
    write(
        "cases.d/a.tsv",
        "from_a\t-in in/gaps.fa\nwarned\tDIAG_POST_LEVEL=Warning -in in/basic.fa",
    );
    let rows = cases_in(&dir);
    let names: Vec<&str> = rows.iter().map(|case| case.name.as_str()).collect();
    assert_eq!(
        names,
        ["kept", "second", "from_10", "from_9", "from_a", "warned"]
    );
    let row = |name: &str| rows.iter().find(|case| case.name == name).unwrap();
    assert_eq!(row("from_a").words, ["-in", "in/gaps.fa"]);
    assert_eq!(row("from_9").words, ["-in", "-"]);
    assert_eq!(row("from_9").stdin.as_deref(), Some("in/basic.fa"));
    assert_eq!(
        row("warned").variables,
        [("DIAG_POST_LEVEL".to_string(), "Warning".to_string())]
    );
    write("cases.d/b.tvs", "lost\t-in in/basic.fa\n");
    let refused = std::panic::catch_unwind(|| cases_in(&dir));
    fs::remove_dir_all(&dir).unwrap();
    assert!(refused.is_err(), "cases.d/b.tvs was read or left out");
}

/// A name that an earlier row has, in `cases.tsv` or in a file of `cases.d/`, fails the test and
/// names both rows: a row whose name another row has would run never, its NCBI output
/// `ncbi/<name>.*` being the other row's (dustmasker's `-window " 5"` until 2026-12-23).
#[test]
fn a_name_given_again_fails_the_test_and_names_both_rows() {
    let dir = table_directory("again");
    fs::write(
        dir.join("cases.tsv"),
        "# rows\none\t-in in/basic.fa\ntwice\t-in in/basic.fa -window \" 5\"\n",
    )
    .unwrap();
    fs::write(
        dir.join("cases.d/a.tsv"),
        "twice\t-in in/basic.fa -window \"5 \"\n",
    )
    .unwrap();
    let refused = std::panic::catch_unwind(|| cases_in(&dir));
    let places = [
        format!("{}:3", dir.join("cases.tsv").display()),
        format!("{}:1", dir.join("cases.d").join("a.tsv").display()),
    ];
    fs::remove_dir_all(&dir).unwrap();
    let Err(payload) = refused else {
        panic!("a name given again was run");
    };
    let message = *payload.downcast::<String>().unwrap();
    for place in places {
        assert!(
            message.contains(&place),
            "{message:?} does not name {place}"
        );
    }
    assert!(message.contains("twice"), "{message:?}");
}

/// A row in a file of `cases.d/` runs as a row of `cases.tsv` does: two rows of dustmasker's
/// table, written into a table of their own whose `cases.tsv` holds none, give NCBI's bytes.
#[test]
fn a_row_of_cases_d_runs_as_a_row_of_cases_tsv() {
    let table = case_table_support::rows(&fixtures("dustmasker"));
    let rows: String = ["basic_int", "basic_fasta"]
        .iter()
        .map(|name| {
            let (_, rest) = table.iter().find(|(row, _)| row == name).unwrap();
            format!("{name}\t{rest}\n")
        })
        .collect();
    let dir = table_directory("runs");
    fs::write(dir.join("cases.tsv"), "# no rows\n").unwrap();
    fs::write(dir.join("cases.d/rows.tsv"), rows).unwrap();
    let cases = cases_in(&dir);
    fs::remove_dir_all(&dir).unwrap();
    let names: Vec<&str> = cases.iter().map(|case| case.name.as_str()).collect();
    assert_eq!(names, ["basic_int", "basic_fasta"]);
    let differ: Vec<(String, Streams, Streams)> = cases
        .iter()
        .map(|case| {
            let (got, want) = (run("dustmasker", case), expected("dustmasker", case));
            (case.name.clone(), got, want)
        })
        .filter(|(_, got, want)| got != want)
        .collect();
    assert!(differ.is_empty(), "{}", describe(&differ));
}
