//! `losat blastn -use_index true` against NCBI BLAST+ 2.17.0 (line RG items D5b-1 to D5b-5):
//! each row of `tests/blastn_mb_index/cases.tsv` runs in its own copy of
//! `tests/blastn_mb_index/in`, after its setup steps (LOSAT's `makembindex`, whose index files are
//! NCBI's bytes, LOSAT's `makeblastdb` of FASTA files made from the genomes of `tests/fasta`
//! (`@TESTS@` in a step is `tests`), and edits of the files), and gives NCBI's standard output,
//! standard error and exit status (`ncbi/<name>.{out,err,rc}`, the row's directory written
//! `@CWD@`; of a row with `-out NAME` also the file NAME, `ncbi/<name>.file`), frozen with the
//! local official release and NCBI's makembindex and makeblastdb. NCBI is not run here. A row's
//! first `NAME=value` words are variables of its run (`masker_fixtures::take_variables`).
//!
//! A row with a refusal is one where NCBI reads the index in a way that leaves the search
//! undefined, crashes or never ends: LOSAT refuses it with that text before the search and writes
//! nothing, and NCBI's output is kept for the lines that take these searches.
//!
//! A row whose fourth field is `batch NAME` (row NAME's search with the index, in several query
//! batches, at any `-num_threads`; row NAME has `BATCH_SIZE=1000000000`) is compared with row
//! NAME's NCBI files: NCBI's search of the same queries as one query batch, a first search, whose
//! output LOSAT gives when it searches every query batch of an index of only some volumes with the
//! index (the Owner's answer C to Q-MIXIDX, approved exception 30 of PD-LOSAT-NCBI-DEFECTS; NCBI's
//! later batches lose seeds there or crash, `ncbi_loses_seeds_after_the_first_search`). A row
//! whose fourth field is `plain NAME` (row NAME's search with `-use_index true` (and `-index_name`
//! for an old-style index), its setup with the index made, at any `-num_threads`) is compared with
//! row NAME's NCBI files: NCBI's search without the index, whose output LOSAT's one-hit search
//! with the index gives there: with `-db_hard_mask`, the masked letters matching nothing and the
//! seeds in their hard ranges (the Owner's answer C to Q-HARDIDX, approved exception 24 of
//! PD-LOSAT-NCBI-DEFECTS); in the query chunks of an index of only some volumes, the index
//! searched for each chunk (approved exception 30). A row whose fourth field is `expect NAME` (a search with the index and
//! `-db_hard_mask`) is compared with `exception24/NAME.{out,err,rc}`: LOSAT's output where no NCBI
//! search gives it, the two-hit search (`-window_size`), whose index and scan pair other hits; that
//! file is NCBI's search without the index with the rows that
//! `the_two_hit_index_search_adds_the_index_s_pairs` names, and its rows are the same at every
//! `-num_threads` and on the database whose masked letters are others (hmr). A row whose fourth
//! field is `threads NAME` (row NAME's run at another `-num_threads`) is compared with row NAME's
//! NCBI files: LOSAT's output is NCBI's at one thread (CLI DECISIONS 5).
//!
//! The lines of NCBI's stack trace under an error's text are not compared.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use crate::masker_fixtures::{shell_words, take_variables};
use crate::ncbi_windows_paths::ncbi_paths_on_windows;

/// `tests/blastn_mb_index`.
fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/blastn_mb_index")
}

/// One row of the table.
struct Case {
    name: String,
    /// The setup steps, each as shell words.
    setup: Vec<Vec<String>>,
    words: Vec<String>,
    /// The variables of the row's first `NAME=value` words.
    variables: Vec<(String, String)>,
    /// LOSAT's refusal (`@CWD@` for the row's directory), for a row that NCBI searches with
    /// the index.
    refusal: Option<String>,
    /// The row whose NCBI files this row is compared with (itself, or that of `batch NAME`,
    /// `plain NAME` or `threads NAME`), or the name of its `exception24` files (`expect NAME`).
    ncbi: String,
    /// A `plain NAME` row.
    plain: bool,
    /// A `threads NAME` row (else a `batch NAME` row, when `ncbi` is another row and not `plain`).
    threads: bool,
    /// The directory of the files that the row is compared with: `ncbi`, or `exception24` for
    /// an `expect NAME` row.
    files: &'static str,
}

/// The rows of the table.
fn cases() -> Vec<Case> {
    let table = fs::read_to_string(fixtures().join("cases.tsv")).unwrap();
    let mut cases = Vec::new();
    for line in table.lines() {
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let setup = match fields[1] {
            "-" => Vec::new(),
            steps => steps.split(" ; ").map(|step| shell_words(step).0).collect(),
        };
        let mut words = shell_words(fields[2]).0;
        let variables = take_variables(&mut words);
        let batch = fields.get(3).and_then(|text| text.strip_prefix("batch "));
        let plain = fields.get(3).and_then(|text| text.strip_prefix("plain "));
        let expect = fields.get(3).and_then(|text| text.strip_prefix("expect "));
        let threads = fields.get(3).and_then(|text| text.strip_prefix("threads "));
        let other = batch.or(plain).or(expect).or(threads);
        cases.push(Case {
            name: fields[0].to_string(),
            setup,
            words,
            variables,
            refusal: fields
                .get(3)
                .filter(|_| other.is_none())
                .map(|text| text.to_string()),
            ncbi: other.unwrap_or(fields[0]).to_string(),
            plain: plain.is_some(),
            threads: threads.is_some(),
            files: if expect.is_some() {
                "exception24"
            } else {
                "ncbi"
            },
        });
    }
    for case in cases.iter().filter(|case| case.files == "exception24") {
        assert!(
            case.words
                .windows(2)
                .any(|pair| pair == ["-use_index", "true"])
                && case.words.iter().any(|word| word == "-db_hard_mask"),
            "{}: an expect row is a search with the index and -db_hard_mask",
            case.name
        );
    }
    // A `batch` row runs its row's search in more query batches (`BATCH_SIZE`), at any thread
    // count; a `plain` row, with the index (made in its setup, named by `-index_name` for an
    // old-style one), at any thread count; a `threads` row, at another thread count alone.
    let without_threads = |words: &[String], index: bool| {
        let mut kept = Vec::new();
        let mut words = words.iter();
        while let Some(word) = words.next() {
            if word == "-num_threads" || (index && (word == "-use_index" || word == "-index_name"))
            {
                words.next();
            } else {
                kept.push(word.clone());
            }
        }
        kept
    };
    let without_index = |setup: &[Vec<String>]| -> Vec<Vec<String>> {
        setup
            .iter()
            .filter(|step| step[0] != "makembindex")
            .cloned()
            .collect()
    };
    for case in cases
        .iter()
        .filter(|case| case.ncbi != case.name && case.files == "ncbi")
    {
        let row = cases
            .iter()
            .find(|row| row.name == case.ncbi)
            .unwrap_or_else(|| panic!("{}: no row {}", case.name, case.ncbi));
        // A `plain` row is a search with `-db_hard_mask` (approved exception 24), or a one-hit
        // search in query chunks (`CHUNK_SIZE`, approved exception 30), where NCBI's search without
        // the index is LOSAT's output.
        let chunked_one_hit = case.variables.iter().any(|(name, _)| name == "CHUNK_SIZE")
            && !case.words.iter().any(|word| word == "-window_size");
        let same = if case.plain {
            row.ncbi == row.name
                && row.refusal.is_none()
                && without_index(&row.setup) == without_index(&case.setup)
                && case
                    .words
                    .windows(2)
                    .any(|pair| pair == ["-use_index", "true"])
                && (case.words.iter().any(|word| word == "-db_hard_mask") || chunked_one_hit)
                && !row.words.iter().any(|word| word == "-use_index")
                && row.variables == case.variables
        } else if case.threads {
            row.ncbi == row.name
                && row.refusal.is_none()
                && row.setup == case.setup
                && row.variables == case.variables
                && row.words != case.words
        } else {
            let one_batch = |variables: &[(String, String)]| -> Vec<(String, String)> {
                let mut kept: Vec<(String, String)> = variables
                    .iter()
                    .filter(|(name, _)| name != "BATCH_SIZE")
                    .cloned()
                    .collect();
                kept.push(("BATCH_SIZE".to_string(), "1000000000".to_string()));
                kept.sort();
                kept
            };
            let mut variables = row.variables.clone();
            variables.sort();
            row.ncbi == row.name
                && row.refusal.is_none()
                && row.setup == case.setup
                && variables == one_batch(&case.variables)
                && !case.variables.iter().any(|(name, _)| name == "CHUNK_SIZE")
        };
        assert!(
            same && without_threads(&row.words, case.plain)
                == without_threads(&case.words, case.plain),
            "{}: not row {}'s search in more query batches, with the index or at other threads",
            case.name,
            row.name
        );
    }
    cases
}

/// A command of LOSAT with no LOSAT, NCBI or BLAST variable, run in `dir` (the worker log of
/// the `blastx-worker-probe` feature is kept: its threaded searches write to it).
fn command(dir: &Path) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && text != "LOSAT_BLASTX_WORKER_LOG")
            || text.starts_with("NCBI_")
            || text.starts_with("BLAST")
        {
            command.env_remove(&name);
        }
    }
    command
        .env("NCBI_CONFIG_PATH", dir)
        .current_dir(dir)
        .stdin(Stdio::null());
    command
}

/// Copies the files of `from` into `to`.
fn copy_dir(from: &Path, to: &Path) {
    fs::create_dir_all(to).unwrap();
    for entry in fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        fs::copy(entry.path(), to.join(entry.file_name())).unwrap();
    }
}

/// The sequence lines of the FASTA file `bytes` (each with its end of line).
fn sequence_lines(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(bytes.len());
    for line in bytes.split(|&byte| byte == b'\n') {
        if !line.is_empty() && line[0] != b'>' {
            out.extend_from_slice(line);
            out.push(b'\n');
        }
    }
    out
}

/// Runs the setup step `step` in `dir`: `makembindex` and `makeblastdb` (LOSAT's), `put FILE
/// OFFSET VALUE` (a little-endian 32-bit word), `cut FILE SIZE`, `cp FROM TO`, `rm FILE`, `cat OUT
/// FROM...` (the bytes of the FROM files one after another) and `join OUT TITLE FROM...` (one FASTA
/// record `>TITLE` with the sequence lines of the FROM files).
fn setup(step: &[String], dir: &Path) {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let step: Vec<String> = step
        .iter()
        .map(|word| word.replace("@TESTS@", &tests.to_string_lossy()))
        .collect();
    let file = |at: usize| dir.join(&step[at]);
    let number = |at: usize| step[at].parse::<u64>().unwrap();
    match step[0].as_str() {
        "makembindex" | "makeblastdb" => {
            let output = command(dir).args(&step).output().unwrap();
            assert!(output.status.success(), "{step:?}: {output:?}");
        }
        "cat" => {
            let mut bytes = Vec::new();
            for from in &step[2..] {
                bytes.extend(fs::read(dir.join(from)).unwrap());
            }
            fs::write(file(1), bytes).unwrap();
        }
        "join" => {
            let mut bytes = format!(">{}\n", step[2]).into_bytes();
            for from in &step[3..] {
                bytes.extend(sequence_lines(&fs::read(dir.join(from)).unwrap()));
            }
            fs::write(file(1), bytes).unwrap();
        }
        "put" => {
            let mut bytes = fs::read(file(1)).unwrap();
            let at = number(2) as usize;
            bytes[at..at + 4].copy_from_slice(&(number(3) as u32).to_le_bytes());
            fs::write(file(1), bytes).unwrap();
        }
        "cut" => {
            let bytes = fs::read(file(1)).unwrap();
            fs::write(file(1), &bytes[..number(2) as usize]).unwrap();
        }
        "cp" => {
            fs::copy(file(1), file(2)).unwrap();
        }
        "rm" => fs::remove_file(file(1)).unwrap(),
        other => panic!("unknown step {other}"),
    }
}

/// `text` with `@CWD@` read as `dir` (and NCBI's paths as Windows writes them there).
fn here(text: &str, dir: &Path) -> String {
    let text = if cfg!(windows) {
        ncbi_paths_on_windows(text, &["@CWD@"])
    } else {
        text.to_string()
    };
    text.replace("@CWD@", &dir.to_string_lossy())
}

/// `text` without the ends of line that wrap the message strings of an archive (`message "..."`):
/// the writer wraps a string by its length, which the row's directory in a message changes
/// (the wraps themselves are `wording::losat_output_bytes`'s tests').
fn messages_unwrapped(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(at) = rest.find("message") {
        let after = at + "message".len();
        let Some(quote) = rest[after..]
            .find(|c: char| c != ' ' && c != '\n')
            .map(|n| after + n)
            .filter(|&quote| rest[quote..].starts_with('"'))
        else {
            out.push_str(&rest[..after]);
            rest = &rest[after..];
            continue;
        };
        out.push_str(&rest[..=quote]);
        rest = &rest[quote + 1..];
        // To the closing quote (a doubled quote is a quote of the string).
        let bytes = rest.as_bytes();
        let mut end = 0;
        while end < bytes.len() && !(bytes[end] == b'"' && bytes.get(end + 1) != Some(&b'"')) {
            end += if bytes[end] == b'"' { 2 } else { 1 };
        }
        out.push_str(&rest[..end].replace('\n', ""));
        rest = &rest[end..];
    }
    out.push_str(rest);
    out
}

/// `text` (standard error, or an archive with its messages unwrapped) without NCBI's stack trace:
/// from its title to the end of the message string, or to the empty line after it.
fn without_stack_trace(text: &str) -> String {
    let Some(at) = text.find("Stack trace:") else {
        return text.to_string();
    };
    let rest = &text[at..];
    let end = rest
        .find('"')
        .or_else(|| rest.find("\n\n").map(|end| end + 1))
        .unwrap_or(rest.len());
    format!("{}{}", text[..at].trim_end_matches(' '), &rest[end..])
}

/// The rows whose run differs from NCBI's (or from LOSAT's refusal).
fn rows_that_differ() -> Vec<String> {
    let mut differ = Vec::new();
    for case in cases() {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!(
            "blastn-mb-index-{}-{}",
            case.name,
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&dir);
        copy_dir(&fixtures().join("in"), &dir);
        for step in &case.setup {
            setup(step, &dir);
        }
        let output = command(&dir)
            .arg("blastn")
            .args(&case.words)
            .envs(case.variables.iter().map(|(name, value)| (name, value)))
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
        let matches = match &case.refusal {
            Some(refusal) => {
                let line = format!(
                    "-use_index true with {} is not supported by LOSAT's BLASTN",
                    here(refusal, &dir)
                );
                output.status.code() == Some(1)
                    && output.stdout.is_empty()
                    && stderr.contains(&line)
            }
            None => {
                let file = |extension: &str| {
                    fs::read(
                        fixtures()
                            .join(case.files)
                            .join(format!("{}.{extension}", case.ncbi)),
                    )
                    .unwrap()
                };
                let text = |bytes: Vec<u8>| here(&String::from_utf8(bytes).unwrap(), &dir);
                let err = losat::wording::losat_bytes(&file("err")).into_owned();
                let rc: i32 = String::from_utf8(file("rc"))
                    .unwrap()
                    .trim()
                    .parse()
                    .unwrap();
                // An archive's messages are in LOSAT's words.
                let want_out = String::from_utf8(
                    losat::wording::losat_output_bytes(text(file("out")).as_bytes()).into_owned(),
                )
                .unwrap();
                let want_err = without_stack_trace(&text(err));
                // A row with `-out NAME`: the file NAME is NCBI's (`<name>.file`), in LOSAT's words.
                let file_same = match case.words.iter().position(|word| word == "-out") {
                    Some(at) => {
                        let want =
                            losat::wording::losat_output_bytes(text(file("file")).as_bytes())
                                .into_owned();
                        fs::read(dir.join(&case.words[at + 1]))
                            .ok()
                            .is_some_and(|got| {
                                messages_unwrapped(&String::from_utf8_lossy(&got))
                                    == messages_unwrapped(&String::from_utf8_lossy(&want))
                            })
                    }
                    None => true,
                };
                let same = output.status.code() == Some(rc)
                    && messages_unwrapped(&String::from_utf8_lossy(&output.stdout))
                        == without_stack_trace(&messages_unwrapped(&want_out))
                    && stderr == want_err
                    && file_same;
                if !same {
                    eprintln!(
                        "--- {}: LOSAT status {:?}, NCBI {rc}\nLOSAT stderr: {stderr:?}\n\
                         NCBI stderr:  {want_err:?}\nLOSAT stdout: {:?}\nNCBI stdout:  {:?}",
                        case.name,
                        output.status.code(),
                        String::from_utf8_lossy(&output.stdout)
                            .chars()
                            .take(600)
                            .collect::<String>(),
                        want_out.chars().take(600).collect::<String>(),
                    );
                }
                same
            }
        };
        if matches {
            let _ = fs::remove_dir_all(&dir);
        } else {
            if case.refusal.is_some() {
                eprintln!(
                    "--- {}: LOSAT status {:?}, stderr {stderr:?}",
                    case.name,
                    output.status.code()
                );
            }
            differ.push(case.name.clone());
        }
    }
    differ
}

/// The rows of `exception24/hm_i_win.out` (LOSAT's two-hit search with the index and
/// `-db_hard_mask 11`, approved exception 24) are NCBI's search without the index
/// (`ncbi/hm_n_win.out`) and three rows that the index's two-hit search finds and the scan's does
/// not: NCBI's own search with the index and without the mask finds the row of qhm7 in hm4 too
/// (`ncbi/hm_iu_win.out`; hm4's only mask is 700 letters away); the rows of qhm2 in hm0 and of
/// qhm8 in hm5 are stretches that a mask ends (hm0 999..1060, hm5 2304..2562 with 2238..2304), of
/// exact runs a mismatch apart that the index's search pairs within the window (it pairs a hit
/// with one that ends at most the window before its start; NCBI's scan, before its end).
///
/// `exception24/hm_win_stretches.out` is NCBI's own two-hit search with the index of the database
/// of hm's unmasked stretches, each its own sequence (`hm0_1061`: hm0's letters from 1,061), with
/// each query's search space of hm's search with `-db_hard_mask 11` (`-searchsp`), its rows mapped
/// back to hm's sequences and letters (`remaining-gaps-20261112/D/d5/probe/d5b5/st_oracle.py`). Its
/// rows are LOSAT's, the three above included, but for the three rows that cross hm0's 7-letter
/// mask at 1,502..1,508: NCBI's search without the index (and LOSAT's) runs the traceback on the
/// whole sequence with the masked letters as B, across the mask, where the stretches end.
#[test]
fn the_two_hit_index_search_adds_the_index_s_pairs() {
    let read = |path: &str| fs::read_to_string(fixtures().join(path)).unwrap();
    let added = [
        "qhm2\thm0\t98.990\t99\t1\t0\t1152\t1250\t999\t901\t4.13e-47\t178",
        "qhm7\thm4\t97.100\t1000\t29\t0\t1\t1000\t301\t1300\t0.0\t1687",
        "qhm8\thm5\t97.959\t196\t4\t0\t2105\t2300\t2305\t2500\t9.21e-96\t340",
    ];
    let expected = read("exception24/hm_i_win.out");
    let without: Vec<&str> = expected
        .lines()
        .filter(|line| !added.contains(line))
        .collect();
    assert_eq!(
        without,
        read("ncbi/hm_n_win.out").lines().collect::<Vec<_>>()
    );
    assert_eq!(expected.lines().count(), without.len() + added.len());
    assert!(read("ncbi/hm_iu_win.out")
        .lines()
        .any(|line| line == added[1]));
    for extension in ["err", "rc"] {
        assert_eq!(
            read(&format!("exception24/hm_i_win.{extension}")),
            read(&format!("ncbi/hm_n_win.{extension}"))
        );
    }
    let stretches = read("exception24/hm_win_stretches.out");
    let crossing: Vec<&str> = expected
        .lines()
        .filter(|line| !stretches.lines().any(|row| row == *line))
        .collect();
    assert_eq!(
        crossing,
        [
            "qhm0\thm0\t99.222\t900\t7\t0\t261\t1160\t1061\t1960\t0.0\t1637",
            "qhm1\thm0\t97.444\t900\t23\t0\t211\t1110\t1061\t1960\t0.0\t1548",
            "qhm2\thm0\t97.778\t900\t20\t0\t191\t1090\t1960\t1061\t0.0\t1565",
        ]
    );
}

/// NCBI's own search with an index of only some volumes in several query batches or query chunks
/// (`ncbi/<row>.*` of the `batch` and `plain` rows of D5c): after its first search it loses the
/// seeds of the last index volume before a volume without an index (its rows are those of the
/// search as one query batch, or without the index, less the hits in that volume: AP027131.1 of
/// mz, sbj3 of mv), or its scan frees the list of initial hits and it crashes (134 `double free
/// detected`, 139) after the output of the batches before. LOSAT's rows are the whole list
/// (approved exception 30 of PD-LOSAT-NCBI-DEFECTS).
#[test]
fn ncbi_loses_seeds_after_the_first_search() {
    let read = |path: String| fs::read_to_string(fixtures().join("ncbi").join(path)).unwrap();
    // Rows that lose the hits of a volume.
    for (row, whole, lost) in [
        ("m_part_b1", "m_part_b1_1b", "\tsbj3\t"),
        ("m_part_c2000", "m_part_c2000_n", "\tsbj3\t"),
        ("m_mixed1", "m_mixed1_1b", "\tAP027131.1\t"),
        ("m_mixed1_win", "m_mixed1_win_1b", "\tAP027131.1\t"),
    ] {
        let ncbi = read(format!("{row}.out"));
        let whole_rows = read(format!("{whole}.out"));
        let mut rest = whole_rows.lines();
        let mut missing = Vec::new();
        for line in ncbi.lines() {
            loop {
                let next = rest
                    .next()
                    .unwrap_or_else(|| panic!("{row}: {line} not in {whole}"));
                if next == line {
                    break;
                }
                missing.push(next);
            }
        }
        missing.extend(rest);
        assert!(!missing.is_empty(), "{row}: no row lost");
        assert!(
            missing.iter().all(|line| line.contains(lost)),
            "{row}: {missing:?}"
        );
        assert_eq!(read(format!("{row}.rc")).trim(), "0", "{row}");
    }
    // Rows that crash: a beginning of the whole list, then the crash (`double free detected` for
    // exit status 134).
    for (row, whole, status) in [
        ("m_part_two", "m_part_two_1b", "134"),
        ("m_part_c1200", "m_part_c1200_n", "134"),
        ("m_mixed2", "m_mixed2_1b", "139"),
    ] {
        let ncbi = read(format!("{row}.out"));
        let whole_rows = read(format!("{whole}.out"));
        assert!(
            ncbi.len() < whole_rows.len() && whole_rows.starts_with(&ncbi),
            "{row}"
        );
        assert_eq!(read(format!("{row}.rc")).trim(), status, "{row}");
        if status == "134" {
            assert!(
                read(format!("{row}.err")).contains("double free detected"),
                "{row}"
            );
        }
    }
}

#[test]
fn blastn_use_index_gives_ncbis_bytes_or_refuses_an_indexed_search() {
    let differ = rows_that_differ();
    assert!(differ.is_empty(), "rows that differ: {differ:?}");
}

/// `count` sequences of `length` letters named `prefix` and a number, from a generator of `seed`.
fn made_sequences(
    prefix: &str,
    count: usize,
    length: usize,
    mut seed: u64,
) -> Vec<(String, String)> {
    let mut letter = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        ['A', 'C', 'G', 'T'][(seed >> 33) as usize % 4]
    };
    (0..count)
        .map(|at| {
            (
                format!("{prefix}{at}"),
                (0..length).map(|_| letter()).collect(),
            )
        })
        .collect()
}

/// Old-style indexes of several databases (PD-LOSAT-NCBI-DEFECTS #2679, the order of an old-style
/// index): the search with the index has the rows of the search without it, however the names are
/// typed and whatever their volumes are named. NCBI numbers the index's sequences in the order of the
/// names typed, takes them for the database's, and loses the hits where the two orders differ. Where
/// the index does not hold the database's sequences one after another, it is not used.
#[test]
fn an_old_style_index_stands_in_the_order_of_the_database() {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("blastn-mb-index-order-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    for folder in ["x", "y", "z"] {
        fs::create_dir_all(dir.join(folder)).unwrap();
    }
    let run = |words: &[&str]| {
        let output = command(&dir).args(words).output().unwrap();
        assert!(output.status.success(), "{words:?}: {output:?}");
        output
    };
    let fasta = |name: &str, records: &[(String, String)]| {
        let text: String = records
            .iter()
            .map(|(id, letters)| format!(">{id}\n{letters}\n"))
            .collect();
        fs::write(dir.join(name), text).unwrap();
    };
    let database = |fasta: &str, out: &str| {
        run(&["makeblastdb", "-in", fasta, "-dbtype", "nucl", "-out", out]);
    };
    let index = |input: &str, output: &str, more: &[&str]| {
        let mut words = vec!["makembindex", "-input", input, "-iformat", "blastdb"];
        words.extend(["-old_style_index", "true", "-output", output, "-nmer", "8"]);
        words.extend(more);
        run(&words);
    };
    let sets = [
        (
            "x",
            "zebra",
            "one",
            made_sequences("a", 4, 900, 0x9e37_79b9_7f4a_7c15),
        ),
        (
            "y",
            "apple",
            "two",
            made_sequences("b", 2, 1200, 0xd1b5_4a32_d192_ed03),
        ),
    ];
    let mut queries = Vec::new();
    for (folder, volume, alias, records) in &sets {
        let at = |name: &str| format!("{folder}/{name}");
        fasta("all.fa", records);
        for name in ["nt", volume, "noidx", "pair"] {
            database("all.fa", &at(name));
        }
        // An alias file whose name stands before the other's, its volume after the other's.
        fs::write(
            dir.join(at(&format!("{alias}.nal"))),
            format!("TITLE t\nDBLIST {volume}\n"),
        )
        .unwrap();
        // A database of two volumes, of one base name in both folders.
        let (first, second) = records.split_at(records.len() / 2);
        for (part, number) in [(first, "nt2.00"), (second, "nt2.01")] {
            fasta("part.fa", part);
            database("part.fa", &at(number));
        }
        fs::write(dir.join(at("nt2.nal")), "TITLE t\nDBLIST nt2.00 nt2.01\n").unwrap();
        for name in ["nt", alias, "nt2"] {
            index(&at(name), &at(name), &[]);
        }
        queries.extend(
            records
                .iter()
                .map(|(id, letters)| (format!("q{id}"), letters[200..600].to_string())),
        );
    }
    // One index of two databases that has the name of the first.
    index("x/pair y/pair", "x/pair", &[]);
    // An index of three volumes, one for each sequence.
    let long = made_sequences("c", 3, 1_200_000, 0x2545_f491_4f6c_dd1d);
    fasta("all.fa", &long);
    database("all.fa", "z/nt");
    index("z/nt", "z/nt", &["-volsize", "2"]);
    assert!(dir.join("z/nt.02.idx").is_file() && !dir.join("z/nt.03.idx").exists());
    queries.extend(
        long.iter()
            .map(|(id, letters)| (format!("q{id}"), letters[200..600].to_string())),
    );
    fasta("q.fa", &queries);
    // The same three sequences as a database of three volumes, `z/m`.
    for (at, record) in long.iter().enumerate() {
        fasta("part.fa", std::slice::from_ref(record));
        database("part.fa", &format!("z/m.0{at}"));
    }
    fs::write(dir.join("z/m.nal"), "TITLE t\nDBLIST m.00 m.01 m.02\n").unwrap();
    index("z/m", "z/m", &["-volsize", "2"]);
    let absolute = format!("{}/x/nt y/nt", dir.display());
    let relative_first = format!("x/nt {}/y/nt", dir.display());
    let other = "The MegaBLAST database index does not hold every sequence of the database in its \
                 place. Database index will not be used.";
    let word_size = "MegaBLAST database index requires word size greater than 8. Database index \
                     will not be used.";
    let blanks = dir.to_string_lossy().contains(' ');
    let gap = "Index volume 0 not resolved.";
    // (the value of -db, that of -index_name, more words, the hits, the message)
    type Row<'a> = (
        &'a str,
        Option<&'a str>,
        &'a [&'a str],
        usize,
        Option<&'a str>,
    );
    let rows: [Row<'_>; 25] = [
        ("x/nt y/nt", None, &[], 6, None),
        ("y/nt x/nt", None, &[], 6, None),
        (&absolute, None, &[], 6, None),
        (&relative_first, None, &[], 6, None),
        ("x/one y/two", None, &[], 6, None),
        ("x/nt x/nt y/nt", None, &[], 6, None),
        ("x/nt y/nt", Some("y/nt x/nt"), &[], 6, None),
        ("x/pair y/pair", None, &[], 6, None),
        ("x/nt2", None, &[], 4, None),
        ("z/nt", None, &[], 3, None),
        // One index named in parts, in any order; a part alone.
        ("z/nt", Some("z/nt,,0,1 z/nt,,2,99"), &[], 3, Some(gap)),
        ("z/nt", Some("z/nt,,1,99 z/nt,,0,0"), &[], 3, Some(gap)),
        ("z/nt", Some("z/nt,,0,1"), &[], 3, Some(other)),
        // A part of a database with the index of the whole, or with its part of that index.
        ("z/m.00", Some("z/m"), &[], 1, None),
        ("z/m.01", Some("z/m"), &[], 1, None),
        ("z/m.01", Some("z/m,,1,1"), &[], 1, Some(gap)),
        ("z/m.01 z/m.02", Some("z/m,,1,2"), &[], 2, Some(gap)),
        ("z/m.02 z/m.00", Some("z/m"), &[], 2, None),
        ("z/m", None, &[], 3, None),
        ("x/nt2 y/nt2", None, &[], 6, Some(other)),
        ("x/nt y/noidx", None, &[], 6, Some(other)),
        ("x/nt y/nt", Some("x/nt"), &[], 6, Some(other)),
        ("x/nt y/nt", Some("y/nt"), &[], 6, Some(other)),
        ("x/nt2.01", Some("x/nt2"), &[], 2, Some(other)),
        // The word size comes first, as in NCBI.
        (
            "x/nt y/noidx",
            None,
            &["-word_size", "7"],
            6,
            Some(word_size),
        ),
    ];
    let check = |(names, index_names, more, hits, message): Row<'_>| {
        if blanks && names.contains(&*dir.to_string_lossy()) {
            return;
        }
        let mut words = vec!["blastn", "-query", "q.fa", "-outfmt", "6", "-db", names];
        words.extend(["-evalue", "1e-50"]);
        words.extend(more);
        let without = run(&words);
        words.extend(["-use_index", "true"]);
        if let Some(index_names) = index_names {
            words.extend(["-index_name", index_names]);
        }
        let with = run(&words);
        let rows = String::from_utf8_lossy(&with.stdout).into_owned();
        assert_eq!(rows, String::from_utf8_lossy(&without.stdout), "{words:?}");
        assert_eq!(rows.lines().count(), hits, "{words:?}: {rows}");
        let errors = String::from_utf8_lossy(&with.stderr);
        match message {
            Some(message) => {
                assert!(errors.contains(message), "{words:?}: {errors}");
                let unused = errors.contains("will not be used");
                assert_eq!(unused, message != gap, "{words:?}: {errors}");
            }
            None => assert!(errors.is_empty(), "{words:?}: {errors}"),
        }
    };
    for row in rows {
        check(row);
    }
    // How many sequences a volume outside the search holds is not known.
    fs::write(dir.join("z/m.00.nin"), "").unwrap();
    check(("z/m.01", Some("z/m"), &[], 1, Some(other)));
    let _ = fs::remove_dir_all(&dir);
}
