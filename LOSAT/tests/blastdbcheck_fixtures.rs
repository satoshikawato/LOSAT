//! `losat blastdbcheck` against NCBI BLAST+ 2.17.0 blastdbcheck: each row of
//! `tests/fixtures/blastdbcheck/cases.tsv` runs in its own fresh run directory (`in/` copied from
//! `tests/fixtures/blastdb_aliastool/in`, an empty `home/`, and the row's case directory built by
//! the operations of `setup.tsv`) and gives NCBI's standard output, standard error (in LOSAT's
//! words, `losat::wording`; the run's directory replaced by `<RUN>`), exit status
//! (`ncbi/<row>.{out,err,rc}`) and, for each file the run made or changed, its size and FNV-1a
//! digest (`ncbi/<row>.files`), frozen from the oracle of row RG-D2b (2026-11-25) or as README.md
//! of the directory says. NCBI is not run here.
//!
//! NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:1-1560
//! The rows whose output depends on the time-seeded random sample (`seed` not `-`) are skipped
//! here; a crate-internal test covers them.
//! Every row runs through the library API too (`losat::api::run_blastdbcheck`, by
//! `examples/library_command_line`), but for those skipped; it refuses `-xmlhelp`.

#![cfg(unix)]

use std::collections::BTreeMap;
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use crate::library_examples::example_binary;

mod temp_support;
use temp_support::empty_home;

mod thread_freeze_support;

/// Rows where LOSAT must refuse (exit status 1, standard error starting `Error: ` and containing
/// `not supported by LOSAT`) because NCBI's result is a crash or an endless loop that LOSAT does
/// not reproduce: a sequence file of no bytes, an empty `.rps` profile file, a cut string ISAM, a
/// garbage index found by `-dir` (status 139), `-stride` of 0 or less (killed after 5 s); NCBI's
/// frozen result stays beside it.
const LOSAT_REFUSES: [&str; 8] = [
    "d_p4_psq_zero",
    "d_p5_psq_zero",
    "c_rps0",
    "d_p4_psd_cut",
    "r_garbage",
    "r_garbage2",
    "stride0",
    "strideneg",
];

/// Rows covered by approved exception 35 (`Q-D2b-OV=A`, `PD-LOSAT-NCBI-DEFECTS` version 1.124,
/// Owner decision 2026-11-25 17:54 JST): NCBI's 32/64-bit signed integer arithmetic overflows and
/// wraps to produce false alias errors (`a_ov1`, `a_ov2`, and `-dir .` runs `a_dir`, `a_dir_v1`
/// that visit them) or a wrapped OID (`ends_intmin`), whereas LOSAT widens the calculation and
/// reports the exact result (NCBI's frozen output stays beside every row for provenance).
const APPROVED_WIDENED_OVERFLOW: [&str; 5] = ["a_ov1", "a_ov2", "a_dir", "a_dir_v1", "ends_intmin"];

/// `tests/fixtures/blastdbcheck`.
fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blastdbcheck")
}

/// The base databases, shared with the blastdb_aliastool fixtures.
fn base_in() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/blastdb_aliastool/in")
}

/// One row of `cases.tsv`.
struct Row {
    id: String,
    dir: String,
    env: Vec<(String, String)>,
    seed: String,
    args: String,
}

fn rows() -> Vec<Row> {
    let table = fs::read_to_string(fixtures().join("cases.tsv")).unwrap();
    table
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .map(|line| {
            let mut part = line.splitn(5, '\t');
            let mut next = || part.next().unwrap_or("").to_string();
            let (id, dir, env, seed, args) = (next(), next(), next(), next(), next());
            let env = if env == "-" {
                Vec::new()
            } else {
                env.split(' ')
                    .map(|pair| {
                        let (name, value) = pair.split_once('=').unwrap();
                        (name.to_string(), value.to_string())
                    })
                    .collect()
            };
            Row {
                id,
                dir,
                env,
                seed,
                args,
            }
        })
        .collect()
}

/// The words of `text` as bash splits them: spaces separate words, single quotes keep their text
/// (the table's only quoting).
fn words(text: &str) -> Vec<String> {
    let mut words = Vec::new();
    let mut word: Option<String> = None;
    let mut quoted = false;
    for c in text.chars() {
        match c {
            '\'' => {
                quoted = !quoted;
                word.get_or_insert_with(String::new);
            }
            ' ' if !quoted => {
                if let Some(word) = word.take() {
                    words.push(word);
                }
            }
            _ => word.get_or_insert_with(String::new).push(c),
        }
    }
    words.extend(word);
    words
}

/// FNV-1a 64 of `bytes`.
fn fnv1a64(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |hash, &byte| {
        (hash ^ u64::from(byte)).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

fn copy_tree(from: &Path, to: &Path) {
    fs::create_dir_all(to).unwrap();
    for entry in fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        let target = to.join(entry.file_name());
        if entry.file_type().unwrap().is_dir() {
            copy_tree(&entry.path(), &target);
        } else {
            fs::copy(entry.path(), target).unwrap();
        }
    }
}

/// `text` of a `text` operation with `\n`, `\r`, `\t`, `\\` and `<RUN>` replaced.
fn unescape(text: &str, run: &str) -> String {
    let mut out = String::new();
    let mut rest = text;
    while let Some(c) = rest.chars().next() {
        if let Some(after) = rest.strip_prefix("<RUN>") {
            out.push_str(run);
            rest = after;
        } else if c == '\\' && rest.len() > 1 && "nrt\\".contains(&rest[1..2]) {
            out.push(match &rest[1..2] {
                "n" => '\n',
                "r" => '\r',
                "t" => '\t',
                _ => '\\',
            });
            rest = &rest[2..];
        } else {
            out.push(c);
            rest = &rest[c.len_utf8()..];
        }
    }
    out
}

fn hex_bytes(hex: &str) -> Vec<u8> {
    (0..hex.len() / 2)
        .map(|i| u8::from_str_radix(&hex[2 * i..2 * i + 2], 16).unwrap())
        .collect()
}

fn set_mode_644(path: &Path) {
    use std::os::unix::fs::PermissionsExt;
    fs::set_permissions(path, fs::Permissions::from_mode(0o644)).unwrap();
}

/// Makes the fresh run directory `dir` and gives its path as a run in it reads it, which NCBI's
/// report prints in the paths of the volumes: the working directory's path without links, as
/// `getcwd` gives it (on macOS `/var` of the temporary directory is a link to `/private/var`).
fn fresh_run_dir(dir: &Path) -> PathBuf {
    let _ = fs::remove_dir_all(dir);
    fs::create_dir_all(dir).unwrap();
    dir.canonicalize().unwrap()
}

/// Builds `run/in`, `run/home` and `run/cases/<dir>` by the operations of `setup.tsv` for the
/// case directory `dir` in the fresh run directory `run` (the tests of a closed pipe,
/// `tool_logfile_closed_pipe`): the run directory as a run reads it (`fresh_run_dir`) and the
/// directory `run/cases/<dir>` in it.
pub(crate) fn build_case_dir(run: &Path, dir: &str) -> (PathBuf, PathBuf) {
    let run = fresh_run_dir(run);
    let row = Row {
        id: String::new(),
        dir: dir.to_string(),
        env: Vec::new(),
        seed: String::new(),
        args: String::new(),
    };
    build(&run, &row);
    let case = run.join("cases").join(dir);
    (run, case)
}

/// Builds `run/in`, `run/home` and `run/cases/<dir>` of `row` by the operations of `setup.tsv`.
fn build(run: &Path, row: &Row) {
    let run_text = run.to_str().unwrap();
    copy_tree(&base_in(), &run.join("in"));
    fs::create_dir_all(run.join("home")).unwrap();
    let dir = run.join("cases").join(&row.dir);
    fs::create_dir_all(&dir).unwrap();
    let files = fixtures().join("files");
    let table = fs::read_to_string(fixtures().join("setup.tsv")).unwrap();
    for line in table
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let part: Vec<&str> = line.split('\t').collect();
        if part[0] != row.dir {
            continue;
        }
        let (op, a) = (part[1], &part[2..]);
        match op {
            "db" => {
                let sub = a.get(1).copied().unwrap_or(".");
                let prefix = a.get(2).copied().unwrap_or("");
                let target = dir.join(sub);
                fs::create_dir_all(&target).unwrap();
                let stem = format!("{}.", a[0]);
                for entry in fs::read_dir(base_in()).unwrap() {
                    let name = entry.unwrap().file_name().to_string_lossy().into_owned();
                    if name.starts_with(&stem) {
                        let to = target.join(format!("{prefix}{name}"));
                        fs::copy(base_in().join(&name), &to).unwrap();
                        set_mode_644(&to);
                    }
                }
            }
            "tax" => {
                for name in ["taxdb.bti", "taxdb.btd"] {
                    fs::copy(files.join("tax").join(a[0]).join(name), dir.join(name)).unwrap();
                }
            }
            "put" => {
                let to = dir.join(a[0]);
                fs::create_dir_all(to.parent().unwrap()).unwrap();
                fs::copy(files.join(a[1]), &to).unwrap();
                set_mode_644(&to);
            }
            "cp" => {
                fs::copy(dir.join(a[0]), dir.join(a[1])).unwrap();
            }
            "rm" => fs::remove_file(dir.join(a[0])).unwrap(),
            "trunc" => {
                let path = dir.join(a[0]);
                let mut bytes = fs::read(&path).unwrap();
                let size = if a[1] == "half" {
                    bytes.len() / 2
                } else if let Some(drop) = a[1].strip_prefix('-') {
                    bytes.len() - drop.parse::<usize>().unwrap()
                } else {
                    a[1].parse().unwrap()
                };
                bytes.truncate(size);
                fs::write(path, bytes).unwrap();
            }
            "poke" => {
                let path = dir.join(a[0]);
                let mut bytes = fs::read(&path).unwrap();
                let at: usize = a[1].parse().unwrap();
                let value = hex_bytes(a[2]);
                bytes[at..at + value.len()].copy_from_slice(&value);
                fs::write(path, bytes).unwrap();
            }
            "text" => {
                let text = unescape(a.get(1).copied().unwrap_or(""), run_text);
                fs::write(dir.join(a[0]), text).unwrap();
            }
            "mkdir" => fs::create_dir_all(dir.join(a[0])).unwrap(),
            "link" => std::os::unix::fs::symlink(a[1], dir.join(a[0])).unwrap(),
            other => panic!("unknown setup operation {other}"),
        }
    }
}

/// Every file below `dir` with its bytes, by its `/`-separated path relative to `dir`
/// (links to directories are not followed).
fn listing(dir: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut found = BTreeMap::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(at) = stack.pop() {
        for entry in fs::read_dir(&at).unwrap() {
            let entry = entry.unwrap();
            let path = entry.path();
            let kind = entry.file_type().unwrap();
            if kind.is_dir() {
                stack.push(path);
            } else if kind.is_symlink() && path.is_dir() {
                continue;
            } else if let Ok(bytes) = fs::read(&path) {
                let relative = path.strip_prefix(dir).unwrap();
                let parts: Vec<String> = relative
                    .components()
                    .map(|part| part.as_os_str().to_string_lossy().into_owned())
                    .collect();
                found.insert(parts.join("/"), bytes);
            }
        }
    }
    found
}

/// What a run gave: stdout, stderr, exit status, and the files it made, changed or removed
/// (`path\tsize\tdigest`).
type Run = (Vec<u8>, Vec<u8>, i32, String);

/// `bytes` with the run's directory `dir` replaced by `<RUN>`.
fn with_run(bytes: &[u8], dir: &Path) -> Vec<u8> {
    let run = dir.as_os_str().as_encoded_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i..].starts_with(run) {
            out.extend_from_slice(b"<RUN>");
            i += run.len();
        } else {
            out.push(bytes[i]);
            i += 1;
        }
    }
    out
}

/// A command of `binary` with no LOSAT, NCBI or BLAST variable, run in `cwd` in UTC with `home` as
/// its home directory.
fn command(binary: &Path, cwd: &Path, home: &Path, row: &Row) -> Command {
    let mut command = Command::new(binary);
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") || text.starts_with("NCBI_") || text.starts_with("BLAST") {
            command.env_remove(&name);
        }
    }
    command.env("NCBI_CONFIG_PATH", home);
    empty_home(&mut command, home);
    command
        .env("TZ", "UTC")
        .env("LC_ALL", "C")
        .env("BLAST_USAGE_REPORT", "false");
    for (name, value) in &row.env {
        command.env(name, value);
    }
    command.current_dir(cwd);
    command
}

/// The run of `binary` (`losat`, or the library's example) with `blastdbcheck` for `row` in the
/// fresh run directory `dir`.
fn run(binary: &Path, dir: &Path, row: &Row) -> Run {
    let dir = fresh_run_dir(dir);
    build(&dir, row);
    let before = listing(&dir);
    let cwd = dir.join("cases").join(&row.dir);
    let arguments: Vec<String> = words(&row.args)
        .into_iter()
        .map(|word| word.replace("<RUN>", dir.to_str().unwrap()))
        .collect();
    let io = dir.with_extension("io");
    fs::create_dir_all(&io).unwrap();
    let mut child = command(binary, &cwd, &dir.join("home"), row)
        .arg("blastdbcheck")
        .args(&arguments)
        .stdin(Stdio::null())
        .stdout(fs::File::create(io.join("out")).unwrap())
        .stderr(fs::File::create(io.join("err")).unwrap())
        .spawn()
        .unwrap();
    let started = Instant::now();
    let status = loop {
        if let Some(status) = child.try_wait().unwrap() {
            break status.code().unwrap_or(-1);
        }
        if started.elapsed() > Duration::from_secs(120) {
            let _ = child.kill();
            let _ = child.wait();
            break -2;
        }
        std::thread::sleep(Duration::from_millis(10));
    };
    let read = |name: &str| {
        let mut bytes = Vec::new();
        fs::File::open(io.join(name))
            .unwrap()
            .read_to_end(&mut bytes)
            .unwrap();
        bytes
    };
    let (stdout, stderr) = (read("out"), read("err"));
    let _ = fs::remove_dir_all(&io);
    let after = listing(&dir);
    let mut files = String::new();
    for (path, bytes) in &after {
        if before.get(path) == Some(bytes) {
            continue;
        }
        let bytes = with_run(bytes, &dir);
        files.push_str(&format!(
            "{path}\t{}\t{:016x}\n",
            bytes.len(),
            fnv1a64(&bytes)
        ));
    }
    for path in before.keys().filter(|path| !after.contains_key(*path)) {
        files.push_str(&format!("{path}\tREMOVED\t-\n"));
    }
    (
        with_run(&stdout, &dir),
        with_run(&stderr, &dir),
        status,
        files,
    )
}

/// NCBI's run of the row `name`, its standard output and error in LOSAT's words
/// (`losat::wording`). A file the run made whose bytes are frozen (`ncbi/<name>.made/<path>`, the
/// `-logfile` rows: NCBI's exception texts) is given by the size and digest of those bytes in
/// LOSAT's words.
fn expected(name: &str) -> Run {
    let file = |extension: &str| fixtures().join("ncbi").join(format!("{name}.{extension}"));
    let err = losat::wording::losat_bytes(&fs::read(file("err")).unwrap()).into_owned();
    let out = losat::wording::losat_output_bytes(&fs::read(file("out")).unwrap()).into_owned();
    let made = file("made");
    let mut files = String::new();
    for line in fs::read_to_string(file("files")).unwrap().lines() {
        let path = line.split('\t').next().unwrap();
        match fs::read(made.join(path)) {
            Ok(bytes) => {
                let bytes = losat::wording::losat_output_bytes(&bytes);
                files.push_str(&format!(
                    "{path}\t{}\t{:016x}\n",
                    bytes.len(),
                    fnv1a64(&bytes)
                ));
            }
            Err(_) => {
                files.push_str(line);
                files.push('\n');
            }
        }
    }
    (
        out,
        err,
        fs::read_to_string(file("rc"))
            .unwrap()
            .trim()
            .parse()
            .unwrap(),
        files,
    )
}

fn scratch(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("blastdbcheck-{name}-{}", std::process::id()))
}

/// The text of `bytes` for a report, cut to 800 characters.
fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).chars().take(800).collect()
}

/// Every list of rows that LOSAT must refuse.
const REFUSAL_LISTS: [&[&str]; 1] = [&LOSAT_REFUSES];

fn must_refuse(name: &str) -> bool {
    REFUSAL_LISTS.iter().any(|list| list.contains(&name))
}

/// Expected LOSAT output for an approved widened-overflow row (`Q-D2b-OV=A`,
/// `PD-LOSAT-NCBI-DEFECTS` exception 35): exact arithmetic avoids NCBI's signed overflow false
/// errors (`a_ov1`, `a_ov2`, and `-dir .` runs `a_dir`/`a_dir_v1` that visit them) and negative
/// wraparound (`ends_intmin`), keeping every other line and warning identical to NCBI.
fn expected_widened(name: &str) -> Run {
    if matches!(name, "a_dir" | "a_dir_v1") {
        let (out, err, rc, files) = expected(name);
        let text = String::from_utf8(out).unwrap();
        let adjusted = text
            .replace(
                "  <RUN>/cases/a/ov1.pal / AliasFileTest:   [ERROR] FIRST_OID not paired with LAST_OID\n",
                "",
            )
            .replace(
                "  <RUN>/cases/a/ov2.pal / AliasFileTest:   [ERROR] OIDLIST cannot be provided without MAXOID , LENGTH, or NSEQ\n",
                "",
            )
            .replace(
                " Result=FAILURE. 21 errors reported in 26 alias(es).\n",
                " Result=FAILURE. 19 errors reported in 26 alias(es).\n",
            )
            .replace("Total errors: 39\n", "Total errors: 37\n");
        return (adjusted.into_bytes(), err, rc, files);
    }
    let alias_ok = |alias: &str, warn: &str| -> Vec<u8> {
        let mut s = String::from(concat!(
            "Writing messages to <stdout> at verbosity (Detailed)\n",
            "ISAM testing is ENABLED.\n",
            "Legacy testing is DISABLED.\n",
            "TaxID testing is DISABLED.\n",
            "Testing every 100-th OID.\n",
            "\n",
            "Testing 1 volume(s).\n",
            " <RUN>/cases/a/p5\n",
            " Result=SUCCESS. No errors reported for 1 volume(s).\n",
            "Testing 1 alias(es).\n",
        ));
        s.push_str(&format!(" <RUN>/cases/a/{alias}\n{warn}"));
        s.push_str(" Result=SUCCESS. No errors reported for 1 alias(es).\n");
        s.into_bytes()
    };
    let (out, rc): (Vec<u8>, i32) = match name {
        "a_ov1" => (alias_ok("ov1.pal", ""), 0),
        "a_ov2" => (
            alias_ok(
                "ov2.pal",
                "  <RUN>/cases/a/ov2.pal / AliasFileTest:   [WARNING] oidlist file gi.gil does not have .msk extension\n",
            ),
            0,
        ),
        "ends_intmin" => (
            concat!(
                "Writing messages to <stdout> at verbosity (Minutiae)\n",
                "ISAM testing is ENABLED.\n",
                "Legacy testing is DISABLED.\n",
                "TaxID testing is DISABLED.\n",
                "Testing first -2147483648 and last -2147483648 OIDs.\n",
                "\n",
                "Testing 1 volume(s).\n",
                " <RUN>/in/p5\n",
                "  <RUN>/in/p5 / EndPoints: <testing -2147483648 OIDs at each end>\n",
                "  <RUN>/in/p5 / EndPoints:     Failed during headers, oid 2147483657: OID not found\n",
                "\n",
                "  <RUN>/in/p5 / EndPoints:       Status for OID 2147483657: FAIL\n",
                " Result=FAILURE. 1 errors reported in 1 volume(s).\n",
                "Testing 0 alias(es).\n",
                " Result=SUCCESS. No errors reported for 0 alias(es).\n",
                "\n",
                "Total errors: 1\n",
            )
            .as_bytes()
            .to_vec(),
            1,
        ),
        _ => panic!("unexpected approved widened row {name}"),
    };
    (out, Vec::new(), rc, String::new())
}

/// The library API's refusal of `-xmlhelp`.
const XMLHELP_REFUSAL: &[u8] = b"Error: the option -xmlhelp runs on the command line of LOSAT's \
    BLASTDBCHECK only: the library API and the Web engine do not write NCBI's XML description of \
    the arguments\n";

/// The rows whose run by `binary` differs from NCBI's, but for those that the clock seeds
/// (`seed`), which no run of a process repeats (`library`: the example, which ends every failure
/// with exit status 1).
fn rows_that_differ(binary: &Path, library: bool) -> Vec<String> {
    let tag = if library { "lib" } else { "cli" };
    let mut differ = Vec::new();
    for row in rows() {
        if row.seed != "-" {
            continue;
        }
        let name = row.id.clone();
        let dir = scratch(&format!("{tag}-{name}"));
        let got = run(binary, &dir, &row);
        if must_refuse(&name) {
            let refused = got.2 == 1
                && got.1.starts_with(b"Error: ")
                && text(&got.1).contains("not supported by LOSAT");
            if !refused {
                eprintln!(
                    "--- {name}: expected LOSAT's refusal, got status {}\nstderr: {:?}\nfiles:\n{}",
                    got.2,
                    text(&got.1),
                    got.3
                );
                differ.push(name);
            } else {
                let _ = fs::remove_dir_all(&dir);
            }
            continue;
        }
        let mut want = if APPROVED_WIDENED_OVERFLOW.contains(&name.as_str()) {
            expected_widened(&name)
        } else {
            expected(&name)
        };
        if library {
            want.2 = i32::from(want.2 != 0);
            if words(&row.args).iter().any(|word| word == "-xmlhelp") {
                // The library API writes no XML of the arguments: it refuses the option.
                want = (Vec::new(), XMLHELP_REFUSAL.to_vec(), 1, String::new());
            }
        }
        if got != want {
            eprintln!(
                "--- {name}: LOSAT status {}, expected {}\nLOSAT stdout: {:?}\nexpected stdout:  {:?}\n\
                 LOSAT stderr: {:?}\nexpected stderr:  {:?}\nLOSAT files:\n{}expected files:\n{}",
                got.2,
                want.2,
                text(&got.0),
                text(&want.0),
                text(&got.1),
                text(&want.1),
                got.3,
                want.3,
            );
            differ.push(name);
        } else {
            let _ = fs::remove_dir_all(&dir);
        }
    }
    differ
}

#[test]
fn blastdbcheck_gives_ncbis_bytes() {
    let differ = rows_that_differ(Path::new(env!("CARGO_BIN_EXE_losat")), false);
    assert!(
        differ.is_empty(),
        "rows that differ from expected: {differ:?}"
    );
}

#[test]
fn blastdbcheck_through_the_library_gives_the_command_line_s_bytes() {
    let differ = rows_that_differ(&example_binary("library_command_line"), true);
    assert!(
        differ.is_empty(),
        "rows that differ through the library: {differ:?}"
    );
}

/// Every id in the refusal and approved-exception lists names a row of the table, and no row is in
/// two lists.
#[test]
fn refusal_lists_name_rows() {
    let ids: Vec<String> = rows().into_iter().map(|row| row.id).collect();
    let mut seen = Vec::new();
    for name in REFUSAL_LISTS
        .iter()
        .flat_map(|list| list.iter())
        .chain(APPROVED_WIDENED_OVERFLOW.iter())
    {
        assert!(ids.iter().any(|id| id == name), "no row {name}");
        assert!(!seen.contains(name), "{name} is in two lists");
        seen.push(name);
    }
}

const PROT_ALL_FASTA: [&str; 6] = ["-db", "p4", "-dbtype", "prot", "-entry", "all"];
const PROT_ALL_FMT: [&str; 8] = [
    "-db", "p4", "-dbtype", "prot", "-entry", "all", "-outfmt", "%o %l %t",
];

fn copy_base_db(dst: &Path, stem: &str) {
    fs::create_dir_all(dst).unwrap();
    let prefix = format!("{stem}.");
    for entry in fs::read_dir(base_in()).unwrap() {
        let entry = entry.unwrap();
        let name = entry.file_name().into_string().unwrap();
        if name.starts_with(&prefix) {
            fs::copy(entry.path(), dst.join(name)).unwrap();
        }
    }
}

/// D2b-3 cross-program parity: `blastdbcmd`, `blastp`, and `blastn` share the same 4 KiB
/// last-page zero-read behavior in `seqdb` and match NCBI BLAST+ 2.17.0 on the same truncated
/// inputs (`p4_pin_10`, `p4_pin_cut`, `p4_psq_half`, `p4_phr_half`, `n4_nsq_half`).
#[test]
fn zero_page_cross_program_parity() {
    let run_prog = |dir: &Path, sub: &str, args: &[&str]| -> (Vec<u8>, Vec<u8>, i32) {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_losat"));
        cmd.arg(sub)
            .args(args)
            .current_dir(dir)
            .stdin(Stdio::null())
            .env_clear()
            .env("PATH", "/usr/bin:/bin")
            .env("TZ", "UTC")
            .env("LC_ALL", "C");
        let out = cmd.output().unwrap();
        (out.stdout, out.stderr, out.status.code().unwrap_or(-1))
    };
    let cp_db = copy_base_db;

    let root = scratch("zp-xprog");
    fs::create_dir_all(&root).unwrap();
    let q_prot = root.join("q.faa");
    fs::write(&q_prot, b">q\nCSNFRHATLYNGCRFTMHYLCSNFRHATLYNGCRFTMHYL\n").unwrap();
    let q_nucl = root.join("q.fna");
    fs::write(
        &q_nucl,
        b">qn\nATGAAACCCTTTGGGCCCAAATTTGGGCCCAAATTTGGGCCCAAATTTGGGCCCAAATTT\n",
    )
    .unwrap();
    let q_prot_s = q_prot.to_str().unwrap();
    let q_nucl_s = q_nucl.to_str().unwrap();
    let blastp_args = ["-query", q_prot_s, "-db", "p4", "-outfmt", "6"];
    let prot_all_args = PROT_ALL_FMT;
    let run_ok = |dir: &Path, sub: &str, args: &[&str]| -> Vec<u8> {
        let (out, err, rc) = run_prog(dir, sub, args);
        assert_eq!((rc, err.as_slice()), (0, b"".as_slice()));
        out
    };
    let run_bp = |dir: &Path| run_prog(dir, "blastp", &blastp_args);
    let run_bp_ok = |dir: &Path| run_ok(dir, "blastp", &blastp_args);

    // 1. p4_pin_10: blastdbcmd -info sees 0 sequences; blastp exits 3 with memory map error.
    let d = root.join("p4_pin10");
    cp_db(&d, "p4");
    fs::OpenOptions::new()
        .write(true)
        .open(d.join("p4.pin"))
        .unwrap()
        .set_len(10)
        .unwrap();
    let out = run_ok(&d, "blastdbcmd", &["-db", "p4", "-dbtype", "prot", "-info"]);
    assert!(
        text(&out).contains("\t0 sequences; 0 total residues\n"),
        "{}",
        text(&out)
    );
    let (out, err, rc) = run_bp(&d);
    assert_eq!((rc, out.as_slice()), (3, b"".as_slice()));
    assert_eq!(err, b"LOSAT engine error: Database memory map file error\n");

    // 2. p4_pin_cut (-8 bytes): blastdbcmd prints signed negative lengths -364 and -1; blastp hits XP_000104.1.
    let d = root.join("p4_pincut");
    cp_db(&d, "p4");
    let pin_len = fs::metadata(d.join("p4.pin")).unwrap().len();
    fs::OpenOptions::new()
        .write(true)
        .open(d.join("p4.pin"))
        .unwrap()
        .set_len(pin_len - 8)
        .unwrap();
    let out = run_ok(&d, "blastdbcmd", &prot_all_args);
    assert_eq!(
        text(&out),
        concat!(
            "0 60 alpha protein\n",
            "1 45 beta predicted protein\n",
            "2 70 gamma protein\n",
            "3 50 delta predicted protein\n",
            "4 40 epsilon protein\n",
            "5 55 zeta protein\n",
            "6 35 pir protein\n",
            "7 -364 prf protein\n",
            "8 -1 local protein\n",
        )
    );
    let out = run_bp_ok(&d);
    assert_eq!(
        text(&out),
        "q\tXP_000104.1\t100.000\t40\t0\t0\t1\t40\t1\t40\t2.85e-28\t82.8\n\
         q\tXP_000104.1\t100.000\t30\t0\t0\t1\t30\t21\t50\t2.81e-20\t62.4\n"
    );

    // 3. p4_psq_half: zero-filled trailing protein bytes cut the alignment at residue 31 in blastp.
    let d = root.join("p4_psqhalf");
    cp_db(&d, "p4");
    let psq_len = fs::metadata(d.join("p4.psq")).unwrap().len();
    fs::OpenOptions::new()
        .write(true)
        .open(d.join("p4.psq"))
        .unwrap()
        .set_len(psq_len / 2)
        .unwrap();
    let out = run_bp_ok(&d);
    assert_eq!(
        text(&out),
        "q\tXP_000104.1\t100.000\t31\t0\t0\t1\t31\t1\t31\t2.62e-21\t65.1\n\
         q\tXP_000104.1\t100.000\t20\t0\t0\t21\t40\t1\t20\t5.39e-13\t44.3\n"
    );

    // 4. p4_phr_half: blastdbcmd outputs OIDs 0..3, posts 8 Error (803.7) lines for NUL bytes,
    // then stops with `byte 25: member seqid expected`; blastp exits 255 on zero-filled header.
    let d = root.join("p4_phrhalf");
    cp_db(&d, "p4");
    let phr_len = fs::metadata(d.join("p4.phr")).unwrap().len();
    fs::OpenOptions::new()
        .write(true)
        .open(d.join("p4.phr"))
        .unwrap()
        .set_len(phr_len / 2)
        .unwrap();
    let (out, err, rc) = run_prog(&d, "blastdbcmd", &prot_all_args);
    assert_eq!(rc, 1);
    assert_eq!(
        text(&out),
        "0 60 alpha protein\n1 45 beta predicted protein\n2 70 gamma protein\n3 50 delta predicted protein\n"
    );
    let err_s = String::from_utf8_lossy(&err);
    assert_eq!(
        err_s
            .matches("Error: (803.7) [blastdbcmd] Blast-def-line-set.E.title\n")
            .count(),
        8,
        "{err_s}"
    );
    assert!(
        err_s.ends_with("Error: [blastdbcmd] byte 25: member seqid expected\n"),
        "{err_s}"
    );
    let (out, err, rc) = run_bp(&d);
    assert_eq!((rc, out.as_slice()), (255, b"".as_slice()));
    assert_eq!(
        text(&err),
        "Error: byte 0: unexpected tag: None (0), should be constructed/None (32) ( at Blast-def-line-set.[])\n\n"
    );

    // 5. n4_nsq_half: zero-filled trailing 2-bit bytes yield lengths 120, 90, 148, 80 and blastn rc 0.
    let d = root.join("n4_nsqhalf");
    cp_db(&d, "n4");
    let nsq_len = fs::metadata(d.join("n4.nsq")).unwrap().len();
    fs::OpenOptions::new()
        .write(true)
        .open(d.join("n4.nsq"))
        .unwrap()
        .set_len(nsq_len / 2)
        .unwrap();
    let out = run_ok(&d, "blastdbcmd", N4_DBCMD_FMT);
    assert_eq!(
        text(&out),
        "0 120 n one\n1 90 n two predicted\n2 148 n three\n3 80 n four\n"
    );
    let out = run_ok(
        &d,
        "blastn",
        &["-query", q_nucl_s, "-db", "n4", "-outfmt", "6"],
    );
    assert!(out.is_empty(), "{}", text(&out));

    let _ = fs::remove_dir_all(&root);
}

const N4_DBCMD: &[&str] = &["-db", "n4", "-dbtype", "nucl", "-entry", "all"];
const N4_DBCMD_FMT: &[&str] = &[
    "-db", "n4", "-dbtype", "nucl", "-entry", "all", "-outfmt", "%o %l %t",
];
const N4_CHECK: &[&str] = &["-db", "n4", "-dbtype", "nucl", "-full"];
const N4_CHECK_V3: &[&str] = &["-db", "n4", "-dbtype", "nucl", "-full", "-verbosity", "3"];

/// Loads a frozen NCBI BLAST+ 2.17.0 cross-program fixture (`nonasc_xprog/<name>.{out,err,rc}`)
/// translated into LOSAT wording.
fn load_nonasc_expected(name: &str) -> (Vec<u8>, Vec<u8>, i32) {
    let base = fixtures().join("nonasc_xprog");
    let out =
        losat::wording::losat_output_bytes(&fs::read(base.join(format!("{name}.out"))).unwrap())
            .into_owned();
    let err = losat::wording::losat_bytes(&fs::read(base.join(format!("{name}.err"))).unwrap())
        .into_owned();
    let rc: i32 = fs::read_to_string(base.join(format!("{name}.rc")))
        .unwrap()
        .trim()
        .parse()
        .unwrap();
    (out, err, rc)
}

/// Runs a `losat <subcommand>` with clean environment (plus `vars`) and `<RUN>` substitution
/// against `root`, optionally wrapped by an executable prefix (such as `["taskset", "-c", "0"]`).
fn run_losat_sub_prefixed(
    root: &Path,
    dir: &Path,
    prefix: &[&str],
    vars: &[(&str, &str)],
    sub: &str,
    args: &[&str],
) -> (Vec<u8>, Vec<u8>, i32) {
    let home = root.join("home");
    fs::create_dir_all(&home).unwrap();
    let mut sub_cmd = if let Some((prog, rest)) = prefix.split_first() {
        let mut cmd = Command::new(prog);
        cmd.args(rest).arg(env!("CARGO_BIN_EXE_losat"));
        cmd
    } else {
        Command::new(env!("CARGO_BIN_EXE_losat"))
    };
    sub_cmd
        .arg(sub)
        .args(args)
        .current_dir(dir)
        .stdin(Stdio::null())
        .env_clear()
        .env("PATH", "/usr/bin:/bin")
        .env("TZ", "UTC")
        .env("LC_ALL", "C");
    empty_home(&mut sub_cmd, &home);
    sub_cmd
        .env("NCBI_CONFIG_PATH", &home)
        .env("BLAST_USAGE_REPORT", "false")
        .envs(vars.iter().copied());
    if let Some(log) = std::env::var_os("LOSAT_BLASTX_WORKER_LOG") {
        sub_cmd.env("LOSAT_BLASTX_WORKER_LOG", log);
    }
    let out = sub_cmd.output().unwrap();
    (
        with_run(&out.stdout, root),
        with_run(&out.stderr, root),
        out.status.code().unwrap_or(-1),
    )
}

/// Runs a `losat <subcommand>` with clean environment and `<RUN>` substitution against `root`.
fn run_losat_sub(root: &Path, dir: &Path, sub: &str, args: &[&str]) -> (Vec<u8>, Vec<u8>, i32) {
    run_losat_sub_prefixed(root, dir, &[], &[], sub, args)
}

/// Cross-program parity for non-ascending index offsets (`d_p4_nonasc_seq`, `d_p4_nonasc_hdr`,
/// `n4_amb_eq_start`, `n4_amb_gt_next`, `n4_amb0_eq_0`) across `blastdbcmd`, `blastp`, `blastx`,
/// `psiblast`, `blastn`, and `blastdbcheck` (under `[profile.test]` with overflow checks enabled)
/// against frozen NCBI BLAST+ 2.17.0 outputs in `nonasc_xprog/`.
#[test]
fn nonasc_cross_program_parity() {
    let root = scratch("nonasc-xprog");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();

    let cp_db = |dst: &Path, stem: &str, with_tax: bool| {
        copy_base_db(dst, stem);
        if with_tax {
            let tax = fixtures().join("files/tax/good");
            for f in ["taxdb.bti", "taxdb.btd"] {
                fs::copy(tax.join(f), dst.join(f)).unwrap();
            }
        }
    };
    let poke = |path: PathBuf, at: usize, hex: &str| {
        let mut b = fs::read(&path).unwrap();
        let v = hex_bytes(hex);
        b[at..at + v.len()].copy_from_slice(&v);
        fs::write(path, b).unwrap();
    };
    let assert_refused = |label: &str, got: (Vec<u8>, Vec<u8>, i32)| {
        assert_eq!(got.2, 1, "{label}: expected rc=1, err={:?}", text(&got.1));
        assert!(
            got.1.starts_with(b"Error: ") && text(&got.1).contains("not supported by LOSAT"),
            "{label}: expected LOSAT refusal, got stderr={:?}",
            text(&got.1)
        );
    };

    let q3 = root.join("q3.faa");
    fs::write(&q3, b">q3\nCSNFRHATLYNGCRFTMHYLCSNFRHATLYNGCRFTMHYL\n").unwrap();
    let q3_dna = root.join("q3_dna.fna");
    fs::write(
        &q3_dna,
        b">q3_dna\n\
          TGCTCCAACTTCCGCCACGCAACGCTGTACAATGGCTGCCGCTTCACGATGCACTACCTG\
          TGCTCCAACTTCCGCCACGCAACGCTGTACAATGGCTGCCGCTTCACGATGCACTACCTG\n",
    )
    .unwrap();
    let q2 = root.join("q2.faa");
    fs::write(&q2, b">q2\nRKFVIYQLDPFWRIVLEYPDRKFVIYQLDPFWRIVLEYPD\n").unwrap();
    let q4 = root.join("q4.faa");
    fs::write(&q4, b">q4\nKDWNCQIETHWPKCNEVQHTKDWNCQIETHWPKCNEVQHT\n").unwrap();
    let qn = root.join("qn.fna");
    fs::write(
        &qn,
        b">qn\nAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTG\n",
    )
    .unwrap();
    let (q3s, q3ds, q2s, q4s, qns) = (
        q3.to_str().unwrap(),
        q3_dna.to_str().unwrap(),
        q2.to_str().unwrap(),
        q4.to_str().unwrap(),
        qn.to_str().unwrap(),
    );

    let neg_gi = root.join("neg_gi.txt");
    fs::write(&neg_gi, b"103\n").unwrap();
    let pos_gi = root.join("pos_gi.txt");
    fs::write(&pos_gi, b"101\n102\n104\n105\n106\n").unwrap();
    let neg_si = root.join("neg_si.txt");
    fs::write(&neg_si, b"AAB00103.2\n").unwrap();
    let n4_neg_gi = root.join("n4_neg_gi.txt");
    fs::write(&n4_neg_gi, b"302\n").unwrap();
    let neg_gi2 = root.join("neg_gi2.txt");
    fs::write(&neg_gi2, b"103\n105\n").unwrap();
    let n4_neg_gi304 = root.join("n4_neg_gi304.txt");
    fs::write(&n4_neg_gi304, b"304\n").unwrap();
    let n4_neg_gi_all = root.join("n4_neg_gi_all.txt");
    fs::write(&n4_neg_gi_all, b"301\n302\n303\n304\n").unwrap();
    let (neg_gis, pos_gis, neg_sis, n4_neg_gis) = (
        neg_gi.to_str().unwrap(),
        pos_gi.to_str().unwrap(),
        neg_si.to_str().unwrap(),
        n4_neg_gi.to_str().unwrap(),
    );
    let (neg_gi2s, n4_neg_gi304s, n4_neg_gi_alls) = (
        neg_gi2.to_str().unwrap(),
        n4_neg_gi304.to_str().unwrap(),
        n4_neg_gi_all.to_str().unwrap(),
    );

    // 1. d_p4_nonasc_seq (p4.pin@106 = 01f4 -> seq=[1, 62, 500, 179, ...]).
    // At 2+ threads in DB-split mode, NCBI's CSeqDBImpl::x_FillSeqBuffer stops at OID 2 (len=-322)
    // before applying any GI or seqid list; at 1 thread or `-mt_mode 1` (split by queries), NCBI
    // scans all included OIDs.
    let d_seq = root.join("d_p4_nonasc_seq");
    cp_db(&d_seq, "p4", true);
    poke(d_seq.join("p4.pin"), 106, "01f4");
    for (name, sub, args) in [
        (
            "nonasc_seq_dbcmd_fasta",
            "blastdbcmd",
            PROT_ALL_FASTA.to_vec(),
        ),
        ("nonasc_seq_dbcmd_fmt", "blastdbcmd", PROT_ALL_FMT.to_vec()),
        (
            "nonasc_seq_blastp_t1",
            "blastp",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
            ],
        ),
        (
            "nonasc_seq_blastp_t2",
            "blastp",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-num_threads",
                "2",
            ],
        ),
        (
            "nonasc_seq_blastp_t4",
            "blastp",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_blastp_mt1_t4",
            "blastp",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-mt_mode",
                "1",
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_blastp_neggi_t1",
            "blastp",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-negative_gilist",
                neg_gis,
                "-num_threads",
                "1",
            ],
        ),
        (
            "nonasc_seq_blastp_neggi_t4",
            "blastp",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-negative_gilist",
                neg_gis,
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_blastp_gi_t4",
            "blastp",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-gilist",
                pos_gis,
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_blastp_negsi_t4",
            "blastp",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-negative_seqidlist",
                neg_sis,
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_blastp_neggi2_t4",
            "blastp",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-negative_gilist",
                neg_gi2s,
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_blastp_neggi2_t1",
            "blastp",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-negative_gilist",
                neg_gi2s,
                "-num_threads",
                "1",
            ],
        ),
        (
            "nonasc_seq_blastx_t1",
            "blastx",
            vec![
                "-query",
                q3ds,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
            ],
        ),
        (
            "nonasc_seq_blastx_t4",
            "blastx",
            vec![
                "-query",
                q3ds,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_blastx_mt1_t4",
            "blastx",
            vec![
                "-query",
                q3ds,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-mt_mode",
                "1",
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_blastx_neggi_t1",
            "blastx",
            vec![
                "-query",
                q3ds,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-negative_gilist",
                neg_gis,
                "-num_threads",
                "1",
            ],
        ),
        (
            "nonasc_seq_blastx_neggi_t4",
            "blastx",
            vec![
                "-query",
                q3ds,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-negative_gilist",
                neg_gis,
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_blastx_gi_t4",
            "blastx",
            vec![
                "-query",
                q3ds,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-gilist",
                pos_gis,
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_blastx_negsi_t4",
            "blastx",
            vec![
                "-query",
                q3ds,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-negative_seqidlist",
                neg_sis,
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_blastx_neggi2_t4",
            "blastx",
            vec![
                "-query",
                q3ds,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-negative_gilist",
                neg_gi2s,
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_psiblast_t1",
            "psiblast",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
            ],
        ),
        (
            "nonasc_seq_psiblast_t4",
            "psiblast",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_seq_psiblast_neggi2_t4",
            "psiblast",
            vec![
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-negative_gilist",
                neg_gi2s,
                "-num_threads",
                "4",
            ],
        ),
    ] {
        let got = run_losat_sub(&root, &d_seq, sub, &args);
        let want = load_nonasc_expected(name);
        assert_eq!(got, want, "{name}");
    }
    // Under Linux CPU affinity (`taskset -c 0`), NCBI's `CSystemInfo::GetCpuCount` still counts
    // online CPUs (`_SC_NPROCESSORS_ONLN`) and keeps the 4-thread DB-split stop on both unfiltered
    // and list-filtered searches.
    #[cfg(target_os = "linux")]
    if Command::new("taskset")
        .args(["-c", "0", "true"])
        .status()
        .is_ok_and(|s| s.success())
    {
        let base = [
            "-query",
            q3s,
            "-db",
            "p4",
            "-outfmt",
            "6",
            "-num_threads",
            "4",
        ];
        for (name, extra) in [
            ("nonasc_seq_blastp_t4", &[][..]),
            ("nonasc_seq_blastp_neggi_t4", &["-negative_gilist", neg_gis]),
        ] {
            let mut args = base.to_vec();
            args.extend_from_slice(extra);
            let got = run_losat_sub_prefixed(
                &root,
                &d_seq,
                &["taskset", "-c", "0"],
                &[],
                "blastp",
                &args,
            );
            let want = load_nonasc_expected(name);
            assert_eq!(got, want, "{name} under taskset -c 0");
        }
    }

    // 2. d_p4_nonasc_hdr (p4.pin@68 = 00000000 -> hdr=[0, 79, 167, 0, 334, ...]).
    let d_hdr = root.join("d_p4_nonasc_hdr");
    cp_db(&d_hdr, "p4", true);
    poke(d_hdr.join("p4.pin"), 68, "00000000");
    for (name, sub, args) in [
        (
            "nonasc_hdr_dbcmd_fasta",
            "blastdbcmd",
            PROT_ALL_FASTA.to_vec(),
        ),
        ("nonasc_hdr_dbcmd_fmt", "blastdbcmd", PROT_ALL_FMT.to_vec()),
        (
            "nonasc_hdr_blastp_q2_t1",
            "blastp",
            vec![
                "-query",
                q2s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
            ],
        ),
        (
            "nonasc_hdr_blastp_q2_t1",
            "blastp",
            vec![
                "-query",
                q2s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-num_threads",
                "4",
            ],
        ),
        (
            "nonasc_hdr_blastp_q4_t1",
            "blastp",
            vec![
                "-query",
                q4s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
            ],
        ),
        (
            "nonasc_hdr_blastp_q4_t1",
            "blastp",
            vec![
                "-query",
                q4s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-num_threads",
                "4",
            ],
        ),
    ] {
        let got = run_losat_sub(&root, &d_hdr, sub, &args);
        let want = load_nonasc_expected(name);
        assert_eq!(got, want, "{name}");
    }
    // OID 3's header range [0, 334) decodes OID 0's gi|101: the lookup of that Seq-align id gives
    // OID 0 first, whose Bioseq holds it, so NCBI writes OID 0's names (and OID 3's alignment, at
    // 0.000 % identity in OID 0's letters), as LOSAT does since line DBID hr-2a (the holder that
    // the subject's own lookup gives).
    for t in ["1", "4"] {
        let got = run_losat_sub(
            &root,
            &d_hdr,
            "blastp",
            &[
                "-query",
                q3s,
                "-db",
                "p4",
                "-outfmt",
                "6",
                "-num_threads",
                t,
            ],
        );
        let want = load_nonasc_expected("nonasc_hdr_blastp_q3_t1");
        assert_eq!(got, want, "nonasc_hdr_blastp_q3_t{t}");
    }

    // 3. n4_amb_eq_start (n4.nin@100 = 00000020 -> amb[1] = seq[1] = 32; length = -4 inside mapping).
    // Deterministic in blastn, blastdbcmd, and blastdbcheck; blastn -t 4 stops at OID 1 via
    // x_FillSeqBuffer (even when a GI list excludes OID 1). tblastn and tblastx read the same scan
    // (`nonasc_translated_scan_stop_parity`).
    let d_ambeq = root.join("n4_amb_eq_start");
    cp_db(&d_ambeq, "n4", true);
    poke(d_ambeq.join("n4.nin"), 100, "00000020");
    for (name, sub, args) in [
        ("n4_ambeq_dbcmd", "blastdbcmd", N4_DBCMD.to_vec()),
        ("n4_ambeq_dbcmd_fmt", "blastdbcmd", N4_DBCMD_FMT.to_vec()),
        (
            "n4_ambeq_blastn_t1",
            "blastn",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
            ],
        ),
        (
            "n4_ambeq_blastn_t4",
            "blastn",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-num_threads",
                "4",
            ],
        ),
        (
            "n4_ambeq_blastn_mt1_t4",
            "blastn",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-mt_mode",
                "1",
                "-num_threads",
                "4",
            ],
        ),
        (
            "n4_ambeq_blastn_neggi_t1",
            "blastn",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-negative_gilist",
                n4_neg_gis,
                "-num_threads",
                "1",
            ],
        ),
        (
            "n4_ambeq_blastn_neggi_t4",
            "blastn",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-negative_gilist",
                n4_neg_gis,
                "-num_threads",
                "4",
            ],
        ),
        ("n4_ambeq_check", "blastdbcheck", N4_CHECK.to_vec()),
        ("n4_ambeq_check_v3", "blastdbcheck", N4_CHECK_V3.to_vec()),
    ] {
        let got = run_losat_sub(&root, &d_ambeq, sub, &args);
        let want = load_nonasc_expected(name);
        assert_eq!(got, want, "{name}");
    }

    // 4. n4_amb_gt_next (n4.nin@100 = 0000003b -> amb[1] = 59 > next = 55; length = 107).
    // Deterministic in blastdbcmd, blastn -t 1, and blastdbcheck; blastn at 2+ threads aborts in
    // NCBI (SIGABRT) and is refused.
    let d_ambgt = root.join("n4_amb_gt_next");
    cp_db(&d_ambgt, "n4", true);
    poke(d_ambgt.join("n4.nin"), 100, "0000003b");
    for (name, sub, args) in [
        ("n4_ambgt_dbcmd", "blastdbcmd", N4_DBCMD.to_vec()),
        ("n4_ambgt_dbcmd_fmt", "blastdbcmd", N4_DBCMD_FMT.to_vec()),
        (
            "n4_ambgt_blastn_t1",
            "blastn",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
            ],
        ),
        ("n4_ambgt_check", "blastdbcheck", N4_CHECK.to_vec()),
        ("n4_ambgt_check_v3", "blastdbcheck", N4_CHECK_V3.to_vec()),
    ] {
        let got = run_losat_sub(&root, &d_ambgt, sub, &args);
        let want = load_nonasc_expected(name);
        assert_eq!(got, want, "{name}");
    }
    for (label, args) in [
        (
            "n4_ambgt_blastn_t4",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-num_threads",
                "4",
            ],
        ),
        (
            "n4_ambgt_blastn_mt1_t4",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-mt_mode",
                "1",
                "-num_threads",
                "4",
            ],
        ),
    ] {
        let got = run_losat_sub(&root, &d_ambgt, "blastn", &args);
        assert_refused(label, got);
    }

    // 5. n4_amb0_eq_0 (n4.nin@96 = 00000000 -> amb[0] = 0; NCBI reads file[-1] before its mapping
    // and crashes with SIGSEGV). Refused across all programs.
    let d_amb0 = root.join("n4_amb0_eq_0");
    cp_db(&d_amb0, "n4", true);
    poke(d_amb0.join("n4.nin"), 96, "00000000");
    for (sub, args) in [
        ("blastdbcmd", N4_DBCMD.to_vec()),
        (
            "blastn",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
            ],
        ),
        (
            "blastn",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-num_threads",
                "4",
            ],
        ),
        ("blastdbcheck", N4_CHECK.to_vec()),
    ] {
        let got = run_losat_sub(&root, &d_amb0, sub, &args);
        assert_refused(&format!("n4_amb0_eq_0_{sub}"), got);
    }

    // 6. n4_amb_past_end (n4.nin@108 = 10000000 -> amb[3] = 2^28: OID 3's last byte lies 256 MiB
    // past the 114-byte .nsq; NCBI reads it and crashes with SIGSEGV). With `-negative_gilist
    // {304}` (OID 3 excluded) NCBI at 1 thread and `-mt_mode 1` never reads OID 3; at 2+ threads in
    // DB-split mode `x_FillSeqBuffer` reads the excluded OIDs after the last included one up to
    // the iteration range's end and crashes. A list that excludes every OID is scanned the same
    // way. LOSAT refuses those inside-range crashes. For an alias file's `FIRST_OID`/`LAST_OID`
    // range (`n4r`: OIDs 0..2, range end 3), NCBI's loop reads OID 3 at the range's end and
    // crashes at 2+ threads, while LOSAT never reads at or past the range's end and returns the
    // range's valid result (= NCBI's 1-thread bytes; PD-LOSAT-NCBI-DEFECTS approved exception 38,
    // Q-D2-PASTEND=A).
    let d_past = root.join("n4_amb_past_end");
    cp_db(&d_past, "n4", true);
    poke(d_past.join("n4.nin"), 108, "10000000");
    // Alias files whose only filter is an OID range (OIDs 0..2 and 0..1): NCBI's iteration range
    // ends at OID 3 (2).
    fs::write(
        d_past.join("n4r.nal"),
        b"TITLE r\nDBLIST n4\nFIRST_OID 1\nLAST_OID 3\n",
    )
    .unwrap();
    fs::write(
        d_past.join("n4r2.nal"),
        b"TITLE r2\nDBLIST n4\nFIRST_OID 1\nLAST_OID 2\n",
    )
    .unwrap();
    let mut past_refusal: Option<Vec<u8>> = None;
    for (name, args) in [
        (
            "n4_ambpast_blastn_neggi_t1",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-negative_gilist",
                n4_neg_gi304s,
                "-num_threads",
                "1",
            ],
        ),
        (
            "n4_ambpast_blastn_neggi_mt1_t4",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-negative_gilist",
                n4_neg_gi304s,
                "-mt_mode",
                "1",
                "-num_threads",
                "4",
            ],
        ),
        (
            "n4_ambpast_blastn_negall_t1",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-negative_gilist",
                n4_neg_gi_alls,
                "-num_threads",
                "1",
            ],
        ),
        (
            "n4_ambpast_blastn_range3_t1",
            vec![
                "-query",
                qns,
                "-db",
                "n4r",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
            ],
        ),
        (
            "n4_ambpast_blastn_range2_t4",
            vec![
                "-query",
                qns,
                "-db",
                "n4r2",
                "-outfmt",
                "6",
                "-num_threads",
                "4",
            ],
        ),
    ] {
        let got = run_losat_sub(&root, &d_past, "blastn", &args);
        let want = load_nonasc_expected(name);
        assert_eq!(got, want, "{name}");
    }
    // Approved exception 38 (Q-D2-PASTEND=A): NCBI's frozen `n4_ambpast_blastn_range3_t4` crashes
    // (SIGSEGV, rc=-11) reading OID 3 at the end of `n4r`'s range; LOSAT does not read OID 3 and
    // matches `n4_ambpast_blastn_range3_t1` byte-for-byte at any thread count.
    assert_eq!(
        load_nonasc_expected("n4_ambpast_blastn_range3_t4").2,
        -11,
        "n4_ambpast_blastn_range3_t4 provenance"
    );
    let want_range3_t1 = load_nonasc_expected("n4_ambpast_blastn_range3_t1");
    for threads in ["2", "4"] {
        let got = run_losat_sub(
            &root,
            &d_past,
            "blastn",
            &[
                "-query",
                qns,
                "-db",
                "n4r",
                "-outfmt",
                "6",
                "-num_threads",
                threads,
            ],
        );
        assert_eq!(
            got, want_range3_t1,
            "n4_ambpast_blastn_range3_t{threads} (exception 38)"
        );
    }
    for (name, args) in [
        (
            "n4_ambpast_blastn_t1",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-num_threads",
                "1",
            ],
        ),
        (
            "n4_ambpast_blastn_t4",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-num_threads",
                "4",
            ],
        ),
        (
            "n4_ambpast_blastn_neggi_t4",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-negative_gilist",
                n4_neg_gi304s,
                "-num_threads",
                "4",
            ],
        ),
        (
            "n4_ambpast_blastn_negall_t4",
            vec![
                "-query",
                qns,
                "-db",
                "n4",
                "-outfmt",
                "6",
                "-negative_gilist",
                n4_neg_gi_alls,
                "-num_threads",
                "4",
            ],
        ),
    ] {
        // NCBI's frozen result (SIGSEGV, rc=-11, no output) stays beside the row for provenance.
        assert_eq!(load_nonasc_expected(name).2, -11, "{name}");
        let got = run_losat_sub(&root, &d_past, "blastn", &args);
        assert!(got.0.is_empty(), "{name}: stdout {:?}", text(&got.0));
        let err = got.1.clone();
        assert_refused(name, got);
        // Every row refuses as the first (1 thread, no list) does: the same read of OID 3's last
        // byte.
        match &past_refusal {
            None => {
                let past = "byte range 268435455..268435456 passes the end of the file";
                assert!(text(&err).contains(past), "{name}: {:?}", text(&err));
                past_refusal = Some(err);
            }
            Some(first) => assert_eq!(text(&err), text(first), "{name}"),
        }
    }

    let _ = fs::remove_dir_all(&root);
}
/// LOSAT's refusal where NCBI crashes (exit status 1, `Error: ...not supported by LOSAT`, no
/// standard output).
fn assert_tail_refusal(label: &str, got: &(Vec<u8>, Vec<u8>, i32)) {
    assert_eq!(text(&got.0), "", "{label}: stdout");
    assert_eq!(got.2, 1, "{label}: expected rc=1, err={:?}", text(&got.1));
    assert!(
        got.1.starts_with(b"Error: ") && text(&got.1).contains("not supported by LOSAT"),
        "{label}: expected LOSAT refusal, got stderr={:?}",
        text(&got.1)
    );
}

/// What a row of NCBI's frozen results asks of LOSAT: a crash (`SIGSEGV`, `rc=-11`) is refused,
/// anything else is byte-identical (standard output, standard error in LOSAT's words, status).
fn assert_tail_row(label: &str, got: &(Vec<u8>, Vec<u8>, i32), ncbi: (i32, &[u8], &[u8])) {
    if ncbi.0 == -11 {
        assert_tail_refusal(label, got);
        return;
    }
    let out = losat::wording::losat_output_bytes(ncbi.1).into_owned();
    let err = losat::wording::losat_bytes(ncbi.2).into_owned();
    assert_eq!(got, &(out, err, ncbi.0), "{label}");
}

/// The offsets of the arrays of a version 4 nucleotide `.nin`: (number of OIDs, header offsets,
/// sequence offsets, ambiguity offsets), each as a byte position in the file.
fn nin_v4_layout(nin: &[u8]) -> (usize, usize, usize, usize) {
    let be = |at: usize| u32::from_be_bytes(nin[at..at + 4].try_into().unwrap()) as usize;
    let mut at = 8;
    at += 4 + be(at);
    at += 4 + be(at);
    let count = be(at);
    at += 4 + 8 + 4;
    let seq = at + 4 * (count + 1);
    (count, at, seq, seq + 4 * (count + 1))
}

/// Sets the ambiguity offset of OID `oid` of `nin`: `2^28` makes NCBI read the last byte of the
/// sequence far past its file (`SIGSEGV`), the sequence's own start gives the signed length `-4`.
fn poke_amb_offset(nin: &Path, oid: usize, crash: bool) {
    let mut bytes = fs::read(nin).unwrap();
    let (count, _, seq, amb) = nin_v4_layout(&bytes);
    assert!(oid < count);
    let value: [u8; 4] = if crash {
        0x1000_0000u32.to_be_bytes()
    } else {
        bytes[seq + 4 * oid..seq + 4 * oid + 4].try_into().unwrap()
    };
    bytes[amb + 4 * oid..amb + 4 * oid + 4].copy_from_slice(&value);
    fs::write(nin, bytes).unwrap();
}

/// Protein `oid` of the version 4 volume index `pin` gets the length -1: its end (the next start)
/// is set to its start.
fn protein_negative_length(pin: &Path, oid: usize) {
    let mut bytes = fs::read(pin).unwrap();
    let (count, _, seq, _) = nin_v4_layout(&bytes);
    assert!(oid < count);
    let start: [u8; 4] = bytes[seq + 4 * oid..seq + 4 * oid + 4].try_into().unwrap();
    bytes[seq + 4 * (oid + 1)..seq + 4 * (oid + 1) + 4].copy_from_slice(&start);
    fs::write(pin, bytes).unwrap();
}

/// NCBI's frozen result `nonasc_xprog/<label>.{rc,out,err}` as NCBI wrote it: (exit status,
/// standard output, standard error). A label without a frozen row panics, so no row is skipped
/// for a typo.
fn frozen_tail_row(label: &str) -> (i32, Vec<u8>, Vec<u8>) {
    let base = fixtures().join("nonasc_xprog");
    let read = |ext: &str| {
        fs::read(base.join(format!("{label}.{ext}")))
            .unwrap_or_else(|error| panic!("{label}.{ext}: {error}"))
    };
    let rc = String::from_utf8(read("rc"))
        .unwrap()
        .trim()
        .parse()
        .unwrap();
    (rc, read("out"), read("err"))
}

/// LOSAT's result of a row for the closing checks of a test: (exit status, lines of standard
/// output).
fn losat_status(got: &(Vec<u8>, Vec<u8>, i32)) -> (i32, usize) {
    (got.2, got.0.iter().filter(|&&byte| byte == b'\n').count())
}

/// The CPUs that this test may run on (`thread_freeze_support::usable_cpus`): a row of NCBI's
/// results at no more threads than these runs as NCBI ran it (uncapped); a test skips a row at
/// more threads.
fn usable_cpus() -> i64 {
    i64::try_from(thread_freeze_support::usable_cpus()).unwrap_or(i64::MAX)
}

/// The guard of a test of rows at 1, 2 and 4 threads (`threads`: each row's), of which `ran`
/// ran: a row is skipped only for threads past the host's CPUs (`usable_cpus`), so on two CPUs
/// or more (every CI runner) every 1- and 2-thread row runs.
fn assert_rows_ran(test: &str, ran: usize, threads: &[i64]) {
    let cpus = usable_cpus();
    let runnable = threads.iter().filter(|&&t| t <= cpus).count();
    assert_eq!(
        ran,
        runnable,
        "{test}: {ran} of {} rows ran on {cpus} CPUs",
        threads.len()
    );
    assert!(ran > 0, "{test}: no row ran");
}

/// PR #1660 review R6 (`n6db/`: six sequences, OID 1 with the signed length `-4`, OID 5 with
/// its last byte `2^28` past the file): a block that the scan's own gap stops, before a last
/// block whose trailing excluded OID would crash. NCBI's results (`n6_<row>.{out,err,rc}`) are
/// `SIGSEGV` at one thread without a list, and rows without a crash otherwise (OID 0's rows only
/// at 2 and 4 threads); LOSAT is byte-identical, and refuses the crash. A row at more threads
/// than the host's CPUs is skipped (`usable_cpus`).
#[test]
fn nonasc_gap_stop_before_crash_parity() {
    let root = scratch("n6-gapstop");
    let _ = fs::remove_dir_all(&root);
    let db = root.join("db");
    fs::create_dir_all(&db).unwrap();
    let root = root.canonicalize().unwrap();
    let db = db.canonicalize().unwrap();
    let source = fixtures().join("nonasc_xprog/n6db");
    for entry in fs::read_dir(&source).unwrap() {
        let entry = entry.unwrap();
        fs::copy(entry.path(), db.join(entry.file_name())).unwrap();
    }
    let query = root.join("q.fna");
    fs::write(
        &query,
        b">q\nAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTG\n",
    )
    .unwrap();
    let lists = [
        ("neg135", "602\n604\n606\n"),
        ("neg35", "604\n606\n"),
        ("neg5", "606\n"),
    ];
    for (name, gis) in lists {
        fs::write(root.join(format!("{name}.txt")), gis).unwrap();
    }
    let query = query.to_str().unwrap().to_string();
    let mut rows = Vec::new();
    for (named, list) in [
        ("t", None),
        ("neg135_t", Some("neg135")),
        ("neg35_t", Some("neg35")),
        ("neg5_t", Some("neg5")),
    ] {
        for threads in [1i64, 2, 4] {
            rows.push((named, list, threads));
        }
    }
    let cpus = usable_cpus();
    let mut results = BTreeMap::new();
    for &(named, list, threads) in &rows {
        let label = format!("n6_{named}{threads}");
        let ncbi = frozen_tail_row(&label);
        if threads > cpus {
            continue;
        }
        let threads = threads.to_string();
        let mut args = vec!["-query", &query, "-db", "n6", "-outfmt", "6"];
        let list_path;
        if let Some(list) = list {
            list_path = root
                .join(format!("{list}.txt"))
                .to_str()
                .unwrap()
                .to_string();
            args.extend(["-negative_gilist", &list_path]);
        }
        args.extend(["-num_threads", &threads]);
        let got = run_losat_sub(&root, &db, "blastn", &args);
        assert_tail_row(&label, &got, (ncbi.0, &ncbi.1, &ncbi.2));
        results.insert(label, losat_status(&got));
    }
    let threads: Vec<i64> = rows.iter().map(|row| row.2).collect();
    assert_rows_ran(
        "nonasc_gap_stop_before_crash_parity",
        results.len(),
        &threads,
    );
    // LOSAT's results: one thread without a list is refused (NCBI's crash), the lists complete
    // at one thread, and at 2 threads the scan stops at OID 1 (OID 0's rows only).
    assert_eq!(results["n6_t1"], (1, 0));
    assert_eq!(results["n6_neg35_t1"], (0, 15));
    assert_eq!(results["n6_neg5_t1"], (0, 20));
    if cpus >= 2 {
        assert_eq!(results["n6_t2"], (0, 5));
        assert_eq!(results["n6_neg5_t2"], (0, 5));
    }
    let _ = fs::remove_dir_all(&root);
}

/// The sequence file of `pv1` in a row of `nonasc_protein_scan_stop_parity`.
#[derive(Clone, Copy, PartialEq)]
enum Pv1Psq {
    Kept,
    Empty,
    Missing,
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:324-373,684-710
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1783-1838
/// The multithreaded scan of a protein database whose later volume's sequence file has no bytes
/// or is missing (RG-D2 tail R2 review finding 8, R4 review findings 1 and 2). `p2db/` has the
/// volumes `pv0` (GIs 7001-7003) and `pv1` (7004-7006) under an alias `p`; `p2_<row>` (blastp)
/// and `p2x_<row>` (blastx) hold NCBI's results at 1 and 2 threads. The scan reads every raw OID
/// of the iteration range, the excluded ones after the last included one too, up to the first
/// negative length; its first read in `pv1` opens `pv1.psq` (missing: NCBI's memory map error),
/// and a read of a positive length from the empty file crashes (`SIGSEGV`, refused by LOSAT).
/// `gapstop`: OID 1 of `pv0` has the length -1 and the list leaves it out before the block of
/// `pv1`, so the scan stops before `pv1`; `v1gap`: the negative OID is OID 1 of `pv1`;
/// `emptyv1_skipfirst`: no stop before the empty file. `trail`: the list holds only OID 0, so
/// only the excluded OIDs after it reach `pv1` (`trail_neg`: OID 1 of `pv0` of length -1 stops
/// them first). `none`: the list includes no OID; one thread warns that the filtering left no
/// database, two threads read the whole range first. `v1firstneg`: OID 0 of `pv1` has the
/// length -1 and `pv1.psq` is empty: a non-positive length reads nothing, so two threads stop
/// there and one thread crashes at the next OID; with the list of OIDs 0 and 3 nothing is read
/// from the file (blastx: NCBI's error of the length -1). A row at more threads than the host's
/// CPUs is skipped (`usable_cpus`).
#[test]
fn nonasc_protein_scan_stop_parity() {
    use Pv1Psq::{Empty, Kept, Missing};
    let root = scratch("p2-stop");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    let base = fixtures().join("nonasc_xprog");
    let protein_query = root.join("q.faa");
    fs::write(
        &protein_query,
        b">q\nYKNTARICGENSIPVEWIAHQKGPGDFYYRFFAAHHGGLMHVHGHPLANQGFKDMLYWAY\n",
    )
    .unwrap();
    // The codons of the protein query.
    let nucleotide_query = root.join("q.fna");
    fs::write(
        &nucleotide_query,
        concat!(
            ">qn\nTATAAAAATACTGCTCGTATTTGTGGTGAAAATTCTATTCCTGTTGAATGGATTGCTCATCAAAAAGGTCCTGG",
            "TGATTTTTATTATCGTTTTTTTGCTGCTCATCATGGTGGTCTTATGCATGTTCATGGTCATCCTCTTGCTAATCAAGGT",
            "TTTAAAGATATGCTTTATTGGGCTTAT\n"
        ),
    )
    .unwrap();
    // (row, GI list, the OID of length -1, `pv1.psq`, blastx too)
    let cases: [(&str, Option<&str>, Option<(&str, usize)>, Pv1Psq, bool); 13] = [
        (
            "gapstop",
            Some("7001\n7004\n7005\n7006\n"),
            Some(("pv0", 1)),
            Kept,
            false,
        ),
        (
            "gapstop_emptyv1",
            Some("7001\n7004\n7005\n7006\n"),
            Some(("pv0", 1)),
            Empty,
            false,
        ),
        (
            "gapstop_missingv1",
            Some("7001\n7004\n7005\n7006\n"),
            Some(("pv0", 1)),
            Missing,
            false,
        ),
        (
            "v1gap_emptyv1",
            Some("7001\n7006\n"),
            Some(("pv1", 1)),
            Empty,
            false,
        ),
        (
            "v1gap_missingv1",
            Some("7001\n7006\n"),
            Some(("pv1", 1)),
            Missing,
            false,
        ),
        (
            "emptyv1_skipfirst",
            Some("7001\n7006\n"),
            None,
            Empty,
            false,
        ),
        ("trail_missingv1", Some("7001\n"), None, Missing, true),
        (
            "trail_neg_missingv1",
            Some("7001\n"),
            Some(("pv0", 1)),
            Missing,
            true,
        ),
        ("trail_emptyv1", Some("7001\n"), None, Empty, true),
        ("none_missingv1", Some("9999\n"), None, Missing, true),
        (
            "none_neg_missingv1",
            Some("9999\n"),
            Some(("pv0", 1)),
            Missing,
            true,
        ),
        ("v1firstneg_emptyv1", None, Some(("pv1", 0)), Empty, true),
        (
            "v1firstneg_emptyv1_list",
            Some("7001\n7004\n"),
            Some(("pv1", 0)),
            Empty,
            true,
        ),
    ];
    let mut rows = Vec::new();
    for case in cases {
        for program in ["blastp", "blastx"] {
            if program == "blastp" || case.4 {
                for threads in [1i64, 2] {
                    rows.push((case, program, threads));
                }
            }
        }
    }
    let cpus = usable_cpus();
    let mut results = BTreeMap::new();
    for &((named, list, negative_oid, psq, _), program, threads) in &rows {
        let prefix = if program == "blastp" { "p2" } else { "p2x" };
        let label = format!("{prefix}_{named}_t{threads}");
        let ncbi = frozen_tail_row(&label);
        if threads > cpus {
            continue;
        }
        let dir = root.join(format!("run_{label}"));
        fs::create_dir_all(&dir).unwrap();
        for entry in fs::read_dir(base.join("p2db")).unwrap() {
            let entry = entry.unwrap();
            fs::copy(entry.path(), dir.join(entry.file_name())).unwrap();
        }
        fs::write(dir.join("p.pal"), "TITLE p\nDBLIST pv0 pv1\n").unwrap();
        if let Some((volume, oid)) = negative_oid {
            protein_negative_length(&dir.join(format!("{volume}.pin")), oid);
        }
        match psq {
            Kept => {}
            Empty => fs::write(dir.join("pv1.psq"), b"").unwrap(),
            Missing => fs::remove_file(dir.join("pv1.psq")).unwrap(),
        }
        let query = if program == "blastp" {
            &protein_query
        } else {
            &nucleotide_query
        };
        let threads = threads.to_string();
        let mut args = vec![
            "-query",
            query.to_str().unwrap(),
            "-db",
            "p",
            "-outfmt",
            "6",
        ];
        if let Some(list) = list {
            fs::write(dir.join("gl.txt"), list).unwrap();
            args.extend(["-gilist", "gl.txt"]);
        }
        args.extend(["-num_threads", &threads]);
        let got = run_losat_sub(&root, &dir, program, &args);
        assert_tail_row(&label, &got, (ncbi.0, &ncbi.1, &ncbi.2));
        results.insert(label, losat_status(&got));
    }
    let threads: Vec<i64> = rows.iter().map(|row| row.2).collect();
    assert_rows_ran("nonasc_protein_scan_stop_parity", results.len(), &threads);
    // LOSAT's results. One thread reads only the included OIDs: the missing file after them is
    // never opened, the list of no OID warns, and the empty file is refused where a positive
    // length is read from it (NCBI's crash).
    assert_eq!(results["p2_trail_missingv1_t1"], (0, 1));
    assert_eq!(results["p2x_trail_missingv1_t1"], (0, 1));
    assert_eq!(results["p2_none_missingv1_t1"], (0, 0));
    assert_eq!(results["p2_v1firstneg_emptyv1_t1"], (1, 0));
    assert_eq!(results["p2_v1firstneg_emptyv1_list_t1"], (0, 1));
    if cpus >= 2 {
        // Two threads: the stop before `pv1` completes; the excluded OIDs after the last
        // included one open `pv1.psq` (missing: the error, also where no OID is included)
        // unless a negative length stops them first; the length -1 of OID 0 of `pv1` stops the
        // scan before the empty file.
        assert_eq!(results["p2_gapstop_missingv1_t2"], (0, 1));
        assert_eq!(results["p2_emptyv1_skipfirst_t2"], (1, 0));
        assert_eq!(results["p2_trail_missingv1_t2"], (3, 0));
        assert_eq!(results["p2x_trail_missingv1_t2"], (3, 0));
        assert_eq!(results["p2_trail_neg_missingv1_t2"], (0, 1));
        assert_eq!(results["p2_none_missingv1_t2"], (3, 0));
        assert_eq!(results["p2x_none_missingv1_t2"], (3, 0));
        assert_eq!(results["p2_none_neg_missingv1_t2"], (0, 0));
        assert_eq!(results["p2_v1firstneg_emptyv1_t2"], (0, 3));
        assert_eq!(results["p2x_v1firstneg_emptyv1_t2"], (0, 3));
    }
    let _ = fs::remove_dir_all(&root);
}

/// The first read of the database by a search without `CLocalBlast`'s catch (RG-D2 item 5,
/// 2026-11-29: psiblast, deltablast and PSI-TBLASTN, whose `CPsiBlast` reports SeqDB's error
/// itself) where a volume's sequence file is missing or empty. `psi_rows.tsv` holds NCBI
/// BLAST+ 2.17.0's results (the exit status, then the standard output and error as files of this
/// folder, `-` for none, `<RUN>` for the test's folder): `psi_p2_<case>` of `psiblast -db p` and
/// `delta_p2_<case>` of `deltablast -db p -rpsdb tests/db_search/delta/deltatest` on `p2db` (`p`:
/// `DBLIST pv0 pv1`), `phi_p2_<case>` of `psiblast -phi_pattern psi_ykn.pat` (whose one round
/// runs through `CLocalBlast`: its catch gives `BLAST engine error: Database memory map file error`,
/// exit status 3), `ptn_pt3_<case>` of `tblastn -in_pssm` (the PSSM of
/// `tests/fixtures/db_search/db.ps.asn.rnd.6.asn`) `-db n` on `pt3db` (`n`: `DBLIST v0 v1 v2`),
/// and `<program>_empty_whole`, `ptn_nempty_whole` on a database without sequences
/// (`tests/seqdb/db/empty`, `tests/db_search/aliaskeys/en`: `OID not found` at one thread), with
/// `-outfmt 6` at 1, 2 and 4 threads. A case names its list (`trail`, `gil0a`: the first OID;
/// `gil0`: the first volume's; `gil1`, `lead`: the first OID of the second volume; `none`, `gnone`: a GI
/// that the database does not hold; `neg2`: `-negative_gilist` of the last volume's; `whole`: no
/// list), `neg` for a negative length of OID 1 of the first volume (-1 for a protein, -4 for a
/// nucleotide), and the volume whose sequence file is missing or empty; `bigq`: a query file of
/// more than 200,000 bytes, which deltablast searches with threads as any other (no split by
/// queries). One thread opens only the volumes that hold an included OID, also past a volume
/// before them (`lead_missingv0`), and reports SeqDB's `Error: File (...) not found.`; more
/// threads read every OID of the iteration range from its start (not from the list's first OID) up to the
/// first negative length, and the thread's catch reports `Database memory map file error -
/// Database memory map file error`; exit status 2 for both. A row at more threads than the host's
/// CPUs is skipped (`usable_cpus`). PSI-TBLASTN at more threads reads as psiblast does: tblastn's
/// search is NCBI's multithreaded one there (`SeqDb::mt_stop_at_negative`, RG-D2 item 1).
#[test]
fn nonasc_psi_search_first_read_parity() {
    let root = scratch("psi-first-read");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    let base = fixtures().join("nonasc_xprog");
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let pssm = manifest.join("tests/fixtures/db_search/db.ps.asn.rnd.6.asn");
    let rpsdb = manifest.join("tests/db_search/delta/deltatest");
    let pattern = base.join("psi_ykn.pat");
    let letters = "YKNTARICGENSIPVEWIAHQKGPGDFYYRFFAAHHGGLMHVHGHPLANQGFKDMLYWAY\n";
    let query = root.join("q.faa");
    fs::write(&query, format!(">q\n{letters}")).unwrap();
    let big_query = root.join("qbig.faa");
    fs::write(&big_query, format!(">q {}\n{letters}", "0".repeat(210_000))).unwrap();
    let table = fs::read_to_string(base.join("psi_rows.tsv")).unwrap();
    let cpus = usable_cpus();
    let mut results = BTreeMap::new();
    let mut threads_of_rows = Vec::new();
    for line in table.lines().skip(1) {
        let cell: Vec<&str> = line.split('\t').collect();
        let label = cell[0];
        let (rest, threads) = label.rsplit_once("_t").unwrap();
        let threads: i64 = threads.parse().unwrap();
        threads_of_rows.push(threads);
        if threads > cpus {
            continue;
        }
        let (program, rest) = rest.split_once('_').unwrap();
        let (db, case) = rest.split_once('_').unwrap();
        let dir = root.join(format!("run_{label}"));
        let (volumes, index, sequences, alias): (&[&str], _, _, _) = match db {
            "p2" | "pt3" => {
                let (fixture, volumes, index, sequences, alias, extension): (
                    _,
                    &[&str],
                    _,
                    _,
                    _,
                    _,
                ) = match db {
                    "p2" => ("p2db", &["pv0", "pv1"], "pin", "psq", "p", "pal"),
                    _ => ("pt3db", &["v0", "v1", "v2"], "nin", "nsq", "n", "nal"),
                };
                copy_tree(&base.join(fixture), &dir);
                fs::write(
                    dir.join(format!("{alias}.{extension}")),
                    format!("TITLE {alias}\nDBLIST {}\n", volumes.join(" ")),
                )
                .unwrap();
                (volumes, index, sequences, alias)
            }
            // A database without sequences, protein and nucleotide.
            "empty" | "nempty" => {
                let (source, extensions) = match db {
                    "empty" => ("tests/seqdb/db/empty", ["phr", "pin", "psq"]),
                    _ => ("tests/db_search/aliaskeys/en", ["nhr", "nin", "nsq"]),
                };
                fs::create_dir_all(&dir).unwrap();
                for extension in extensions {
                    fs::copy(
                        manifest.join(format!("{source}.{extension}")),
                        dir.join(format!("{db}.{extension}")),
                    )
                    .unwrap();
                }
                (&[], "", "", db)
            }
            other => panic!("{label}: database {other}"),
        };
        let mut tokens: Vec<&str> = case.split('_').collect();
        let big = tokens[0] == "bigq";
        if big {
            tokens.remove(0);
        }
        let list = match tokens[0] {
            "trail" => Some(("-gilist", "7001\n")),
            "none" => Some(("-gilist", "9999\n")),
            "gil0a" => Some(("-gilist", "9001\n")),
            "gil0" => Some(("-gilist", "9001\n9002\n9003\n")),
            "gil1" => Some(("-gilist", "9004\n")),
            "lead" => Some(("-gilist", "7004\n")),
            "gnone" => Some(("-gilist", "99999\n")),
            "neg2" => Some(("-negative_gilist", "9007\n9008\n9009\n")),
            "whole" => None,
            other => panic!("{label}: list {other}"),
        };
        for token in &tokens[1..] {
            let volume = |at: &str| volumes[at.parse::<usize>().unwrap()];
            if *token == "neg" {
                let path = dir.join(format!("{}.{index}", volumes[0]));
                match db {
                    "p2" => protein_negative_length(&path, 1),
                    _ => poke_amb_offset(&path, 1, false),
                }
            } else if let Some(at) = token.strip_prefix("missingv") {
                fs::remove_file(dir.join(format!("{}.{sequences}", volume(at)))).unwrap();
            } else if let Some(at) = token.strip_prefix("emptyv") {
                fs::write(dir.join(format!("{}.{sequences}", volume(at))), b"").unwrap();
            } else {
                panic!("{label}: {token}");
            }
        }
        let threads = threads.to_string();
        let mut args: Vec<&str> = match program {
            "ptn" => vec!["-in_pssm", pssm.to_str().unwrap()],
            _ => {
                let query = if big { &big_query } else { &query };
                vec!["-query", query.to_str().unwrap()]
            }
        };
        args.extend(["-db", alias, "-outfmt", "6"]);
        if program == "phi" {
            args.extend(["-phi_pattern", pattern.to_str().unwrap()]);
        }
        if let Some((flag, gis)) = list {
            fs::write(dir.join("gl.txt"), gis).unwrap();
            args.extend([flag, "gl.txt"]);
        }
        args.extend(["-num_threads", &threads]);
        if program == "delta" {
            args.extend(["-rpsdb", rpsdb.to_str().unwrap()]);
        }
        let sub = match program {
            "psi" | "phi" => "psiblast",
            "delta" => "deltablast",
            _ => "tblastn",
        };
        let got = run_losat_sub(&root, &dir, sub, &args);
        let file = |name: &str| match name {
            "-" => Vec::new(),
            name => fs::read(base.join(name)).unwrap(),
        };
        let ncbi_rc: i32 = cell[1].parse().unwrap();
        assert_tail_row(label, &got, (ncbi_rc, &file(cell[2]), &file(cell[3])));
        results.insert(label.to_string(), losat_status(&got));
    }
    assert_rows_ran(
        "nonasc_psi_search_first_read_parity",
        results.len(),
        &threads_of_rows,
    );
    // LOSAT's results: one thread never opens the missing file of a volume without an included OID
    // (the list of no OID warns), and opens it where it holds one; two threads open every volume
    // of the range unless a negative length stops the scan before it.
    assert_eq!(results["psi_p2_trail_missingv1_t1"], (0, 1));
    assert_eq!(results["psi_p2_none_missingv1_t1"], (0, 0));
    assert_eq!(results["psi_p2_whole_missingv1_t1"], (2, 0));
    assert_eq!(results["ptn_pt3_gil0_missingv2_t1"].0, 0);
    assert_eq!(results["ptn_pt3_whole_missingv2_t1"], (2, 0));
    // PHI-BLAST's first round reads as `CLocalBlast` reads, whose catch gives the engine error.
    assert_eq!(results["phi_p2_trail_missingv1_t1"], (0, 1));
    assert_eq!(results["phi_p2_whole_missingv1_t1"], (3, 0));
    assert_eq!(results["phi_empty_whole_t1"], (3, 0));
    assert_eq!(results["psi_empty_whole_t1"], (2, 0));
    // A missing first volume before the list's OIDs: one thread never opens it; two threads scan the
    // range from OID 0 and reach it.
    assert_eq!(results["psi_p2_lead_missingv0_t1"], (0, 2));
    assert_eq!(results["delta_p2_lead_missingv0_t1"], (0, 2));
    assert_eq!(results["phi_p2_lead_missingv0_t1"], (0, 1));
    if cpus >= 2 {
        assert_eq!(results["psi_p2_lead_missingv0_t2"], (2, 0));
        assert_eq!(results["delta_p2_lead_missingv0_t2"], (2, 0));
        assert_eq!(results["phi_p2_lead_missingv0_t2"], (3, 0));
        assert_eq!(results["phi_p2_trail_missingv1_t2"], (3, 0));
        assert_eq!(results["phi_p2_trail_neg_missingv1_t2"], (0, 1));
        assert_eq!(results["psi_p2_trail_missingv1_t2"], (2, 0));
        assert_eq!(results["psi_p2_trail_neg_missingv1_t2"], (0, 1));
        assert_eq!(results["psi_p2_none_missingv1_t2"], (2, 0));
        assert_eq!(results["psi_p2_none_neg_missingv1_t2"], (0, 0));
        assert_eq!(results["delta_p2_bigq_whole_neg_missingv1_t2"].0, 0);
        // PSI-TBLASTN's multithreaded scan reads from the range's start: it reaches the missing
        // file of a volume without an included OID, and the empty database's OID 0 in the threads.
        assert_eq!(results["ptn_pt3_gil0_missingv2_t2"], (2, 0));
        assert_eq!(results["ptn_pt3_gnone_missingv2_t2"], (2, 0));
        assert_eq!(results["ptn_nempty_whole_t2"], (2, 0));
        assert_eq!(results["ptn_pt3_gil0a_neg_missingv2_t2"].0, 0);
    }
    let _ = fs::remove_dir_all(&root);
}

/// A later volume whose sequence file has no bytes (RG-D2 tail, item 3). `mv3db/` has three
/// volumes `v0` (5 OIDs), `v1` (6) and `v2` (4); `mv3e_rows.tsv` holds NCBI's results for
/// four kinds of the database (`empty`: `v1.nsq` of 0 bytes; `neg`: and OID 2 of `v0` with the
/// signed length `-4`; `zero`: and the first sequence offset of `v1` 0; `negzero`: both), the
/// aliases `n` (the three volumes), `r_head`, `r_tail` and `r_pre` (OID ranges), with or without
/// a GI list, at 1, 2 and 4 threads. NCBI's read at an empty file's sequence offset 0 (a null
/// pointer) gives the length -1, which stops the multithreaded scan and which one thread skips
/// (`posv1first`: the list of OID 5 only, the first of `v1`), and it crashes where it reads
/// another offset; LOSAT matches both. A row at more threads than the host's CPUs is skipped
/// (`usable_cpus`).
#[test]
fn nonasc_empty_later_volume_sequence_file_parity() {
    let root = scratch("mv3-empty");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    let base = fixtures().join("nonasc_xprog");
    let query = root.join("qn.fna");
    fs::write(
        &query,
        b">qn\nAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTG\n",
    )
    .unwrap();
    let query = query.to_str().unwrap().to_string();
    let gis = |oids: &[u32]| {
        oids.iter()
            .map(|o| format!("{}\n", 601 + o))
            .collect::<String>()
    };
    let all_v1: Vec<u32> = (5..11).collect();
    let all_v0: Vec<u32> = (0..5).collect();
    let all_v2: Vec<u32> = (11..15).collect();
    let v0_v2: Vec<u32> = all_v0.iter().chain(&all_v2).copied().collect();
    let list_of = |name: &str| -> Option<(&'static str, String)> {
        match name {
            "none" => None,
            "negv1" => Some(("-negative_gilist", gis(&all_v1))),
            "negv1first" => Some(("-negative_gilist", gis(&[5]))),
            "negv0" => Some(("-negative_gilist", gis(&[0]))),
            "posv0v2" => Some(("-gilist", gis(&v0_v2))),
            "posv0" => Some(("-gilist", gis(&all_v0))),
            "negoid2" => Some(("-negative_gilist", gis(&[2]))),
            "posv1first" => Some(("-gilist", gis(&[5]))),
            "posv1first2" => Some(("-gilist", gis(&[5, 6]))),
            other => panic!("unknown list {other}"),
        }
    };
    let setup = |kind: &str| -> PathBuf {
        let dir = root.join(format!("run_{kind}"));
        fs::create_dir_all(&dir).unwrap();
        for entry in fs::read_dir(base.join("mv3db")).unwrap() {
            let entry = entry.unwrap();
            fs::copy(entry.path(), dir.join(entry.file_name())).unwrap();
        }
        fs::write(dir.join("n.nal"), "TITLE n\nDBLIST v0 v1 v2\n").unwrap();
        for (name, first, last) in [("r_head", 1, 7), ("r_tail", 12, 15), ("r_pre", 1, 5)] {
            let head = format!("TITLE r\nDBLIST n\nFIRST_OID {first}\nLAST_OID {last}\n");
            fs::write(dir.join(format!("{name}.nal")), head).unwrap();
        }
        fs::write(dir.join("v1.nsq"), b"").unwrap();
        if kind == "neg" || kind == "negzero" {
            poke_amb_offset(&dir.join("v0.nin"), 2, false);
        }
        if kind == "zero" || kind == "negzero" {
            let mut nin = fs::read(dir.join("v1.nin")).unwrap();
            let (_, _, seq, _) = nin_v4_layout(&nin);
            nin[seq..seq + 4].copy_from_slice(&0u32.to_be_bytes());
            fs::write(dir.join("v1.nin"), nin).unwrap();
        }
        dir
    };
    let dirs: Vec<(String, PathBuf)> = ["empty", "neg", "zero", "negzero"]
        .iter()
        .map(|kind| (kind.to_string(), setup(kind)))
        .collect();
    let table = fs::read_to_string(base.join("mv3e_rows.tsv")).unwrap();
    let rows: Vec<Vec<&str>> = table
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect())
        .collect();
    let cpus = usable_cpus();
    let mut results = BTreeMap::new();
    let mut threads_of_rows = Vec::new();
    for cell in &rows {
        let label = cell[0];
        let (rest, threads) = label
            .strip_prefix("mv3e_")
            .unwrap()
            .rsplit_once("_t")
            .unwrap();
        let threads: i64 = threads.parse().unwrap();
        threads_of_rows.push(threads);
        if threads > cpus {
            continue;
        }
        let ncbi_rc: i32 = cell[1].parse().unwrap();
        let (kind, rest) = rest.split_once('_').unwrap();
        let threads = threads.to_string();
        let (db, list) = ["r_head_", "r_tail_", "r_pre_", "n_"]
            .iter()
            .find_map(|prefix| {
                rest.strip_prefix(prefix)
                    .map(|l| (prefix.trim_end_matches('_'), l))
            })
            .unwrap();
        let dir = &dirs.iter().find(|(k, _)| k == kind).unwrap().1;
        let mut args = vec![
            "-query",
            &query,
            "-db",
            db,
            "-outfmt",
            "6",
            "-num_threads",
            &threads,
        ];
        let list_path = dir.join(format!("{list}.txt"));
        if let Some((flag, content)) = list_of(list) {
            fs::write(&list_path, content).unwrap();
            args.extend([flag, list_path.to_str().unwrap()]);
        }
        let got = run_losat_sub(&root, dir, "blastn", &args);
        let file = |name: &str| {
            if name == "-" {
                Vec::new()
            } else {
                fs::read(base.join(name)).unwrap()
            }
        };
        assert_tail_row(label, &got, (ncbi_rc, &file(cell[2]), &file(cell[3])));
        results.insert(label.to_string(), losat_status(&got));
    }
    assert_rows_ran(
        "nonasc_empty_later_volume_sequence_file_parity",
        results.len(),
        &threads_of_rows,
    );
    // LOSAT's results: every row of the table at 4 threads or fewer, 59 refused (NCBI's crashes)
    // and 145 completed, among them the skip at one thread and the stop at two of a read at
    // offset 0 of the empty file.
    let refused = results.values().filter(|status| status.0 == 1).count();
    let completed = results.values().filter(|status| status.0 == 0).count();
    assert_eq!(refused + completed, results.len(), "{results:?}");
    if cpus >= 4 {
        assert_eq!((refused, completed), (59, 145));
    }
    assert_eq!(results["mv3e_zero_n_posv1first_t1"], (0, 0));
    assert_eq!(results["mv3e_zero_n_posv1first2_t1"], (1, 0));
    if cpus >= 2 {
        assert_eq!(results["mv3e_zero_n_posv1first2_t2"], (0, 0));
    }
    let _ = fs::remove_dir_all(&root);
}

/// The queries of the TBLASTN and TBLASTX rows on `mv3db` (`mv3t_rows.tsv`, `mv3z_rows.tsv`),
/// written in `root` (`translated_query`).
fn write_translated_queries(root: &Path) {
    fs::write(
        translated_query(root, "tblastn"),
        b">qp\nRQLHNNPGLNPGLNPGLNPGLNPGLIHVSTK\n",
    )
    .unwrap();
    fs::write(
        translated_query(root, "tblastx"),
        b">qn\nAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTG\n",
    )
    .unwrap();
}

/// The path of `program`'s query in `root` (`write_translated_queries`).
fn translated_query(root: &Path, program: &str) -> PathBuf {
    match program {
        "tblastn" => root.join("qp.faa"),
        _ => root.join("qn.fna"),
    }
}

/// A copy of `nonasc_xprog/mv3db` in `root/run_{name}`, with the alias `n` of its three volumes.
fn mv3_copy(root: &Path, name: &str) -> PathBuf {
    let dir = root.join(format!("run_{name}"));
    fs::create_dir_all(&dir).unwrap();
    for entry in fs::read_dir(fixtures().join("nonasc_xprog/mv3db")).unwrap() {
        let entry = entry.unwrap();
        fs::copy(entry.path(), dir.join(entry.file_name())).unwrap();
    }
    fs::write(dir.join("n.nal"), "TITLE n\nDBLIST v0 v1 v2\n").unwrap();
    dir
}

/// Calls `check` with every row of `rows`, four rows at a time (a TBLASTX run takes about a
/// second in the test profile).
fn for_each_row_in_parallel(rows: &[Vec<&str>], check: impl Fn(&[&str]) + Sync) {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let next = AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| {
                while let Some(row) = rows.get(next.fetch_add(1, Ordering::Relaxed)) {
                    check(row);
                }
            });
        }
    });
}

/// Damages OID `oid` of the version 4 nucleotide `.nin` at `nin` (`kind`): `neg` and `crash`
/// (`poke_amb_offset`), `lt` (its ambiguity offset 4 below its start), `amb1` (1 past its start:
/// the ambiguity data begin inside the last word of its letters), `next` (4 past the next
/// sequence's start: NCBI's `could not get ambiguity data`) or `seqdesc` (the next sequence's
/// offset 2 below its start).
fn poke_nin(nin: &Path, oid: usize, kind: &str) {
    if matches!(kind, "neg" | "crash") {
        return poke_amb_offset(nin, oid, kind == "crash");
    }
    let mut bytes = fs::read(nin).unwrap();
    let (count, _, seq, amb) = nin_v4_layout(&bytes);
    assert!(oid < count);
    let word = |at: usize| u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap());
    let (start, next) = (word(seq + 4 * oid), word(seq + 4 * (oid + 1)));
    let (at, value) = match kind {
        "lt" => (amb + 4 * oid, start - 4),
        "amb1" => (amb + 4 * oid, start + 1),
        "next" => (amb + 4 * oid, next + 4),
        "seqdesc" => (seq + 4 * (oid + 1), start - 2),
        other => panic!("unknown poke {other}"),
    };
    bytes[at..at + 4].copy_from_slice(&value.to_be_bytes());
    fs::write(nin, bytes).unwrap();
}

/// `mv3_copy` of `shape`, with the alias ranges `r_head` (OIDs 1..7), `r_tail` (12..15) and
/// `r_pre` (1..5) of `n`, damaged by `pokes` (volume, OID in it, and `poke_nin`'s kind, or
/// `empty` for a `.nsq` of 0 bytes).
fn mv3_shape_dir(root: &Path, shape: &str, pokes: &[(&str, usize, &str)]) -> PathBuf {
    let dir = mv3_copy(root, shape);
    for (name, first, last) in [("r_head", 1, 7), ("r_tail", 12, 15), ("r_pre", 1, 5)] {
        let head = format!("TITLE {name}\nDBLIST n\nFIRST_OID {first}\nLAST_OID {last}\n");
        fs::write(dir.join(format!("{name}.nal")), head).unwrap();
    }
    for &(volume, oid, kind) in pokes {
        if kind == "empty" {
            fs::write(dir.join(format!("{volume}.nsq")), b"").unwrap();
        } else {
            poke_nin(&dir.join(format!("{volume}.nin")), oid, kind);
        }
    }
    dir
}

/// The options of a row's `mode` in `mv3t_rows.tsv`, `mv3a_rows.tsv` and `nh_rows.tsv`, after
/// `-outfmt 6` (`of0`: `-outfmt 0`, see `run_translated_table`).
fn translated_mode_args(mode: &str) -> &'static [&'static str] {
    match mode {
        "plain" | "of0" => &[],
        "mt1" => &["-mt_mode", "1"],
        "ungapped" => &["-comp_based_stats", "0", "-ungapped"],
        "cbs0" => &["-comp_based_stats", "0"],
        "cbs1" => &["-comp_based_stats", "1"],
        "cbs3" => &["-comp_based_stats", "3"],
        other => panic!("unknown mode {other}"),
    }
}

/// Runs every row of `nonasc_xprog/<table>` (label, shape, program, database, mode, threads,
/// NCBI's exit status and output files) in the directory `dir_of` makes for its shape (once per
/// shape), with TBLASTN's `-seg no`, and checks it (`assert_translated_row`). Returns the rows
/// refused and completed; a row at more threads than the host's CPUs is skipped (`usable_cpus`).
fn run_translated_table(
    test: &str,
    root: &Path,
    table: &str,
    dir_of: impl Fn(&str) -> PathBuf,
) -> (usize, usize) {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let table = fs::read_to_string(fixtures().join("nonasc_xprog").join(table)).unwrap();
    let rows: Vec<Vec<&str>> = table
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect())
        .collect();
    let mut shapes: Vec<&str> = rows.iter().map(|row| row[1]).collect();
    shapes.dedup();
    let dirs: Vec<(&str, PathBuf)> = shapes.iter().map(|&shape| (shape, dir_of(shape))).collect();
    let cpus = usable_cpus();
    let (refused, completed) = (AtomicUsize::new(0), AtomicUsize::new(0));
    for_each_row_in_parallel(&rows, |row| {
        let (label, shape, program, db, mode) = (row[0], row[1], row[2], row[3], row[4]);
        let run = row[5];
        if run.parse::<i64>().unwrap() > cpus {
            return;
        }
        let query = translated_query(root, program);
        let outfmt = if mode == "of0" { "0" } else { "6" };
        let mut args = vec![
            "-query",
            query.to_str().unwrap(),
            "-db",
            db,
            "-outfmt",
            outfmt,
            "-num_threads",
            run,
        ];
        if program == "tblastn" {
            args.extend(["-seg", "no"]);
        }
        args.extend(translated_mode_args(mode));
        let dir = &dirs.iter().find(|(s, _)| *s == shape).unwrap().1;
        let got = run_losat_sub(root, dir, program, &args);
        let refusal = assert_translated_row(label, &got, row[6], row[7], row[8]);
        if refusal { &refused } else { &completed }.fetch_add(1, Ordering::Relaxed);
    });
    let (refused, completed) = (refused.into_inner(), completed.into_inner());
    let threads: Vec<i64> = rows.iter().map(|row| row[5].parse().unwrap()).collect();
    assert_rows_ran(test, refused + completed, &threads);
    (refused, completed)
}

/// What a row of NCBI's frozen TBLASTN or TBLASTX results asks of LOSAT (`ncbi_rc`, and the
/// files of `nonasc_xprog/` that hold NCBI's standard output and error, `-` for none): a crash
/// (`SIGSEGV`, `SIGABRT`), or `racy` (NCBI's exit status follows its threads' timing: an error
/// in one run, a crash in another), is refused, anything else is byte-identical
/// (`assert_tail_row`). Returns whether the row was refused.
fn assert_translated_row(
    label: &str,
    got: &(Vec<u8>, Vec<u8>, i32),
    ncbi_rc: &str,
    stdout_file: &str,
    stderr_file: &str,
) -> bool {
    if matches!(ncbi_rc, "-11" | "-6" | "racy") {
        assert_tail_refusal(label, got);
        return true;
    }
    let ncbi_rc: i32 = ncbi_rc.parse().unwrap();
    let file = |name: &str| {
        if name == "-" {
            Vec::new()
        } else {
            fs::read(fixtures().join("nonasc_xprog").join(name)).unwrap()
        }
    };
    assert_tail_row(
        label,
        got,
        (ncbi_rc, &file(stdout_file), &file(stderr_file)),
    );
    false
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:684-710
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1425-1432
// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:95-168
/// RG-D2 item 1 (finding 5): TBLASTN and TBLASTX `-db` searches of `mv3db` (three volumes, OIDs
/// 0..4, 5..10 and 11..14) with sequences of negative length (the ambiguity offset at or below
/// the start). NCBI's multithreaded DB-split scan stops at the first one, and at one thread, or
/// with TBLASTN's `-mt_mode 1`, the search skips them. `mv3t_rows.tsv` holds NCBI BLAST+
/// 2.17.0's results (`mv3t_o*.out`, frozen 2026-11-28 with `D/d2/tt/probe/freeze_mv3t.py`) for
/// `stop` (OID 2), `stopcrash` (also OID 6 with its last byte `2^28` past the file: NCBI crashes
/// at one thread, and its scan stops before it with threads), `first` (OID 0), `v1neg` (OID 6),
/// `v2last` (OID 14), `negs` (OIDs 2 and 8), `lt` (OID 2, the offset 4 below its start),
/// `negemptyv1` (OID 2, and `v1.nsq` of 0 bytes: NCBI crashes at one thread, and its scan stops
/// before `v1` with threads) and `v1negemptyv2` (OID 6, and `v2.nsq` of 0 bytes), on the whole
/// database `n` and the alias ranges `r_head` (OIDs 1..7), `r_tail` (12..15) and `r_pre` (1..5),
/// at 1, 2 and 4 threads. A crash is refused; every other row is byte-identical. A row at more
/// threads than the host's CPUs is skipped (`usable_cpus`).
#[test]
fn nonasc_translated_scan_stop_parity() {
    let root = scratch("mv3-translated");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    write_translated_queries(&root);
    let pokes = |shape: &str| -> &'static [(&'static str, usize, &'static str)] {
        match shape {
            "stop" => &[("v0", 2, "neg")],
            "stopcrash" => &[("v0", 2, "neg"), ("v1", 1, "crash")],
            "first" => &[("v0", 0, "neg")],
            "v1neg" => &[("v1", 1, "neg")],
            "v2last" => &[("v2", 3, "neg")],
            "negs" => &[("v0", 2, "neg"), ("v1", 3, "neg")],
            "lt" => &[("v0", 2, "lt")],
            "negemptyv1" => &[("v0", 2, "neg"), ("v1", 0, "empty")],
            "v1negemptyv2" => &[("v1", 1, "neg"), ("v2", 0, "empty")],
            other => panic!("unknown shape {other}"),
        }
    };
    let (refused, completed) = run_translated_table(
        "nonasc_translated_scan_stop_parity",
        &root,
        "mv3t_rows.tsv",
        |shape| mv3_shape_dir(&root, shape, pokes(shape)),
    );
    if usable_cpus() >= 4 {
        assert_eq!((refused, completed), (28, 260));
    }
    let _ = fs::remove_dir_all(&root);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2350-2363
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1404-1405
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:819-828
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3429-3460
/// RG-D2 item 1 round 2: TBLASTN and TBLASTX `-db` searches of `mv3db` whose ambiguity data are
/// damaged: `amb1` (OID 2's ambiguity offset 1 past its start, so the header's count of entries
/// passes the data: NCBI reads the runs it has), `next` (OID 2's offset 4 bytes past the next
/// sequence's start), `nextv2` (the same on OID 14, the last of `v2`) and `seqdesc` (OID 3's
/// sequence offset 2 below OID 2's start). NCBI reads a subject's ambiguity data only where it
/// fetches its letters for an alignment: the preliminary stage of TBLASTX and of TBLASTN's
/// `-ungapped` (`ungapped`: `-comp_based_stats 0 -ungapped`) ends in NCBI's engine error
/// (`rc=3`), TBLASTN's gapped traceback in its database error (`rc=2`) at one thread, and with
/// more threads (plain and `-mt_mode 1`) in a crash or in an exit status that follows the
/// threads' timing (`racy`), which LOSAT refuses. `mv3a_rows.tsv` holds NCBI BLAST+ 2.17.0's
/// results (`mv3a_o*.out`, `mv3a_e*.err`, frozen 2026-11-30 with
/// `D/d2/tt/probe2/freeze_tt2.py`) on `n`, `r_head`, `r_tail` and `r_pre` at 1, 2 and 4 threads.
/// A crash or a `racy` row is refused; every other row is byte-identical. A row at more threads
/// than the host's CPUs is skipped (`usable_cpus`).
#[test]
fn nonasc_translated_ambiguity_parity() {
    let root = scratch("mv3-translated-amb");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    write_translated_queries(&root);
    let pokes = |shape: &str| -> &'static [(&'static str, usize, &'static str)] {
        match shape {
            "amb1" => &[("v0", 2, "amb1")],
            "next" => &[("v0", 2, "next")],
            "nextv2" => &[("v2", 3, "next")],
            "seqdesc" => &[("v0", 2, "seqdesc")],
            other => panic!("unknown shape {other}"),
        }
    };
    let (refused, completed) = run_translated_table(
        "nonasc_translated_ambiguity_parity",
        &root,
        "mv3a_rows.tsv",
        |shape| mv3_shape_dir(&root, shape, pokes(shape)),
    );
    if usable_cpus() >= 4 {
        assert_eq!((refused, completed), (32, 144));
    }
    let _ = fs::remove_dir_all(&root);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2350-2363
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:819-828
/// RG-D2 item 1 round 2: a damaged subject that shares nothing with the query is searched, as
/// NCBI reads ambiguity data only for the subjects it aligns. `nhdb/` holds `nh` and `nhc`, made
/// with NCBI `makeblastdb` (v4, GIs 801..804): `n0`, `n2` and `n3` hold the motif of the queries,
/// `n1` is 120 `A`s in `nh` and 60 `A`s, `NNNN` and 56 `A`s in `nhc` (no word hit for either
/// query). Shapes (each searched as `n`, an alias of the one volume, copied to `nh.*`): `nhok`
/// (`nh` intact), `nhnext` (`n1`'s ambiguity offset 4 bytes past the next sequence's start:
/// NCBI completes), `nhnext0` (the same on `n0`, a subject with hits: NCBI's errors, see
/// `nonasc_translated_ambiguity_parity`) and `nhcnt` (`nhc` with `n1`'s count of ambiguity
/// entries 2 past its one entry: NCBI completes). Modes: `plain`, `mt1`, `cbs0`, `cbs1`, `cbs3`
/// (`-comp_based_stats`), `ungapped` and `of0` (`-outfmt 0`, one thread). `nh_rows.tsv` holds
/// NCBI BLAST+ 2.17.0's results (`nh_o*.out`, `nh_e*.err`, frozen 2026-11-30 with
/// `D/d2/tt/probe2/freeze_tt2.py`). A crash or a `racy` row is refused; every other row is
/// byte-identical. A row at more threads than the host's CPUs is skipped (`usable_cpus`).
#[test]
fn nonasc_translated_unaligned_damage_parity() {
    let root = scratch("nh-translated");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    write_translated_queries(&root);
    let make = |shape: &str| {
        let (base, poke) = match shape {
            "nhok" => ("nh", None),
            "nhnext" => ("nh", Some(("next", 1))),
            "nhnext0" => ("nh", Some(("next", 0))),
            "nhcnt" => ("nhc", Some(("cnt", 1))),
            other => panic!("unknown shape {other}"),
        };
        let dir = root.join(format!("run_{shape}"));
        fs::create_dir_all(&dir).unwrap();
        for entry in fs::read_dir(fixtures().join("nonasc_xprog/nhdb")).unwrap() {
            let name = entry.unwrap().file_name().into_string().unwrap();
            if let Some(ext) = name.strip_prefix(&format!("{base}.")) {
                let from = fixtures().join("nonasc_xprog/nhdb").join(&name);
                fs::copy(from, dir.join(format!("nh.{ext}"))).unwrap();
            }
        }
        fs::write(dir.join("n.nal"), "TITLE n\nDBLIST nh\n").unwrap();
        match poke {
            Some(("next", oid)) => poke_nin(&dir.join("nh.nin"), oid, "next"),
            Some((_, oid)) => {
                let nin = fs::read(dir.join("nh.nin")).unwrap();
                let (_, _, _, amb) = nin_v4_layout(&nin);
                let word = |bytes: &[u8], at: usize| {
                    u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap())
                };
                let at = word(&nin, amb + 4 * oid) as usize;
                let mut nsq = fs::read(dir.join("nh.nsq")).unwrap();
                let count = word(&nsq, at) + 2;
                nsq[at..at + 4].copy_from_slice(&count.to_be_bytes());
                fs::write(dir.join("nh.nsq"), nsq).unwrap();
            }
            None => {}
        }
        dir
    };
    let (refused, completed) = run_translated_table(
        "nonasc_translated_unaligned_damage_parity",
        &root,
        "nh_rows.tsv",
        make,
    );
    if usable_cpus() >= 4 {
        assert_eq!((refused, completed), (10, 78));
    }
    let _ = fs::remove_dir_all(&root);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1817-1838
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:684-710
/// TBLASTN and TBLASTX on `mv3db` with `v1.nsq` of 0 bytes (`empty`), and also the first
/// sequence offset of `v1` set to 0 (`zero`), without a list (`none`), with `-gilist` of OID 5,
/// the first of `v1` (`posv1first`), or of OIDs 5 and 6 (`posv1first2`), and with
/// `-negative_gilist` of OID 0 (`negv0`), at 1, 2 and 4 threads. `mv3z_rows.tsv` holds NCBI
/// BLAST+ 2.17.0's results (`mv3z_o*.out`, frozen 2026-11-28 with `D/d2/tt/probe/tt_zero.py`):
/// NCBI maps the empty file as a null pointer, so a sequence at offset 0 has the length -1,
/// which stops its multithreaded scan, and one thread skips it (`x_empty_file_nucleotide`), and
/// it crashes where it reads any other offset. A crash is refused; every other row is
/// byte-identical. A row at more threads than the host's CPUs is skipped (`usable_cpus`).
#[test]
fn nonasc_translated_empty_volume_parity() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let root = scratch("mv3-translated-empty");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    write_translated_queries(&root);
    let dirs: Vec<(&str, PathBuf)> = ["zero", "empty"]
        .into_iter()
        .map(|kind| {
            let dir = mv3_copy(&root, kind);
            fs::write(dir.join("v1.nsq"), b"").unwrap();
            if kind == "zero" {
                let mut nin = fs::read(dir.join("v1.nin")).unwrap();
                let (_, _, seq, _) = nin_v4_layout(&nin);
                nin[seq..seq + 4].copy_from_slice(&0u32.to_be_bytes());
                fs::write(dir.join("v1.nin"), nin).unwrap();
            }
            for (list, gis) in [("posv1first", "606\n"), ("posv1first2", "606\n607\n")] {
                fs::write(dir.join(format!("{list}.txt")), gis).unwrap();
            }
            fs::write(dir.join("negv0.txt"), "601\n").unwrap();
            (kind, dir)
        })
        .collect();
    let table = fs::read_to_string(fixtures().join("nonasc_xprog/mv3z_rows.tsv")).unwrap();
    let rows: Vec<Vec<&str>> = table
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect())
        .collect();
    let cpus = usable_cpus();
    let (refused, completed) = (AtomicUsize::new(0), AtomicUsize::new(0));
    for_each_row_in_parallel(&rows, |row| {
        let (label, kind, list, program) = (row[0], row[1], row[2], row[3]);
        let run = row[4];
        if run.parse::<i64>().unwrap() > cpus {
            return;
        }
        let dir = &dirs.iter().find(|(k, _)| *k == kind).unwrap().1;
        let query = translated_query(&root, program);
        let list_path = dir.join(format!("{list}.txt"));
        let mut args = vec![
            "-query",
            query.to_str().unwrap(),
            "-db",
            "n",
            "-outfmt",
            "6",
            "-num_threads",
            run,
        ];
        match list {
            "none" => {}
            "negv0" => args.extend(["-negative_gilist", list_path.to_str().unwrap()]),
            _ => args.extend(["-gilist", list_path.to_str().unwrap()]),
        }
        if program == "tblastn" {
            args.extend(["-seg", "no"]);
        }
        let got = run_losat_sub(&root, dir, program, &args);
        let crash = assert_translated_row(label, &got, row[5], row[6], row[7]);
        if crash { &refused } else { &completed }.fetch_add(1, Ordering::Relaxed);
    });
    let (refused, completed) = (refused.into_inner(), completed.into_inner());
    let threads: Vec<i64> = rows.iter().map(|row| row[4].parse().unwrap()).collect();
    assert_rows_ran(
        "nonasc_translated_empty_volume_parity",
        refused + completed,
        &threads,
    );
    if cpus >= 4 {
        assert_eq!((refused, completed), (30, 18));
    }
    let _ = fs::remove_dir_all(&root);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:374-399
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-652
/// The search of the repeats of `-filtering_db` is NCBI's `CLocalBlast` of one thread, whatever
/// `-num_threads` gives the search (RG-D2 tail R4 item 5). `fdb/` holds `main` (`s0` holds R, the
/// first 150 bases of the query `fdb_q.fna`, `s1` holds U, its last 150) and the databases of
/// repeats `rep` (`r2` holds R) and `repa` (`r1` holds R), made with NCBI `makeblastdb` (v4);
/// `fdb_<case>_t<T>.{out,err,rc}` are NCBI's results at 1 and 2 threads. `clean`: R is a repeat,
/// so only `s1` is reported. `neg`: OID 1 of `rep` has the signed length -3; the one-thread scan
/// reads on past it and finds R (a multithreaded scan would stop there and leave R unmasked).
/// `repa`'s OID 1 has its ambiguity offset 4 bytes past the next sequence's start (`ambnext`):
/// the repeat search's traceback cannot read its ambiguity data, and each query's set-up posts
/// the error (exit status 3), as at one thread (a multithreaded traceback aborts). A row at more
/// threads than the host's CPUs is skipped (`usable_cpus`).
#[test]
fn nonasc_filtering_db_repeat_search_runs_one_thread() {
    let root = scratch("fdb-one-thread");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    let base = fixtures().join("nonasc_xprog");
    let query = base.join("fdb_q.fna");
    let query = query.to_str().unwrap().to_string();
    let cpus = usable_cpus();
    let mut results = BTreeMap::new();
    let mut threads_of_rows = Vec::new();
    for (named, repeats) in [("clean", "rep"), ("neg", "rep"), ("ambnext", "repa")] {
        for threads in [1i64, 2] {
            let label = format!("fdb_{named}_t{threads}");
            let ncbi = frozen_tail_row(&label);
            threads_of_rows.push(threads);
            if threads > cpus {
                continue;
            }
            let dir = root.join(format!("run_{label}"));
            fs::create_dir_all(&dir).unwrap();
            for entry in fs::read_dir(base.join("fdb")).unwrap() {
                let entry = entry.unwrap();
                fs::copy(entry.path(), dir.join(entry.file_name())).unwrap();
            }
            if named == "neg" {
                poke_amb_offset(&dir.join("rep.nin"), 1, false);
            } else if named == "ambnext" {
                poke_nin(&dir.join("repa.nin"), 1, "next");
            }
            let threads = threads.to_string();
            let args = [
                "-query",
                &query,
                "-db",
                "main",
                "-filtering_db",
                repeats,
                "-outfmt",
                "6",
                "-num_threads",
                &threads,
            ];
            let got = run_losat_sub(&root, &dir, "blastn", &args);
            assert_tail_row(&label, &got, (ncbi.0, &ncbi.1, &ncbi.2));
            results.insert(label, got);
        }
    }
    assert_rows_ran(
        "nonasc_filtering_db_repeat_search_runs_one_thread",
        results.len(),
        &threads_of_rows,
    );
    // LOSAT's results: R is masked past the negative length (the rows of `clean`), and the
    // traceback's error is posted, at 2 threads as at 1.
    let mut threads = vec![1];
    if cpus >= 2 {
        threads.push(2);
    }
    for t in threads {
        let got = |named: &str| &results[&format!("fdb_{named}_t{t}")];
        assert_eq!(losat_status(got("clean")), (0, 1));
        assert_eq!(got("neg"), got("clean"));
        assert_eq!(losat_status(got("ambnext")), (3, 0));
    }
    let _ = fs::remove_dir_all(&root);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:302-323
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1380-1386
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1619-1628
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1783-1841
/// blastdbcmd on a sequence file of no bytes (RG-D2 tail R6, review R5 findings 1 and 5). NCBI's
/// readers of the letters (`GetBioseq`, `x_GetAmbigSeq`) take `x_GetSequence`'s length, which
/// reads nothing for a nucleotide at offset 0 (the null pointer's -1) or a protein of index
/// length 0 or less, while the exact length of `-outfmt %l` (`GetSeqLengthExact`) copies a byte
/// out of the empty file and crashes. `mv3z_dbcmd_<row>`: `mv3db` of kind `zero` (`v1.nsq` of
/// no bytes, the first sequence offset of `v1` 0) under the alias `n`; `-entry 606` (OID 5, at
/// offset 0) gives no output (the FASTA path), NCBI's error with `-outfmt %s`, and the crash
/// with `%l`; `-entry 607` (OID 6, at offset 28) crashes; `-entry 605,606` writes OID 4 only.
/// `p2_dbcmd_<row>`: `p2db` with OID 0 of `pv1` of length -1 and `pv1.psq` of no bytes under
/// the alias `p`: `-entry 7004` gives no output, NCBI's error with `-outfmt "%a %l %s"`,
/// `-entry 7001,7004` writes OID 0 only, and `-entry 7005` (a positive length) crashes. An
/// `-outfmt` line without `%l`, `%s` or `%h` reads neither the length nor the letters
/// (seq_formatter.cpp:199-201, 282-313), so it is printed also for a sequence whose length or
/// letters crash NCBI (`mv3z_dbcmd_e607_a*`, `far_dbcmd_e603_a`: an ambiguity offset of 2^28).
/// `-range 0-` is NCBI's empty `TSeqRange` (its start stored as -1), so `x_GetSeq` reads no length
/// (RG-D2 tail R7, review R6 finding 3): `mv3z_dbcmd_e606_s_r0` gives the error of `%s` without
/// the length's crash, `_e606_a_r0` and `_e606_r0` (the FASTA) are those of no range, and
/// `_e605_s_r0` writes OID 4's whole sequence. LOSAT is byte-identical and refuses the crashes.
#[test]
fn nonasc_blastdbcmd_empty_sequence_file_parity() {
    let root = scratch("dbcmd-empty-seq-file");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    let base = fixtures().join("nonasc_xprog");
    let copy_db = |name: &str, db: &str| -> PathBuf {
        let dir = root.join(name);
        fs::create_dir_all(&dir).unwrap();
        for entry in fs::read_dir(base.join(db)).unwrap() {
            let entry = entry.unwrap();
            fs::copy(entry.path(), dir.join(entry.file_name())).unwrap();
        }
        dir
    };
    let mv3z = copy_db("run_mv3z", "mv3db");
    fs::write(mv3z.join("n.nal"), "TITLE n\nDBLIST v0 v1 v2\n").unwrap();
    fs::write(mv3z.join("v1.nsq"), b"").unwrap();
    let mut nin = fs::read(mv3z.join("v1.nin")).unwrap();
    let (_, _, seq, _) = nin_v4_layout(&nin);
    nin[seq..seq + 4].copy_from_slice(&0u32.to_be_bytes());
    fs::write(mv3z.join("v1.nin"), nin).unwrap();
    let p2z = copy_db("run_p2z", "p2db");
    fs::write(p2z.join("p.pal"), "TITLE p\nDBLIST pv0 pv1\n").unwrap();
    fs::write(p2z.join("pv1.psq"), b"").unwrap();
    let mut pin = fs::read(p2z.join("pv1.pin")).unwrap();
    let (_, _, seq, _) = nin_v4_layout(&pin);
    let start: [u8; 4] = pin[seq..seq + 4].try_into().unwrap();
    pin[seq + 4..seq + 8].copy_from_slice(&start);
    fs::write(p2z.join("pv1.pin"), pin).unwrap();
    // OID 2 of `mv3db/v0` (GI 603) whose ambiguity offset is 2^28: its last byte lies far past
    // the sequence file, which NCBI reads (and crashes) for its length or its letters only.
    let far = copy_db("run_far", "mv3db");
    fs::write(far.join("n.nal"), "TITLE n\nDBLIST v0\n").unwrap();
    poke_amb_offset(&far.join("v0.nin"), 2, true);
    let entry_fmt = |entry: &'static str, fmt: &'static str| -> Vec<&'static str> {
        vec!["-db", "n", "-entry", entry, "-outfmt", fmt]
    };
    let mut rows: Vec<(&str, &Path, Vec<&str>)> = vec![
        ("mv3z_dbcmd_e607_a", &mv3z, entry_fmt("607", "%a")),
        (
            "mv3z_dbcmd_e607_aot",
            &mv3z,
            entry_fmt("607", "%a %o %g %t"),
        ),
        ("mv3z_dbcmd_e607_h", &mv3z, entry_fmt("607", "%h")),
        ("mv3z_dbcmd_e606_h", &mv3z, entry_fmt("606", "%h")),
        ("mv3z_dbcmd_e606_a", &mv3z, entry_fmt("606", "%a")),
        ("mv3z_dbcmd_e607_s", &mv3z, entry_fmt("607", "%s")),
        (
            "mv3z_dbcmd_e607_a_range",
            &mv3z,
            vec![
                "-db", "n", "-entry", "607", "-outfmt", "%a", "-range", "1-5",
            ],
        ),
        ("far_dbcmd_e603_a", &far, entry_fmt("603", "%a")),
        ("far_dbcmd_e603_l", &far, entry_fmt("603", "%l")),
        ("far_dbcmd_e603_s", &far, entry_fmt("603", "%s")),
        ("far_dbcmd_e603_h", &far, entry_fmt("603", "%h")),
        ("far_dbcmd_e603_f", &far, vec!["-db", "n", "-entry", "603"]),
    ];
    for (label, entry, fmt) in [
        ("mv3z_dbcmd_e606_s_r0", "606", Some("%s")),
        ("mv3z_dbcmd_e606_a_r0", "606", Some("%a")),
        ("mv3z_dbcmd_e605_s_r0", "605", Some("%s")),
        ("mv3z_dbcmd_e606_r0", "606", None),
    ] {
        let mut args = vec!["-db", "n", "-entry", entry];
        if let Some(fmt) = fmt {
            args.extend(["-outfmt", fmt]);
        }
        args.extend(["-range", "0-"]);
        rows.push((label, &mv3z, args));
    }
    let first: [(&str, &Path, &[&str]); 9] = [
        ("mv3z_dbcmd_e606", &mv3z, &["-db", "n", "-entry", "606"]),
        (
            "mv3z_dbcmd_e606_s",
            &mv3z,
            &["-db", "n", "-entry", "606", "-outfmt", "%s"],
        ),
        (
            "mv3z_dbcmd_e606_al",
            &mv3z,
            &["-db", "n", "-entry", "606", "-outfmt", "%a %l"],
        ),
        ("mv3z_dbcmd_e607", &mv3z, &["-db", "n", "-entry", "607"]),
        (
            "mv3z_dbcmd_e605_606",
            &mv3z,
            &["-db", "n", "-entry", "605,606"],
        ),
        ("p2_dbcmd_e7004", &p2z, &["-db", "p", "-entry", "7004"]),
        (
            "p2_dbcmd_e7004_als",
            &p2z,
            &["-db", "p", "-entry", "7004", "-outfmt", "%a %l %s"],
        ),
        (
            "p2_dbcmd_e7001_7004",
            &p2z,
            &["-db", "p", "-entry", "7001,7004"],
        ),
        ("p2_dbcmd_e7005", &p2z, &["-db", "p", "-entry", "7005"]),
    ];
    rows.extend(first.map(|(label, dir, args)| (label, dir, args.to_vec())));
    let mut results = BTreeMap::new();
    for (label, dir, args) in rows {
        let ncbi = frozen_tail_row(label);
        let got = run_losat_sub(&root, dir, "blastdbcmd", &args);
        assert_tail_row(label, &got, (ncbi.0, &ncbi.1, &ncbi.2));
        results.insert(label, losat_status(&got));
    }
    // LOSAT's results: nothing for the sequences that read nothing, NCBI's error where `%s`
    // needs letters, the refusal of NCBI's crashes.
    assert_eq!(results["mv3z_dbcmd_e606"], (0, 0));
    assert_eq!(results["mv3z_dbcmd_e606_s"], (1, 0));
    assert_eq!(results["mv3z_dbcmd_e606_al"], (1, 0));
    assert_eq!(results["mv3z_dbcmd_e605_606"], (0, 3));
    assert_eq!(results["p2_dbcmd_e7004"], (0, 0));
    assert_eq!(results["p2_dbcmd_e7001_7004"], (0, 3));
    // A line without `%l`, `%s` or `%h` reads neither the length nor the letters: NCBI and LOSAT
    // print it also for a sequence whose length crashes NCBI (also with `-range`).
    for label in [
        "mv3z_dbcmd_e607_a",
        "mv3z_dbcmd_e607_aot",
        "mv3z_dbcmd_e606_a",
        "mv3z_dbcmd_e607_a_range",
        "far_dbcmd_e603_a",
    ] {
        assert_eq!(results[label], (0, 1), "{label}");
    }
    assert_eq!(results["mv3z_dbcmd_e606_h"], (1, 0));
    assert_eq!(results["far_dbcmd_e603_l"], (1, 0));
    assert_eq!(results["p2_dbcmd_e7005"], (1, 0));
    // `-range 0-` reads no length: NCBI's error of `%s` (not a refusal), the line of `%a`.
    assert_eq!(results["mv3z_dbcmd_e606_s_r0"], (1, 0));
    assert_eq!(results["mv3z_dbcmd_e606_a_r0"], (0, 1));
    assert_eq!(results["mv3z_dbcmd_e605_s_r0"], (0, 1));
    assert_eq!(results["mv3z_dbcmd_e606_r0"], (0, 0));
    let _ = fs::remove_dir_all(&root);
}

/// LOSAT's refusal where NCBI crashes after writing whole lines (each flushed by `endl`): those
/// lines on standard output, no part of the line NCBI was writing, then the refusal.
fn assert_tail_refusal_after_lines(label: &str, got: &(Vec<u8>, Vec<u8>, i32), ncbi_out: &[u8]) {
    assert!(
        ncbi_out.ends_with(b"\n"),
        "{label}: NCBI's output ends with a line"
    );
    let expected_out = losat::wording::losat_output_bytes(ncbi_out);
    assert_eq!(text(&got.0), text(&expected_out), "{label}: stdout");
    assert_tail_refusal(label, &(Vec::new(), got.1.clone(), got.2));
}

/// The offsets of the arrays of a version 5 nucleotide `.nin` (a volume number before the title,
/// the LMDB file's name after it): (number of OIDs, header offsets, sequence offsets, ambiguity
/// offsets), each as a byte position in the file.
fn nin_v5_layout(nin: &[u8]) -> (usize, usize, usize, usize) {
    let be = |at: usize| u32::from_be_bytes(nin[at..at + 4].try_into().unwrap()) as usize;
    let mut at = 12;
    for _ in 0..3 {
        at += 4 + be(at);
    }
    let count = be(at);
    at += 4 + 8 + 4;
    let seq = at + 4 * (count + 1);
    (count, at, seq, seq + 4 * (count + 1))
}

/// A fresh canonicalized scratch directory under `scratch(name)`.
fn fresh_scratch(name: &str) -> PathBuf {
    let root = scratch(name);
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    root.canonicalize().unwrap()
}

/// Copies the files in `from` whose names satisfy `keep` into a newly created `dir`.
fn copy_dir_files(from: &Path, dir: PathBuf, keep: impl Fn(&str) -> bool) -> PathBuf {
    fs::create_dir_all(&dir).unwrap();
    for entry in fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        if entry.file_type().unwrap().is_file() && keep(&entry.file_name().to_string_lossy()) {
            fs::copy(entry.path(), dir.join(entry.file_name())).unwrap();
        }
    }
    dir
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/blastdb_format/seq_formatter.cpp:165-201
// NCBI reference (598d8ae6): c++/src/objtools/blast/blastdb_format/seq_formatter.cpp:315-358
/// blastdbcmd's `%l` reads the length (`GetSeqLength`) where NCBI's `x_Print` reaches the
/// specifier, so only for a printed line, after `GetHdr` and the fields before it (RG-D2 tail R7,
/// review R6 finding 1). `omn*_dbcmd_<row>`: a copy of `tests/db_search/oidmask` whose OID 2
/// (`XM_000003.1`, `AY000003.1`) has its ambiguity offset at 2^28 in `omn.00.nin`, so its exact
/// length crashes NCBI. The alias `omnx` (`OID_MASK_TYPE 1`) erases every line of OID 2, which
/// `-entry all` still visits: with `%a` it prints the other OIDs (`all_oal`, `all_al`), its
/// accessions give no line (`a3_oal`, `x3_oal`), and without a field of the lines (`all_ol`) its
/// line is printed and crashes after the lines before it, as in `omn` (`omn_dbcmd_all_ol`). In
/// `omn`, an unknown specifier before `%l` throws with the line written up to it (`x3_ozl`); one
/// after it, or `%a` before it, comes after the crash (`x3_olz`, `x3_oal`).
/// `nullhdr_dbcmd_<row>`: `mv3db/v0` under the alias `n` whose OID 2 (GI 603) has its ambiguity
/// offset at 2^28 and a header of no bytes (NCBI's null set): `%o %a %l` skips it, `%o %l` crashes
/// there. LOSAT is byte-identical and refuses the crashes.
#[test]
fn nonasc_blastdbcmd_length_read_by_printed_line_parity() {
    let root = fresh_scratch("dbcmd-length-printed-line");
    let oidmask = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/oidmask");
    let omn = copy_dir_files(&oidmask, root.join("run_omn"), |_| true);
    let mut nin = fs::read(omn.join("omn.00.nin")).unwrap();
    let (count, _, _, amb) = nin_v5_layout(&nin);
    assert_eq!(count, 4);
    nin[amb + 8..amb + 12].copy_from_slice(&0x1000_0000u32.to_be_bytes());
    fs::write(omn.join("omn.00.nin"), nin).unwrap();
    let nullhdr = copy_dir_files(
        &fixtures().join("nonasc_xprog/mv3db"),
        root.join("run_nullhdr"),
        |_| true,
    );
    fs::write(nullhdr.join("n.nal"), "TITLE n\nDBLIST v0\n").unwrap();
    poke_amb_offset(&nullhdr.join("v0.nin"), 2, true);
    let mut nin = fs::read(nullhdr.join("v0.nin")).unwrap();
    let (_, hdr, _, _) = nin_v4_layout(&nin);
    let next: [u8; 4] = nin[hdr + 12..hdr + 16].try_into().unwrap();
    nin[hdr + 8..hdr + 12].copy_from_slice(&next);
    fs::write(nullhdr.join("v0.nin"), nin).unwrap();
    let all = |db: &'static str, fmt: &'static str| -> Vec<&'static str> {
        vec![
            "-db", db, "-dbtype", "nucl", "-entry", "all", "-outfmt", fmt,
        ]
    };
    let entry = |db: &'static str, id: &'static str, fmt: &'static str| -> Vec<&'static str> {
        vec!["-db", db, "-dbtype", "nucl", "-entry", id, "-outfmt", fmt]
    };
    let rows: Vec<(&str, &Path, Vec<&str>)> = vec![
        ("omnx_dbcmd_all_oal", &omn, all("omnx", "%o %a %l")),
        ("omnx_dbcmd_all_al", &omn, all("omnx", "%a %l")),
        (
            "omnx_dbcmd_a3_oal",
            &omn,
            entry("omnx", "AY000003.1", "%o %a %l"),
        ),
        (
            "omnx_dbcmd_x3_oal",
            &omn,
            entry("omnx", "XM_000003.1", "%o %a %l"),
        ),
        ("omnx_dbcmd_all_ol", &omn, all("omnx", "%o %l")),
        ("omn_dbcmd_all_ol", &omn, all("omn", "%o %l")),
        (
            "omn_dbcmd_x3_ozl",
            &omn,
            entry("omn", "XM_000003.1", "%o %z %l"),
        ),
        (
            "omn_dbcmd_x3_olz",
            &omn,
            entry("omn", "XM_000003.1", "%o %l %z"),
        ),
        (
            "omn_dbcmd_x3_oal",
            &omn,
            entry("omn", "XM_000003.1", "%o %a %l"),
        ),
        (
            "nullhdr_dbcmd_all_oal",
            &nullhdr,
            vec!["-db", "n", "-entry", "all", "-outfmt", "%o %a %l"],
        ),
        (
            "nullhdr_dbcmd_all_ol",
            &nullhdr,
            vec!["-db", "n", "-entry", "all", "-outfmt", "%o %l"],
        ),
    ];
    let mut results = BTreeMap::new();
    for (label, dir, args) in rows {
        let ncbi = frozen_tail_row(label);
        let got = run_losat_sub(&root, dir, "blastdbcmd", &args);
        if ncbi.0 == -11 && !ncbi.1.is_empty() {
            assert_tail_refusal_after_lines(label, &got, &ncbi.1);
        } else {
            assert_tail_row(label, &got, (ncbi.0, &ncbi.1, &ncbi.2));
        }
        results.insert(label, losat_status(&got));
    }
    // The OID whose length crashes NCBI prints no line where no line reaches `%l`.
    assert_eq!(results["omnx_dbcmd_all_oal"], (0, 5));
    assert_eq!(results["omnx_dbcmd_all_al"], (0, 5));
    assert_eq!(results["omnx_dbcmd_a3_oal"], (0, 0));
    assert_eq!(results["omnx_dbcmd_x3_oal"], (0, 0));
    assert_eq!(results["nullhdr_dbcmd_all_oal"], (0, 4));
    // The unknown specifier before `%l`: NCBI's error after `2 `, with no length read.
    assert_eq!(results["omn_dbcmd_x3_ozl"], (1, 0));
    // The crashes are refused after the lines before them.
    assert_eq!(results["omnx_dbcmd_all_ol"], (1, 1));
    assert_eq!(results["omn_dbcmd_all_ol"], (1, 2));
    assert_eq!(results["nullhdr_dbcmd_all_ol"], (1, 2));
    assert_eq!(results["omn_dbcmd_x3_olz"], (1, 0));
    assert_eq!(results["omn_dbcmd_x3_oal"], (1, 0));
    let _ = fs::remove_dir_all(&root);
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:500-505
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1805-1841
/// blastdbcheck's `GetSequence` on a sequence file of no bytes (RG-D2 tail R7, review R6 finding
/// 2): `x_GetSequence` gives the null pointer at offset 0, which NCBI's test reports as `sequence
/// data is empty` (exit status 1), where `GetSeqLengthExact` would crash. `v1z_check*`: `v1` of
/// `mv3db` alone, `v1.nsq` of no bytes and every sequence offset 0; `v1z1_check*`: only the first
/// offset 0 (the volume's test stops at OID 0, before OID 1 at offset 28 would crash). `_full`:
/// `-full -verbosity 3`, else the default sample. No taxonomy database is found, so the
/// metadata test fails too (`Taxid 9606 not found`). LOSAT is byte-identical.
#[test]
fn nonasc_blastdbcheck_empty_sequence_file_parity() {
    let root = fresh_scratch("check-empty-seq-file");
    let base = fixtures().join("nonasc_xprog/mv3db");
    for (name, every) in [("v1z", true), ("v1z1", false)] {
        let dir = copy_dir_files(&base, root.join(format!("run_{name}")), |file| {
            file.starts_with("v1.")
        });
        fs::write(dir.join("v1.nsq"), b"").unwrap();
        let mut nin = fs::read(dir.join("v1.nin")).unwrap();
        let (count, _, seq, _) = nin_v4_layout(&nin);
        let poked = if every { count } else { 1 };
        for oid in 0..poked {
            nin[seq + 4 * oid..seq + 4 * oid + 4].copy_from_slice(&0u32.to_be_bytes());
        }
        fs::write(dir.join("v1.nin"), nin).unwrap();
        for (suffix, args) in [
            (
                "_full",
                &["-db", "v1", "-dbtype", "nucl", "-full", "-verbosity", "3"][..],
            ),
            ("", &["-db", "v1", "-dbtype", "nucl"][..]),
        ] {
            let label = format!("{name}_check{suffix}");
            let ncbi = frozen_tail_row(&label);
            let got = run_losat_sub(&root, &dir, "blastdbcheck", args);
            assert_tail_row(&label, &got, (ncbi.0, &ncbi.1, &ncbi.2));
            assert_eq!(got.2, 1, "{label}");
            if suffix == "_full" {
                let empty = "Stride:     sequence failed; oid=0: sequence data is empty";
                assert!(text(&got.0).contains(empty), "{label}: {:?}", text(&got.0));
            }
        }
    }
    let _ = fs::remove_dir_all(&root);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:325-344
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1557-1610
/// The totals of a list-filtered nucleotide database (RG-D2 tail R5 decision D2, review R5
/// finding 2): blastdbcmd `-info` of the alias `g` (`GILIST` of `ap_g.gil`, GIs 601-605, over
/// `mv3db/v0`) whose OID 2 (start 55, `oid & 3` 2) has its ambiguity offset at `start + delta`.
/// NCBI adds each approximate length as 32-bit `int` arithmetic computes it (`ap_<row>_info`):
/// `pos29` (`delta` 2^29 + 6) prints 432 plus a length wrapped to -2^31 + 22 (a total near
/// 2^64, with NCBI's lost digit), `pos30` (2^30 + 6) and `neg31` (2^31 + 6) 454, `neg30`
/// (2^31 + 2^30) and `eq` (0) 430. LOSAT's lengths are NCBI's without the overflow of the 32-bit
/// product (approved exception 40, Owner 2026-11-28 21:46 JST, 「Q-D2T-APPROX:B」): NCBI's bytes
/// with the totals of those lengths (`info_row_in_64_bits`; the offsets 2^31 bytes or more apart
/// of `neg30` and `neg31` keep NCBI's narrowing to a negative `int` of whole bytes). With
/// `-exact_length` (`ap_<row>_info_t`) NCBI reads the sequence's last byte, past the file
/// (`SIGSEGV`, refused by LOSAT), except for `eq`, where LOSAT is byte-identical.
#[test]
fn nonasc_approx_length_info_parity() {
    let root = scratch("approx-length-info");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    let base = fixtures().join("nonasc_xprog");
    let mut results = BTreeMap::new();
    for (name, delta, total, longest) in [
        ("pos29", (1u64 << 29) + 6, "2,147,484,102", "2,147,483,670"),
        ("pos30", (1 << 30) + 6, "4,294,967,750", "4,294,967,318"),
        (
            "neg30",
            (1 << 31) + (1 << 30),
            "1,846,744,069,414,584,750",
            "131",
        ),
        ("neg31", (1 << 31) + 6, "1,846,744,065,119,617,478", "131"),
        ("eq", 0, "430", "131"),
    ] {
        let dir = root.join(format!("run_ap_{name}"));
        fs::create_dir_all(&dir).unwrap();
        for entry in fs::read_dir(base.join("mv3db")).unwrap() {
            let entry = entry.unwrap();
            fs::copy(entry.path(), dir.join(entry.file_name())).unwrap();
        }
        fs::copy(base.join("ap_g.gil"), dir.join("g.gil")).unwrap();
        fs::write(dir.join("g.nal"), "TITLE g\nDBLIST v0\nGILIST g.gil\n").unwrap();
        let nin = dir.join("v0.nin");
        let mut bytes = fs::read(&nin).unwrap();
        let (_, _, seq, amb) = nin_v4_layout(&bytes);
        let start = u32::from_be_bytes(bytes[seq + 8..seq + 12].try_into().unwrap());
        let poked = (u64::from(start) + delta) as u32;
        bytes[amb + 8..amb + 12].copy_from_slice(&poked.to_be_bytes());
        fs::write(&nin, bytes).unwrap();
        for (suffix, args) in [
            ("info", &["-db", "g", "-info"][..]),
            ("info_t", &["-db", "g", "-info", "-exact_length"][..]),
        ] {
            let label = format!("ap_{name}_{suffix}");
            let ncbi = if suffix == "info" {
                info_row_in_64_bits(&label, total, longest)
            } else {
                frozen_tail_row(&label)
            };
            let got = run_losat_sub(&root, &dir, "blastdbcmd", args);
            assert_tail_row(&label, &got, (ncbi.0, &ncbi.1, &ncbi.2));
            results.insert(label, got);
        }
    }
    // NCBI's record: the totals of its wrapped lengths.
    let ncbi_total = |label: &str| {
        let out = frozen_tail_row(label).1;
        text(&out).lines().nth(1).unwrap().to_string()
    };
    assert_eq!(
        ncbi_total("ap_pos29_info"),
        "\t5 sequences; 1,846,744,071,562,068,422 total bases"
    );
    assert_eq!(
        ncbi_total("ap_pos30_info"),
        "\t5 sequences; 454 total bases"
    );
    assert_eq!(
        ncbi_total("ap_neg30_info"),
        "\t5 sequences; 430 total bases"
    );
    // LOSAT's totals, of the lengths in 64 bits.
    let total = |label: &str| text(&results[label].0).lines().nth(1).unwrap().to_string();
    assert_eq!(
        total("ap_pos29_info"),
        "\t5 sequences; 2,147,484,102 total bases"
    );
    assert_eq!(
        total("ap_pos30_info"),
        "\t5 sequences; 4,294,967,750 total bases"
    );
    assert_eq!(total("ap_eq_info"), "\t5 sequences; 430 total bases");
    assert_eq!(total("ap_eq_info_t"), "\t5 sequences; 433 total bases");
    assert_eq!(results["ap_neg31_info_t"].2, 1);
    let _ = fs::remove_dir_all(&root);
}

/// NCBI's frozen blastdbcmd `-info` row `label` (`Database:`, `\tN sequences; T total bases`, an
/// empty line, `Date: ...\tLongest sequence: L bases`, ...) with `total` for `T` and `longest` for
/// `L`: LOSAT's row where NCBI's 32-bit product of a nucleotide's length wraps and LOSAT counts
/// the length in 64 bits (approved exception 40, Owner 2026-11-28 21:46 JST, 「Q-D2T-APPROX:B」).
fn info_row_in_64_bits(label: &str, total: &str, longest: &str) -> (i32, Vec<u8>, Vec<u8>) {
    let (rc, out, err) = frozen_tail_row(label);
    let mut lines: Vec<String> = String::from_utf8(out)
        .unwrap()
        .split_inclusive('\n')
        .map(str::to_string)
        .collect();
    let (count, _) = lines[1].split_once("; ").unwrap();
    lines[1] = format!("{count}; {total} total bases\n");
    let (date, _) = lines[3].split_once("\tLongest sequence: ").unwrap();
    lines[3] = format!("{date}\tLongest sequence: {longest} bases\n");
    (rc, lines.concat().into_bytes(), err)
}

/// LOSAT's refusal of a nucleotide whose length passes a signed 32-bit `int` where its letters are
/// read: LOSAT's readers of the letters and its search engines hold a position in 32 bits, as
/// NCBI's do (whose length wraps there).
fn assert_longer_than_int_refusal(label: &str, got: &(Vec<u8>, Vec<u8>, i32)) {
    assert_eq!(text(&got.0), "", "{label}: stdout");
    assert_eq!(got.2, 1, "{label}: expected rc=1, err={:?}", text(&got.1));
    assert!(
        text(&got.1).contains("the sequence is longer than a signed 32-bit length"),
        "{label}: expected the refusal of a length past int, got stderr={:?}",
        text(&got.1)
    );
}

/// A run directory `root/run_<name>` of `mv3db/v0` (five OIDs, GIs 601-605) whose OID `oid` has
/// its ambiguity offset at its start plus `delta`, with the aliases `g` (`GILIST g.gil`, of
/// `ap_g.gil`: GIs 601-605) and `n` (no list) and the GI list `x.gil` (602), its sequence file
/// sparse up to that offset if `sparse` (no bytes are written: a hole of up to 3 GiB).
fn mv3_v0_run(root: &Path, name: &str, pokes: &[(usize, u64)], sparse: bool) -> PathBuf {
    let base = fixtures().join("nonasc_xprog");
    let dir = root.join(format!("run_{name}"));
    fs::create_dir_all(&dir).unwrap();
    for entry in fs::read_dir(base.join("mv3db")).unwrap() {
        let entry = entry.unwrap();
        if entry.file_name().to_string_lossy().starts_with("v0.") {
            fs::copy(entry.path(), dir.join(entry.file_name())).unwrap();
        }
    }
    fs::copy(base.join("ap_g.gil"), dir.join("g.gil")).unwrap();
    fs::write(dir.join("g.nal"), "TITLE g\nDBLIST v0\nGILIST g.gil\n").unwrap();
    fs::write(dir.join("n.nal"), "TITLE n\nDBLIST v0\n").unwrap();
    fs::write(dir.join("x.gil"), "602\n").unwrap();
    let nin = dir.join("v0.nin");
    let mut bytes = fs::read(&nin).unwrap();
    let (_, _, seq, amb) = nin_v4_layout(&bytes);
    for &(oid, delta) in pokes {
        let at = seq + 4 * oid;
        let start = u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap());
        let poked = u64::from(start) + delta;
        bytes[amb + 4 * oid..amb + 4 * oid + 4].copy_from_slice(&(poked as u32).to_be_bytes());
        if sparse {
            let nsq = fs::OpenOptions::new()
                .write(true)
                .open(dir.join("v0.nsq"))
                .unwrap();
            let len = nsq.metadata().unwrap().len();
            nsq.set_len(len.max(poked)).unwrap();
        }
    }
    fs::write(&nin, bytes).unwrap();
    dir
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:302-344
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1805-1841
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:684-710
/// Approved exception 40 (Owner 2026-11-28 21:46 JST, 「Q-D2T-APPROX:B」): a nucleotide's length
/// is NCBI's without the overflow of its 32-bit product, `4 x whole bytes + remainder`, which
/// wraps from 2^29 whole bytes (sequences of 2^31 bases or more). NCBI BLAST+ 2.17.0's rows of
/// `mv3db/v0` (frozen in `nonasc_xprog`, its README) are the record; LOSAT writes them with the
/// lengths in 64 bits:
/// - `aps_<row>_{info,info_t,l,f}`: OID 2's ambiguity offset at its start plus the `delta` of
///   the rows `ap_*`, its sequence file sparse up to it. `-info` (the approximate lengths of the
///   list's scan) and `-info -exact_length` give the totals and the longest length of the 64-bit
///   lengths, `-outfmt %l` the exact one; `aps_pos29_meta` (`blastdbcmd -metadata`) and
///   `aps_pos29_bn_neg_f0` (`blastn -outfmt 0` at one thread, the long sequence left out by
///   `-negative_gilist`) are NCBI's bytes with the list's total in 64 bits where NCBI's wraps
///   (`number-of-letters`, the report's header and footer); the FASTA (`f`) needs its letters, which LOSAT refuses
///   for a length past `int` (NCBI: no output, or `could not get ambiguity data`) and NCBI's
///   crash for offsets 2^31 bytes or more apart (`neg30`, `neg31`, whose whole bytes NCBI's
///   defined narrowing to `int` makes negative, kept).
/// - `xs_pos29_neg_t<T>`: `blastn -negative_gilist x.gil` with OID 1 (GI 602) at its start plus
///   2^29 + 6, sparse. NCBI's scan at 2 and 4 threads stops at the excluded OID's wrapped negative
///   length (OID 0's rows only); LOSAT's length is positive, so its rows at every thread count
///   are NCBI's at one thread. `xs_pos29_none_t<T>` (no list) searches that sequence of
///   2^31 + 20 bases, which LOSAT refuses (NCBI skips it at one thread and stops before it at more).
/// - `ev_*`: the list `g` over OID 1 of length -3 (`amb == start`, NCBI's negative length, kept)
///   and OID 2 at its start plus 2^30 + 6 (not sparse): `-info` totals 2^32 + 342 bases (NCBI's
///   wrapped 342), and `blastn` (`ev_t<T>`), `tblastn -seg no` (`ev_tbn_t<T>`) and `tblastx`
///   (`ev_tbx_t<T>`), with the queries of `write_translated_queries`, at 2 and 4 threads (where
///   both scans stop at OID 1) compute their E-values with that database length: NCBI's rows of
///   `-dbsize 4294967638` (`ev_dbsize_t<T>`, `ev_tbn_dbsize_t<T>`, `ev_tbx_dbsize_t<T>`). At one
///   thread NCBI crashes reading OID 2's last byte past the file, which LOSAT refuses.
/// - `hm_info`, `hm2_info`: `-info` of `n` whose index stores the longest length 2^31 + 5 or
///   0xF0000000: NCBI's `int` of it is negative and its maximum from 0 stays 0, as LOSAT's (the
///   stored value is no product of NCBI's, so no 64-bit value).
///
/// A row at more threads than the host's CPUs is skipped (`usable_cpus`).
#[test]
fn nonasc_long_nucleotide_lengths_in_64_bits() {
    let root = scratch("long-nucleotide-64");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    let cpus = usable_cpus();
    // blastn's query is TBLASTX's `qn`.
    write_translated_queries(&root);
    let query = translated_query(&root, "blastn");
    let query = query.to_str().unwrap().to_string();
    let mut results = BTreeMap::new();
    // 1. The four shapes of `ap_*`, sparse.
    for (name, delta, approx, exact, length) in [
        (
            "pos29",
            (1u64 << 29) + 6,
            ("2,147,484,102", "2,147,483,670"),
            ("2,147,484,103", "2,147,483,668"),
            "2147483668",
        ),
        (
            "pos30",
            (1 << 30) + 6,
            ("4,294,967,750", "4,294,967,318"),
            ("4,294,967,751", "4,294,967,316"),
            "4294967316",
        ),
        (
            "neg30",
            (1 << 31) + (1 << 30),
            ("1,846,744,069,414,584,750", "131"),
            ("1,846,744,069,414,584,751", "130"),
            "-4294967300",
        ),
        (
            "neg31",
            (1 << 31) + 6,
            ("1,846,744,065,119,617,478", "131"),
            ("1,846,744,065,119,617,479", "130"),
            "-8589934572",
        ),
    ] {
        let dir = mv3_v0_run(&root, &format!("aps_{name}"), &[(2, delta)], true);
        for (suffix, args) in [
            ("info", &["-db", "g", "-info"][..]),
            ("info_t", &["-db", "g", "-info", "-exact_length"][..]),
            ("l", &["-db", "g", "-entry", "603", "-outfmt", "%l"][..]),
            ("f", &["-db", "g", "-entry", "603"][..]),
        ] {
            let label = format!("aps_{name}_{suffix}");
            let got = run_losat_sub(&root, &dir, "blastdbcmd", args);
            let ncbi = frozen_tail_row(&label);
            match suffix {
                "info" => {
                    let want = info_row_in_64_bits(&label, approx.0, approx.1);
                    assert_tail_row(&label, &got, (want.0, &want.1, &want.2));
                }
                "info_t" => {
                    let want = info_row_in_64_bits(&label, exact.0, exact.1);
                    assert_tail_row(&label, &got, (want.0, &want.1, &want.2));
                }
                "l" => {
                    assert_eq!(ncbi.1.iter().filter(|&&b| b == b'\n').count(), 1, "{label}");
                    let want = format!("{length}\n").into_bytes();
                    assert_tail_row(&label, &got, (ncbi.0, &want, &ncbi.2));
                }
                _ if ncbi.0 == -11 => assert_tail_row(&label, &got, (ncbi.0, &ncbi.1, &ncbi.2)),
                _ => assert_longer_than_int_refusal(&label, &got),
            }
            results.insert(label, losat_status(&got));
        }
        if name == "pos29" {
            // The list's total in `-metadata` and in a search report's database lines, also at
            // one thread with the long sequence left out (`-negative_gilist` of GI 603).
            fs::write(dir.join("z.gil"), "603\n").unwrap();
            let negative = [
                "-db",
                "g",
                "-query",
                &query,
                "-outfmt",
                "0",
                "-negative_gilist",
                "z.gil",
            ];
            for (label, sub, args, total) in [
                (
                    "aps_pos29_meta",
                    "blastdbcmd",
                    &["-db", "g", "-metadata"][..],
                    [("18446744071562068422,", "2147484102,")].as_slice(),
                ),
                (
                    "aps_pos29_bn_neg_f0",
                    "blastn",
                    &negative[..],
                    [
                        (
                            "; -2,147,483,194 total letters",
                            "; 2,147,484,102 total letters",
                        ),
                        (": -2,147,483,194\n", ": 2,147,484,102\n"),
                    ]
                    .as_slice(),
                ),
            ] {
                let ncbi = frozen_tail_row(label);
                // The whole output: `text` keeps only its first 800 characters.
                let mut want = String::from_utf8_lossy(&ncbi.1).into_owned();
                for (wrapped, wide) in total {
                    assert_eq!(
                        want.matches(wrapped).count(),
                        1,
                        "{label}: NCBI's {wrapped:?}"
                    );
                    want = want.replace(wrapped, wide);
                }
                let got = run_losat_sub(&root, &dir, sub, args);
                assert_tail_row(label, &got, (ncbi.0, want.as_bytes(), &ncbi.2));
                results.insert(label.to_string(), losat_status(&got));
            }
        }
        fs::remove_dir_all(&dir).unwrap();
    }
    // 2. `xs`: an excluded OID of 2^31 + 20 bases.
    let dir = mv3_v0_run(&root, "xs_pos29", &[(1, (1 << 29) + 6)], true);
    let one_thread = frozen_tail_row("xs_pos29_neg_t1");
    let mut threads = Vec::new();
    for t in [1i64, 2, 4] {
        for (list, named) in [(Some("x.gil"), "neg"), (None, "none")] {
            let label = format!("xs_pos29_{named}_t{t}");
            let ncbi = frozen_tail_row(&label);
            threads.push(t);
            if t > cpus {
                continue;
            }
            let t_arg = t.to_string();
            let mut args = vec!["-db", "n", "-query", &query, "-outfmt", "6"];
            if let Some(list) = list {
                args.extend(["-negative_gilist", list]);
            }
            args.extend(["-num_threads", &t_arg]);
            let got = run_losat_sub(&root, &dir, "blastn", &args);
            if list.is_some() {
                // NCBI's scan stops at more threads than one; LOSAT's rows are its one thread's.
                assert_eq!(ncbi.1 == one_thread.1, t == 1, "{label}: NCBI's record");
                assert_tail_row(&label, &got, (one_thread.0, &one_thread.1, &one_thread.2));
            } else {
                assert_longer_than_int_refusal(&label, &got);
            }
            results.insert(label, losat_status(&got));
        }
    }
    fs::remove_dir_all(&dir).unwrap();
    // 3. `ev`: the database length of the E-values.
    let dir = mv3_v0_run(&root, "ev", &[(1, 0), (2, (1 << 30) + 6)], false);
    let label = "ev_info";
    let got = run_losat_sub(&root, &dir, "blastdbcmd", &["-db", "g", "-info"]);
    let want = info_row_in_64_bits(label, "4,294,967,638", "4,294,967,318");
    assert_tail_row(label, &got, (want.0, &want.1, &want.2));
    assert_eq!(
        text(&frozen_tail_row(label).1).lines().nth(1).unwrap(),
        "\t5 sequences; 342 total bases"
    );
    for t in [1i64, 2, 4] {
        for (program, tag) in [("blastn", ""), ("tblastn", "tbn_"), ("tblastx", "tbx_")] {
            let label = format!("ev_{tag}t{t}");
            let ncbi = frozen_tail_row(&label);
            threads.push(t);
            if t > cpus {
                continue;
            }
            let t_arg = t.to_string();
            let program_query = translated_query(&root, program);
            let mut args = vec![
                "-db",
                "g",
                "-query",
                program_query.to_str().unwrap(),
                "-outfmt",
                "6",
                "-num_threads",
                &t_arg,
            ];
            if program == "tblastn" {
                args.extend(["-seg", "no"]);
            }
            let got = run_losat_sub(&root, &dir, program, &args);
            if t == 1 {
                assert_tail_row(&label, &got, (ncbi.0, &ncbi.1, &ncbi.2));
            } else {
                let want = frozen_tail_row(&format!("ev_{tag}dbsize_t{t}"));
                assert_ne!(
                    want.1, ncbi.1,
                    "{label}: NCBI's E-values of its wrapped length"
                );
                assert_tail_row(&label, &got, (want.0, &want.1, &want.2));
            }
            results.insert(label, losat_status(&got));
        }
    }
    fs::remove_dir_all(&dir).unwrap();
    // 4. `hm`: the index's longest length past `int`.
    for (name, value) in [("hm", 0x8000_0005u32), ("hm2", 0xF000_0000)] {
        let dir = mv3_v0_run(&root, name, &[], false);
        let nin = dir.join("v0.nin");
        let mut bytes = fs::read(&nin).unwrap();
        let (_, header, _, _) = nin_v4_layout(&bytes);
        // The longest length precedes the arrays: count (4), total length (8), longest (4).
        let at = header - 4;
        bytes[at..at + 4].copy_from_slice(&value.to_be_bytes());
        fs::write(&nin, bytes).unwrap();
        let label = format!("{name}_info");
        let ncbi = frozen_tail_row(&label);
        let got = run_losat_sub(&root, &dir, "blastdbcmd", &["-db", "n", "-info"]);
        assert_tail_row(&label, &got, (ncbi.0, &ncbi.1, &ncbi.2));
        results.insert(label, losat_status(&got));
        fs::remove_dir_all(&dir).unwrap();
    }
    let ran = results
        .keys()
        .filter(|label| label.starts_with("xs_") || label.starts_with("ev_t"))
        .count();
    assert_rows_ran("nonasc_long_nucleotide_lengths_in_64_bits", ran, &threads);
    // LOSAT's results: the totals and lengths of the 64-bit lengths, every list row at one
    // thread's 20 rows, and the E-value rows at 2 threads OID 0's: blastn's 5, tblastn's 2 and
    // tblastx's 1 (NCBI's 3 and 13 of the wrapped length).
    assert_eq!(results["aps_pos29_l"], (0, 1));
    assert_eq!(results["aps_pos30_f"], (1, 0));
    assert_eq!(results["xs_pos29_neg_t1"], (0, 20));
    if cpus >= 2 {
        assert_eq!(results["xs_pos29_neg_t2"], (0, 20));
        assert_eq!(results["ev_t2"], (0, 5));
        assert_eq!(results["ev_tbn_t2"], (0, 2));
        assert_eq!(results["ev_tbx_t2"], (0, 1));
    }
    let _ = fs::remove_dir_all(&root);
}

/// NCBI BLAST+ 2.17.0 dustmasker and windowmasker of `-infmt blastdb` over an OID whose
/// `GetBioseq` gives no Bioseq (frozen rows `mv3z_wm_counts`, `mv3z_dust_iv`, `wmnull_*` of
/// `nonasc_xprog`): OID 5 (GI 606) at offset 0 of a sequence file of no bytes (its
/// `x_GetSequence` length is -1), or a sequence whose ambiguity offset is its start in a sequence
/// file with bytes.
/// `CMaskBDBReader` gives an empty Seq-entry for it: windowmasker's counts (`-mk_counts`, also
/// after `-checkdup true`) end there with `Seq_entry.seq`, dustmasker with `Seq_entry.set`, after
/// the output of the earlier sequences.
#[test]
fn nonasc_masker_entry_without_bioseq_parity() {
    let root = scratch("masker-no-bioseq");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    let base = fixtures().join("nonasc_xprog/mv3db");
    let copy_db = |name: &str| -> PathBuf {
        let dir = root.join(name);
        fs::create_dir_all(&dir).unwrap();
        for entry in fs::read_dir(&base).unwrap() {
            let entry = entry.unwrap();
            fs::copy(entry.path(), dir.join(entry.file_name())).unwrap();
        }
        dir
    };
    let mv3z = copy_db("run_mv3z");
    fs::write(mv3z.join("n.nal"), "TITLE n\nDBLIST v0 v1 v2\n").unwrap();
    fs::write(mv3z.join("v1.nsq"), b"").unwrap();
    let mut nin = fs::read(mv3z.join("v1.nin")).unwrap();
    let (_, _, seq, _) = nin_v4_layout(&nin);
    nin[seq..seq + 4].copy_from_slice(&0u32.to_be_bytes());
    fs::write(mv3z.join("v1.nin"), nin).unwrap();
    let k0 = copy_db("run_wmnull_k0");
    let k2 = copy_db("run_wmnull_k2");
    for (dir, oid) in [(&k0, 0), (&k2, 2)] {
        fs::write(dir.join("n.nal"), "TITLE n\nDBLIST v0\n").unwrap();
        poke_amb_offset(&dir.join("v0.nin"), oid, false);
    }
    let counts: &[&str] = &["-in", "n", "-infmt", "blastdb", "-mk_counts"];
    let checkdup: &[&str] = &[
        "-in",
        "n",
        "-infmt",
        "blastdb",
        "-mk_counts",
        "-checkdup",
        "true",
    ];
    let dust: &[&str] = &["-in", "n", "-infmt", "blastdb", "-outfmt", "interval"];
    let rows: [(&str, &Path, &str, &[&str]); 6] = [
        ("mv3z_wm_counts", &mv3z, "windowmasker", counts),
        ("mv3z_dust_iv", &mv3z, "dustmasker", dust),
        ("wmnull_k0_counts", &k0, "windowmasker", counts),
        ("wmnull_k2_counts", &k2, "windowmasker", counts),
        ("wmnull_k2_checkdup", &k2, "windowmasker", checkdup),
        ("wmnull_k2_dust_iv", &k2, "dustmasker", dust),
    ];
    for (label, dir, sub, args) in rows {
        let ncbi = frozen_tail_row(label);
        let got = run_losat_sub(&root, dir, sub, args);
        assert_tail_row(label, &got, (ncbi.0, &ncbi.1, &ncbi.2));
        // Every row ends with NCBI's exit status 3 of the exception, after the earlier output.
        assert_eq!(got.2, 3, "{label}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:684-710
/// PD-LOSAT-NCBI-DEFECTS approved exception 38 (Q-D2-PASTEND=A): in a multi-volume database whose
/// alias `FIRST_OID`/`LAST_OID` range ends inside a volume after the first (`mv3db` with
/// `FIRST_OID 1`, `LAST_OID 7` ending at DB OID 7 inside `v1`), NCBI BLAST+ 2.17.0 at 2+ threads
/// compares the volume-relative OID with the DB-wide range end and reads at (`ate`, `v1` OID 2 =
/// DB OID 7) and past (`paste`, `v1` OID 4 = DB OID 9) the range end, crashing with `SIGSEGV`
/// (`rc=-11`) when an index entry there is damaged. LOSAT never reads at or past the range end and
/// writes NCBI's `-num_threads 1` bytes at every thread count. A row at more threads than the
/// host's CPUs is skipped (`usable_cpus`).
#[test]
fn nonasc_alias_range_past_end_exception_parity() {
    let root = scratch("mv3-pastend");
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    let base = fixtures().join("nonasc_xprog");
    let query = root.join("qn.fna");
    fs::write(
        &query,
        b">qn\nAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTGAATCCAGGCTTG\n",
    )
    .unwrap();
    let query = query.to_str().unwrap().to_string();
    // 100 comment lines (~8 KiB) so NCBI's atlas chunk budget covers `v1` OID 4 at 2 and 4 threads.
    let pad = format!("# {}\n", "x".repeat(78)).repeat(100);
    let cpus = usable_cpus();
    let mut ran = 0usize;
    let mut threads_of_rows = Vec::new();
    for (case, v1_oid) in [("ate", 2usize), ("paste", 4)] {
        let dir = root.join(format!("run_{case}"));
        fs::create_dir_all(&dir).unwrap();
        for entry in fs::read_dir(base.join("mv3db")).unwrap() {
            let entry = entry.unwrap();
            fs::copy(entry.path(), dir.join(entry.file_name())).unwrap();
        }
        fs::write(dir.join("n.nal"), "TITLE n\nDBLIST v0 v1 v2\n").unwrap();
        fs::write(
            dir.join("r_head.nal"),
            format!("TITLE r\nDBLIST n\nFIRST_OID 1\nLAST_OID 7\n{pad}"),
        )
        .unwrap();
        poke_amb_offset(&dir.join("v1.nin"), v1_oid, true);

        let t1 = frozen_tail_row(&format!("mv3_pastend_{case}_t1"));
        assert_eq!(t1.0, 0, "mv3_pastend_{case}_t1 provenance");
        for threads in [1i64, 2, 4] {
            let label = format!("mv3_pastend_{case}_t{threads}");
            let ncbi = frozen_tail_row(&label);
            if threads > 1 {
                assert_eq!(ncbi.0, -11, "{label} provenance: NCBI crashes");
            }
            threads_of_rows.push(threads);
            if threads > cpus {
                continue;
            }
            let t_str = threads.to_string();
            let got = run_losat_sub(
                &root,
                &dir,
                "blastn",
                &[
                    "-query",
                    &query,
                    "-db",
                    "r_head",
                    "-outfmt",
                    "6",
                    "-num_threads",
                    &t_str,
                ],
            );
            assert_tail_row(&label, &got, (t1.0, &t1.1, &t1.2));
            assert_eq!(losat_status(&got), (0, 35), "{label}");
            ran += 1;
        }
    }
    assert_rows_ran(
        "nonasc_alias_range_past_end_exception_parity",
        ran,
        &threads_of_rows,
    );
    let _ = fs::remove_dir_all(&root);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1565-1595
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:119-150
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:804-838
/// RG-D2 item 6 (`pf_<shape>/`, rows `pf_rows.tsv`): nucleotide databases whose one sequence has
/// its ambiguity runs stored with decreasing offsets (`swap.nsq`: makeblastdb's runs reversed).
/// NCBI rebuilds each slice of its partial fetch after the preliminary stage, and each slice of
/// 65,536 bases of its data loader, as its own region, so a slice can leave out a run that the
/// whole sequence's rebuild writes there: blastn, tblastn and tblastx search, trace back and
/// report those letters. LOSAT is byte-identical to NCBI's frozen results
/// (`pf_<row>.{out,err,rc}`; NCBI's two runs of each were equal when frozen on 2026-11-30). A row
/// at more threads than the host's CPUs is skipped (`usable_cpus`).
///
/// Rows `pf_q3_*` (`pf_q3_<shape>/`, databases `dmK`): the header of the first sequence's ambiguity
/// data counts more runs than it stores. NCBI's rebuild of a region stops at the first stored run
/// that starts at or past the region's end, so a region that ends at or before the last stored
/// run's offset reads only stored runs: blastn on a sequence of 70,000 bases (`-outfmt` 0, 6, 8
/// and 11), blastn on one of 8,000 bases with `-outfmt` 8 or 11 (no prefetch), and tblastn
/// (`-comp_based_stats 2`) in the same shapes. LOSAT prints NCBI's results there and keeps its
/// refusal where NCBI reads past the stored runs (NCBI's three runs of each row were equal).
///
/// Rows `pf_r15_*` to `pf_r18_*` and `pf_r22_*` (rounds 15-18 and 22 of the same item): tblastn
/// report identities, `blastn -ungapped`, `blast_formatter` on archives, PSI-TBLASTN `-in_pssm`,
/// holders (duplicate Seq-ids) and alignments on the minus strand on the databases above, each
/// frozen from NCBI's two equal runs. A row whose label has `_refuse_` has no NCBI results: NCBI
/// reads past its ambiguity data there, and the test asks only that LOSAT refuses with the text of
/// `<label>.refusal`.
#[test]
fn descending_ambiguity_runs_parity() {
    let (threads, ran) = pf_rows_parity("pf-descend", &[], |_| true);
    assert_eq!(threads.len(), 313, "pf_rows.tsv rows");
    assert_rows_ran("descending_ambiguity_runs_parity", ran, &threads);
}

/// `pf_rows.tsv`'s blastn rows again with every sequence that is not damaged traced on the ranges
/// of its kept HSPs (`LOSAT_X_BNTBRANGEMIN=0`: the fixtures are shorter than the default's 1 Mi
/// bases): the same NCBI results and refusals. A damaged sequence (runs that descend, or ambiguity
/// data read past) takes the per-list path there as at the default, and the ranges decode the runs
/// already read (`XListedLetters::x_blastna_ranges`). NCBI's pad of the ranges stays (no
/// `LOSAT_X_BNTBRANGEPAD`): the per-list path traces on NCBI's slices, which the pad would move.
#[test]
fn descending_ambiguity_runs_parity_on_ranges() {
    let vars = [("LOSAT_X_BNTBRANGEMIN", "0")];
    let (threads, ran) = pf_rows_parity("pf-descend-ranges", &vars, |program| program == "blastn");
    assert_eq!(threads.len(), 141, "pf_rows.tsv blastn rows");
    assert_rows_ran("descending_ambiguity_runs_parity_on_ranges", ran, &threads);
}

/// Runs the rows of `pf_rows.tsv` whose program `take` accepts, with `vars` set, in a scratch
/// copy `scratch_name` of the fixtures, against NCBI's frozen results or the row's refusal.
/// Returns the thread counts of the rows taken and the number that ran.
fn pf_rows_parity(
    scratch_name: &str,
    vars: &[(&str, &str)],
    take: fn(&str) -> bool,
) -> (Vec<i64>, usize) {
    let base = fixtures().join("nonasc_xprog");
    let root = scratch(scratch_name);
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    let root = root.canonicalize().unwrap();
    let table = fs::read_to_string(base.join("pf_rows.tsv")).unwrap();
    let cpus = usable_cpus();
    let mut threads = Vec::new();
    let mut ran = 0;
    for line in table.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let [label, directory, count, program, args @ ..] = fields.as_slice() else {
            panic!("pf_rows.tsv: {line}");
        };
        if !take(program) {
            continue;
        }
        let count: i64 = count.parse().unwrap();
        threads.push(count);
        // A `_refuse_` row has no NCBI results: NCBI reads past its data there (and so does
        // nothing LOSAT could copy); LOSAT refuses with the text of `<label>.refusal`.
        let refusal = label.contains("_refuse_");
        let ncbi = (!refusal).then(|| frozen_tail_row(label));
        if count > cpus {
            continue;
        }
        let run = root.join(directory);
        if !run.exists() {
            copy_tree(&base.join(directory), &run);
        }
        let got = run_losat_sub_prefixed(&root, &run, &[], vars, program, args);
        if let Some(ncbi) = &ncbi {
            assert_tail_row(label, &got, (ncbi.0, &ncbi.1, &ncbi.2));
        } else {
            let text_of_refusal =
                fs::read_to_string(base.join(format!("{label}.refusal"))).unwrap();
            assert_tail_refusal(label, &got);
            assert!(
                text(&got.1).contains(text_of_refusal.trim_end()),
                "{label}: expected the refusal {text_of_refusal:?}, got stderr={:?}",
                text(&got.1)
            );
        }
        ran += 1;
    }
    let _ = fs::remove_dir_all(&root);
    (threads, ran)
}
