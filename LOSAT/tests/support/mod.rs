//! What the integration tests share: the `losat` binary in a cleaned environment ([`losat`]), its
//! runs ([`Run`], [`LosatCommand`]), the files of `LOSAT/tests/` ([`test_file`], [`fasta`],
//! [`fixture`]), FASTA text and `makeblastdb`. A suite root
//! (`tests/suites/<name>.rs`), or a test file that is a binary of its own and uses it, declares this
//! module once, and its members use `crate::support::...`, so a test file holds what it tests and
//! nothing else. The temporary directories (`temp`), the reach files (`reach`) and the `run_local`
//! harness (`run_local`) are the older shared modules under one name;
//! `manifest` holds the rows of `tests/db_search_manifest/`, `nucl` the nucleotide inputs that
//! several files search, `dbcmd` the runs of `blastdbcmd`, `dbfiles` the tables and the files of the
//! database tools, `unreadable` directories that a run cannot read, `rps` the profile databases,
//! `reports` the comparison of whole runs with frozen ones, `formats` the runs of the output format
//! files and the bodies of the tests that the programs repeat (`run_local_bodies`: those of the
//! `run_local_<program>.rs` files), `toolkit` the runs of the NCBI C++
//! Toolkit's options.
#![allow(
    dead_code,
    unused_imports,
    reason = "each suite that declares this module uses a different subset of it"
)]

use std::collections::HashMap;
use std::ffi::OsStr;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

pub mod dbcmd;
pub mod dbfiles;
pub mod formats;
pub mod manifest;
pub mod nucl;
#[path = "../reach_support/mod.rs"]
pub mod reach;
pub mod reports;
pub mod rps;
#[path = "../run_local_support/mod.rs"]
pub mod run_local;
pub mod run_local_bodies;
#[path = "../temp_support/mod.rs"]
pub mod temp;
pub mod toolkit;
#[cfg(unix)]
pub mod unreadable;

pub use reach::Reach;
pub use temp::{scratch, unique_dir, TempFile, TempPath};

// ---------------------------------------------------------------------------------------------
// The binary
// ---------------------------------------------------------------------------------------------

/// The log of the diagnostic feature `blastx-worker-probe` (`--all-features`). It selects nothing,
/// and a run without it is silent. CI names a file here so that the probe writes during the
/// tests, so it is the one `LOSAT_*` variable that a run takes from the caller.
const WORKER_LOG: &str = "LOSAT_BLASTX_WORKER_LOG";

/// The beginnings of the names of the variables that LOSAT or NCBI's libraries read: LOSAT's
/// switches and diagnostics, the registry's `NCBI_CONFIG...`, the databases' and matrices' paths
/// (`BLASTDB`, `BLASTMAT`), the serializer's, the Seq-id's and the object packers' settings.
const REMOVED_PREFIXES: [&str; 9] = [
    "LOSAT_", "BLEMIR_", "NCBI", "BLAST", "LMDB_", "SEQ_ID_", "SERIAL_", "DIAG_", "OBJECTS_",
];

/// The other variables that change a search, its batches or its report.
const REMOVED_NAMES: [&str; 14] = [
    "ADAPTIVE_CBS",
    "ARCHIVE_FORMAT",
    "BATCH_SIZE",
    "BL2SEQ_LEGACY",
    "CHUNK_SIZE",
    "COLUMNS",
    "CTOOLKIT_COMPATIBLE",
    "FMTCFG",
    "MAX_LMDB_TXN_ENTRY",
    "OLD_FSC",
    "OVERLAP_CHUNK_SIZE",
    "PRE_FETCH_SEQS_LIMIT",
    "RAYON_NUM_THREADS",
    "WINDOW_MASKER_PATH",
];

/// Whether [`clean`] takes the variable `name` out of a run's environment.
fn is_removed(name: &OsStr) -> bool {
    let name = name.to_string_lossy();
    name != WORKER_LOG
        && (REMOVED_PREFIXES
            .iter()
            .any(|prefix| name.starts_with(prefix))
            || REMOVED_NAMES.contains(&name.as_ref()))
}

/// The `losat` binary of this build without any variable of the caller's shell that chooses a code
/// path, a database or a format: only what the test sets itself decides its run. A test that starts
/// the binary through another program (`sh`, `prlimit`) gives that command to [`clean`] instead.
/// The home directory stays the caller's; a test that a `.ncbirc` there could change gives the run
/// an empty one (`temp::empty_home`).
pub fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    clean(&mut command);
    command
}

/// `losat args...` with `dir` as its current directory, its home and the only place of a registry
/// file, in UTC and the C locale, without NCBI's usage report.
pub fn losat_in(dir: &Path, args: &[&str]) -> Run {
    let mut command = losat();
    temp::empty_home(&mut command, dir)
        .env("NCBI_CONFIG_PATH", dir)
        .env("TZ", "UTC")
        .env("LC_ALL", "C")
        .env("BLAST_USAGE_REPORT", "false")
        .current_dir(dir)
        .args(args)
        .run()
}

/// `losat args...` in `dir` with a new empty directory (`<label>...`) as its home: the command, and
/// the home, which has to live until the run has ended.
pub fn losat_with_home<S: AsRef<OsStr>>(
    label: &str,
    dir: &Path,
    args: &[S],
) -> (Command, TempPath) {
    let home = unique_dir(label);
    let mut command = losat();
    temp::empty_home(&mut command, &home);
    command.current_dir(dir).args(args);
    (command, home)
}

/// `program` in `dir` in the environment of NCBI's probes (`env -i PATH HOME`), with nothing on
/// standard input.
pub fn bare(program: impl AsRef<OsStr>, dir: &Path) -> Command {
    let mut command = Command::new(program);
    command.env_clear().env("PATH", "/usr/bin:/bin");
    temp::empty_home(&mut command, "/nonexistent");
    command.current_dir(dir).stdin(Stdio::null());
    if let Some(log) = std::env::var_os(WORKER_LOG) {
        command.env(WORKER_LOG, log);
    }
    command
}

/// Takes the caller's variables that LOSAT or NCBI's libraries read out of `command`'s environment.
/// Call it before the test sets its own.
pub fn clean(command: &mut Command) {
    for (name, _) in std::env::vars_os() {
        if is_removed(&name) {
            command.env_remove(name);
        }
    }
}

/// The options that nearly every run has, and its end, on a [`Command`] made by [`losat`].
pub trait LosatCommand {
    fn query(&mut self, path: impl AsRef<OsStr>) -> &mut Self;
    fn subject(&mut self, path: impl AsRef<OsStr>) -> &mut Self;
    fn db(&mut self, name: impl AsRef<OsStr>) -> &mut Self;
    fn threads(&mut self, threads: impl ToString) -> &mut Self;
    /// The variables of this run, `(name, value)` each.
    fn vars(&mut self, variables: &[(&str, &str)]) -> &mut Self;
    /// Runs the command to its end, whatever its exit status is.
    fn run(&mut self) -> Run;
    /// [`LosatCommand::run`] of a run that must succeed.
    fn ok(&mut self) -> Run;
    /// [`LosatCommand::ok`] of a run that must also write nothing on standard error.
    fn silent(&mut self) -> Run;
}

impl LosatCommand for Command {
    fn query(&mut self, path: impl AsRef<OsStr>) -> &mut Self {
        self.arg("-query").arg(path)
    }

    fn subject(&mut self, path: impl AsRef<OsStr>) -> &mut Self {
        self.arg("-subject").arg(path)
    }

    fn db(&mut self, name: impl AsRef<OsStr>) -> &mut Self {
        self.arg("-db").arg(name)
    }

    fn threads(&mut self, threads: impl ToString) -> &mut Self {
        self.arg("-num_threads").arg(threads.to_string())
    }

    fn vars(&mut self, variables: &[(&str, &str)]) -> &mut Self {
        self.envs(variables.iter().copied())
    }

    fn run(&mut self) -> Run {
        self.output().expect("run losat").into()
    }

    #[track_caller]
    fn ok(&mut self) -> Run {
        let run = self.run();
        assert_eq!(run.code, Some(0), "{}: {}", shown(self), run.stderr);
        run
    }

    #[track_caller]
    fn silent(&mut self) -> Run {
        let run = self.ok();
        assert!(run.stderr.is_empty(), "{}: {}", shown(self), run.stderr);
        run
    }
}

/// The variables that `command` sets and its arguments, for the message of a failed run.
fn shown(command: &Command) -> String {
    let variables = command.get_envs().filter_map(|(name, value)| {
        let (name, value) = (name.to_string_lossy(), value?.to_string_lossy());
        Some(format!("{name}={value}"))
    });
    let arguments = command
        .get_args()
        .map(|argument| argument.to_string_lossy().into_owned());
    variables.chain(arguments).collect::<Vec<_>>().join(" ")
}

/// What a run gave: its exit status (`None` when a signal ended it), its standard output, and its
/// standard error as text, whose bytes that are not UTF-8 are escaped (`\xff`), so that two runs
/// that wrote other bytes there have other texts.
#[derive(PartialEq)]
pub struct Run {
    pub code: Option<i32>,
    pub stdout: Vec<u8>,
    pub stderr: String,
}

impl std::fmt::Debug for Run {
    /// Standard output as text: a failed comparison prints it.
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter
            .debug_struct("Run")
            .field("code", &self.code)
            .field("stdout", &self.text())
            .field("stderr", &self.stderr)
            .finish()
    }
}

impl From<Output> for Run {
    fn from(output: Output) -> Run {
        Run {
            code: output.status.code(),
            stdout: output.stdout,
            stderr: output
                .stderr
                .utf8_chunks()
                .map(|chunk| format!("{}{}", chunk.valid(), chunk.invalid().escape_ascii()))
                .collect(),
        }
    }
}

impl Run {
    /// Standard output as text.
    pub fn text(&self) -> String {
        String::from_utf8_lossy(&self.stdout).into_owned()
    }

    /// Standard error without the lines of LOSAT's diagnostics (`[TIMING]`, `[X_SHADOW]`).
    pub fn messages(&self) -> String {
        self.stderr
            .split_inclusive('\n')
            .filter(|line| !line.starts_with("[TIMING]") && !line.starts_with("[X_SHADOW]"))
            .collect()
    }

    /// The number `name=value` of the first line of standard error that starts with `start`, such
    /// as `[X_STATS] BXGAPKEEP ` or `[TIMING] blastx_subject_flow: `.
    #[track_caller]
    pub fn number(&self, start: &str, name: &str) -> u64 {
        let line = self
            .stderr
            .lines()
            .find(|line| line.starts_with(start))
            .unwrap_or_else(|| panic!("no line {start:?}: {}", self.stderr));
        line.split_whitespace()
            .find_map(|word| word.strip_prefix(name)?.strip_prefix('='))
            .and_then(|value| value.parse().ok())
            .unwrap_or_else(|| panic!("no number {name} in {line}"))
    }

    /// Every counter of the first `[X_STATS] <name>` line, which a run with `LOSAT_X_STATS=1` prints
    /// when a counter is not zero; empty without the line.
    #[track_caller]
    pub fn stats(&self, name: &str) -> HashMap<String, u64> {
        let start = format!("[X_STATS] {name} ");
        let line = self
            .stderr
            .lines()
            .find_map(|line| line.strip_prefix(&start));
        line.unwrap_or_default()
            .split(' ')
            .filter_map(|field| field.split_once('='))
            .map(|(name, value)| (name.to_owned(), value.parse().expect("a count")))
            .collect()
    }

    /// [`Run::stats`] of a line that must be there.
    #[track_caller]
    pub fn printed(&self, name: &str) -> HashMap<String, u64> {
        let counts = self.stats(name);
        assert!(
            !counts.is_empty(),
            "no [X_STATS] {name} line; stderr:\n{}",
            self.stderr
        );
        counts
    }

    /// How many lines of standard error start with `start`.
    pub fn lines(&self, start: &str) -> u64 {
        self.stderr
            .lines()
            .filter(|line| line.starts_with(start))
            .count() as u64
    }

    /// Takes the `[X_STATS]` lines out of standard error and gives the fields of the one named
    /// `name`, so that what is left can be compared with a run that prints none.
    #[track_caller]
    pub fn take_stats(&mut self, name: &str) -> HashMap<String, String> {
        let start = format!("[X_STATS] {name} ");
        assert_eq!(self.lines(&start), 1, "one {name} line:\n{}", self.stderr);
        let (stats, rest): (Vec<&str>, Vec<&str>) = self
            .stderr
            .split_inclusive('\n')
            .partition(|line| line.starts_with("[X_STATS] "));
        let fields = stats
            .iter()
            .find_map(|line| line.strip_prefix(&start))
            .unwrap_or_default()
            .split_whitespace()
            .filter_map(|field| field.split_once('='))
            .map(|(name, value)| (name.to_owned(), value.to_owned()))
            .collect();
        self.stderr = rest.concat();
        fields
    }

    /// The searches of query sets that ran to their reports, with `LOSAT_TIMING=1`: the blocks of
    /// BLASTP's block search. A query chunk of a split batch ends after its preliminary stage and
    /// prints no such line.
    pub fn searches(&self) -> u64 {
        self.lines("[TIMING] blastp_total:")
    }
}

/// The switches that joined the default set on 2026-10-17 (perf/perfmb-default-bundle), each `0`,
/// the default before. A test gives them before its own variables, so that its searches run as it
/// was written, with the switches off that it does not name (the default runs in
/// `default_bundle.rs`).
pub const PREVIOUS_DEFAULT: &[(&str, &str)] = &[
    ("LOSAT_X_BPDBCUT", "0"),
    ("LOSAT_X_BPLKPAHEAD", "0"),
    ("LOSAT_X_BPREDOLPT", "0"),
    ("LOSAT_X_BPREDOPAR", "0"),
    ("LOSAT_X_DIAGLV", "0"),
    ("LOSAT_X_PAIRPARDISC", "0"),
    ("LOSAT_X_PAIRPARFOLD", "0"),
    ("LOSAT_X_QPREPPAR", "0"),
    ("LOSAT_X_RPTSTREAM", "0"),
];

/// The mode and counts of one `[TIMING] x_bpdiag` line of BLASTP (`LOSAT_TIMING=1`).
#[derive(Clone, Debug)]
pub struct DiagCounts {
    pub mode: String,
    pub cells: u64,
    pub hits: u64,
    pub candidates: u64,
}

impl DiagCounts {
    /// The `[TIMING] x_bpdiag` lines of `stderr`, one per search of a query set.
    #[track_caller]
    pub fn read(stderr: &str) -> Vec<DiagCounts> {
        let count = |text: &str| text.parse().expect("a count");
        stderr
            .lines()
            .filter_map(|line| line.strip_prefix("[TIMING] x_bpdiag: mode="))
            .map(|rest| {
                let (mode, rest) = rest.split_once(" cells=").expect("cells");
                let (cells, rest) = rest.split_once(" batched_hits=").expect("hits");
                let (hits, candidates) = rest.split_once(" candidates=").expect("candidates");
                DiagCounts {
                    mode: mode.to_owned(),
                    cells: count(cells),
                    hits: count(hits),
                    candidates: count(candidates),
                }
            })
            .collect()
    }
}

/// One blastp search of `query` against `subject` with `LOSAT_TIMING=1`, a `BATCH_SIZE` of 100000
/// and `variables`, which must succeed: the report and the `[TIMING] x_bpdiag` lines' counts.
#[track_caller]
pub fn diag_search(
    query: &Path,
    subject: &Path,
    threads: u32,
    variables: &[(&str, &str)],
    options: &[&str],
) -> (Vec<u8>, Vec<DiagCounts>) {
    let run = losat()
        .arg("blastp")
        .query(query)
        .subject(subject)
        .args(["-evalue", "0.001"])
        .threads(threads)
        .args(options)
        .vars(&[("LOSAT_TIMING", "1"), ("BATCH_SIZE", "100000")])
        .vars(variables)
        .ok();
    let counts = DiagCounts::read(&run.stderr);
    (run.stdout, counts)
}

/// One `-outfmt 6` search of `query` against `subject`, which must succeed: the report and the
/// standard error. `options` follow `-outfmt 6`.
#[track_caller]
pub fn tabular_search(
    program: &str,
    query: &Path,
    subject: &Path,
    options: &[&str],
    threads: impl ToString,
    variables: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let run = losat()
        .arg(program)
        .query(query)
        .subject(subject)
        .args(["-outfmt", "6"])
        .args(options)
        .threads(threads)
        .vars(variables)
        .ok();
    (run.stdout, run.stderr)
}

/// [`tabular_search`] with the counters on (`LOSAT_X_STATS=1`), whose lines on the standard error
/// [`counts`] reads.
#[track_caller]
pub fn counted_search(
    program: &str,
    query: &Path,
    subject: &Path,
    options: &[&str],
    threads: impl ToString,
    variables: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let variables = [&[("LOSAT_X_STATS", "1")][..], variables].concat();
    tabular_search(program, query, subject, options, threads, &variables)
}

/// The numbers `name=value` of the one line of `stderr` that starts with `start`, in the order of
/// `names`; `None` without the line. A process writes such a line once, so two of them are an error.
#[track_caller]
pub fn counts<const N: usize>(stderr: &str, start: &str, names: [&str; N]) -> Option<[u64; N]> {
    let mut lines = stderr.lines().filter(|line| line.starts_with(start));
    let line = lines.next()?;
    assert!(
        lines.next().is_none(),
        "one line {start:?} per process:\n{stderr}"
    );
    Some(names.map(|name| {
        line.split_whitespace()
            .find_map(|word| word.strip_prefix(name)?.strip_prefix('='))
            .and_then(|value| value.parse().ok())
            .unwrap_or_else(|| panic!("no number {name} in {line}"))
    }))
}

/// [`counts`] of a line that must be there.
#[track_caller]
pub fn expect_counts<const N: usize>(stderr: &str, start: &str, names: [&str; N]) -> [u64; N] {
    counts(stderr, start, names).unwrap_or_else(|| panic!("no line {start:?}:\n{stderr}"))
}

/// The value of `name=<integer>` in the parenthesis that ends a `[TIMING]` line.
#[track_caller]
pub fn count_in_parenthesis(line: &str, name: &str) -> u64 {
    let key = format!("{name}=");
    let tail = line
        .split_once('(')
        .and_then(|(_, tail)| tail.split_once(key.as_str()))
        .unwrap_or_else(|| panic!("no {name}= in {line}"))
        .1;
    tail.split(|c: char| !c.is_ascii_digit())
        .next()
        .and_then(|digits| digits.parse().ok())
        .unwrap_or_else(|| panic!("no number after {name}= in {line}"))
}

/// Which path TBLASTX took, from the line `[X_STATS] PAIRPAR`: the units searched by the unit path,
/// and the batches that a gate sent to the reference frame loop (`units`, `fallback_gate`).
#[track_caller]
pub fn tblastx_path(stderr: &str) -> [u64; 2] {
    expect_counts(stderr, "[X_STATS] PAIRPAR ", ["units", "fallback_gate"])
}

/// `losat makeblastdb` of the FASTA file `input` as the database `out`, with `options` after
/// `-dbtype` and `-out`; returns `out` as an argument.
#[track_caller]
pub fn makeblastdb(input: &Path, dbtype: &str, out: &Path, options: &[&str]) -> String {
    losat()
        .args(["makeblastdb", "-in"])
        .arg(input)
        .args(["-dbtype", dbtype, "-out"])
        .arg(out)
        .args(options)
        .ok();
    argument(out)
}

/// `path` as an argument of a command line kept as text.
pub fn argument(path: &Path) -> String {
    path.to_str().expect("a UTF-8 path").to_owned()
}

// ---------------------------------------------------------------------------------------------
// The files of LOSAT/tests
// ---------------------------------------------------------------------------------------------

/// The crate's directory `LOSAT/`, from which the manifests' rows run.
pub fn crate_dir() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

/// `fs::canonicalize` without the `\\?\` prefix that Windows puts on its result: a verbatim path
/// takes `/` as a character of a name (`{O}/B23.out` is not a file of the directory `{O}` then),
/// and the product prints the paths it lists without the prefix.
pub fn canonical(path: &Path) -> PathBuf {
    let path = std::fs::canonicalize(path).unwrap();
    #[cfg(windows)]
    if let Some(plain) = path.to_str().and_then(|text| text.strip_prefix(r"\\?\")) {
        if plain.as_bytes().get(1) == Some(&b':') {
            return PathBuf::from(plain);
        }
    }
    path
}

/// A new directory for one test ([`scratch`]) under the name that the product prints for it.
pub struct TestDir {
    path: PathBuf,
    _dir: TempPath,
}

impl TestDir {
    pub fn new(label: &str) -> TestDir {
        let dir = scratch(label);
        TestDir {
            path: canonical(&dir),
            _dir: dir,
        }
    }
}

impl std::ops::Deref for TestDir {
    type Target = Path;

    fn deref(&self) -> &Path {
        &self.path
    }
}

impl AsRef<OsStr> for TestDir {
    fn as_ref(&self) -> &OsStr {
        self.path.as_os_str()
    }
}

/// Copies the directory `from` with everything in it to `to`, which is made when it is not there.
pub fn copy_tree(from: &Path, to: &Path) {
    std::fs::create_dir_all(to).unwrap();
    for entry in std::fs::read_dir(from).unwrap() {
        let entry = entry.unwrap();
        let target = to.join(entry.file_name());
        if entry.file_type().unwrap().is_dir() {
            copy_tree(&entry.path(), &target);
        } else {
            std::fs::copy(entry.path(), target).unwrap();
        }
    }
}

/// `LOSAT/tests/<name>`.
pub fn test_file(name: &str) -> PathBuf {
    crate_dir().join("tests").join(name)
}

/// `LOSAT/tests/fasta/<name>`.
pub fn fasta(name: &str) -> PathBuf {
    test_file("fasta").join(name)
}

/// `LOSAT/tests/db_search/<name>` as an argument of a command line kept as text.
pub fn db_search(name: &str) -> String {
    argument(&test_file("db_search").join(name))
}

/// `LOSAT/tests/fixtures/<name>`.
pub fn fixture(name: &str) -> PathBuf {
    test_file("fixtures").join(name)
}

/// The `-db` list of the databases `names` (paths under `tests/db_search/`).
pub fn db_search_list(names: &[&str]) -> String {
    let databases: Vec<String> = names.iter().map(|name| db_search(name)).collect();
    databases.join(" ")
}

/// The directory of a test's generated inputs: the one that an environment variable names, which
/// stays (the README files of the fixtures freeze NCBI's reports from it), or a [`scratch`] one.
pub enum RunDir {
    Named(PathBuf),
    Scratch(TempPath),
}

impl RunDir {
    pub fn new(variable: &str, label: &str) -> RunDir {
        match std::env::var_os(variable) {
            Some(dir) => {
                std::fs::create_dir_all(&dir).expect("the named directory");
                RunDir::Named(dir.into())
            }
            None => RunDir::Scratch(scratch(label)),
        }
    }
}

impl std::ops::Deref for RunDir {
    type Target = Path;

    fn deref(&self) -> &Path {
        match self {
            RunDir::Named(dir) => dir,
            RunDir::Scratch(dir) => dir,
        }
    }
}

// ---------------------------------------------------------------------------------------------
// FASTA text
// ---------------------------------------------------------------------------------------------

/// A record of a FASTA file: its title (the line after `>`) and its letters.
pub type Record = (String, Vec<u8>);

/// The records of a FASTA file, without the white space at the ends of its lines.
pub fn records(path: &Path) -> Vec<Record> {
    let text = std::fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {}: {error}", path.display()));
    let mut records: Vec<Record> = Vec::new();
    for line in text.lines() {
        if let Some(title) = line.strip_prefix('>') {
            records.push((title.to_owned(), Vec::new()));
        } else if let Some((_, letters)) = records.last_mut() {
            letters.extend_from_slice(line.trim().as_bytes());
        }
    }
    records
}

/// The letters of the first record of a FASTA file.
pub fn letters(path: &Path) -> String {
    let (_, letters) = records(path).swap_remove(0);
    String::from_utf8(letters).expect("letters are ASCII")
}

/// The records of a FASTA file as they are written there, each with its title line, its line ends
/// and the file's line width.
pub fn record_texts(path: &Path) -> Vec<String> {
    let text = std::fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {}: {error}", path.display()));
    let mut texts: Vec<String> = Vec::new();
    for line in text.split_inclusive('\n') {
        if line.starts_with('>') {
            texts.push(line.to_owned());
        } else if let Some(record) = texts.last_mut() {
            record.push_str(line);
        }
    }
    texts
}

/// The first `count` records of a FASTA file as they are written there; the file has more.
#[track_caller]
pub fn first_records(path: &Path, count: usize) -> String {
    let texts = record_texts(path);
    assert!(
        texts.len() > count,
        "{} has no more than {count} records",
        path.display()
    );
    texts[..count].concat()
}

/// The records of a FASTA file from the one with the id `first` to the one with the id `last`, both
/// included, as they are written there.
#[track_caller]
pub fn records_between(path: &Path, first: &str, last: &str) -> String {
    let texts = record_texts(path);
    let position = |id: &str| {
        texts
            .iter()
            .position(|record| record[1..].split_whitespace().next() == Some(id))
            .unwrap_or_else(|| panic!("no record {id} in {}", path.display()))
    };
    texts[position(first)..=position(last)].concat()
}

/// Two query files of one test: the first records of a FASTA file, in a directory of their own
/// ([`scratch`]), and the whole file.
pub struct FirstAndAll {
    pub files: [PathBuf; 2],
    _dir: TempPath,
}

impl FirstAndAll {
    /// The first `count` records of `path`, and `path`.
    pub fn new(label: &str, path: PathBuf, count: usize) -> FirstAndAll {
        let dir = scratch(label);
        let first = dir.join(format!("first{count}.fa"));
        std::fs::write(&first, first_records(&path, count)).expect("query file");
        FirstAndAll {
            files: [first, path],
            _dir: dir,
        }
    }
}

/// Writes `records` (title, letters) with `width` letters per line and returns `path`.
pub fn write_fasta<T: AsRef<str>, L: AsRef<[u8]>>(
    path: PathBuf,
    records: &[(T, L)],
    width: usize,
) -> PathBuf {
    let mut text = Vec::new();
    for (title, letters) in records {
        text.extend_from_slice(format!(">{}\n", title.as_ref()).as_bytes());
        for line in letters.as_ref().chunks(width) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    std::fs::write(&path, text).unwrap_or_else(|error| panic!("write {}: {error}", path.display()));
    path
}

/// The files of a search made for one test, in a directory of their own ([`scratch`]): the query,
/// the subjects as a FASTA file, and the same subjects as a database.
pub struct Inputs {
    pub query: PathBuf,
    pub subject: PathBuf,
    pub db: PathBuf,
    pub dir: TempPath,
}

impl Inputs {
    /// Writes `query` and `subject` with 70 letters per line and makes the database of type
    /// `dbtype` from the subjects.
    pub fn new(label: &str, query: &[Record], subject: &[Record], dbtype: &str) -> Inputs {
        let dir = scratch(label);
        let query = write_fasta(dir.join("query.fa"), query, 70);
        let subject = write_fasta(dir.join("subject.fa"), subject, 70);
        Self::with_database(dir, query, subject, dbtype)
    }

    /// [`Inputs::new`] of files whose texts are written as they are.
    pub fn of_texts(label: &str, query: &str, subject: &str, dbtype: &str) -> Inputs {
        let dir = scratch(label);
        let files = [("query.fa", query), ("subject.fa", subject)].map(|(name, text)| {
            let path = dir.join(name);
            std::fs::write(&path, text).expect("input file");
            path
        });
        let [query, subject] = files;
        Self::with_database(dir, query, subject, dbtype)
    }

    fn with_database(dir: TempPath, query: PathBuf, subject: PathBuf, dbtype: &str) -> Inputs {
        let db = dir.join("db");
        makeblastdb(&subject, dbtype, &db, &[]);
        Inputs {
            query,
            subject,
            db,
            dir,
        }
    }

    /// The target options of a search: `-db` and the database, or `-subject` and the FASTA file.
    pub fn target(&self, db: bool) -> [&str; 2] {
        let (option, path) = if db {
            ("-db", &self.db)
        } else {
            ("-subject", &self.subject)
        };
        [option, path.to_str().expect("a UTF-8 path")]
    }
}

// ---------------------------------------------------------------------------------------------
// Inputs that several files search
// ---------------------------------------------------------------------------------------------

/// The pair `tests/fixtures/tblastx_link_fast/short_hsp.*` for TBLASTX: a short HSP whose search in
/// the tree finds a long HSP that follows it in list order. NCBI does not link the two
/// (`make_short_hsp.py` beside the files).
pub struct ShortHsp;

impl ShortHsp {
    pub fn query() -> PathBuf {
        fixture("tblastx_link_fast/short_hsp.query.fna")
    }

    pub fn subject() -> PathBuf {
        fixture("tblastx_link_fast/short_hsp.subject.fna")
    }

    /// The report of NCBI's `tblastx` 2.17.0 (`-outfmt 6`).
    pub fn ncbi_report() -> Vec<u8> {
        std::fs::read(fixture("tblastx_link_fast/short_hsp.ncbi_2.17.0.fmt6.out"))
            .expect("NCBI output")
    }

    /// [`tabular_search`] of the pair with TBLASTX.
    #[track_caller]
    pub fn tblastx(threads: impl ToString, variables: &[(&str, &str)]) -> (Vec<u8>, String) {
        let (query, subject) = (Self::query(), Self::subject());
        tabular_search("tblastx", &query, &subject, &[], threads, variables)
    }
}

/// The first bases of the genomes MelaMJNV (the query) and PemoMJNVA (the subject), in a directory
/// of their own ([`scratch`]).
pub struct GenomePieces {
    pub query: PathBuf,
    pub subject: PathBuf,
    _dir: TempPath,
}

impl GenomePieces {
    pub fn new(label: &str, query_bases: usize, subject_bases: usize) -> GenomePieces {
        let dir = scratch(label);
        let piece = |file: &str, title: &str, genome: &str, bases: usize| {
            let letters = letters(&fasta(genome));
            write_fasta(dir.join(file), &[(title, &letters[..bases])], 70)
        };
        GenomePieces {
            query: piece(
                "q.fna",
                "mela MelaMJNV piece",
                "MelaMJNV.fasta",
                query_bases,
            ),
            subject: piece(
                "s.fna",
                "pemo PemoMJNVA piece",
                "PemoMJNVA.fasta",
                subject_bases,
            ),
            _dir: dir,
        }
    }

    /// [`tabular_search`] of the two pieces with TBLASTX.
    #[track_caller]
    pub fn tblastx(&self, threads: impl ToString, variables: &[(&str, &str)]) -> (Vec<u8>, String) {
        tabular_search(
            "tblastx",
            &self.query,
            &self.subject,
            &[],
            threads,
            variables,
        )
    }
}

/// Records of `MeenMJNV.faa`, from the one with the id `first` to the one with the id `last`, as the
/// query file `queries.faa` in a directory of their own ([`scratch`], the first value). The
/// nimavirus is related to MejoMJNV's ([`mejo_database`]).
#[track_caller]
pub fn meen_queries(label: &str, first: &str, last: &str) -> (TempPath, PathBuf) {
    let dir = scratch(label);
    let path = dir.join("queries.faa");
    let records = records_between(&fasta("MeenMJNV.faa"), first, last);
    std::fs::write(&path, records).expect("query file");
    (dir, path)
}

/// The proteome `MejoMJNV.faa` (124 sequences, about 90 KB) as a database, made with `options` in a
/// directory of its own ([`scratch`], the first value); the second value is the database's name.
#[track_caller]
pub fn mejo_database(label: &str, options: &[&str]) -> (TempPath, PathBuf) {
    let dir = scratch(label);
    let name = dir.join("MejoMJNV");
    makeblastdb(&fasta("MejoMJNV.faa"), "prot", &name, options);
    (dir, name)
}

/// Queries of BLASTP that fill much and little of the lookup table, and their subjects, in a
/// directory of their own ([`scratch`]).
pub struct DenseAndSparse {
    /// The first 30 proteins of AP027131.
    pub dense: PathBuf,
    /// Its first protein.
    pub sparse: PathBuf,
    /// The first 150 proteins of the related AP027133, and the records that the test adds.
    pub subject: PathBuf,
    /// The database of the subjects.
    pub db: String,
    _dir: TempPath,
}

impl DenseAndSparse {
    /// `more_subjects` is the text of the records after the 150 proteins.
    pub fn new(label: &str, more_subjects: &str) -> DenseAndSparse {
        let dir = scratch(label);
        let write = |name: &str, text: String| {
            let path = dir.join(name);
            std::fs::write(&path, text).expect("input file");
            path
        };
        let dense = write("dense.faa", first_records(&fasta("AP027131.faa"), 30));
        let sparse = write("sparse.faa", first_records(&fasta("AP027131.faa"), 1));
        let subjects = first_records(&fasta("AP027133.faa"), 150) + more_subjects;
        let subject = write("subject.faa", subjects);
        let db = makeblastdb(&subject, "prot", &dir.join("db"), &[]);
        DenseAndSparse {
            dense,
            sparse,
            subject,
            db,
            _dir: dir,
        }
    }
}

/// Generated proteins, the query and the subjects, in a directory of their own ([`scratch`], the
/// first value): random proteins, a protein with long repeats (lookup cells far
/// above three hits, so batches of eight and the overflow array), and subjects that are copies of the
/// queries with every sixth letter changed (two hits on a diagonal, extensions with and without a
/// reset of the diagonal), plus unrelated proteins.
pub fn repeat_proteins(label: &str) -> (TempPath, PathBuf, PathBuf) {
    const AMINO: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
    let dir = scratch(label);
    let mut seed = 0xd1a9_u64;
    let mut next = move || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (seed >> 33) as u32
    };
    let mut protein = |n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| AMINO[next() as usize % AMINO.len()])
            .collect()
    };
    let mut queries: Vec<Vec<u8>> = (0..12).map(|i| protein(120 + 37 * i)).collect();
    let mut repeats = Vec::new();
    for _ in 0..12 {
        repeats.extend_from_slice(b"KLSEELLKKAEE");
    }
    repeats.extend(protein(60));
    for _ in 0..10 {
        repeats.extend_from_slice(b"GSGSPGTPGS");
    }
    queries.push(repeats);
    let mut subjects: Vec<Vec<u8>> = queries
        .iter()
        .map(|q| {
            q.iter()
                .enumerate()
                .map(|(i, &a)| if i % 6 == 5 { AMINO[(i * 7) % 20] } else { a })
                .collect()
        })
        .collect();
    subjects.extend((0..8).map(|i| protein(90 + 61 * i)));
    // One line per sequence.
    let write = |name: &str, seqs: &[Vec<u8>], tag: &str| {
        let records: Vec<_> = seqs
            .iter()
            .enumerate()
            .map(|(i, seq)| (format!("{tag}{i}"), seq))
            .collect();
        write_fasta(dir.join(name), &records, usize::MAX)
    };
    let query = write("query.faa", &queries, "q");
    let subject = write("subject.faa", &subjects, "s");
    (dir, query, subject)
}
