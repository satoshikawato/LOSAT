//! The database tools' own outputs that cannot be written: makeblastdb's log on a full device
//! (standard output, `-logfile`), makembindex's index file on a full device, past a size limit or
//! in a folder that does not exist, and a volume file of makeprofiledb that cannot be opened.
//! NCBI BLAST+ 2.17.0 never tests these streams: it ends with exit status 0 and a database or an
//! index that lacks the bytes (probes of 2026-12-05, line RG's W2b and W2e). LOSAT's run ends
//! with its text of a failed write, "BLAST failed to write output", once, and exit status 6 (line
//! RG's RGCUT-1, Owner 2026-12-04 Q-RGCUT=A; the producer `cli::NativeError::write_failure`);
//! through the library (`examples/library_command_line`, which ends every failure with exit
//! status 1) the run fails too, with the same standard error. The files are written on the run's
//! thread, which notes the failure where its file stream meets it (`writedb::ofstream`,
//! `report::run_files::note_failed_file_write`).
//!
//! A size limit is `prlimit --fsize` with SIGXFSZ ignored (the child of `sh` keeps the ignored
//! signal); its rows are skipped where `prlimit` is missing. A file that cannot be opened is a
//! directory of its name that holds a directory that cannot be read, which the removal of the old
//! database cannot delete; its rows are skipped for root, who reads it.

#![cfg(target_os = "linux")]

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use crate::library_examples::example_binary;

mod temp_support;
use temp_support::empty_home;

/// LOSAT's text of a failed write (`NativeError::write_failure`, exit status 6).
const FAILED_WRITE: &str = "BLAST failed to write output\n";

const PROTEINS: &str = ">a one\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV\n>b two\nMVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNA\n";
const NUCLEOTIDES: &str = ">n1\nACGTACGTACGTAGCTAGCTAGCTAGCATCGATCGATCGATCGATCGTAGCTAGCTAGCTAGCTAGCATGC\n>n2\nTTGACCGGTTAACCGGTTAAGGCCTTAAGGCCTTAAACGTACGTACGTAGCTAGCTAGCATCGATCGATCG\n";
/// makembindex's progress of the old-style index `idx` of `NUCLEOTIDES`.
const IDX_DONE: &str = "creating idx.00.idx...done\ncreating idx.01.idx...removed (empty)\n";
const MAKEBLASTDB: &[&str] = &[
    "makeblastdb",
    "-in",
    "p.fa",
    "-dbtype",
    "prot",
    "-out",
    "db",
];
const MAKEMBINDEX: &[&str] = &[
    "makembindex",
    "-old_style_index",
    "true",
    "-iformat",
    "fasta",
    "-input",
    "n.fa",
    "-nmer",
    "8",
    "-output",
];
const MAKEPROFILEDB: &[&str] = &[
    "makeprofiledb",
    "-in",
    "in/l_p3.lst",
    "-out",
    "db",
    "-dbtype",
    "rps",
];

/// How the row's output fails.
#[derive(Clone, Copy)]
enum Failing {
    /// Standard output is `/dev/full`.
    StdoutFull,
    /// The file of this name is a link to `/dev/full`.
    LinkFull(&'static str),
    /// Every file past this many bytes fails (`prlimit --fsize`).
    SizeLimit(u64),
    /// The file of this name cannot be opened (`blocked`).
    Unopenable(&'static str),
    /// Nothing more: the command line names the output that fails.
    Named,
}

struct Row {
    name: &'static str,
    words: &'static [&'static str],
    more: &'static [&'static str],
    failing: Failing,
    /// The standard error before LOSAT's text, where the row pins it.
    before: Option<&'static str>,
    /// Whether the row runs through the library too.
    library: bool,
}

const ROWS: &[Row] = &[
    Row {
        name: "makeblastdb log on standard output, /dev/full",
        words: MAKEBLASTDB,
        more: &[],
        failing: Failing::StdoutFull,
        before: None,
        library: true,
    },
    Row {
        name: "makeblastdb -logfile /dev/full",
        words: MAKEBLASTDB,
        more: &["-logfile", "/dev/full"],
        failing: Failing::Named,
        before: None,
        library: true,
    },
    Row {
        name: "makembindex index on /dev/full",
        words: MAKEMBINDEX,
        more: &["idx"],
        failing: Failing::LinkFull("idx.00.idx"),
        before: Some(IDX_DONE),
        library: true,
    },
    Row {
        name: "makembindex index past a size limit",
        words: MAKEMBINDEX,
        more: &["idx"],
        failing: Failing::SizeLimit(4096),
        before: Some(IDX_DONE),
        library: false,
    },
    Row {
        name: "makembindex index in a folder that does not exist",
        words: MAKEMBINDEX,
        more: &["nodir/idx"],
        failing: Failing::Named,
        before: Some(
            "creating nodir/idx.00.idx...done\ncreating nodir/idx.01.idx...removed (empty)\n",
        ),
        library: true,
    },
    Row {
        name: "makeprofiledb sequence file that cannot be opened",
        words: MAKEPROFILEDB,
        more: &[],
        failing: Failing::Unopenable("db.psq"),
        before: Some(""),
        library: false,
    },
    Row {
        name: "makeprofiledb index file that cannot be opened",
        words: MAKEPROFILEDB,
        more: &[],
        failing: Failing::Unopenable("db.pin"),
        before: Some(""),
        library: false,
    },
];

struct TempDir(PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let dir = std::fs::canonicalize(std::env::temp_dir())
            .unwrap()
            .join(format!("losat-db-own-out-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        writable(&self.0);
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn writable(dir: &Path) {
    use std::os::unix::fs::PermissionsExt;
    let _ = std::fs::set_permissions(dir, std::fs::Permissions::from_mode(0o755));
    if let Ok(entries) = std::fs::read_dir(dir) {
        for entry in entries.map_while(Result::ok) {
            if entry.file_type().is_ok_and(|t| t.is_dir()) {
                writable(&entry.path());
            }
        }
    }
}

/// A directory at `path` that holds a directory that cannot be read: removing it fails.
fn blocked(path: &Path) {
    use std::os::unix::fs::PermissionsExt;
    std::fs::create_dir_all(path.join("u").join("x")).unwrap();
    std::fs::set_permissions(path.join("u"), std::fs::Permissions::from_mode(0o000)).unwrap();
}

/// Whether this process reads a directory that cannot be read (root does).
fn running_as_root() -> bool {
    let tmp = TempDir::new("root-check");
    blocked(&tmp.0.join("b"));
    std::fs::read_dir(tmp.0.join("b").join("u")).is_ok()
}

fn has_prlimit() -> bool {
    Command::new("prlimit")
        .arg("--version")
        .output()
        .is_ok_and(|output| output.status.success())
}

/// The inputs of the rows in `dir`.
fn inputs(dir: &Path) {
    std::fs::write(dir.join("p.fa"), PROTEINS).unwrap();
    std::fs::write(dir.join("n.fa"), NUCLEOTIDES).unwrap();
    let profiles = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/makeprofiledb/in");
    std::fs::create_dir_all(dir.join("in")).unwrap();
    for name in ["l_p3.lst", "pc.smp", "pe.smp", "pf.smp"] {
        std::fs::copy(profiles.join(name), dir.join("in").join(name)).unwrap();
    }
}

/// The run of `row` by `binary` in a directory of its own: exit status and standard error.
fn run(binary: &Path, row: &Row, tag: &str) -> (Option<i32>, String) {
    let tmp = TempDir::new(&format!(
        "{tag}-{}",
        row.name.replace(|c: char| !c.is_ascii_alphanumeric(), "_")
    ));
    inputs(&tmp.0);
    let mut stdout = Stdio::null();
    match row.failing {
        Failing::StdoutFull => {
            stdout = std::fs::File::options()
                .write(true)
                .open("/dev/full")
                .unwrap()
                .into();
        }
        Failing::LinkFull(name) => {
            std::os::unix::fs::symlink("/dev/full", tmp.0.join(name)).unwrap()
        }
        Failing::Unopenable(name) => blocked(&tmp.0.join(name)),
        Failing::SizeLimit(_) | Failing::Named => {}
    }
    let mut command = match row.failing {
        Failing::SizeLimit(limit) => {
            let mut command = Command::new("sh");
            command
                .arg("-c")
                .arg(format!(
                    "trap '' XFSZ; exec prlimit --fsize={limit} -- \"$@\""
                ))
                .arg("sh")
                .arg(binary);
            command
        }
        _ => Command::new(binary),
    };
    command.current_dir(&tmp.0);
    empty_home(&mut command, &tmp.0);
    let output = command
        .env_remove("BLASTDB")
        .env("BLAST_USAGE_REPORT", "false")
        .args(row.words)
        .args(row.more)
        .stdin(Stdio::null())
        .stdout(stdout)
        .stderr(Stdio::piped())
        .output()
        .expect("run losat");
    // A size limit refuses an instrumented build's profile too: its lines are not compared.
    let stderr = crate::llvm_profile::without_profile_errors(&output.stderr);
    (
        output.status.code(),
        String::from_utf8_lossy(&stderr).into_owned(),
    )
}

/// Whether `row` can run here.
fn runs_here(row: &Row) -> bool {
    match row.failing {
        Failing::SizeLimit(_) => has_prlimit(),
        Failing::Unopenable(_) => !running_as_root(),
        _ => true,
    }
}

/// What is wrong with the end of `row`'s run, `status` and `stderr`, where the run ends with exit
/// status `want`: LOSAT's text of a failed write must end the standard error, once, after the
/// row's `before`.
fn wrong_end(row: &Row, (status, stderr): (Option<i32>, String), want: i32) -> Option<String> {
    let text_once = stderr.ends_with(FAILED_WRITE) && stderr.matches(FAILED_WRITE).count() == 1;
    let before_ok = row
        .before
        .is_none_or(|before| stderr == format!("{before}{FAILED_WRITE}"));
    (status != Some(want) || !text_once || !before_ok)
        .then(|| format!("{}: status {status:?}, stderr {stderr:?}", row.name))
}

#[test]
fn a_database_tool_s_own_output_that_fails_ends_with_a_failed_write() {
    let binary = Path::new(env!("CARGO_BIN_EXE_losat"));
    let failures: Vec<String> = ROWS
        .iter()
        .filter(|row| runs_here(row))
        .filter_map(|row| wrong_end(row, run(binary, row, "cli"), 6))
        .collect();
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn a_database_tool_s_own_output_that_fails_ends_a_library_run_with_a_failure() {
    let example = example_binary("library_command_line");
    let failures: Vec<String> = ROWS
        .iter()
        .filter(|row| row.library && runs_here(row))
        .filter_map(|row| wrong_end(row, run(&example, row, "lib"), 1))
        .collect();
    assert!(failures.is_empty(), "{failures:#?}");
}
