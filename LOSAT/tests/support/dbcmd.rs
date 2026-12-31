//! `losat blastdbcmd` in `tests/blastdbcmd`, the directory of its frozen outputs: the runs, their
//! directories and NCBI's bytes with the placeholders filled in.

use std::ops::Deref;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use super::{canonical, losat, scratch, test_file, TempPath};

/// `LOSAT/tests`, as the product prints it.
pub fn tests_dir() -> PathBuf {
    canonical(&test_file(""))
}

/// `LOSAT/tests/blastdbcmd`, the current directory of the runs.
pub fn run_dir() -> PathBuf {
    tests_dir().join("blastdbcmd")
}

/// A new directory for one test ([`scratch`]) under the name that the product prints for it.
pub struct TestDir {
    path: PathBuf,
    _dir: TempPath,
}

impl TestDir {
    pub fn new(label: &str) -> TestDir {
        let dir = scratch(&format!("losat-blastdbcmd-{label}"));
        TestDir {
            path: canonical(&dir),
            _dir: dir,
        }
    }
}

impl Deref for TestDir {
    type Target = Path;

    fn deref(&self) -> &Path {
        &self.path
    }
}

/// Standard output, standard error and exit status, all as they are.
pub type Outcome = (Vec<u8>, Vec<u8>, i32);

/// `losat <program>` in [`run_dir`] without a registry file (`NCBI_CONFIG_PATH` names `config`
/// alone), without `BLASTDB`, and with nothing on standard input. The caller adds the arguments
/// and what its runs have besides.
pub fn command(program: &str, config: &Path) -> Command {
    let mut command = losat();
    command
        .env("NCBI_CONFIG_PATH", config)
        .stdin(Stdio::null())
        .current_dir(run_dir())
        .arg(program);
    command
}

#[track_caller]
pub fn outcome(command: &mut Command) -> Outcome {
    let output = command.output().expect("run losat");
    let code = output.status.code().expect("an exit status");
    (output.stdout, output.stderr, code)
}

/// One run of `losat blastdbcmd words...` ([`command`]).
#[track_caller]
pub fn blastdbcmd(words: &[&str], config: &Path) -> Outcome {
    outcome(command("blastdbcmd", config).args(words))
}

/// The frozen file `name` of `tests/blastdbcmd/expected`, as it is.
#[track_caller]
pub fn frozen(name: &str) -> Vec<u8> {
    let path = run_dir().join("expected").join(name);
    std::fs::read(&path).unwrap_or_else(|error| panic!("{}: {error}", path.display()))
}

/// NCBI's `text` with [`run_dir`] for `{R}` and [`tests_dir`] for `{T}`, in LOSAT's words
/// (`losat::wording`, AGENTS.md rule 8).
pub fn placed(text: &[u8]) -> Vec<u8> {
    let (root, tests) = (run_dir(), tests_dir());
    let mut placed = Vec::with_capacity(text.len());
    let mut rest = text;
    while let Some(at) = rest
        .windows(3)
        .position(|window| window == b"{R}" || window == b"{T}")
    {
        let dir = if rest[at + 1] == b'R' { &root } else { &tests };
        placed.extend_from_slice(&rest[..at]);
        placed.extend_from_slice(dir.to_str().expect("a UTF-8 path").as_bytes());
        rest = &rest[at + 3..];
    }
    placed.extend_from_slice(rest);
    losat::wording::losat_output_bytes(&placed).into_owned()
}
