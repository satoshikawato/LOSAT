//! The rows of `tests/db_search_manifest/*.tsv` as tests run them: a row's cells (`ManifestRow`,
//! `manifest_rows`, `manifest_row`), its run of `losat` (`row_run`, with `losat_command`'s
//! environment) and its frozen NCBI stdout and stderr in LOSAT's words (`frozen_stdout`,
//! `frozen_stderr`).
#![allow(
    dead_code,
    clippy::duplicate_mod,
    reason = "each test file that declares this module uses a different subset of it, and the suites load it through several #[path] files"
)]

use std::path::Path;
use std::process::Command;

use super::temp_support::empty_home;

/// `losat` without the variables that choose a code path or NCBI's batches.
pub fn losat_command() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        // `LOSAT_BLASTX_WORKER_LOG` is the log file of the build with `--all-features` (its worker
        // probe), not a code path.
        if (text.starts_with("LOSAT_") && text != "LOSAT_BLASTX_WORKER_LOG")
            || matches!(
                text.as_ref(),
                "BATCH_SIZE" | "CHUNK_SIZE" | "OVERLAP_CHUNK_SIZE" | "RAYON_NUM_THREADS"
            )
        {
            command.env_remove(name);
        }
    }
    command
}

/// A row of a `db_search_manifest` TSV: its id, program, kind, `db` cell, query, extra arguments
/// (the `NAME=VALUE` words are the run's environment), outfmt and exit status.
#[derive(Clone)]
pub struct ManifestRow {
    pub row_id: String,
    pub program: String,
    pub kind: String,
    pub db: String,
    pub query: String,
    pub extra: String,
    pub outfmt: String,
    pub rc: i32,
}

/// The rows of `tests/db_search_manifest/NAME`, each of whose ids starts with `prefix`.
pub fn manifest_rows(name: &str, prefix: &str) -> Vec<ManifestRow> {
    let rows = all_rows(name);
    for row in &rows {
        assert!(row.row_id.starts_with(prefix), "{}", row.row_id);
    }
    rows
}

/// The row `row_id` of `tests/db_search_manifest/NAME`.
pub fn manifest_row(name: &str, row_id: &str) -> ManifestRow {
    all_rows(name)
        .into_iter()
        .find(|row| row.row_id == row_id)
        .unwrap_or_else(|| panic!("{row_id} in {name}"))
}

/// Every row of `tests/db_search_manifest/NAME`.
fn all_rows(name: &str) -> Vec<ManifestRow> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let manifest = std::fs::read_to_string(root.join("tests/db_search_manifest").join(name))
        .unwrap_or_else(|error| panic!("read {name}: {error}"));
    manifest
        .lines()
        .filter(|line| !(line.starts_with('#') || line.starts_with("row_id\t") || line.is_empty()))
        .map(|line| {
            let cells: Vec<&str> = line.split('\t').collect();
            ManifestRow {
                row_id: cells[0].to_owned(),
                program: cells[1].to_owned(),
                kind: cells[2].to_owned(),
                db: cells[3].to_owned(),
                query: cells[4].to_owned(),
                extra: cells[5].to_owned(),
                outfmt: cells[6].to_owned(),
                rc: cells[7].parse().expect("rc"),
            }
        })
        .collect()
}

/// The exit status, stdout and stderr of `losat` on `row` (its program, `blastp` or `psiblast`) at
/// `threads` threads, with `env` as the only variables that choose a code path besides the row's
/// own `NAME=VALUE` words. The paths of the row are relative to LOSAT/, where the fixture tool runs
/// both programs; no `.ncbirc` is in that directory.
pub fn row_run(
    row: &ManifestRow,
    threads: usize,
    env: &[(&str, &str)],
) -> (Option<i32>, Vec<u8>, Vec<u8>) {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let (row_env, args): (Vec<&str>, Vec<&str>) = row.extra.split_whitespace().partition(|word| {
        word.split_once('=').is_some_and(|(name, _)| {
            !name.is_empty() && name.bytes().all(|b| b.is_ascii_uppercase() || b == b'_')
        })
    });
    let subjects = match row.db.strip_prefix("subject:") {
        Some(path) => ["-subject", path],
        None => ["-db", row.db.as_str()],
    };
    let mut command = losat_command();
    empty_home(&mut command, root);
    let output = command
        .current_dir(root)
        .env_remove("BLASTDB")
        .envs(row_env.iter().filter_map(|word| word.split_once('=')))
        .envs(env.iter().copied())
        .args([row.program.as_str(), "-query", row.query.as_str()])
        .args(subjects)
        .args(args)
        .args([
            "-outfmt",
            row.outfmt.as_str(),
            "-num_threads",
            &threads.to_string(),
        ])
        .output()
        .expect("run LOSAT");
    (output.status.code(), output.stdout, output.stderr)
}

/// The frozen NCBI stdout of a row (`tests/fixtures/db_search/ROW.out`) in LOSAT's words
/// (`losat::wording::losat_output_bytes`: the program and version line and the messages as LOSAT
/// writes them), the bytes LOSAT writes for the row.
pub fn frozen_stdout(row: &ManifestRow) -> Vec<u8> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let ncbi = std::fs::read(root.join(format!("tests/fixtures/db_search/{}.out", row.row_id)))
        .expect("read the frozen stdout");
    losat::wording::losat_output_bytes(&ncbi).into_owned()
}

/// The frozen NCBI stderr of a row (`tests/fixtures/db_search/ROW.err`, none when NCBI wrote
/// none) in LOSAT's words, as `db_search_fixtures.py check` compares it.
pub fn frozen_stderr(row: &ManifestRow) -> Vec<u8> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    match std::fs::read(root.join(format!("tests/fixtures/db_search/{}.err", row.row_id))) {
        Ok(ncbi) => losat::wording::losat_output_bytes(&ncbi).into_owned(),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Vec::new(),
        Err(error) => panic!("read the frozen stderr of {}: {error}", row.row_id),
    }
}
