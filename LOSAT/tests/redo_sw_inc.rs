//! The Smith-Waterman round loop's recording scans of the changed tiles only (`LOSAT_X_SWINC`,
//! `core/src/core/composition_adjustment/smith_waterman.rs` `recorded_scan`) on whole `-use_sw_tback`
//! searches of blastp, blastx and rpsblast.
//!
//! The switch is in the strict set (`core/src/utils/xswitch.rs`): on unless it is `0`, with no rule on
//! sizes, threads or options. In a window that can scan again (more than one HSP) a scan after the
//! first computes only the tiles (segments of rows by strips of subject positions) that a new
//! forbidden range or a changed edge of a tile before them can change, from the segment of the
//! first row and the strip of the first column that the ranges pushed since the last scan hold;
//! `=0` runs the scan of every row at every round. The unit tests of `smith_waterman.rs` compare
//! the two round by round on random windows. Here: each case's report is NCBI's frozen bytes with
//! the switch on and with `=0`, and with the `xstats` feature (`cargo test --all-features`) the
//! `[X_STATS] SWINC` line shows that `=0` computes every cell and the default fewer. Cases (rows of
//! `tests/db_search_manifest`), each a query of 190 or 380 letters against one sequence or a small
//! profile database, so that a run takes well under a second in the test profile (the SicyWSV x
//! paja rows take seconds, `tests/blastp_sw_tback.rs`), and each with a window of three alignments,
//! so with rounds after the first: the third alignment forbids the window's rows 96-189 only
//! (f101's or profile 101's last 94 positions), so the scan after it starts at the checkpoint
//! before row 96, not at row 0. blastp `db.swgap.blastp.dbp.6std` (f101 x nestaa), blastx
//! `db.swgap.blastx.dbp.6std` (f101's bases x nestaa, frame +1), rpsblast `db.rps.mini.sw.nest.6`
//! (nest x rps_mini; the rows are profile 101's).

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::empty_home;

const OFF: (&str, &str) = ("LOSAT_X_SWINC", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

fn root() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

/// A row of a `db_search_manifest` TSV: program, `db` cell, query, extra arguments (their
/// `NAME=VALUE` words are the run's environment), outfmt and exit status.
struct Row {
    row_id: String,
    program: String,
    db: String,
    query: String,
    extra: String,
    outfmt: String,
    rc: i32,
}

fn manifest_row(manifest: &str, row_id: &str) -> Row {
    let text = std::fs::read_to_string(root().join("tests/db_search_manifest").join(manifest))
        .unwrap_or_else(|error| panic!("read {manifest}: {error}"));
    let line = text
        .lines()
        .find(|line| line.split('\t').next() == Some(row_id))
        .unwrap_or_else(|| panic!("{row_id} not in {manifest}"));
    let cells: Vec<&str> = line.split('\t').collect();
    Row {
        row_id: row_id.to_owned(),
        program: cells[1].to_owned(),
        db: cells[3].to_owned(),
        query: cells[4].to_owned(),
        extra: cells[5].to_owned(),
        outfmt: cells[6].to_owned(),
        rc: cells[7].parse().expect("rc"),
    }
}

/// A directory of the test's own, removed when dropped.
struct TempDir(PathBuf);

impl TempDir {
    fn new(stem: &str) -> Self {
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("clock")
            .as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "losat_redo_sw_inc_{stem}_{}_{nanos}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).expect("create the directory");
        Self(dir)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// The profile database `NAME` of an `rps-gz:NAME` cell, inflated into `dir` (the `.gz` files of
/// `tests/db_search/rps`, as `tests/db_search_fixtures.py` inflates them).
fn inflate_rps(name: &str, dir: &Path) -> PathBuf {
    let rps = root().join("tests/db_search/rps");
    let prefix = format!("{name}.");
    for entry in std::fs::read_dir(&rps).expect("read tests/db_search/rps") {
        let file = entry
            .expect("entry")
            .file_name()
            .into_string()
            .expect("UTF-8 name");
        if let Some(plain) = file
            .strip_prefix(&prefix)
            .and_then(|rest| rest.strip_suffix(".gz"))
        {
            let mut bytes = Vec::new();
            flate2::read::GzDecoder::new(std::fs::File::open(rps.join(&file)).expect("open"))
                .read_to_end(&mut bytes)
                .expect("inflate");
            std::fs::write(dir.join(format!("{name}.{plain}")), bytes).expect("write");
        }
    }
    dir.join(name)
}

/// The exit status, stdout and stderr of the row's run at one thread with `env` as the only
/// variables that choose a code path besides the row's own `NAME=VALUE` words. Paths are relative
/// to LOSAT/, where the fixture tool runs both programs; no `.ncbirc` is in that directory.
/// `LOSAT_BLASTX_WORKER_LOG` stays: the build with `--all-features` needs it, and it selects
/// nothing.
fn run(row: &Row, db_dir: &Path, env: &[(&str, &str)]) -> (Option<i32>, Vec<u8>, String) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && text != "LOSAT_BLASTX_WORKER_LOG")
            || matches!(
                text.as_ref(),
                "BATCH_SIZE" | "CHUNK_SIZE" | "OVERLAP_CHUNK_SIZE" | "RAYON_NUM_THREADS"
            )
        {
            command.env_remove(name);
        }
    }
    let (row_env, args): (Vec<&str>, Vec<&str>) = row.extra.split_whitespace().partition(|word| {
        word.split_once('=').is_some_and(|(name, _)| {
            !name.is_empty() && name.bytes().all(|b| b.is_ascii_uppercase() || b == b'_')
        })
    });
    let db = match row.db.strip_prefix("rps-gz:") {
        Some(name) => inflate_rps(name, db_dir).to_string_lossy().into_owned(),
        None => row.db.clone(),
    };
    empty_home(&mut command, root());
    let output = command
        .current_dir(root())
        .env_remove("BLASTDB")
        .envs(row_env.iter().filter_map(|word| word.split_once('=')))
        .envs(env.iter().copied())
        .args([
            row.program.as_str(),
            "-query",
            row.query.as_str(),
            "-db",
            &db,
        ])
        .args(args)
        .args(["-outfmt", row.outfmt.as_str(), "-num_threads", "1"])
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8(output.stderr).expect("UTF-8 stderr");
    (output.status.code(), output.stdout, stderr)
}

/// The frozen NCBI stdout of a row in LOSAT's words (`losat::wording::losat_output_bytes`).
fn frozen_stdout(row: &Row) -> Vec<u8> {
    let ncbi = std::fs::read(root().join(format!("tests/fixtures/db_search/{}.out", row.row_id)))
        .expect("read the frozen stdout");
    losat::wording::losat_output_bytes(&ncbi).into_owned()
}

/// The counts of the `[X_STATS] SWINC scans=N cells=C full_cells=F` line.
fn swinc_counts(stderr: &str) -> Option<(u64, u64, u64)> {
    let line = stderr
        .lines()
        .find_map(|line| line.strip_prefix("[X_STATS] SWINC "))?;
    let mut counts = line.split(' ').map(|field| {
        field
            .split_once('=')
            .and_then(|(_, value)| value.parse::<u64>().ok())
            .expect("a count")
    });
    let mut next = || counts.next().expect("three counts");
    Some((next(), next(), next()))
}

/// The row's report with the switch on and off is NCBI's frozen one; with the `xstats` feature,
/// `=0` computes every cell and the default fewer.
fn check(manifest: &str, row_id: &str) {
    let row = manifest_row(manifest, row_id);
    let dir = TempDir::new(row_id);
    let frozen = frozen_stdout(&row);
    let on = run(&row, &dir.0, &[STATS]);
    let off = run(&row, &dir.0, &[STATS, OFF]);
    for (arm, (code, stdout, stderr)) in [("default", &on), ("=0", &off)] {
        assert_eq!(*code, Some(row.rc), "{row_id} {arm}: {stderr}");
        assert!(
            *stdout == frozen,
            "{row_id} {arm}: the report is not NCBI's frozen one"
        );
    }
    if cfg!(feature = "xstats") {
        let (scans_on, cells_on, full_on) = swinc_counts(&on.2).expect("the default's SWINC line");
        let (scans_off, cells_off, full_off) = swinc_counts(&off.2).expect("=0's SWINC line");
        assert_eq!(
            (scans_on, full_on),
            (scans_off, full_off),
            "{row_id}: the same scans"
        );
        assert_eq!(cells_off, full_off, "{row_id}: =0 computes every cell");
        assert!(
            cells_on < full_on,
            "{row_id}: {cells_on} cells of {full_on}"
        );
    }
}

#[test]
fn blastp_sw_tback_report_is_the_same_with_the_switch_on_and_off() {
    check("blastp.swgap.tsv", "db.swgap.blastp.dbp.6std");
}

#[test]
fn blastx_sw_tback_report_is_the_same_with_the_switch_on_and_off() {
    check("blastx.swgap.tsv", "db.swgap.blastx.dbp.6std");
}

#[test]
fn rpsblast_sw_tback_report_is_the_same_with_the_switch_on_and_off() {
    check("rpsblast.tsv", "db.rps.mini.sw.nest.6");
}
