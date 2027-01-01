//! The Smith-Waterman round loop's recording scans of the changed tiles only (SWINC,
//! `src/core/composition_adjustment/smith_waterman.rs` `recorded_scan`) on whole `-use_sw_tback`
//! searches of blastp, blastx and rpsblast.
//!
//! In a window that can scan again (more than one HSP) a scan after the first computes only the
//! tiles (segments of rows by strips of subject positions) that a new forbidden range or a changed
//! edge of a tile before them can change, from the segment of the first row and the strip of the
//! first column that the ranges pushed since the last scan hold. The unit tests of
//! `smith_waterman.rs` compare it round by round with the scan of every row on random windows.
//! Here: each case's report is NCBI's frozen bytes, and with the `xstats` feature (`cargo test
//! --all-features`) the `[X_STATS] SWINC` line shows that the scans computed fewer cells than their
//! windows hold. Cases (rows of `tests/db_search_manifest`), each a query of 190 or 380 letters
//! against one sequence or a small profile database, so that a run takes well under a second in the
//! test profile (the SicyWSV x paja rows take seconds, `tests/blastp_sw_tback.rs`), and each with a
//! window of three alignments, so with rounds after the first: the third alignment forbids the
//! window's rows 96-189 only (f101's or profile 101's last 94 positions), so the scan after it
//! starts at the checkpoint before row 96, not at row 0. blastp `db.swgap.blastp.dbp.6std` (f101 x
//! nestaa), blastx `db.swgap.blastx.dbp.6std` (f101's bases x nestaa, frame +1), rpsblast
//! `db.rps.mini.sw.nest.6` (nest x rps_mini; the rows are profile 101's).

use std::path::Path;

use crate::support::manifest::{frozen_stdout, manifest_row, ManifestRow};
use crate::support::rps::inflate_database;
use crate::support::temp::empty_home;
use crate::support::{crate_dir, losat, scratch};

const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

/// The exit status, stdout and stderr of the row's run at one thread with `STATS` as the only
/// variable that chooses a code path besides the row's own `NAME=VALUE` words. Paths are relative
/// to LOSAT/, where the fixture tool runs both programs; no `.ncbirc` is in that directory.
fn run(row: &ManifestRow, db_dir: &Path) -> (Option<i32>, Vec<u8>, String) {
    let mut command = losat();
    let (row_env, args): (Vec<&str>, Vec<&str>) = row.extra.split_whitespace().partition(|word| {
        word.split_once('=').is_some_and(|(name, _)| {
            !name.is_empty() && name.bytes().all(|b| b.is_ascii_uppercase() || b == b'_')
        })
    });
    let db = match row.db.strip_prefix("rps-gz:") {
        Some(name) => inflate_database(name, db_dir)
            .to_string_lossy()
            .into_owned(),
        None => row.db.clone(),
    };
    empty_home(&mut command, crate_dir());
    let output = command
        .current_dir(crate_dir())
        .envs(row_env.iter().filter_map(|word| word.split_once('=')))
        .env(STATS.0, STATS.1)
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

/// The row's report is NCBI's frozen one; with the `xstats` feature, its scans computed fewer cells
/// than their windows hold.
fn check(manifest: &str, row_id: &str) {
    let row = manifest_row(manifest, row_id);
    let dir = scratch(&format!("losat_redo_sw_inc_{row_id}"));
    let (code, stdout, stderr) = run(&row, &dir);
    assert_eq!(code, Some(row.rc), "{row_id}: {stderr}");
    assert!(
        stdout == frozen_stdout(&row),
        "{row_id}: the report is not NCBI's frozen one"
    );
    if cfg!(feature = "xstats") {
        let (_, cells, full_cells) = swinc_counts(&stderr).expect("the SWINC line");
        assert!(
            cells < full_cells,
            "{row_id}: {cells} cells of {full_cells}"
        );
    }
}

#[test]
fn blastp_sw_tback_rounds_scan_fewer_cells_for_ncbis_report() {
    check("blastp.swgap.tsv", "db.swgap.blastp.dbp.6std");
}

#[test]
fn blastx_sw_tback_rounds_scan_fewer_cells_for_ncbis_report() {
    check("blastx.swgap.tsv", "db.swgap.blastx.dbp.6std");
}

#[test]
fn rpsblast_sw_tback_rounds_scan_fewer_cells_for_ncbis_report() {
    check("rpsblast.tsv", "db.rps.mini.sw.nest.6");
}
