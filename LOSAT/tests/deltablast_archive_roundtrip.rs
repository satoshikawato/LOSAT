//! `losat deltablast -outfmt 11` archive round-trip through `losat blast_formatter` (PS15b-3):
//! verifies that formatting a deltablast archive with `blast_formatter` reproduces the exact bytes
//! of running `losat deltablast -outfmt <fmt>` directly (for `6`, `10`, `20`), and matches NCBI
//! BLAST+ 2.17.0's exact `psiblast` (`10`) / `# Iteration: 0` promotion on `7`, `8`, `12` and
//! archive re-formatting (`11`).

use std::path::{Path, PathBuf};
use std::process::Command;

struct TempDir(PathBuf);

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn run_deltablast_query(query: &str, extra: &[&str]) -> Vec<u8> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .current_dir(root)
        .env_remove("BLASTDB")
        .args([
            "deltablast",
            "-query",
            &format!("tests/db_search/delta/{query}"),
            "-db",
            "tests/db_search/delta/dbs",
            "-rpsdb",
            "tests/db_search/delta/deltatest",
        ])
        .args(extra)
        .output()
        .expect("runs losat deltablast");
    assert_eq!(
        output.status.code(),
        Some(0),
        "deltablast {query} {extra:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

fn run_deltablast(extra: &[&str]) -> Vec<u8> {
    run_deltablast_query("q_serpin.faa", extra)
}

fn run_blast_formatter(arch_path: &Path, fmt: &str) -> Vec<u8> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .current_dir(root)
        .env_remove("BLASTDB")
        .args([
            "blast_formatter",
            "-archive",
            arch_path.to_str().unwrap(),
            "-outfmt",
            fmt,
        ])
        .output()
        .expect("runs losat blast_formatter");
    assert_eq!(
        output.status.code(),
        Some(0),
        "blast_formatter -outfmt {fmt}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(
        !output.stdout.is_empty(),
        "blast_formatter -outfmt {fmt} empty"
    );
    output.stdout
}

#[test]
fn deltablast_archive_round_trips_byte_identical_through_blast_formatter() {
    let temp = TempDir(
        std::env::temp_dir().join(format!("losat-deltablast-arch-rt-{}", std::process::id())),
    );
    std::fs::create_dir_all(&temp.0).unwrap();
    let arch_path = temp.0.join("delta.asn");
    let _ = run_deltablast(&["-outfmt", "11", "-out", arch_path.to_str().unwrap()]);

    for fmt in ["6", "10", "20"] {
        let direct = run_deltablast(&["-outfmt", fmt]);
        let formatted = run_blast_formatter(&arch_path, fmt);
        assert_eq!(
            formatted, direct,
            "blast_formatter -outfmt {fmt} differed from direct deltablast -outfmt {fmt}"
        );
    }

    // NCBI BLAST+ 2.17.0's `blast_formatter` formats a `deltablast -outfmt 11` archive as
    // `psiblast` (`# PSIBLAST ...` + `# Iteration: 0` in outfmt 7; `Blast Type` `"psiblast"` / 10
    // in outfmt 8 and 12), with every other byte identical to the direct `deltablast` run.
    let direct7 = String::from_utf8(run_deltablast(&["-outfmt", "7"])).unwrap();
    let fmt7 = String::from_utf8(run_blast_formatter(&arch_path, "7")).unwrap();
    let version = env!("CARGO_PKG_VERSION");
    let expected7 = direct7.replacen(
        &format!("# DELTABLAST (LOSAT {version})\n"),
        &format!("# PSIBLAST (LOSAT {version})\n# Iteration: 0\n"),
        1,
    );
    assert_eq!(fmt7, expected7, "blast_formatter -outfmt 7 mismatch");

    let direct8 = String::from_utf8(run_deltablast(&["-outfmt", "8"])).unwrap();
    let fmt8 = String::from_utf8(run_blast_formatter(&arch_path, "8")).unwrap();
    let expected8 = direct8.replacen(
        "label str \"deltablast\",\n          data int 14",
        "label str \"psiblast\",\n          data int 10",
        1,
    );
    assert_eq!(fmt8, expected8, "blast_formatter -outfmt 8 mismatch");

    let direct12 = String::from_utf8(run_deltablast(&["-outfmt", "12"])).unwrap();
    let fmt12 = String::from_utf8(run_blast_formatter(&arch_path, "12")).unwrap();
    let expected12 = direct12
        .replacen("\"str\": \"deltablast\"", "\"str\": \"psiblast\"", 1)
        .replacen("\"int\": 14", "\"int\": 10", 1);
    assert_eq!(fmt12, expected12, "blast_formatter -outfmt 12 mismatch");

    // Re-emitting outfmt 11 from the archive preserves all hits when formatted again to outfmt 6.
    let arch2_path = temp.0.join("delta2.asn");
    std::fs::write(&arch2_path, run_blast_formatter(&arch_path, "11")).unwrap();
    assert_eq!(
        run_blast_formatter(&arch2_path, "6"),
        run_deltablast(&["-outfmt", "6"]),
        "double archive round-trip -outfmt 6 mismatch"
    );
}

fn check_round_trip(
    temp: &Path,
    label: &str,
    query: &str,
    archive_extra: &[&str],
    direct_extra: &[&str],
) {
    let arch_path = temp.join(format!("{label}.asn"));
    let mut arch_args = archive_extra.to_vec();
    arch_args.extend_from_slice(&["-outfmt", "11", "-out", arch_path.to_str().unwrap()]);
    let _ = run_deltablast_query(query, &arch_args);

    for fmt in ["6", "10", "20"] {
        let mut dir_args = direct_extra.to_vec();
        dir_args.extend_from_slice(&["-outfmt", fmt]);
        let direct = run_deltablast_query(query, &dir_args);
        let formatted = run_blast_formatter(&arch_path, fmt);
        assert_eq!(
            formatted, direct,
            "{label}: blast_formatter -outfmt {fmt} differed from direct deltablast"
        );
    }

    let version = env!("CARGO_PKG_VERSION");
    let mut dir7_args = direct_extra.to_vec();
    dir7_args.extend_from_slice(&["-outfmt", "7"]);
    let direct7 = String::from_utf8(run_deltablast_query(query, &dir7_args)).unwrap();
    let fmt7 = String::from_utf8(run_blast_formatter(&arch_path, "7")).unwrap();
    let expected7 = direct7.replacen(
        &format!("# DELTABLAST (LOSAT {version})\n"),
        &format!("# PSIBLAST (LOSAT {version})\n# Iteration: 0\n"),
        1,
    );
    assert_eq!(
        fmt7, expected7,
        "{label}: blast_formatter -outfmt 7 mismatch"
    );

    let mut dir8_args = direct_extra.to_vec();
    dir8_args.extend_from_slice(&["-outfmt", "8"]);
    let direct8 = String::from_utf8(run_deltablast_query(query, &dir8_args)).unwrap();
    let fmt8 = String::from_utf8(run_blast_formatter(&arch_path, "8")).unwrap();
    let expected8 = direct8.replacen(
        "label str \"deltablast\",\n          data int 14",
        "label str \"psiblast\",\n          data int 10",
        1,
    );
    assert_eq!(
        fmt8, expected8,
        "{label}: blast_formatter -outfmt 8 mismatch"
    );

    let mut dir12_args = direct_extra.to_vec();
    dir12_args.extend_from_slice(&["-outfmt", "12"]);
    let direct12 = String::from_utf8(run_deltablast_query(query, &dir12_args)).unwrap();
    let fmt12 = String::from_utf8(run_blast_formatter(&arch_path, "12")).unwrap();
    let expected12 = direct12
        .replacen("\"str\": \"deltablast\"", "\"str\": \"psiblast\"", 1)
        .replacen("\"int\": 14", "\"int\": 10", 1);
    assert_eq!(
        fmt12, expected12,
        "{label}: blast_formatter -outfmt 12 mismatch"
    );

    let arch2_path = temp.join(format!("{label}2.asn"));
    std::fs::write(&arch2_path, run_blast_formatter(&arch_path, "11")).unwrap();
    let mut dir6_args = direct_extra.to_vec();
    dir6_args.extend_from_slice(&["-outfmt", "6"]);
    assert_eq!(
        run_blast_formatter(&arch2_path, "6"),
        run_deltablast_query(query, &dir6_args),
        "{label}: double archive round-trip -outfmt 6 mismatch"
    );
}

#[test]
fn show_domain_hits_and_query_loc_archives_round_trip_through_blast_formatter() {
    let temp = TempDir(std::env::temp_dir().join(format!(
        "losat-deltablast-arch-rt-r2-{}",
        std::process::id()
    )));
    std::fs::create_dir_all(&temp.0).unwrap();

    // 1-round `-show_domain_hits` archive omits domain hits (matches NCBI 2.17.0).
    check_round_trip(&temp.0, "sh", "q_serpin.faa", &["-show_domain_hits"], &[]);
    // `-query_loc` start 1 (NCBI completes).
    check_round_trip(
        &temp.0,
        "ql1",
        "q_serpin.faa",
        &["-query_loc", "1-200"],
        &["-query_loc", "1-200"],
    );
    // `-query_loc` in-row (NCBI completes).
    check_round_trip(
        &temp.0,
        "qlt5",
        "q_tail.faa",
        &["-query_loc", "5-1094"],
        &["-query_loc", "5-1094"],
    );
    // `-query_loc` spill (NCBI completes).
    check_round_trip(
        &temp.0,
        "qld2",
        "q_dd.faa",
        &["-query_loc", "2-1294"],
        &["-query_loc", "2-1294"],
    );
    // `-query_loc` exception 37 range (NCBI crashes; LOSAT completes and round-trips).
    check_round_trip(
        &temp.0,
        "qle300",
        "q_dd.faa",
        &["-query_loc", "300-1294"],
        &["-query_loc", "300-1294"],
    );
}
