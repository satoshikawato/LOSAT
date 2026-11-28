//! `losat deltablast -outfmt 11` archive round-trip through `losat blast_formatter` (PS15b-3):
//! verifies that formatting a deltablast archive with `blast_formatter` reproduces the exact bytes
//! of running `losat deltablast -outfmt <fmt>` directly.

use std::path::{Path, PathBuf};
use std::process::Command;

struct TempDir(PathBuf);

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn run_deltablast(extra: &[&str]) -> Vec<u8> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .current_dir(root)
        .env_remove("BLASTDB")
        .args([
            "deltablast",
            "-query",
            "tests/db_search/delta/q_serpin.faa",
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
        "deltablast {extra:?}: {}",
        String::from_utf8_lossy(&output.stderr)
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

    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    for fmt in ["6", "7", "8", "9", "10", "11", "12", "20"] {
        let direct = run_deltablast(&["-outfmt", fmt]);
        let formatted = Command::new(env!("CARGO_BIN_EXE_losat"))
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
            formatted.status.code(),
            Some(0),
            "blast_formatter -outfmt {fmt}: {}",
            String::from_utf8_lossy(&formatted.stderr)
        );
        assert!(
            !formatted.stdout.is_empty(),
            "blast_formatter -outfmt {fmt} empty"
        );
        assert_eq!(
            formatted.stdout, direct,
            "blast_formatter -outfmt {fmt} differed from direct deltablast -outfmt {fmt}"
        );
    }
}
