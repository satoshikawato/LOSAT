//! tblastn's lookup scan without a branch on the presence vector (`src/algorithm/tblastx/x_aascan_bf.rs`;
//! the former switch `LOSAT_X_TBNSCANBF` graduated on 2026-10-26) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127
//! The loop returns NCBI's offset pairs and scan range on every call (the unit test
//! `x_scan_bf_equals_ncbi_scan_on_random_subjects` compares the calls), so a search gives the
//! report of NCBI's loop (the frozen NCBI hashes of the fast regressions check that). It acts in
//! the unit path, which every search takes. These tests compare the reports at one and four
//! threads and read the `[X_STATS] TBNSCANBF units= calls=` line (`LOSAT_X_STATS=1`) to check that
//! the loop scanned and that the offset array filled.
//!
//! The queries are the first protein of `tests/fasta/PemoMJNVA.faa` (the presence bit is set at
//! few subject words) and all 115 of them (72,314 residues, four query batches; the offset array
//! fills, so the scan stops and resumes); the subject is `tests/fasta/MelaMJNV.fasta`. Every run
//! sets `LOSAT_X_TBNSCANBYTE=0`: that switch (on by default, `tests/tblastn_scan_byte.rs`) scans
//! tblastn's table in place of the loop tested here.

use std::path::{Path, PathBuf};

use crate::support::{fasta, first_records, losat, scratch, LosatCommand, TempPath};

/// The two query files (the first protein of `PemoMJNVA.faa`, and the whole file) in a directory
/// that lives as long as this value.
struct Queries {
    files: [PathBuf; 2],
    _dir: TempPath,
}

fn queries() -> Queries {
    let all = fasta("PemoMJNVA.faa");
    let dir = scratch("tblastn-scan-bf");
    let one = dir.join("one.faa");
    std::fs::write(&one, first_records(&all, 1)).expect("query file");
    Queries {
        files: [one, all],
        _dir: dir,
    }
}

/// One TBLASTN run against `MelaMJNV.fasta` (`-outfmt 6` on standard output) with `variables`,
/// `LOSAT_X_STATS` and `LOSAT_X_TBNSCANBYTE=0`. Returns the report and the standard error.
fn tblastn(query: &Path, threads: usize, variables: &[(&str, &str)]) -> (Vec<u8>, String) {
    let run = losat()
        .arg("tblastn")
        .query(query)
        .subject(fasta("MelaMJNV.fasta"))
        .args(["-outfmt", "6"])
        .threads(threads)
        .env("LOSAT_X_STATS", "1")
        .env("LOSAT_X_TBNSCANBYTE", "0")
        .vars(variables)
        .ok();
    (run.stdout, run.stderr)
}

/// The scan units and calls of the one `[X_STATS] TBNSCANBF` line: `[units, calls]`; `None`
/// without the line (no unit of the unit path was scanned).
fn scans(stderr: &str) -> Option<[u64; 2]> {
    let lines: Vec<_> = stderr
        .lines()
        .filter(|line| line.starts_with("[X_STATS] TBNSCANBF "))
        .collect();
    assert!(lines.len() <= 1, "one line per process:\n{stderr}");
    let line = lines.first()?;
    Some(["units", "calls"].map(|field| {
        line.split_whitespace()
            .find_map(|word| word.strip_prefix(field)?.strip_prefix('='))
            .unwrap_or_else(|| panic!("no {field} in {line}"))
            .parse()
            .expect("a number")
    }))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (above). The report does not
// depend on the threads, and the line says the loop scanned at one and at four threads. The search
// of all proteins took more calls than units: the offset array filled.
#[test]
fn the_loop_scans_and_the_report_is_the_same_at_every_thread_count() {
    for (query, many) in queries().files.iter().zip([false, true]) {
        let (expected, stderr) = tblastn(query, 1, &[]);
        assert!(
            !expected.is_empty(),
            "{query:?}: the search must report hits"
        );
        let [units, calls] = scans(&stderr).expect("a line");
        assert!(units > 0, "{query:?}");
        if many {
            assert!(calls > units, "{query:?}: the offset array never filled");
        }

        let (report, stderr) = tblastn(query, 4, &[]);
        assert!(report == expected, "{query:?}: four threads");
        let [units, _] = scans(&stderr).expect("a line at four threads");
        assert!(units > 0, "{query:?}: four threads");
    }
}
