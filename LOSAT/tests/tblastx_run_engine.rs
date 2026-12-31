//! Engine-level tests for tblastx runs.

use std::fs;
use std::path::Path;

use crate::support::{fasta, losat, scratch, LosatCommand};

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3265-3274
#[test]
fn tblastx_output_filter_debug_stderr_is_env_gated() {
    let dir = scratch("losat_tblastx_debug");
    let query = dir.join("query.fa");
    let subject = dir.join("subject.fa");
    let out_normal = dir.join("normal.txt");
    let out_debug = dir.join("enabled.txt");

    fs::write(&query, ">q\nATGATGATGATGATGATGATGATGATGATG\n").expect("write query FASTA");
    fs::write(&subject, ">s\nATGATGATGATGATGATGATGATGATGATG\n").expect("write subject FASTA");

    let base_args = [
        "tblastx",
        "-query",
        query.to_str().expect("query path UTF-8"),
        "-subject",
        subject.to_str().expect("subject path UTF-8"),
        "-seg",
        "no",
        "-outfmt",
        "6",
        "-num_threads",
        "1",
    ];

    let normal = losat()
        .args(base_args)
        .args([
            "-out",
            out_normal.to_str().expect("normal output path UTF-8"),
        ])
        .run();
    assert_eq!(
        normal.code,
        Some(0),
        "normal tblastx run failed: {}",
        normal.stderr
    );
    let normal_stderr = &normal.stderr;
    assert!(
        !normal_stderr.contains("[DEBUG OUTPUT_FILTER]"),
        "normal run should not emit output-filter debug lines: {normal_stderr}"
    );
    assert!(
        !fs::read_to_string(&out_normal)
            .expect("read normal output")
            .is_empty(),
        "test input should produce at least one hit"
    );

    let debug = losat()
        .args(base_args)
        .args(["-out", out_debug.to_str().expect("debug output path UTF-8")])
        .env("LOSAT_DEBUG_OUTPUT_FILTER", "1")
        .run();
    assert_eq!(
        debug.code,
        Some(0),
        "debug tblastx run failed: {}",
        debug.stderr
    );
    let debug_stderr = &debug.stderr;
    assert!(
        debug_stderr.contains("[DEBUG OUTPUT_FILTER]"),
        "LOSAT_DEBUG_OUTPUT_FILTER=1 should emit output-filter debug lines: {debug_stderr}"
    );
}

// No NCBI counterpart: LOSAT_DIAGNOSTICS (algorithm/common/diagnostics.rs) prints LOSAT's pipeline
// counters after the search. The read of the variable is checked here, in child processes: the
// value check runs in the lib's tests (`diagnostics_tests.rs`), which share one process and so do
// not set the variable.
#[test]
fn tblastx_diagnostics_summary_is_env_gated() {
    let dir = scratch("losat_tblastx_diag");
    let query = dir.join("query.fa");
    let out_normal = dir.join("normal.txt");
    let out_diag = dir.join("enabled.txt");

    fs::write(&query, ">q\nATGATGATGATGATGATGATGATGATGATG\n").expect("write query FASTA");

    let run = |out: &Path, diagnostics: Option<&str>| {
        let mut command = losat();
        command.args([
            "tblastx",
            "-query",
            query.to_str().expect("query path UTF-8"),
            "-subject",
            query.to_str().expect("subject path UTF-8"),
            "-seg",
            "no",
            "-outfmt",
            "6",
            "-num_threads",
            "1",
            "-out",
            out.to_str().expect("output path UTF-8"),
        ]);
        if let Some(value) = diagnostics {
            command.env("LOSAT_DIAGNOSTICS", value);
        }
        let output = command.run();
        assert_eq!(
            output.code,
            Some(0),
            "tblastx run failed: {}",
            output.stderr
        );
        output.stderr
    };

    let normal_stderr = run(&out_normal, None);
    let diag_stderr = run(&out_diag, Some("1"));
    let same_output = fs::read_to_string(&out_normal).expect("read normal output")
        == fs::read_to_string(&out_diag).expect("read diagnostics output");

    assert!(
        !normal_stderr.contains("=== TBLASTX Pipeline Diagnostics ==="),
        "a run without LOSAT_DIAGNOSTICS should not print the diagnostics: {normal_stderr}"
    );
    assert!(
        diag_stderr.contains("=== TBLASTX Pipeline Diagnostics ==="),
        "LOSAT_DIAGNOSTICS=1 should print the diagnostics: {diag_stderr}"
    );
    assert!(
        same_output,
        "LOSAT_DIAGNOSTICS must not change the search output"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:452-584
#[test]
fn tblastx_parallel_chunks_matches_serial_on_real_chunk_boundaries() {
    if !cfg!(debug_assertions) {
        return;
    }

    let query = fasta("truncated/AP027133_50k.fasta");
    let subject = query.clone();
    let dir = scratch("losat_tblastx_parallel_chunks");
    let out_serial = dir.join("serial.txt");
    let out_parallel = dir.join("parallel.txt");
    let chunk_size_aa = "600";

    let base_args = [
        "tblastx",
        "-query",
        query.to_str().expect("query path UTF-8"),
        "-subject",
        subject.to_str().expect("subject path UTF-8"),
        "-seg",
        "no",
        "-outfmt",
        "6",
    ];

    let serial = losat()
        .args(base_args)
        .args([
            "-num_threads",
            "1",
            "-out",
            out_serial.to_str().expect("serial output path UTF-8"),
        ])
        .env("LOSAT_TBLASTX_TEST_CHUNK_SIZE", chunk_size_aa)
        .run();
    assert_eq!(
        serial.code,
        Some(0),
        "serial chunked tblastx failed: {}",
        serial.stderr
    );

    let parallel = losat()
        .args(base_args)
        .args([
            "-num_threads",
            "2",
            "-out",
            out_parallel.to_str().expect("parallel output path UTF-8"),
        ])
        .env("LOSAT_TBLASTX_TEST_CHUNK_SIZE", chunk_size_aa)
        .env("LOSAT_TBLASTX_PARALLEL_CHUNKS", "1")
        .run();
    assert_eq!(
        parallel.code,
        Some(0),
        "parallel chunked tblastx failed: {}",
        parallel.stderr
    );

    let serial_output = fs::read_to_string(&out_serial).expect("read serial output");
    let parallel_output = fs::read_to_string(&out_parallel).expect("read parallel output");
    assert!(
        !serial_output.is_empty(),
        "real AP027133 50k self-search should produce tblastx hits"
    );
    assert!(
        output_spans_forced_chunk_boundary(&serial_output, 600),
        "test output should include a subject hit spanning a forced chunk boundary"
    );
    assert_eq!(
        serial_output, parallel_output,
        "LOSAT_TBLASTX_PARALLEL_CHUNKS must preserve serial chunked output"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83-123
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:614
#[test]
fn tblastx_serial_scan_chunks_matches_normal_on_ap027133_50k() {
    if !cfg!(debug_assertions) {
        return;
    }

    let query = fasta("truncated/AP027133_50k.fasta");
    let subject = query.clone();
    assert_serial_scan_chunks_match_normal(
        &query,
        &subject,
        &["-query_gencode", "1", "-db_gencode", "1", "-seg", "no"],
        true,
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:452-584
#[test]
fn tblastx_serial_scan_chunks_matches_normal_on_mjenmv() {
    if !cfg!(debug_assertions) {
        return;
    }

    let query = fasta("MjeNMV.fasta");
    let subject = fasta("MelaMJNV.fasta");
    assert_serial_scan_chunks_match_normal(
        &query,
        &subject,
        &["-query_gencode", "1", "-db_gencode", "1", "-seg", "yes"],
        false,
    );
}

fn assert_serial_scan_chunks_match_normal(
    query: &Path,
    subject: &Path,
    extra_args: &[&str],
    require_boundary_crossing_hsp: bool,
) {
    let dir = scratch("losat_tblastx_scan_chunks");
    let out_normal = dir.join("normal.txt");
    let out_scan = dir.join("enabled.txt");
    let chunk_size_aa = "600";

    let mut base_args = vec![
        "tblastx",
        "-query",
        query.to_str().expect("query path UTF-8"),
        "-subject",
        subject.to_str().expect("subject path UTF-8"),
        "-outfmt",
        "6",
    ];
    base_args.extend_from_slice(extra_args);

    let normal = losat()
        .args(&base_args)
        .args([
            "-num_threads",
            "1",
            "-out",
            out_normal.to_str().expect("normal output path UTF-8"),
        ])
        .run();
    assert_eq!(
        normal.code,
        Some(0),
        "normal tblastx failed: {}",
        normal.stderr
    );

    let scan = losat()
        .args(&base_args)
        .args([
            "-num_threads",
            "2",
            "-out",
            out_scan.to_str().expect("scan output path UTF-8"),
        ])
        .env("LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS", "1")
        .env("LOSAT_TBLASTX_TEST_SCAN_CHUNK_SIZE", chunk_size_aa)
        .run();
    assert_eq!(
        scan.code,
        Some(0),
        "scan-chunk tblastx failed: {}",
        scan.stderr
    );

    let normal_output = fs::read_to_string(&out_normal).expect("read normal output");
    let scan_output = fs::read_to_string(&out_scan).expect("read scan output");
    assert!(
        !normal_output.is_empty(),
        "test input should produce tblastx hits"
    );
    if require_boundary_crossing_hsp {
        assert!(
            output_spans_forced_chunk_boundary(&normal_output, 600),
            "test output should include a subject hit spanning a forced scan boundary"
        );
    }
    assert_eq!(
        normal_output, scan_output,
        "LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS must preserve normal LOSAT output"
    );
}

fn output_spans_forced_chunk_boundary(output: &str, chunk_size_aa: usize) -> bool {
    let chunk_size_nt = chunk_size_aa * 3;
    output.lines().any(|line| {
        let fields: Vec<_> = line.split('\t').collect();
        if fields.len() < 10 {
            return false;
        }
        let Ok(s_start) = fields[8].parse::<usize>() else {
            return false;
        };
        let Ok(s_end) = fields[9].parse::<usize>() else {
            return false;
        };
        let lo = s_start.min(s_end);
        let hi = s_start.max(s_end);
        let first_boundary = lo.div_ceil(chunk_size_nt) * chunk_size_nt;
        first_boundary > lo && first_boundary < hi
    })
}
