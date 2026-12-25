//! tblastn's lookup scan on presence bytes (`LOSAT_X_TBNSCANBYTE`, in the strict set;
//! `src/algorithm/tblastx/x_scan_byte.rs`) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127
//! The switch's scan returns NCBI's offset pairs and scan range on every call (the unit test
//! `x_scan_byte_equals_ncbi_scan_on_random_subjects` compares the calls of both forms), so a search
//! with it gives the report of the scan before it (`LOSAT_X_TBNSCANBYTE=0`) and takes as many scan
//! calls. The switch is on by default: the AVX2 forms where the CPU has AVX2 and POPCNT, the plain
//! loops for sparse tables (at most three tenths of the cells with hits) on other x86-64 CPUs and
//! in WebAssembly, as before on aarch64; `=2` takes the plain loops on any CPU for every table and
//! `=3` for sparse tables only. It is off with `=0`;
//! it acts in the unit path, which every search takes. These tests compare the reports and read the
//! `[X_STATS] TBNSCANBYTE units= calls= avx2= runs= steps= holds=` line (`LOSAT_X_STATS=1`), the
//! `[X_STATS] TBNSCANBF` line of the branch-free scan before it. `LOSAT_X_CHAINRUN` (in the strict
//! set) writes a chain's first pairs as one run in the AVX2 copy; `runs=` counts the scan calls
//! whose copy did, and `the_chain_runs_change_no_report` compares it with `=0`. `LOSAT_X_LISTSTEP`
//! (in the strict set) writes a block's candidate list eight words a step by masks in the AVX2
//! candidate stage; `steps=` counts the scan calls that did, and `the_list_masks_change_no_report`
//! compares it with `=0`. `LOSAT_X_COPYHOLD` (in the strict set) lists the words' subject offsets
//! and copies on pointers held through the block in the AVX2 forms; `holds=` counts the scan calls
//! that did, and `the_held_copy_changes_no_report` compares it with `=0`. The same searches check
//! `LOSAT_X_TBNHITSTEP` (in the strict set), the two-hit loop of the units after the scan
//! (`the_hit_steps_change_no_report`).
//!
//! The queries are the first protein of `tests/fasta/PemoMJNVA.faa` (few candidate words, a sparse
//! table) and all 115 of them (four query batches, no sparse table; the offset array fills, so the
//! scan stops and resumes); the
//! subject is `tests/fasta/MelaMJNV.fasta`. The last test changes the offset array size
//! (`LOSAT_X_TBNPAIRCAP`) instead.

use std::path::{Path, PathBuf};
use std::process::Command;

/// The two query files: the first protein of `PemoMJNVA.faa` (written once per test process),
/// and the whole file.
fn queries() -> &'static [PathBuf; 2] {
    static FILES: std::sync::OnceLock<[PathBuf; 2]> = std::sync::OnceLock::new();
    FILES.get_or_init(|| {
        let all = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/PemoMJNVA.faa");
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("tblastn_scan_byte");
        std::fs::create_dir_all(&dir).expect("work directory");
        let one = dir.join(format!("one.{}.faa", std::process::id()));
        let text = std::fs::read_to_string(&all).expect("query file");
        let second = text[1..].find('>').map_or(text.len(), |at| at + 1);
        std::fs::write(&one, &text[..second]).expect("query file");
        [one, all]
    })
}

/// One TBLASTN run against `MelaMJNV.fasta` (`-outfmt 6` on standard output) with `variables`
/// and `LOSAT_X_STATS` as its only `LOSAT_*` variables, except `LOSAT_BLASTX_WORKER_LOG`: a build
/// with the worker probe (`--all-features`) writes to that file as soon as a pool starts, so the
/// caller's value is kept, or a file of the tests is named. Returns the report and the standard
/// error.
fn tblastn(query: &Path, threads: usize, variables: &[(&str, &str)]) -> (Vec<u8>, String) {
    const WORKER_LOG: &str = "LOSAT_BLASTX_WORKER_LOG";
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let name_text = name.to_string_lossy();
        if name_text.starts_with("LOSAT_") && name_text != WORKER_LOG {
            command.env_remove(name);
        }
    }
    if std::env::var_os(WORKER_LOG).is_none() {
        command.env(
            WORKER_LOG,
            query.with_file_name(format!("worker.{}.log", std::process::id())),
        );
    }
    let output = command
        .arg("tblastn")
        .arg("-query")
        .arg(query)
        .arg("-subject")
        .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/MelaMJNV.fasta"))
        .args(["-outfmt", "6", "-num_threads", &threads.to_string()])
        .env("LOSAT_X_STATS", "1")
        .envs(variables.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(output.status.success(), "{variables:?}: {stderr}");
    (output.stdout, stderr)
}

/// The numbers of `fields` in the one line of `stderr` that starts with `prefix`; `None` without
/// the line.
fn line_fields<const N: usize>(stderr: &str, prefix: &str, fields: [&str; N]) -> Option<[u64; N]> {
    let lines: Vec<_> = stderr
        .lines()
        .filter(|line| line.starts_with(prefix))
        .collect();
    assert!(lines.len() <= 1, "one {prefix} line per process:\n{stderr}");
    let line = lines.first()?;
    Some(fields.map(|field| {
        line.split_whitespace()
            .find_map(|word| word.strip_prefix(field)?.strip_prefix('='))
            .unwrap_or_else(|| panic!("no {field} in {line}"))
            .parse()
            .expect("a number")
    }))
}

/// `[units, calls]` of the `[X_STATS] TBNSCANBYTE` line, and whether it says the AVX2 forms ran.
fn byte_scans(stderr: &str) -> Option<([u64; 2], bool)> {
    let counts = line_fields(stderr, "[X_STATS] TBNSCANBYTE ", ["units", "calls"])?;
    let avx2 = stderr
        .lines()
        .find(|line| line.starts_with("[X_STATS] TBNSCANBYTE "))
        .and_then(|line| {
            line.split_whitespace()
                .find_map(|w| w.strip_prefix("avx2="))
        })
        .expect("avx2= in the line");
    Some((counts, avx2 == "true"))
}

/// Scan units and calls of the `[X_STATS] TBNSCANBF` line.
fn earlier_scans(stderr: &str) -> Option<[u64; 2]> {
    line_fields(stderr, "[X_STATS] TBNSCANBF ", ["units", "calls"])
}

/// Whether the default (and `=1`) takes the plain loops for sparse tables: no AVX2 or no POPCNT, on
/// the targets the rule was timed on.
fn sparse_default() -> bool {
    !avx2() && cfg!(any(target_arch = "x86_64", target_arch = "wasm32"))
}

/// Whether the CPU has AVX2 and POPCNT, which the AVX2 forms of the scan take (the crate's
/// `avx2_detected`).
fn avx2() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("popcnt")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}

const OFF: (&str, &str) = ("LOSAT_X_TBNSCANBYTE", "0");
const CHAINRUN_OFF: (&str, &str) = ("LOSAT_X_CHAINRUN", "0");
const LISTSTEP_OFF: (&str, &str) = ("LOSAT_X_LISTSTEP", "0");
const COPYHOLD_OFF: (&str, &str) = ("LOSAT_X_COPYHOLD", "0");
const HITSTEP_OFF: (&str, &str) = ("LOSAT_X_TBNHITSTEP", "0");
const PLAIN: (&str, &str) = ("LOSAT_X_TBNSCANBYTE", "2");
const SPARSE: (&str, &str) = ("LOSAT_X_TBNSCANBYTE", "3");
const RESUME_OFF: (&str, &str) = ("LOSAT_X_TBNSCANRESUME", "0");

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (above). Each search gives the
// report of the scan before the switch with the switch on (the default; =2, the plain loops), at
// one and four threads; the lines say which scan ran, and at one thread every scan took the same
// number of calls (with the offset array of the scan before: `LOSAT_X_TBNSCANRESUME=0`, whose
// default is compared in `the_offset_array_size_changes_only_the_scan_calls`). The search of all
// proteins took more calls than units: the offset array filled.
#[test]
fn the_report_and_the_scan_calls_are_those_of_the_scan_before() {
    for (query, many) in queries().iter().zip([false, true]) {
        let (expected, stderr) = tblastn(query, 1, &[OFF]);
        assert!(
            !expected.is_empty(),
            "{query:?}: the search must report hits"
        );
        assert_eq!(byte_scans(&stderr), None, "{query:?}: =0 scans as before");
        let [units, calls] = earlier_scans(&stderr).expect("a TBNSCANBF line with =0");
        assert!(units > 0, "{query:?}");
        if many {
            assert!(calls > units, "{query:?}: the offset array never filled");
        }

        // The default scans this way where the CPU has AVX2 and POPCNT (with the AVX2 forms),
        // with the plain loops for the sparse table of one protein without them (`=3` on any CPU),
        // as before elsewhere; `=2` takes the plain loops on any CPU.
        let (report, stderr) = tblastn(query, 1, &[RESUME_OFF]);
        assert!(
            report == expected,
            "{query:?}: the default (LOSAT_X_TBNSCANRESUME=0) changed the report"
        );
        let plain_sparse = |stderr: &str, what: &str| {
            if many {
                assert_eq!(
                    byte_scans(stderr),
                    None,
                    "{query:?} {what}: no sparse table"
                );
                assert_eq!(
                    earlier_scans(stderr),
                    Some([units, calls]),
                    "{query:?} {what}"
                );
            } else {
                let (counts, ran_avx2) = byte_scans(stderr).expect("a TBNSCANBYTE line");
                assert_eq!(counts, [units, calls], "{query:?} {what}");
                assert!(!ran_avx2, "{query:?} {what}: the plain loops");
                assert_eq!(earlier_scans(stderr), None, "{query:?} {what}");
            }
        };
        if avx2() {
            let (counts, ran_avx2) = byte_scans(&stderr).expect("a TBNSCANBYTE line");
            assert_eq!(counts, [units, calls], "{query:?}");
            assert!(ran_avx2, "{query:?}: the default takes the AVX2 forms");
            assert_eq!(earlier_scans(&stderr), None, "{query:?}");
        } else if sparse_default() {
            plain_sparse(&stderr, "default without AVX2 or POPCNT");
        } else {
            assert_eq!(
                byte_scans(&stderr),
                None,
                "{query:?}: aarch64, the scan before"
            );
            assert_eq!(earlier_scans(&stderr), Some([units, calls]), "{query:?}");
        }
        let (report, stderr) = tblastn(query, 1, &[SPARSE, RESUME_OFF]);
        assert!(report == expected, "{query:?}: =3 changed the report");
        plain_sparse(&stderr, "=3");
        let (report, stderr) = tblastn(query, 1, &[PLAIN, RESUME_OFF]);
        assert!(report == expected, "{query:?}: =2 changed the report");
        let (counts, ran_avx2) = byte_scans(&stderr).expect("a TBNSCANBYTE line with =2");
        assert_eq!(counts, [units, calls], "{query:?}: =2");
        assert!(!ran_avx2, "{query:?}: =2 takes the plain loops");
        assert_eq!(earlier_scans(&stderr), None, "{query:?}: =2");

        for variables in [&[][..], &[OFF]] {
            let (report, stderr) = tblastn(query, 4, variables);
            assert!(report == expected, "{query:?} {variables:?}: four threads");
            let byte = variables.is_empty() && (avx2() || (sparse_default() && !many));
            assert_eq!(
                [
                    byte_scans(&stderr).is_some(),
                    earlier_scans(&stderr).is_some()
                ],
                [byte, !byte],
                "{query:?} {variables:?}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:99-115 (the copy of a cell's hits). The
// AVX2 copy writes the first `X_CHAIN_RUN` pairs of a chain as one run (`LOSAT_X_CHAINRUN`, on by
// default; the unit test `x_scan_byte_equals_ncbi_scan_on_random_subjects` compares its calls with
// NCBI's scan and with the copy before): every search gives the report of `=0`, at one and four
// threads, with the same scan calls; with AVX2 and POPCNT every call of the default took the
// runs (`runs=` = `calls=`), with `=0` none, and without them nothing changes.
#[test]
fn the_chain_runs_change_no_report() {
    for query in queries() {
        let (expected, stderr) = tblastn(query, 1, &[CHAINRUN_OFF]);
        assert!(
            !expected.is_empty(),
            "{query:?}: the search must report hits"
        );
        let off = byte_scans(&stderr).map(|(counts, _)| counts);
        let runs_off = line_fields(&stderr, "[X_STATS] TBNSCANBYTE ", ["runs"]);
        assert!(
            runs_off.is_none_or(|[runs]| runs == 0),
            "{query:?}: =0 wrote runs"
        );
        for threads in [1, 4] {
            let (report, stderr) = tblastn(query, threads, &[]);
            assert!(
                report == expected,
                "{query:?}: {threads} threads: LOSAT_X_CHAINRUN changed the report"
            );
            let on = byte_scans(&stderr).map(|(counts, _)| counts);
            if threads == 1 {
                assert_eq!(on, off, "{query:?}: the same scan units and calls");
            }
            let runs = line_fields(&stderr, "[X_STATS] TBNSCANBYTE ", ["runs"]);
            if avx2() {
                let [_, calls] = on.expect("a TBNSCANBYTE line with AVX2 and POPCNT");
                assert_eq!(runs, Some([calls]), "{query:?}: every call took the runs");
                assert!(calls > 0, "{query:?}");
            } else {
                assert!(
                    runs.is_none_or(|[runs]| runs == 0),
                    "{query:?}: no AVX2 or POPCNT"
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83,90 (the presence test of
// each word). The AVX2 candidate stage lists a block's candidates eight words a step by masks
// (`LOSAT_X_LISTSTEP`, on by default; the unit tests
// `list_forms_equal_the_presence_bytes_at_every_density` and
// `indexes_and_presence_equal_the_rolled_index_and_pv` compare its candidates with the presence
// bytes and the rolled index): every search gives the report of `=0`, at one and four threads,
// with the same scan calls; with AVX2 and POPCNT every call of the default listed by masks
// (`steps=` = `calls=`), with `=0` none, and without them nothing changes.
#[test]
fn the_list_masks_change_no_report() {
    for query in queries() {
        let (expected, stderr) = tblastn(query, 1, &[LISTSTEP_OFF]);
        assert!(
            !expected.is_empty(),
            "{query:?}: the search must report hits"
        );
        let off = byte_scans(&stderr).map(|(counts, _)| counts);
        let steps_off = line_fields(&stderr, "[X_STATS] TBNSCANBYTE ", ["steps"]);
        assert!(
            steps_off.is_none_or(|[steps]| steps == 0),
            "{query:?}: =0 listed by masks"
        );
        for threads in [1, 4] {
            let (report, stderr) = tblastn(query, threads, &[]);
            assert!(
                report == expected,
                "{query:?}: {threads} threads: LOSAT_X_LISTSTEP changed the report"
            );
            let on = byte_scans(&stderr).map(|(counts, _)| counts);
            if threads == 1 {
                assert_eq!(on, off, "{query:?}: the same scan units and calls");
            }
            let steps = line_fields(&stderr, "[X_STATS] TBNSCANBYTE ", ["steps"]);
            if avx2() {
                let [_, calls] = on.expect("a TBNSCANBYTE line with AVX2 and POPCNT");
                assert_eq!(
                    steps,
                    Some([calls]),
                    "{query:?}: every call listed by masks"
                );
                assert!(calls > 0, "{query:?}");
            } else {
                assert!(
                    steps.is_none_or(|[steps]| steps == 0),
                    "{query:?}: no AVX2 or POPCNT"
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:91-123 (the copy of each
// candidate's hits and the test of the offset array's room). The AVX2 forms list the words'
// subject offsets and copy on pointers held through the block (`LOSAT_X_COPYHOLD`, on by default;
// the unit tests `the_copy_stage_equals_ncbis_statements_at_every_exit` and
// `x_scan_byte_equals_ncbi_scan_on_random_subjects` compare both list entries with NCBI's
// statements and scan): every search gives the report of `=0`, at one and four threads, with the
// same scan calls (the offset array of all 115 queries fills, so calls stop and resume in their
// blocks); with AVX2 and POPCNT every call of the default took the held copy (`holds=` =
// `calls=`), with `=0` none, and without them nothing changes.
#[test]
fn the_held_copy_changes_no_report() {
    for query in queries() {
        let (expected, stderr) = tblastn(query, 1, &[COPYHOLD_OFF]);
        assert!(
            !expected.is_empty(),
            "{query:?}: the search must report hits"
        );
        let off = byte_scans(&stderr).map(|(counts, _)| counts);
        let holds_off = line_fields(&stderr, "[X_STATS] TBNSCANBYTE ", ["holds"]);
        assert!(
            holds_off.is_none_or(|[holds]| holds == 0),
            "{query:?}: =0 took the held copy"
        );
        for threads in [1, 4] {
            let (report, stderr) = tblastn(query, threads, &[]);
            assert!(
                report == expected,
                "{query:?}: {threads} threads: LOSAT_X_COPYHOLD changed the report"
            );
            let on = byte_scans(&stderr).map(|(counts, _)| counts);
            if threads == 1 {
                assert_eq!(on, off, "{query:?}: the same scan units and calls");
            }
            let holds = line_fields(&stderr, "[X_STATS] TBNSCANBYTE ", ["holds"]);
            if avx2() {
                let [_, calls] = on.expect("a TBNSCANBYTE line with AVX2 and POPCNT");
                assert_eq!(
                    holds,
                    Some([calls]),
                    "{query:?}: every call took the held copy"
                );
                assert!(calls > 0, "{query:?}");
            } else {
                assert!(
                    holds.is_none_or(|[holds]| holds == 0),
                    "{query:?}: no AVX2 or POPCNT"
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:516-552 (the tests of each hit
// of the two-hit loop). The units' loop takes each hit's outcomes from one compare, two hits a step
// (`LOSAT_X_TBNHITSTEP`, on by default; the unit tests of `tblastn/x_tbn_hitbf.rs` compare it with
// the loop before and with the reference's statements on random tables): every search gives the
// report of `=0`, at one and four threads, with the same scan calls.
#[test]
fn the_hit_steps_change_no_report() {
    for query in queries() {
        let (expected, stderr) = tblastn(query, 1, &[HITSTEP_OFF]);
        assert!(
            !expected.is_empty(),
            "{query:?}: the search must report hits"
        );
        let off = byte_scans(&stderr).map(|(counts, _)| counts);
        for threads in [1, 4] {
            let (report, stderr) = tblastn(query, threads, &[]);
            assert!(
                report == expected,
                "{query:?}: {threads} threads: LOSAT_X_TBNHITSTEP changed the report"
            );
            if threads == 1 {
                let on = byte_scans(&stderr).map(|(counts, _)| counts);
                assert_eq!(on, off, "{query:?}: the same scan units and calls");
            }
        }
    }
}

const PAIRCAP_OFF: (&str, &str) = ("LOSAT_X_TBNPAIRCAP", "0");

/// The scan calls of whichever scan line `stderr` holds.
fn scan_calls(stderr: &str) -> u64 {
    byte_scans(stderr)
        .map(|(counts, _)| counts)
        .or_else(|| earlier_scans(stderr))
        .expect("a scan line")[1]
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:264-266
// `LOSAT_X_TBNPAIRCAP` (in the strict set) gives the offset array 32768 + the longest chain where
// that is less than 1024 x the longest chain (`=0`), and `LOSAT_X_TBNSCANRESUME` (in the strict
// set) NCBI's 4096 + the longest chain to the scan on presence bytes, whose calls resume in the
// block where the call before stopped. The size only decides where the scan calls stop: the
// search of all proteins (whose array fills) gives the same report with and without the switches,
// at one and four threads, and takes more scan calls with each (the smaller arrays).
#[test]
fn the_offset_array_size_changes_only_the_scan_calls() {
    let query = &queries()[1];
    let (expected, stderr) = tblastn(query, 1, &[PAIRCAP_OFF, RESUME_OFF]);
    assert!(!expected.is_empty(), "the search must report hits");
    let off = scan_calls(&stderr);
    let (report, stderr) = tblastn(query, 1, &[RESUME_OFF]);
    assert!(report == expected, "LOSAT_X_TBNPAIRCAP changed the report");
    let cap = scan_calls(&stderr);
    assert!(
        cap > off,
        "{cap} scan calls with LOSAT_X_TBNPAIRCAP, {off} without: the array did not get smaller"
    );
    let (report, stderr) = tblastn(query, 1, &[]);
    assert!(
        report == expected,
        "LOSAT_X_TBNSCANRESUME changed the report"
    );
    let on = scan_calls(&stderr);
    // Without the scan on presence bytes (aarch64; x86-64 without AVX2 or POPCNT, where this table
    // is not sparse) the array keeps LOSAT_X_TBNPAIRCAP's size.
    if byte_scans(&stderr).is_some() {
        assert!(
            on > cap,
            "{on} scan calls with LOSAT_X_TBNSCANRESUME, {cap} without: the array did not get \
             smaller"
        );
    }
    for variables in [&[][..], &[RESUME_OFF], &[PAIRCAP_OFF, RESUME_OFF]] {
        let (report, _) = tblastn(query, 4, variables);
        assert!(report == expected, "{variables:?}: four threads");
    }
}
