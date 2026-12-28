//! Which query batches TBLASTX searches on its unit path (`decide` in
//! `src/algorithm/tblastx/x_pair_par.rs`): every batch, whatever its length, the thread count, the
//! lookup threshold, the matrix and the subjects, except those of a gate or a guard. The gates
//! keep the reference frame loop for the diagnostics, for `-window_size 0`, for `-lcase_masking`
//! with a lower-case subject, for a masked `-db` (`-db_soft_mask`, `-db_hard_mask`), for the two
//! scan-chunk variables (`LOSAT_TBLASTX_PARALLEL_CHUNKS` at two or more threads) and for threaded
//! Wasm with a subject of more than one chunk.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:500-505
//! Both paths give NCBI's list of each subject (module doc of x_pair_par.rs), so a report may not
//! depend on the path. The tests compare the default's reports with those of the reference frame
//! loop (`LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS=1`, a gate) and read `[X_STATS] PAIRPAR ... units=` and
//! `fallback_gate=` to see which path ran. That reports equal NCBI's is the business of the TBLASTX
//! fixtures.

use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::TempPath;

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// The binary with no `LOSAT_*` variable that chooses a code path, then `switches`.
/// `LOSAT_BLASTX_WORKER_LOG` stays: a binary built with the `blastx-worker-probe` feature
/// (`cargo test --all-features`, as in CI) needs that file name as soon as a search has more than
/// one thread, and it selects nothing.
fn losat(switches: &[(&str, &str)]) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    for (name, value) in switches {
        command.env(name, value);
    }
    command
}

/// A directory of the test's own, removed with what is in it when the value is dropped.
fn temp_dir(tag: &str) -> TempPath {
    let dir = std::env::temp_dir().join(format!(
        "losat-tblastx-unit-gate-{tag}-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    TempPath::new(dir)
}

fn letters(name: &str) -> Vec<u8> {
    std::fs::read_to_string(fasta(name))
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.trim().bytes())
        .collect()
}

fn record(defline: &str, letters: &[u8]) -> String {
    let mut text = format!(">{defline}\n");
    for line in letters.chunks(70) {
        text.push_str(std::str::from_utf8(line).unwrap());
        text.push('\n');
    }
    text
}

/// A file of one record, the first `length` bases of `name`.
fn query(dir: &Path, name: &str, length: usize) -> PathBuf {
    let file = dir.join(format!("q{length}.fna"));
    std::fs::write(&file, record("q", &letters(name)[..length])).unwrap();
    file
}

/// 40 pieces of 1,500 bases of the MelaMJNV and PemoMJNVA genomes (many short subjects).
fn pieces(dir: &Path) -> PathBuf {
    let mela = letters("MelaMJNV.fasta");
    let pemo = letters("PemoMJNVA.fasta");
    let mut set = String::new();
    for piece in 0..40 {
        let source = if piece % 2 == 0 { &mela } else { &pemo };
        let start = (piece * 7_919) % (source.len() - 1_500);
        set += &record(&format!("piece{piece}"), &source[start..start + 1_500]);
    }
    let file = dir.join("pieces.fna");
    std::fs::write(&file, set).unwrap();
    file
}

/// The report (`-outfmt 6`) and the counters of `[X_STATS] PAIRPAR`: (units, fallback_gate).
fn tblastx(
    query: &Path,
    subject: &Path,
    threads: u32,
    extra: &[&str],
    switches: &[(&str, &str)],
) -> (Vec<u8>, u64, u64) {
    let mut all = vec![("LOSAT_X_STATS", "1")];
    all.extend_from_slice(switches);
    let output = losat(&all)
        .arg("tblastx")
        .arg("-query")
        .arg(query)
        .arg("-subject")
        .arg(subject)
        .args(["-outfmt", "6", "-num_threads", &threads.to_string()])
        .args(extra)
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "{switches:?} threads {threads}: {stderr}"
    );
    let line = stderr
        .lines()
        .find(|line| line.starts_with("[X_STATS] PAIRPAR "))
        .unwrap_or_else(|| panic!("no PAIRPAR counters:\n{stderr}"));
    let field = |name: &str| -> u64 {
        line.split_whitespace()
            .find_map(|word| word.strip_prefix(name))
            .unwrap_or_else(|| panic!("no {name} in {line}"))
            .parse()
            .unwrap()
    };
    (output.stdout, field("units="), field("fallback_gate="))
}

/// The reference frame loop, for every batch.
const REFERENCE: (&str, &str) = ("LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS", "1");

/// The report (`-outfmt 6`) of the default, without a diagnostics variable: LOSAT_X_STATS clears the
/// units' diagonal table before every unit, the default keeps it (`XScratch::table`).
fn plain(query: &Path, subject: &Path, threads: u32, extra: &[&str]) -> Vec<u8> {
    let output = losat(&[])
        .arg("tblastx")
        .arg("-query")
        .arg(query)
        .arg("-subject")
        .arg(subject)
        .args(["-outfmt", "6", "-num_threads", &threads.to_string()])
        .args(extra)
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "threads {threads}: {stderr}");
    output.stdout
}

/// The default's report at each of `threads` is the reference frame loop's, with and without
/// LOSAT_X_STATS, and its units ran. Returns the report.
fn units_give_the_reference_report(
    query: &Path,
    subject: &Path,
    threads: &[u32],
    extra: &[&str],
) -> Vec<u8> {
    let (reference, units, gate) = tblastx(query, subject, 1, extra, &[REFERENCE]);
    assert_eq!((units, gate), (0, 1), "the reference frame loop");
    for &threads in threads {
        let what = format!("{} {extra:?} threads {threads}", query.display());
        let (report, units, gate) = tblastx(query, subject, threads, extra, &[]);
        assert!(report == reference, "{what}: the report differs");
        assert!(units > 0, "{what}: no unit ran");
        assert_eq!(gate, 0, "{what}");
        let report = plain(query, subject, threads, extra);
        assert!(report == reference, "{what}: the plain report differs");
    }
    reference
}

// Short queries (600 and 2,000 letters) against many short subjects and against one genome, at the
// default threshold, below it, and with another matrix.
#[test]
fn a_short_query_takes_the_units() {
    let dir = temp_dir("short");
    let set = pieces(&dir);
    let genome = fasta("PemoMJNVA.fasta");
    for length in [300, 1_000] {
        let q = query(&dir, "MelaMJNV.fasta", length);
        for extra in [&[][..], &["-threshold", "11"], &["-matrix", "BLOSUM45"]] {
            for subject in [&set, &genome] {
                let report = units_give_the_reference_report(&q, subject, &[1, 2, 8], extra);
                assert!(!report.is_empty(), "{length} {extra:?}: no hits");
            }
        }
    }
}

// Queries of 6 kb (12,000 letters) and of 70 kb (a reference table of 2^18 cells).
#[test]
fn a_longer_query_takes_the_units() {
    let dir = temp_dir("longer");
    let set = pieces(&dir);
    let q = query(&dir, "MjeNMV.fasta", 6_000);
    for subject in [&set, &fasta("PemoMJNVA.fasta")] {
        let report = units_give_the_reference_report(&q, subject, &[1, 2, 4], &[]);
        assert!(!report.is_empty());
    }
    let q = query(&dir, "MelaMJNV.fasta", 70_000);
    assert!(!units_give_the_reference_report(&q, &set, &[1], &[]).is_empty());
}

// Batches with little or nothing to search: a query with no word of three codons, one of N alone,
// each by itself and before a query with hits, and a subject too short to search. The exit code
// and the report are those of the reference frame loop.
#[test]
fn a_batch_with_nothing_to_search_ends_as_on_the_reference_loop() {
    let dir = temp_dir("nothing");
    let hits = letters("MelaMJNV.fasta")[..300].to_vec();
    let long = record("hits", &hits);
    let set = pieces(&dir);
    let tiny = dir.join("tiny.fna");
    std::fs::write(&tiny, ">tiny\nACGTACG\n").unwrap();
    let run = |q: &Path, s: &Path, threads: &str, switches: &[(&str, &str)]| {
        let output = losat(switches)
            .arg("tblastx")
            .arg("-query")
            .arg(q)
            .arg("-subject")
            .arg(s)
            .args(["-outfmt", "7", "-num_threads", threads])
            .output()
            .expect("run LOSAT");
        (output.status.code(), output.stdout, output.stderr)
    };
    let q = dir.join("q.fna");
    for head in ["ACGTACG", "AC", &"N".repeat(200), &"N".repeat(5)] {
        for tail in ["", &long] {
            std::fs::write(&q, format!(">head\n{head}\n{tail}")).unwrap();
            if !tail.is_empty() {
                // The units take the batch, not the frame loop.
                let (_, units, gate) = tblastx(&q, &set, 1, &[], &[]);
                assert_eq!((units > 0, gate), (true, 0), "{} letters", head.len());
            }
            for subject in [&set, &tiny] {
                let reference = run(&q, subject, "1", &[REFERENCE]);
                for threads in ["1", "2", "8"] {
                    assert!(
                        run(&q, subject, threads, &[]) == reference,
                        "{} letters {:.1}, {} more, {}, threads {threads}",
                        head.len(),
                        head,
                        tail.len(),
                        subject.display()
                    );
                }
            }
        }
    }
}

// Two of the gates: the one-hit word finder and a subject with lower-case masking run in the
// reference frame loop.
#[test]
fn the_gates_keep_the_reference_loop() {
    let dir = temp_dir("gates");
    let q = query(&dir, "MelaMJNV.fasta", 1_000);
    let subject = dir.join("lower.fna");
    let mut bases = letters("MelaMJNV.fasta")[..3_000].to_vec();
    bases[1_200..1_500].make_ascii_lowercase();
    std::fs::write(&subject, record("lower", &bases)).unwrap();
    for extra in [&["-window_size", "0"][..], &["-lcase_masking"]] {
        for threads in [1, 4] {
            let (report, units, gate) = tblastx(&q, &subject, threads, extra, &[]);
            assert!(!report.is_empty(), "{extra:?} threads {threads}: no hits");
            assert_eq!((units, gate), (0, 1), "{extra:?} threads {threads}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1434-1443
// A database whose alias file says LENGTH 0 has the word cutoffs of each subject. The rows
// db.cnt.l0txr.tx and .tx.e1 of the database manifest hold NCBI's reports, which the units give
// now; the two-hit word finder of the frame loop reads the same cutoffs.
#[test]
fn the_frame_loop_reads_each_subjects_cutoffs() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let run = |evalue: &str, switches: &[(&str, &str)]| {
        let output = losat(&[&[("LOSAT_X_STATS", "1")], switches].concat())
            .arg("tblastx")
            .arg("-query")
            .arg(tests.join("taxfilter/q.fna"))
            .arg("-db")
            .arg(tests.join("dbcounts/l0txr"))
            .args(["-evalue", evalue, "-num_threads", "1"])
            .args(["-outfmt", "6 std score"])
            .output()
            .expect("run LOSAT");
        let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
        assert!(output.status.success(), "{stderr}");
        let line = stderr
            .lines()
            .find(|line| line.starts_with("[X_STATS] PAIRPAR "))
            .unwrap_or_else(|| panic!("no PAIRPAR counters:\n{stderr}"));
        (output.stdout, line.contains(" units=0 "))
    };
    for evalue in ["10", "1"] {
        let (report, frame_loop) = run(evalue, &[]);
        assert!(!report.is_empty() && !frame_loop, "-evalue {evalue}");
        assert_eq!(
            run(evalue, &[REFERENCE]),
            (report, true),
            "-evalue {evalue}"
        );
    }
}
