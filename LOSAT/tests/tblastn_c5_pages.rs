//! EXPERIMENT (LOSAT_X_TBNPAGES): the ring of pages of 32 subjects in which a TBLASTN search keeps
//! its subject plans between query batches (8 MiB of plans, at least 16 pages, or a page for every
//! 32 subjects where the plans are no more than the threads have in flight; `TranslationPages` in
//! `src/algorithm/tblastn/search_seed.rs`) changes no report: the reports equal those of
//! `LOSAT_X_TBNPAGES=0` (the plans kept for the whole search) and the one-thread report, which
//! keeps no plan.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775
//! NCBI translates every subject again in every query batch; a kept plan has the same values.
//! `tests/fasta/PemoMJNVA.faa` is four query batches (as in `tests/tblastn_batch_rule.rs`). The
//! subjects are pieces of `tests/fasta/MelaMJNV.fasta`, as a `-db` made with `losat makeblastdb` or
//! as `-subject`:
//! - 10,000 of 120 bases: more plans than the ring holds, so pages are evicted and made again;
//! - 300 of 600 bases: 10 pages, which the ring keeps whole;
//! - MelaMJNV itself and 600 of 600 bases (a genome of one long sequence and many short ones): each
//!   plan is made once.
//!
//! `LOSAT_X_REACH` shows that a run used the ring (`LOSAT_X_TBNPAGES`) in the store's place
//! (`LOSAT_X_TBNSSIDE`), `LOSAT_X_STATS` how many plans it made.
use std::path::{Path, PathBuf};
use std::process::Command;

/// Pieces of 120 bases whose plans (240 bytes of residues and some 700 of records each) are more
/// than the 8 MiB of the ring.
const SHORT_PIECES: usize = 10_000;

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

fn temp_dir(label: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("tblastn-c5-{label}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// The first `count` pieces of `bases` bases of MelaMJNV, one every `step` bases, as FASTA.
fn pieces(count: usize, bases: usize, step: usize) -> Vec<u8> {
    let text = std::fs::read(fixture("MelaMJNV.fasta")).unwrap();
    let letters: Vec<u8> = text
        .split(|&byte| byte == b'\n')
        .skip(1)
        .flat_map(|line| {
            line.iter()
                .copied()
                .filter(|byte| !byte.is_ascii_whitespace())
        })
        .collect();
    let mut fasta = Vec::new();
    for (index, piece) in letters.windows(bases).step_by(step).take(count).enumerate() {
        fasta.extend_from_slice(format!(">p{index} piece {index}\n").as_bytes());
        fasta.extend_from_slice(piece);
        fasta.push(b'\n');
    }
    let made = fasta.iter().filter(|&&byte| byte == b'>').count();
    assert_eq!(made, count, "MelaMJNV holds the pieces");
    fasta
}

/// `fasta` as the nucleotide database `label` in `dir`.
fn database(dir: &Path, label: &str, fasta: &[u8]) -> PathBuf {
    let input = dir.join(format!("{label}.fna"));
    std::fs::write(&input, fasta).unwrap();
    let name = dir.join(label);
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .arg("makeblastdb")
        .arg("-in")
        .arg(&input)
        .args(["-dbtype", "nucl", "-out"])
        .arg(&name)
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    name
}

/// One TBLASTN run of PemoMJNVA (`-outfmt 6`) against `-db` or `-subject` `target` with the
/// given variables as its only `LOSAT_*` variables (the worker log of a build with the worker
/// probe kept, as in `tests/tblastn_batch_rule.rs`); returns the report.
fn tblastn(
    dir: &Path,
    target: (&str, &Path),
    threads: usize,
    variables: &[(&str, &str)],
) -> Vec<u8> {
    run_tblastn(dir, target, threads, variables).0
}

/// `tblastn`, with the standard error too.
fn run_tblastn(
    dir: &Path,
    target: (&str, &Path),
    threads: usize,
    variables: &[(&str, &str)],
) -> (Vec<u8>, String) {
    const WORKER_LOG: &str = "LOSAT_BLASTX_WORKER_LOG";
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_") && text != WORKER_LOG {
            command.env_remove(name);
        }
    }
    if std::env::var_os(WORKER_LOG).is_none() {
        command.env(WORKER_LOG, dir.join("worker.log"));
    }
    let output = command
        .arg("tblastn")
        .arg("-query")
        .arg(fixture("PemoMJNVA.faa"))
        .arg(target.0)
        .arg(target.1)
        .args(["-outfmt", "6", "-num_threads", &threads.to_string()])
        .envs(variables.iter().copied())
        .output()
        .expect("run LOSAT");
    assert!(
        output.status.success(),
        "{target:?} {threads} {variables:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    (output.stdout, stderr)
}

/// The subject plans a run with `LOSAT_X_STATS` made (its `packed_plans` counter).
fn plans_made(stderr: &str) -> u64 {
    let (_, count) = stderr
        .split_once("packed_plans=")
        .unwrap_or_else(|| panic!("no packed_plans in: {stderr}"));
    count.split_whitespace().next().unwrap().parse().unwrap()
}

/// Whether a run with `LOSAT_X_REACH=<reach>` recorded switch `name` (`LOSAT_X_TBNSSIDE`: the
/// store; `LOSAT_X_TBNPAGES`: the ring).
fn reached(reach: &Path, name: &str) -> bool {
    std::fs::read_dir(reach).unwrap().any(|entry| {
        std::fs::read_to_string(entry.unwrap().path())
            .unwrap()
            .contains(name)
    })
}

/// A new `LOSAT_X_REACH` directory `label` in `dir`, as the variable's value.
fn reach_dir(dir: &Path, label: &str) -> (PathBuf, String) {
    let reach = dir.join(format!("reach-{label}"));
    std::fs::create_dir_all(&reach).unwrap();
    let text = reach.to_str().unwrap().to_owned();
    (reach, text)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775 (above). More plans than
// the ring holds. At 2 and 4 threads batches are searched side by side; with
// `LOSAT_X_TBNKEEPFEW=0` at 16 threads the four batches are searched one after another with the
// plans kept between them, so a later batch finds the first pages gone and makes their plans again.
#[test]
fn reports_with_evicted_plans_of_a_database_are_the_one_thread_report() {
    let dir = temp_dir("db");
    let db = database(&dir, "pieces", &pieces(SHORT_PIECES, 120, 28));
    let target = ("-db", db.as_path());
    let expected = evicted_plans_report(&dir, target);
    assert_eq!(tblastn(&dir, target, 2, &[]), expected, "2 threads");
    let variables = [
        ("LOSAT_X_TBNKEEPFEW", "0"),
        ("LOSAT_X_STATS", "1"),
        ("LOSAT_X_TBNPAGES", "0"),
    ];
    let (report, ring) = run_tblastn(&dir, target, 16, &variables[..2]);
    assert_eq!(report, expected, "LOSAT_X_TBNKEEPFEW=0, 16 threads");
    let (report, whole) = run_tblastn(&dir, target, 16, &variables);
    assert_eq!(report, expected, "the whole store, 16 threads");
    assert_eq!(plans_made(&whole), SHORT_PIECES as u64, "the whole store");
    let made = plans_made(&ring);
    assert!(
        made > SHORT_PIECES as u64,
        "the ring evicts pages: {made} plans made"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775 (above). The same
// subjects as `-subject`.
#[test]
fn reports_with_evicted_plans_of_a_subject_file_are_the_one_thread_report() {
    let dir = temp_dir("subject");
    let fasta = dir.join("pieces.fna");
    std::fs::write(&fasta, pieces(SHORT_PIECES, 120, 28)).unwrap();
    evicted_plans_report(&dir, ("-subject", &fasta));
    let _ = std::fs::remove_dir_all(&dir);
}

/// The one-thread report of `target`, after the checks that a run at 4 threads uses the ring and
/// that it and the run with `LOSAT_X_TBNPAGES=0` give the same report.
fn evicted_plans_report(dir: &Path, target: (&str, &Path)) -> Vec<u8> {
    let expected = tblastn(dir, target, 1, &[]);
    assert!(!expected.is_empty(), "the search must report hits");
    let (reach, reach_text) = reach_dir(dir, "ring");
    let report = tblastn(dir, target, 4, &[("LOSAT_X_REACH", &reach_text)]);
    assert_eq!(report, expected, "{target:?}: 4 threads");
    for name in ["LOSAT_X_TBNSSIDE", "LOSAT_X_TBNPAGES"] {
        assert!(reached(&reach, name), "{target:?}: {name} was reached");
    }
    let report = tblastn(dir, target, 4, &[("LOSAT_X_TBNPAGES", "0")]);
    assert_eq!(
        report, expected,
        "{target:?}: LOSAT_X_TBNPAGES=0, 4 threads"
    );
    expected
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775 (above). Fewer pages
// than the ring holds: it evicts none and keeps what the whole store keeps.
#[test]
fn reports_with_the_kept_plans_of_300_subjects_are_the_one_thread_report() {
    let dir = temp_dir("few");
    let db = database(&dir, "pieces", &pieces(300, 600, 400));
    let target = ("-db", db.as_path());
    let expected = tblastn(&dir, target, 1, &[]);
    assert!(!expected.is_empty(), "the search must report hits");
    let (reach, reach_text) = reach_dir(&dir, "few");
    let report = tblastn(&dir, target, 4, &[("LOSAT_X_REACH", &reach_text)]);
    assert_eq!(report, expected, "4 threads");
    assert!(reached(&reach, "LOSAT_X_TBNPAGES"), "the ring was reached");
    let report = tblastn(&dir, target, 4, &[("LOSAT_X_TBNPAGES", "0")]);
    assert_eq!(report, expected, "LOSAT_X_TBNPAGES=0, 4 threads");
    let _ = std::fs::remove_dir_all(&dir);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775 (above). A genome of one
// long sequence and more than 512 short ones, whose plans are no more than the threads could have
// in flight: the ring has a page for every 32 subjects, so no plan is made again in a later batch
// (4 threads: the four batches side by side; 8 threads: one after another).
#[test]
fn a_long_sequence_with_600_short_ones_is_translated_once_per_search() {
    let dir = temp_dir("genome");
    let mut fasta = std::fs::read(fixture("MelaMJNV.fasta")).unwrap();
    if fasta.last() != Some(&b'\n') {
        fasta.push(b'\n');
    }
    fasta.extend_from_slice(&pieces(600, 600, 400));
    let db = database(&dir, "genome", &fasta);
    let target = ("-db", db.as_path());
    let expected = tblastn(&dir, target, 1, &[]);
    assert!(!expected.is_empty(), "the search must report hits");
    for threads in [4, 8] {
        let stats = ("LOSAT_X_STATS", "1");
        let (report, ring) = run_tblastn(&dir, target, threads, &[stats]);
        assert_eq!(report, expected, "{threads} threads");
        let off = ("LOSAT_X_TBNPAGES", "0");
        let (report, whole) = run_tblastn(&dir, target, threads, &[stats, off]);
        assert_eq!(report, expected, "LOSAT_X_TBNPAGES=0, {threads} threads");
        assert_eq!(plans_made(&whole), 601, "{threads} threads, whole store");
        assert_eq!(plans_made(&ring), 601, "{threads} threads, ring");
    }
    let _ = std::fs::remove_dir_all(&dir);
}
