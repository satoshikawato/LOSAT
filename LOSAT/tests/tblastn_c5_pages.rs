//! PROBE TBN-C5 (line SPD-TBN, scratch branch, no PR): the subject plans a TBLASTN search keeps
//! between query batches (`TranslationPages` in `src/algorithm/tblastn/search_seed.rs`, the form
//! of the build's `LOSAT_TBNC5_BUILD`) change no report.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775
//! NCBI translates every subject again in every query batch; a kept plan has the same values.
//! `tests/fasta/PemoMJNVA.faa` is four query batches (as in `tests/tblastn_batch_rule.rs`); the
//! subjects are 700 pieces of `tests/fasta/MelaMJNV.fasta` (600 bases every 400), more than the
//! 512 subjects of a ring of 16 pages, as a `-db` made with `losat makeblastdb` and as
//! `-subject`. The reports at 2, 4 and 16 threads, with the store (side by side at 2 and 4
//! threads; `LOSAT_X_TBNKEEPFEW=0` one batch after another), must be the one-thread report, which
//! keeps no store; `LOSAT_X_REACH` shows that the store was reached.
use std::path::{Path, PathBuf};
use std::process::Command;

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

/// The 700 pieces of MelaMJNV as FASTA.
fn pieces() -> Vec<u8> {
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
    assert!(
        letters.len() >= 699 * 400 + 600,
        "MelaMJNV holds the pieces"
    );
    let mut fasta = Vec::new();
    for index in 0..700 {
        let start = index * 400;
        fasta.extend_from_slice(format!(">p{index} piece {index}\n").as_bytes());
        fasta.extend_from_slice(&letters[start..start + 600]);
        fasta.push(b'\n');
    }
    fasta
}

/// The pieces as a FASTA file and as a nucleotide database in `dir`.
fn subjects(dir: &Path) -> (PathBuf, PathBuf) {
    let input = dir.join("pieces.fna");
    std::fs::write(&input, pieces()).unwrap();
    let name = dir.join("pieces");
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
    (input, name)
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
    output.stdout
}

/// Whether a run with `LOSAT_X_REACH=<reach>` recorded the store (`LOSAT_X_TBNSSIDE`).
fn store_reached(reach: &Path) -> bool {
    std::fs::read_dir(reach).unwrap().any(|entry| {
        std::fs::read_to_string(entry.unwrap().path())
            .unwrap()
            .contains("LOSAT_X_TBNSSIDE")
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775 (above).
#[test]
fn reports_with_the_kept_plans_of_more_than_512_subjects_are_the_one_thread_report() {
    let dir = temp_dir("db");
    let (fasta, db) = subjects(&dir);
    for target in [("-db", db.as_path()), ("-subject", fasta.as_path())] {
        let expected = tblastn(&dir, target, 1, &[]);
        assert!(
            !expected.is_empty(),
            "{target:?}: the search must report hits"
        );
        let reach = dir.join(format!("reach{}", target.0));
        std::fs::create_dir_all(&reach).unwrap();
        let reach_text = reach.to_str().unwrap().to_owned();
        let report = tblastn(&dir, target, 4, &[("LOSAT_X_REACH", &reach_text)]);
        assert_eq!(report, expected, "{target:?}: 4 threads");
        assert!(store_reached(&reach), "{target:?}: the store was reached");
        if target.0 == "-db" {
            assert_eq!(tblastn(&dir, target, 2, &[]), expected, "2 threads");
            for threads in [4, 16] {
                let report = tblastn(&dir, target, threads, &[("LOSAT_X_TBNKEEPFEW", "0")]);
                assert_eq!(report, expected, "LOSAT_X_TBNKEEPFEW=0, {threads} threads");
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}
