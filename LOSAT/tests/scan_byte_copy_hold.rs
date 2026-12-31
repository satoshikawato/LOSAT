//! The copy stage of the scan on presence bytes that holds its pointers through the block
//! (`LOSAT_X_COPYHOLD`, `src/algorithm/tblastx/x_scan_byte_vector.rs` `copy_block_hold`) on
//! whole searches of tblastn, tblastx and blastx.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127
//! The switch is in the strict set (on unless it is `0`) and acts in the vector forms of the scan,
//! on x86-64 CPUs with AVX2 and POPCNT, on little-endian aarch64 and on wasm32 (tblastn's units,
//! blastx's direct seed loop, and but for aarch64 tblastx's group tables of the full backbone). Its copy gives the pairs, the
//! return value and `s_range` of `=0` on every call (the lib tests
//! `the_copy_stage_equals_ncbis_statements_at_every_exit` and
//! `x_scan_byte_equals_ncbi_scan_on_random_subjects`), so the property under test is that the
//! report and the messages do not depend on it: tblastn, tblastx (the standard code and gencode 4)
//! and blastx (a short query, which the direct loop scans by default, and a long one with
//! `LOSAT_X_BXDIAG=0`, which makes the direct loop scan every subject), at 1 and 2 threads. Where
//! the CPU has the vector forms, the blastx runs and on x86-64 the tblastx runs must have scanned on
//! presence bytes (`LOSAT_X_REACH`), so the held copy ran (on aarch64 the tblastx runs must not); tblastn takes the scan on presence bytes for every
//! table there (`tests/tblastn_scan_byte.rs` `the_held_copy_changes_no_report` counts its calls).
//! On other CPUs both arms run the copy before. That reports equal NCBI's is the business of the
//! programs' fixtures. A build without the `parallel` feature runs the one-thread cases only.
//!
//! The proteins are the first 30 of AP027131 (tblastn's queries) and its first 150 (blastx's
//! subjects); the nucleotide sequences are the first 60,000 bases of AP027133 (tblastn's
//! subject), bases 10,000-30,000 of AP027131 and 20,000-60,000 of AP027133 (tblastx), and bases
//! 4,000-4,300 and the first 30,000 of AP027131 (blastx's queries).

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

const OFF: (&str, &str) = ("LOSAT_X_COPYHOLD", "0");

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// A path in the temporary directory that no other test of this process uses.
fn temp_path(tag: &str) -> PathBuf {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    std::env::temp_dir().join(format!(
        "losat_scan_byte_copy_hold_{}_{}_{tag}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ))
}

/// Records `0..to` of a FASTA file, as text.
fn records(name: &str, to: usize) -> String {
    let text = std::fs::read_to_string(fixture(name)).expect("read fixture");
    let mut out = String::new();
    let mut record = 0;
    for line in text.lines() {
        if line.starts_with('>') {
            record += 1;
        }
        if record <= to {
            out.push_str(line);
            out.push('\n');
        }
    }
    assert!(record >= to, "{name} has fewer than {to} records");
    out
}

/// Letters `from..to` of a one-record FASTA file, as a record of 60 letters per line.
fn piece(name: &str, from: usize, to: usize) -> String {
    let text = std::fs::read_to_string(fixture(name)).expect("read fixture");
    let mut lines = text.lines();
    let title = lines.next().expect("a title line");
    let letters: Vec<u8> = lines
        .flat_map(|line| line.trim().bytes())
        .skip(from)
        .take(to - from)
        .collect();
    assert_eq!(letters.len(), to - from, "{name} is shorter than {to}");
    let mut out = format!("{title} {from}-{to}\n");
    for chunk in letters.chunks(60) {
        out.push_str(std::str::from_utf8(chunk).unwrap());
        out.push('\n');
    }
    out
}

/// The inputs of the searches, removed when dropped.
struct Inputs {
    dir: PathBuf,
    /// tblastn's queries and blastx's subjects.
    queries: PathBuf,
    subjects: PathBuf,
    /// tblastn's subject.
    subject_genome: PathBuf,
    /// tblastx's query and subject.
    tblastx_query: PathBuf,
    tblastx_subject: PathBuf,
    /// blastx's queries.
    short: PathBuf,
    long: PathBuf,
}

impl Inputs {
    fn new() -> Self {
        let dir = temp_path("inputs");
        std::fs::create_dir_all(&dir).unwrap();
        let write = |name: &str, text: String| {
            let path = dir.join(name);
            std::fs::write(&path, text).unwrap();
            path
        };
        Inputs {
            queries: write("queries.faa", records("AP027131.faa", 30)),
            subjects: write("subjects.faa", records("AP027131.faa", 150)),
            subject_genome: write("subject_genome.fna", piece("AP027133.fasta", 0, 60_000)),
            tblastx_query: write("tblastx_query.fna", piece("AP027131.fasta", 10_000, 30_000)),
            tblastx_subject: write(
                "tblastx_subject.fna",
                piece("AP027133.fasta", 20_000, 60_000),
            ),
            short: write("short.fna", piece("AP027131.fasta", 4_000, 4_300)),
            long: write("long.fna", piece("AP027131.fasta", 0, 30_000)),
            dir,
        }
    }
}

impl Drop for Inputs {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// The binary with `env` as its only variables that choose a code path. `LOSAT_BLASTX_WORKER_LOG`
/// names `worker_log`, in a directory the caller removes: a binary built with the
/// `blastx-worker-probe` feature (`cargo test --all-features`, as in CI) needs that file name as
/// soon as a search has more than one thread, and it selects nothing.
fn losat(env: &[(&str, &str)], worker_log: &Path) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if text.starts_with("LOSAT_")
            || matches!(
                text.as_ref(),
                "BATCH_SIZE" | "CHUNK_SIZE" | "OVERLAP_CHUNK_SIZE" | "RAYON_NUM_THREADS"
            )
        {
            command.env_remove(name);
        }
    }
    command
        .env("LOSAT_BLASTX_WORKER_LOG", worker_log)
        .envs(env.iter().copied());
    command
}

struct Run {
    stdout: Vec<u8>,
    stderr: String,
    code: Option<i32>,
    /// Whether the run recorded the new side of `switch` (`LOSAT_X_REACH`).
    reached: bool,
}

/// `program` with `args` and `env`, `LOSAT_X_REACH` set to a directory of its own (read for the
/// new side of `switch`; the worker log is in a directory of its own too; both removed here).
fn run(program: &str, args: &[&str], env: &[(&str, &str)], switch: &str) -> Run {
    let worker_log = temp_path("worker");
    std::fs::create_dir_all(&worker_log).unwrap();
    let reach = temp_path("reach");
    std::fs::create_dir_all(&reach).unwrap();
    let output = losat(env, &worker_log.join("worker.log"))
        .env("LOSAT_X_REACH", &reach)
        .arg(program)
        .args(args)
        .output()
        .expect("run LOSAT");
    let mut reached = false;
    for file in std::fs::read_dir(&reach).expect("the reach directory") {
        let text = std::fs::read_to_string(file.unwrap().path()).unwrap();
        for row in text.lines().skip(1) {
            let f: Vec<&str> = row.split('\t').collect();
            reached |= f[0] == switch && f[1] == "1";
        }
    }
    let _ = std::fs::remove_dir_all(&worker_log);
    let _ = std::fs::remove_dir_all(&reach);
    Run {
        stdout: output.stdout,
        stderr: String::from_utf8_lossy(&output.stderr).into_owned(),
        code: output.status.code(),
        reached,
    }
}

/// Whether the CPU has the vector forms of the scan: AVX2 and POPCNT on x86-64, NEON (always there)
/// on little-endian aarch64 (the crate's `vector_detected`).
fn vector_forms() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("popcnt")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        cfg!(all(target_arch = "aarch64", target_endian = "little"))
    }
}

/// Default and `=0` give the same report and messages for tblastn, tblastx and blastx, at 1 and 2
/// threads.
#[test]
fn reports_do_not_depend_on_the_held_copy() {
    let inputs = Inputs::new();
    let path = |p: &PathBuf| p.to_str().unwrap().to_owned();
    let (queries, subjects) = (path(&inputs.queries), path(&inputs.subjects));
    let subject_genome = path(&inputs.subject_genome);
    let (tblastx_query, tblastx_subject) =
        (path(&inputs.tblastx_query), path(&inputs.tblastx_subject));
    let (short, long) = (path(&inputs.short), path(&inputs.long));
    // (program, arguments, variables of both arms, the switch whose new side shows the scan on
    // presence bytes ran: none for tblastn, whose switch records no side).
    let cases: Vec<(&str, Vec<&str>, Vec<(&str, &str)>, Option<&str>)> = vec![
        (
            "tblastn",
            vec!["-query", &queries, "-subject", &subject_genome],
            vec![],
            None,
        ),
        (
            "tblastx",
            vec!["-query", &tblastx_query, "-subject", &tblastx_subject],
            vec![],
            Some("LOSAT_X_TBXSCANBYTE"),
        ),
        (
            "tblastx",
            vec![
                "-query",
                &tblastx_query,
                "-subject",
                &tblastx_subject,
                "-query_gencode",
                "4",
                "-db_gencode",
                "4",
            ],
            vec![],
            Some("LOSAT_X_TBXSCANBYTE"),
        ),
        (
            "blastx",
            vec!["-query", &short, "-subject", &subjects],
            vec![],
            Some("LOSAT_X_BXSCANBYTE"),
        ),
        (
            "blastx",
            vec!["-query", &long, "-subject", &subjects],
            vec![("LOSAT_X_BXDIAG", "0")],
            Some("LOSAT_X_BXSCANBYTE"),
        ),
    ];
    for (program, case_args, env, switch) in &cases {
        for threads in ["1", "2"] {
            // A build without the `parallel` feature refuses two threads.
            if threads == "2" && !cfg!(feature = "parallel") {
                continue;
            }
            let case = format!("{program} {} {env:?} n{threads}", case_args.join(" "));
            let mut args = case_args.clone();
            args.extend(["-outfmt", "6", "-evalue", "10", "-num_threads", threads]);
            let side = switch.unwrap_or("");
            let on = run(program, &args, env, side);
            assert_eq!(on.code, Some(0), "{case}: {}", on.stderr);
            assert!(!on.stdout.is_empty(), "{case}: no hits");
            if switch.is_some() && vector_forms() {
                // tblastx's tables of the full backbone keep NCBI's loop on aarch64.
                let taken = *program != "tblastx" || cfg!(target_arch = "x86_64");
                assert_eq!(on.reached, taken, "{case}: the scan on presence bytes ran");
            }
            let mut env_off = env.clone();
            env_off.push(OFF);
            let off = run(program, &args, &env_off, side);
            assert_eq!(off.code, Some(0), "{case} off: {}", off.stderr);
            assert!(off.stdout == on.stdout, "{case} off: report differs");
            assert_eq!(off.stderr, on.stderr, "{case} off: messages");
        }
    }
}
