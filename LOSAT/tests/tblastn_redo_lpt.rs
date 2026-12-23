//! The composition-based redo of tblastn taken match by match, largest first
//! (`LOSAT_X_TBNREDOLPT`, `src/algorithm/tblastn/stage_d_pipeline.rs`, `x_redo_lpt`) on whole
//! searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): on unless it is `0`. It acts wherever
//! the redo runs on the search pool (`parallel_redo` in `stage_d_pipeline.rs`: two or more threads,
//! any number, and two or more (query, subject) matches, except the Smith-Waterman redo of e-value
//! mode, which reads the heaps), on every chunk, also one with fewer than two matches to redo
//! (before #2083 such a chunk took the `par_iter` that `=0` runs); at one thread the redo stays on
//! the calling thread (the pool's own condition, not the switch's). At two threads or more the
//! default runs show that the redo ran on the pool: the `kappa_redo` stage line that
//! `LOSAT_WASI_THREADS_DEBUG` writes for each query batch says `parallel_selected=true`.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3448-3451
//! The order changes only which thread redoes which match, and when (the unit tests of
//! `stage_d_pipeline.rs` compare the scope with the `par_iter` path in one process); either way
//! the matches are applied in list order. So the property under test is that the report depends
//! neither on the switch nor on the thread count; that reports equal NCBI's is the business of the
//! fixture comparisons. Two inputs:
//! - the first 40 proteins of AvCLPV against its genome cut into 42 pieces of 10 kb: two query
//!   batches of 429 and 415 matches, more than one chunk holds at 2 threads (64) and at 4 (128),
//!   every chunk with matches to redo;
//! - its proteins 2 and 21 against the genome cut into 416 pieces of 1 kb with
//!   `-max_target_seqs 2`: 146 matches; once both heaps are full, early termination leaves
//!   matches out before their chunk starts (at 2 threads 8 of the second chunk's 64 are redone,
//!   by the new path with the others' slots empty, and none of the third chunk's 18, which the new
//!   path takes with no task; at 4 threads none of the second chunk's 18).

use std::path::{Path, PathBuf};
use std::process::Command;

const OFF: (&str, &str) = ("LOSAT_X_TBNREDOLPT", "0");
/// The stage lines on standard error (`utils/threading.rs`, `report_stage`); they change no report.
const DEBUG: (&str, &str) = ("LOSAT_WASI_THREADS_DEBUG", "1");

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// The binary with the given variables as its only `LOSAT_*` variables that choose a code path.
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
    command.envs(switches.iter().copied());
    command
}

/// The query file (the records of AvCLPV.faa at `proteins`, 0-based) and the subject file (the
/// AvCLPV genome in pieces of `piece` bases), in a directory of the test's own.
struct Inputs {
    dir: PathBuf,
    query: PathBuf,
    subject: PathBuf,
}

impl Inputs {
    fn new(test: &str, proteins: &[usize], piece: usize) -> Self {
        let dir = std::env::temp_dir().join(format!(
            "losat-tblastn-redo-lpt-{test}-{}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let query = dir.join("q.faa");
        let text = std::fs::read_to_string(fasta("AvCLPV.faa")).unwrap();
        let starts: Vec<usize> = text.match_indices('>').map(|(at, _)| at).collect();
        let record = |index: usize| {
            &text[starts[index]..starts.get(index + 1).copied().unwrap_or(text.len())]
        };
        let picked: String = proteins.iter().map(|&index| record(index)).collect();
        std::fs::write(&query, picked).unwrap();
        let subject = dir.join("pieces.fna");
        let genome = std::fs::read_to_string(fasta("AvCLPV.fasta")).unwrap();
        let bases: String = genome
            .lines()
            .skip(1)
            .flat_map(|line| line.trim().chars())
            .collect();
        let pieces: String = bases
            .as_bytes()
            .chunks(piece)
            .enumerate()
            .map(|(index, piece)| format!(">p{index}\n{}\n", std::str::from_utf8(piece).unwrap()))
            .collect();
        std::fs::write(&subject, pieces).unwrap();
        Self {
            dir,
            query,
            subject,
        }
    }

    /// One tblastn search on standard output (`-outfmt 6`) keeping `targets` subjects per query;
    /// returns the report and standard error.
    fn tblastn(&self, targets: u32, threads: u32, switches: &[(&str, &str)]) -> (Vec<u8>, Vec<u8>) {
        let output = losat(switches)
            .arg("tblastn")
            .arg("-query")
            .arg(&self.query)
            .arg("-subject")
            .arg(&self.subject)
            .args(["-max_target_seqs", &targets.to_string()])
            .args(["-outfmt", "6"])
            .args(["-num_threads", &threads.to_string()])
            .output()
            .expect("run LOSAT");
        assert!(
            output.status.success(),
            "targets {targets} {switches:?} threads {threads}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        (output.stdout, output.stderr)
    }
}

/// Whether the composition-based redo of each query batch ran on the search pool: the
/// `parallel_selected` field of each `kappa_redo` stage line of `stderr` (under `DEBUG`).
fn redo_on_the_pool(stderr: &[u8]) -> Vec<bool> {
    String::from_utf8_lossy(stderr)
        .lines()
        .filter(|line| line.starts_with("[losat-thread-stage] program=tblastn stage=kappa_redo "))
        .map(|line| line.contains(" parallel_selected=true "))
        .collect()
}

/// The default run at `threads` threads (two or more): its report, after it checked that every
/// query batch's redo ran on the search pool, where the new path acts.
fn on_the_pool(inputs: &Inputs, targets: u32, threads: u32) -> Vec<u8> {
    let (report, stderr) = inputs.tblastn(targets, threads, &[DEBUG]);
    let pool = redo_on_the_pool(&stderr);
    assert!(
        !pool.is_empty() && pool.iter().all(|&on| on),
        "targets {targets} threads {threads}: the redo of each batch on the pool {pool:?}"
    );
    report
}

impl Drop for Inputs {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// At 2, 4 and 17 threads the redo takes the new path (each batch's redo on the pool), at 1
/// thread the calling thread redoes the matches; every report is the one-thread report of `=0`.
#[test]
fn the_redo_largest_first_gives_the_same_report() {
    let proteins: Vec<usize> = (0..40).collect();
    let inputs = Inputs::new("same", &proteins, 10_000);
    for targets in [500, 1] {
        let (reference, _) = inputs.tblastn(targets, 1, &[OFF]);
        assert!(!reference.is_empty(), "targets {targets}: no hits");
        for threads in [1, 2, 4, 17] {
            let (off, _) = inputs.tblastn(targets, threads, &[OFF]);
            assert_eq!(
                off, reference,
                "targets {targets} threads {threads}: =0 against one thread"
            );
            let report = if threads > 1 {
                on_the_pool(&inputs, targets, threads)
            } else {
                inputs.tblastn(targets, threads, &[]).0
            };
            assert_eq!(
                report, reference,
                "targets {targets} threads {threads}: against =0"
            );
        }
    }
}

/// With matches that early termination leaves out before their chunk starts, the new path runs
/// with empty slots, and a chunk with none left to redo runs it with no task (the side `=0` took
/// before #2083 also in the default; at 2 and 4 threads the redo runs on the pool); every report
/// is the one-thread report of `=0`.
#[test]
fn matches_left_out_before_their_chunk_give_the_same_report() {
    let inputs = Inputs::new("ended", &[1, 20], 1_000);
    let (reference, _) = inputs.tblastn(2, 1, &[OFF]);
    assert!(!reference.is_empty(), "no hits");
    for threads in [1, 2, 4] {
        let (off, _) = inputs.tblastn(2, threads, &[OFF]);
        assert_eq!(off, reference, "threads {threads}: =0 against one thread");
        let report = if threads > 1 {
            on_the_pool(&inputs, 2, threads)
        } else {
            inputs.tblastn(2, threads, &[]).0
        };
        assert_eq!(report, reference, "threads {threads}: against =0");
    }
}
