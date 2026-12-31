//! rpsblast searched in the query blocks of blastp's block search (`LOSAT_X_BPQBLOCK`,
//! `blast_engine.rs` `x_query_block_plan`): the blocks write the report, the files of `-outfmt 13`
//! and `14`, the messages and the exit status of the search of all queries (`LOSAT_X_BPQBLOCK=0`),
//! on a database of one volume and of three. The rows of `tests/db_search_manifest/rpsblast*.tsv`
//! and `tests/fixtures/strategy/cases.tsv` with a `BATCH_SIZE` hold NCBI's bytes of runs of several
//! batches (`export_search_strategy.rs` checks the latter in blocks and without).

use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::Command;

mod reach_support;
mod temp_support;
use temp_support::{empty_home, unique_dir, worker_log_if_unset, TempPath};

const SWITCH: &str = "LOSAT_X_BPQBLOCK";

fn tests() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests")
}

/// A directory with the databases `rps_mini` (one volume) and `rps_mini3v` (three volumes with one
/// profile each), inflated from `tests/db_search/rps`.
fn databases(label: &str) -> TempPath {
    let dir = unique_dir(label);
    let rps = tests().join("db_search/rps");
    for entry in std::fs::read_dir(&rps).unwrap() {
        let file = entry.unwrap().file_name().into_string().unwrap();
        let Some(plain) = file.strip_suffix(".gz") else {
            continue;
        };
        if plain.starts_with("rps_mini.") || plain.starts_with("rps_mini3v.") {
            let mut bytes = Vec::new();
            flate2::read::GzDecoder::new(std::fs::File::open(rps.join(&file)).unwrap())
                .read_to_end(&mut bytes)
                .unwrap();
            std::fs::write(dir.join(plain), bytes).unwrap();
        }
    }
    dir
}

#[derive(Debug, PartialEq)]
struct Run {
    code: Option<i32>,
    stdout: Vec<u8>,
    /// Without the `[TIMING]` lines.
    stderr: String,
    /// The files that the run wrote into its own directory.
    files: BTreeMap<String, Vec<u8>>,
}

/// `losat rpsblast -db <db> -query <query> <args>` with the database of `dir`, in an empty
/// directory of its own, and the number of its searches (the block search makes one per block).
/// `LOSAT_*`, `NCBI_*` and batch variables come from `vars` alone.
fn rpsblast(
    dir: &Path,
    db: &str,
    query: &Path,
    args: &[&str],
    vars: &[(&str, &str)],
) -> (Run, usize) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && text != "LOSAT_BLASTX_WORKER_LOG")
            || text.starts_with("NCBI")
            || matches!(text.as_ref(), "BATCH_SIZE" | "ARCHIVE_FORMAT")
        {
            command.env_remove(&name);
        }
    }
    let cwd = unique_dir("rps_query_blocks_run");
    empty_home(&mut command, dir);
    let _log = worker_log_if_unset(&mut command, "rps_query_blocks");
    let output = command
        .current_dir(&cwd)
        .env("BLASTDB", dir)
        .env("LOSAT_TIMING", "1")
        .envs(vars.iter().copied())
        .args(["rpsblast", "-db", db, "-query"])
        .arg(query)
        .args(args)
        .output()
        .expect("run LOSAT");
    let all = String::from_utf8(output.stderr).unwrap();
    let searches = all
        .lines()
        .filter(|line| line.starts_with("[TIMING] blastp_total:"))
        .count();
    let files = std::fs::read_dir(&cwd)
        .unwrap()
        .map(|entry| {
            let path = entry.unwrap().path();
            let name = path.file_name().unwrap().to_str().unwrap().to_string();
            (name, std::fs::read(&path).unwrap())
        })
        .collect();
    let run = Run {
        code: output.status.code(),
        stdout: output.stdout,
        stderr: all
            .split_inclusive('\n')
            .filter(|line| !line.starts_with("[TIMING]"))
            .collect(),
        files,
    };
    (run, searches)
}

/// Asserts that `run` gave what `reference` gave, naming the part that differs.
fn assert_same(run: &Run, reference: &Run, what: &str) {
    assert_eq!(run.code, reference.code, "{what}: {}", run.stderr);
    assert_eq!(run.stderr, reference.stderr, "{what}: standard error");
    assert!(run.stdout == reference.stdout, "{what}: standard output");
    let names = |run: &Run| run.files.keys().cloned().collect::<Vec<_>>();
    assert_eq!(names(run), names(reference), "{what}: the files written");
    for (name, bytes) in &run.files {
        assert!(*bytes == reference.files[name], "{what}: file {name}");
    }
}

// Every report format that the block search writes, on both databases, each at every thread count
// over the formats, in blocks of one query batch. The queries are q40.faa's (33, with hits in each
// volume and without hits) and xoj.faa's (one of X alone, one with O and J, which post warnings), in
// batches that hold several queries (3000), or one query, X alone in its own batch (1). It fails
// where a block loses or repeats a prolog, an epilog, a count, an ordinal ID, a warning or a side
// file, merges the volumes' lists over other queries than a batch's, or takes another batch's Karlin
// block; and where rpsblast does not take the block search (`sides`, `searches`).
#[test]
fn rpsblast_blocks_write_the_reports_of_the_search_of_all_queries() {
    let dir = databases("rps_query_blocks_reports");
    let query = dir.join("queries.faa");
    let text = ["xoj.faa", "q40.faa"]
        .map(|file| std::fs::read_to_string(tests().join("fasta/rps").join(file)).unwrap())
        .concat();
    std::fs::write(&query, text).unwrap();
    let formats: [&[&str]; 11] = [
        &["-outfmt", "0"],
        &["-outfmt", "5"],
        &["-outfmt", "6", "-max_target_seqs", "1"],
        &["-outfmt", "7"],
        &["-outfmt", "11"],
        &["-outfmt", "13", "-out", "r"],
        &["-outfmt", "14", "-out", "r"],
        &["-outfmt", "15"],
        &["-outfmt", "16"],
        &["-outfmt", "0", "-comp_based_stats", "0", "-max_hsps", "1"],
        &["-outfmt", "7", "-comp_based_stats", "0", "-seg", "yes"],
    ];
    for (d, db) in ["rps_mini", "rps_mini3v"].into_iter().enumerate() {
        for (f, format) in formats.into_iter().enumerate() {
            let threads = ["0", "1", "4"][(d + f) % 3];
            let batch = ("BATCH_SIZE", ["3000", "1"][(d + f) % 2]);
            let args = [format, &["-num_threads", threads]].concat();
            let what = format!("{db} {args:?} {batch:?}");
            let (reference, one) = rpsblast(&dir, db, &query, &args, &[batch, (SWITCH, "0")]);
            assert_eq!(reference.code, Some(0), "{what}: {}", reference.stderr);
            assert!(
                reference.stdout.len() + reference.files.values().map(Vec::len).sum::<usize>()
                    > 1000,
                "{what}: a report"
            );
            assert_eq!(one, 1, "{what}: searches with the switch off");
            let reach = reach_support::Reach::new("rps_query_blocks");
            let vars = [batch, (SWITCH, "1"), reach.var()];
            let (run, blocks) = rpsblast(&dir, db, &query, &args, &vars);
            assert_same(&run, &reference, &what);
            assert_eq!(reach.sides(SWITCH), (true, false), "{what}");
            assert!(blocks >= 3, "{what}: {blocks} blocks");
        }
    }
}

// The size of a block without a number in the variable: four query batches for each thread. Twelve
// queries of one length in batches of that length are three blocks at one thread, two at two and
// one search at three. It fails with blastp's 50,000 letters (one block at any count here) and with
// a size that leaves out the batch size or the threads.
#[test]
fn a_block_holds_four_query_batches_for_each_thread() {
    let dir = databases("rps_query_blocks_size");
    let query = dir.join("queries.faa");
    let text = std::fs::read_to_string(tests().join("fasta/rps/q40.faa")).unwrap();
    let letters: String = text
        .lines()
        .skip(1)
        .take_while(|line| !line.starts_with('>'))
        .collect();
    let fasta: String = (0..12).map(|n| format!(">q{n}\n{letters}\n")).collect();
    std::fs::write(&query, fasta).unwrap();
    let batch = letters.len().to_string();
    let batch = ("BATCH_SIZE", batch.as_str());
    for (threads, blocks) in [("1", 3), ("2", 2), ("3", 1)] {
        let args = ["-outfmt", "7", "-num_threads", threads];
        let (reference, _) = rpsblast(&dir, "rps_mini", &query, &args, &[batch, (SWITCH, "0")]);
        let (run, searches) = rpsblast(&dir, "rps_mini", &query, &args, &[batch]);
        assert_eq!(run.code, Some(0), "{threads} threads: {}", run.stderr);
        assert_same(&run, &reference, &format!("{threads} threads"));
        assert_eq!(searches, blocks, "{threads} threads: blocks");
    }
}
