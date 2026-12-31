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
/// directory of its own, and the number of its searches that wrote their report to its end (the block
/// search makes one search per block).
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

/// Runs a LOSAT tool that makes or reads a database, which must succeed; its standard output.
fn tool(dir: &Path, args: &[&str]) -> String {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    empty_home(&mut command, dir);
    let output = command
        .current_dir(dir)
        .env_remove("BLASTDB")
        .args(args)
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{args:?}: {stderr}");
    String::from_utf8(output.stdout).unwrap()
}

/// `rps_mini` of `dir` as the database `name`, with the titles `titles` in place of its profiles'
/// definition lines: the database that `makeblastdb` makes of the profiles' sequences, with the
/// profile files of `rps_mini`.
fn retitled(dir: &Path, name: &str, titles: [&str; 3]) {
    let args = [
        "blastdbcmd",
        "-db",
        "rps_mini",
        "-entry",
        "all",
        "-outfmt",
        "%s",
    ];
    let sequences = tool(dir, &args);
    assert_eq!(sequences.lines().count(), 3);
    let fasta: String = titles
        .iter()
        .zip(sequences.lines())
        .map(|(title, sequence)| format!(">{title}\n{sequence}\n"))
        .collect();
    std::fs::write(dir.join("profiles.faa"), fasta).unwrap();
    let args = [
        "makeblastdb",
        "-in",
        "profiles.faa",
        "-dbtype",
        "prot",
        "-out",
        name,
    ];
    tool(dir, &args);
    for extension in ["aux", "freq", "loo", "rps"] {
        std::fs::copy(
            dir.join(format!("rps_mini.{extension}")),
            dir.join(format!("{name}.{extension}")),
        )
        .unwrap();
    }
}

// LOSAT's own refusal of a subject that a later block reports (`blast_engine/x_hand_over.rs`): the
// search of all queries runs again and ends the run with its error and exit status, and the reports of
// the blocks before stay in front of the error. The queries are a copy of profile 102, of profile 101
// and of profile 102 again, one batch each.
// - Profile 101 with a title of punctuation, of which outfmt 6 makes no id: the search of all queries
//   refuses before its first byte, the blocks after the first query's rows.
// - Profile 101 with a definition line without a Seq-id (`ln_a.*`, as the manifest's row
//   `db.il.rps.ln.a.q2b.b1.rej.6s`), whose `sallacc` is refused inside its row: both write the rows up
//   to it, once.
// It fails where the hand-over writes the first block's rows twice or loses them, or gives another
// message or status.
#[test]
fn a_subject_refused_in_a_later_block_ends_the_run_after_the_reports_before() {
    let dir = databases("rps_query_blocks_refused");
    let read = |file: &str| std::fs::read_to_string(tests().join("fasta/rps").join(file)).unwrap();
    let query = dir.join("queries.faa");
    let first = dir.join("first.faa");
    let (two, one) = (read("ln2b.faa"), read("ln102.faa"));
    std::fs::write(&query, format!("{two}{one}")).unwrap();
    std::fs::write(&first, one).unwrap();
    retitled(&dir, "punct", [", ,", "p102", "p103"]);
    retitled(&dir, "plain", ["p101", "p102", "p103"]);
    let batch = ("BATCH_SIZE", "1");
    for threads in ["1", "4"] {
        let args = ["-outfmt", "6", "-num_threads", threads];
        let what = format!("a title of punctuation, {threads} threads");
        let rows = |db: &str, query: &Path, block| {
            rpsblast(&dir, db, query, &args, &[batch, (SWITCH, block)])
        };
        let (reference, all) = rows("punct", &query, "0");
        assert_eq!(reference.code, Some(1), "{what}: {}", reference.stderr);
        assert!(reference.stdout.is_empty(), "{what}: the search of all");
        let (run, searches) = rows("punct", &query, "1");
        assert_eq!(run.code, reference.code, "{what}: {}", run.stderr);
        assert_eq!(run.stderr, reference.stderr, "{what}: standard error");
        // A search counts once its report is written: the first block's alone.
        assert_eq!((searches, all), (1, 0), "{what}: searches");
        // The same first query on the database whose titles all make ids.
        let (plain, _) = rows("plain", &first, "0");
        assert!(!plain.stdout.is_empty(), "{what}: {}", plain.stderr);
        assert_eq!(
            String::from_utf8_lossy(&run.stdout),
            String::from_utf8_lossy(&plain.stdout),
            "{what}: the rows of the block before"
        );
    }

    for extension in ["phr", "pin"] {
        let mut bytes = Vec::new();
        let file = tests().join(format!("db_search/rps/ln_a.{extension}.gz"));
        flate2::read::GzDecoder::new(std::fs::File::open(file).unwrap())
            .read_to_end(&mut bytes)
            .unwrap();
        std::fs::write(dir.join(format!("rps_mini.{extension}")), bytes).unwrap();
    }
    for threads in ["1", "4"] {
        let args = ["-outfmt", "6 qseqid sallacc", "-num_threads", threads];
        let what = format!("a line without a Seq-id, {threads} threads");
        let arm = |block| rpsblast(&dir, "rps_mini", &query, &args, &[batch, (SWITCH, block)]);
        let ((reference, all), (run, searches)) = (arm("0"), arm("1"));
        assert_eq!(reference.code, Some(1), "{what}: {}", reference.stderr);
        assert!(!reference.stdout.is_empty(), "{what}: the rows before");
        assert_same(&run, &reference, &what);
        assert_eq!((searches, all), (1, 0), "{what}: searches");
    }
}
