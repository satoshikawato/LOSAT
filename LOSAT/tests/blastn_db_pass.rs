//! `LOSAT_X_BNDBPASS` (`src/algorithm/blastn/blast_engine/db_pass.rs`) on whole searches: BLASTN reads
//! the database once for several query batches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): on unless it is `0`. These tests compare
//! every report, message and exit code with the switch off (each batch reads the database) and on, and
//! read what the passes did from `[X_STATS] BNDBPASS`. The batches are small: `CHUNK_SIZE` gives the
//! largest size of the batch mixer, and `BATCH_SIZE` a fixed one.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-301
//! NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:65-81

use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::{unique_dir, worker_log_if_unset, TempPath};

/// The letters of a query.
const QUERY: usize = 900;
/// The chunk size, which makes 39,000 letters (44 queries) the largest batch of the mixer.
const CHUNK: &str = "40000";

/// Random letters, the same in every run.
struct Letters(u64);

impl Letters {
    fn take(&mut self, length: usize) -> Vec<u8> {
        (0..length)
            .map(|_| {
                self.0 ^= self.0 << 13;
                self.0 ^= self.0 >> 7;
                self.0 ^= self.0 << 17;
                b"ACGT"[(self.0 >> 33) as usize % 4]
            })
            .collect()
    }
}

/// The database and the queries of a test.
struct Input {
    dir: TempPath,
    queries: Vec<(String, Vec<u8>)>,
}

impl Input {
    /// A database of 60 records of 1,500 letters, and `count` queries, each with a piece of 200 letters
    /// of two records where `hits` says so of its number, the second one of the other strand.
    fn new(label: &str, count: usize, hits: impl Fn(usize) -> bool) -> Self {
        Self::with(label, false, count, hits)
    }

    /// `new`, with `one_record` a database of one record, the 60 of `new` one after the other.
    fn with(label: &str, one_record: bool, count: usize, hits: impl Fn(usize) -> bool) -> Self {
        let dir = unique_dir(label);
        let mut letters = Letters(0x9E37_79B9_7F4A_7C15);
        let subjects: Vec<Vec<u8>> = (0..60).map(|_| letters.take(1_500)).collect();
        let records: Vec<_> = if one_record {
            vec![("s0".to_string(), subjects.concat())]
        } else {
            (0..)
                .map(|s| format!("s{s}"))
                .zip(subjects.clone())
                .collect()
        };
        std::fs::write(dir.path().join("db.fa"), fasta(&records)).unwrap();
        make_database(dir.path());
        let queries = (0..count)
            .map(|query| {
                let mut own = letters.take(QUERY);
                if hits(query) {
                    for (at, subject) in [(100, query * 7 % 60), (500, query * 11 % 59)] {
                        let from = query * 13 % 1_200;
                        let piece = &mut own[at..at + 200];
                        piece.copy_from_slice(&subjects[subject][from..from + 200]);
                        if at == 500 {
                            reverse_complement(piece);
                        }
                    }
                }
                (format!("q{query} title {query}"), own)
            })
            .collect();
        Self { dir, queries }
    }

    fn write_queries(&self) {
        std::fs::write(self.dir.path().join("q.fa"), fasta(&self.queries)).unwrap();
    }
}

/// The database `db` of the records of `db.fa` in `dir`.
fn make_database(dir: &Path) {
    let made = Command::new(env!("CARGO_BIN_EXE_losat"))
        .current_dir(dir)
        .args([
            "makeblastdb",
            "-in",
            "db.fa",
            "-dbtype",
            "nucl",
            "-out",
            "db",
        ])
        .output()
        .expect("run LOSAT makeblastdb");
    assert!(made.status.success(), "{made:?}");
}

fn reverse_complement(letters: &mut [u8]) {
    letters.reverse();
    for letter in letters {
        *letter = match *letter {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        };
    }
}

fn fasta(records: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut text = Vec::new();
    for (id, letters) in records {
        text.extend(format!(">{id}\n").bytes());
        text.extend_from_slice(letters);
        text.push(b'\n');
    }
    text
}

/// What a run gave: its exit code, its standard output, its messages without the statistics, and the
/// files it wrote.
#[derive(PartialEq, Eq)]
struct Run {
    code: Option<i32>,
    stdout: Vec<u8>,
    messages: String,
    files: Vec<(PathBuf, Vec<u8>)>,
}

/// What the passes of a run did.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Passes {
    passes: u64,
    guesses: u64,
    taken: u64,
    refused: u64,
    dropped: u64,
}

impl Passes {
    fn of(stderr: &str) -> Self {
        let mut found = Self::default();
        let line = stderr
            .lines()
            .find_map(|line| line.strip_prefix("[X_STATS] BNDBPASS "));
        for field in line
            .unwrap_or_default()
            .split(' ')
            .filter(|f| !f.is_empty())
        {
            let (name, value) = field.split_once('=').unwrap();
            let value = value.parse().unwrap();
            match name {
                "passes" => found.passes = value,
                "guesses" => found.guesses = value,
                "taken" => found.taken = value,
                "refused" => found.refused = value,
                "dropped" => found.dropped = value,
                _ => panic!("{field}"),
            }
        }
        found
    }
}

/// `losat blastn` of `q.fa` against the database in `dir`, with the arguments `extra` and the
/// environment `env`.
fn run(
    dir: &Path,
    on: bool,
    threads: usize,
    extra: &[&str],
    env: &[(&str, &str)],
) -> (Run, Passes) {
    let out = dir.join("out");
    let _ = std::fs::remove_dir_all(&out);
    std::fs::create_dir(&out).unwrap();
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    command
        .current_dir(dir)
        .args(["blastn", "-query", "q.fa", "-db", "db"])
        .args(["-num_threads", &threads.to_string()])
        .args(extra)
        .env("LOSAT_X_STATS", "1")
        .env("LOSAT_X_BNDBPASS", if on { "1" } else { "0" })
        .envs(env.iter().copied());
    let _log = worker_log_if_unset(&mut command, "db-pass");
    let output = command.output().expect("run LOSAT blastn");
    let stderr = String::from_utf8_lossy(&output.stderr);
    let mut files: Vec<_> = std::fs::read_dir(&out)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .map(|path| (path.clone(), std::fs::read(path).unwrap()))
        .collect();
    files.sort();
    let messages = stderr
        .lines()
        .filter(|line| !line.starts_with("[X_STATS]"))
        .map(|line| format!("{line}\n"))
        .collect();
    let found = Run {
        code: output.status.code(),
        stdout: output.stdout,
        messages,
        files,
    };
    (found, Passes::of(&stderr))
}

/// Runs the search with the switch off and on, at 1 and 4 threads: the same bytes. What the passes did,
/// which is the same at both.
fn same(input: &Input, extra: &[&str], env: &[(&str, &str)]) -> (Run, Passes) {
    let mut last: Option<(Run, Passes)> = None;
    for threads in [1, 4] {
        let (off, none) = run(input.dir.path(), false, threads, extra, env);
        let (on, passes) = run(input.dir.path(), true, threads, extra, env);
        let what = format!("{extra:?} {env:?} at {threads} threads");
        assert_eq!(none, Passes::default(), "{what}");
        assert_eq!((off.code, &off.messages), (on.code, &on.messages), "{what}");
        assert!(off == on, "{what}: the reports differ");
        if let Some((_, before)) = &last {
            assert_eq!(*before, passes, "{what}");
        }
        last = Some((on, passes));
    }
    last.unwrap()
}

/// The first batch (5,000 letters: 6 queries) and 4 of the largest size (44 queries): the guesses come
/// true, one pass reads the database for the first 4 batches, the most it holds, and the last one, with
/// none after it, is searched alone.
const TRUE_GUESSES: Passes = Passes {
    passes: 1,
    guesses: 3,
    taken: 3,
    refused: 0,
    dropped: 0,
};

#[test]
fn every_format_is_that_of_a_reading_for_each_batch() {
    let input = Input::new("db-pass-formats", 6 + 4 * 44, |_| true);
    input.write_queries();
    let env = [("CHUNK_SIZE", CHUNK)];
    for format in ["0", "5", "6", "7", "11", "17"] {
        let (run, passes) = same(&input, &["-outfmt", format], &env);
        assert_eq!((run.code, passes), (Some(0), TRUE_GUESSES), "{format}");
        assert!(run.stdout.len() > 5_000, "{format}");
    }
    let (run, passes) = same(&input, &["-outfmt", "13", "-out", "out/r"], &env);
    assert_eq!((run.code, passes), (Some(0), TRUE_GUESSES));
    assert!(run.files.len() > 100, "{}", run.files.len());
    let strategy = ["-export_search_strategy", "out/strategy"];
    let (run, passes) = same(&input, &strategy, &env);
    assert_eq!((run.code, passes), (Some(0), TRUE_GUESSES));
    assert_eq!(run.files.len(), 1);
}

#[test]
fn every_option_keeps_its_rows() {
    let input = Input::new("db-pass-options", 6 + 4 * 44, |_| true);
    let env = [("CHUNK_SIZE", CHUNK)];
    // Lower case in the first piece of every third query.
    let mut cased = Input {
        dir: unique_dir("db-pass-cased"),
        queries: input.queries.clone(),
    };
    for (_, letters) in cased.queries.iter_mut().step_by(3) {
        letters[80..320].make_ascii_lowercase();
    }
    cased.write_queries();
    let text = std::fs::read(cased.dir.path().join("q.fa")).unwrap();
    std::fs::write(input.dir.path().join("q.fa"), text).unwrap();
    for extra in [
        &["-outfmt", "6"][..],
        &["-outfmt", "7", "-parse_deflines"],
        &["-outfmt", "5", "-parse_deflines"],
        &["-outfmt", "6", "-query_loc", "51-850"],
        &["-outfmt", "6", "-lcase_masking"],
        &["-outfmt", "6", "-lcase_masking", "-query_loc", "51-850"],
        &["-outfmt", "6", "-lcase_masking", "-soft_masking", "false"],
        &["-outfmt", "6", "-max_target_seqs", "1"],
        &["-outfmt", "6", "-culling_limit", "1"],
        &["-outfmt", "6", "-subject_besthit"],
        &["-outfmt", "6", "-ungapped"],
        &["-outfmt", "6", "-strand", "minus"],
        &["-outfmt", "6", "-dust", "no"],
        &["-outfmt", "6", "-dbsize", "1000000000"],
        &["-outfmt", "6", "-task", "blastn"],
        &["-outfmt", "6", "-task", "dc-megablast"],
    ] {
        let (run, passes) = same(&input, extra, &env);
        assert_eq!(run.code, Some(0), "{extra:?} {}", run.messages);
        assert!(
            passes.passes > 0 && passes.taken > 0,
            "{extra:?} {passes:?}"
        );
        assert!(run.stdout.len() > 1_000, "{extra:?}");
    }
}

/// A database of one record, whose scan the threads share in strips (`x_pair_seed.rs`): the strips fold
/// the hits of several batches, each batch's into its own diagonal hash.
///
/// The ordinary table (`x_pairparna_seed`) is of batches of 23 queries, 20,700 letters: a batch's table
/// has more entries than NCBI's small one, and two batches fit the letters that a pass takes for a word
/// of 8 (`db_pass.rs` `table_letters`: 20,000 + 30,720). For a word of 7 those are the largest batch
/// and 7,680 letters, so no pass has two batches above the small table.
#[test]
fn the_strips_of_one_sequence_hold_several_batches() {
    let input = Input::with("db-pass-strips", true, 6 + 2 * 44, |_| true);
    input.write_queries();
    let mixed = ("CHUNK_SIZE", CHUNK);
    for (options, size, stage) in [
        (&["-outfmt", "6"][..], mixed, "x_pairpar_seed"),
        (&["-outfmt", "6", "-ungapped"], mixed, "x_pairpar_seed"),
        (
            &["-outfmt", "6", "-task", "blastn", "-word_size", "8"],
            ("BATCH_SIZE", "20000"),
            "x_pairparna_seed",
        ),
        (
            &["-outfmt", "6", "-task", "dc-megablast"],
            mixed,
            "x_pairpardisc_seed",
        ),
    ] {
        let env = [size];
        let (run, passes) = same(&input, options, &env);
        assert_eq!(run.code, Some(0), "{options:?} {}", run.messages);
        assert!(
            passes.passes > 0 && passes.taken > 0,
            "{options:?} {passes:?}"
        );
        assert!(run.stdout.len() > 1_000, "{options:?}");
        let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
        command
            .current_dir(input.dir.path())
            .args(["blastn", "-query", "q.fa", "-db", "db", "-num_threads", "4"])
            .args(options)
            .env("LOSAT_TIMING", "1")
            .envs(env);
        let _log = worker_log_if_unset(&mut command, "db-pass");
        let output = command.output().expect("run LOSAT blastn");
        assert!(output.stdout == run.stdout, "{options:?}");
        let stderr = String::from_utf8_lossy(&output.stderr);
        let batched = stderr
            .lines()
            .find(|line| line.contains(stage))
            .and_then(|line| line.split(' ').find_map(|f| f.strip_prefix("batched=")))
            .and_then(|count| count.parse::<u64>().ok());
        assert!(
            batched.is_some_and(|count| count > 0),
            "{options:?} {stderr}"
        );
    }
}

/// The records read batch by batch from the file (one pass over it, and in parts on the threads), whose
/// readings ahead are held for the loop.
#[test]
fn records_read_ahead_are_the_loops() {
    let input = Input::new("db-pass-live", 200, |_| true);
    input.write_queries();
    for extra in [&["-outfmt", "6"][..], &["-query_loc", "51-850"]] {
        for part in ["1000000000", "20000"] {
            let env = [("BATCH_SIZE", "20000"), ("LOSAT_X_QSCANPARMIN", part)];
            let (run, passes) = same(&input, extra, &env);
            assert_eq!(run.code, Some(0), "{}", run.messages);
            assert!(passes.taken >= 6 && passes.refused == 0, "{passes:?}");
        }
    }
}

#[test]
fn a_batch_cut_otherwise_drops_its_guesses() {
    // The first batch finds nothing: the mixer then cuts the smallest batch, not the largest.
    let input = Input::new("db-pass-refused", 6 + 2 * 44, |query| query >= 6);
    input.write_queries();
    let (run, passes) = same(&input, &["-outfmt", "6"], &[("CHUNK_SIZE", CHUNK)]);
    assert_eq!(run.code, Some(0));
    assert!(passes.refused >= 1, "{passes:?}");
}

/// A database of 5,000,000 letters, two blocks of one thread and more of several, each of whose 200
/// records has a tandem repeat of the first batch's queries: every two of them give hits on a hundred
/// diagonals. The blocks before the last one then show that the mixer will cut the second batch far below its
/// largest size, at which the guesses are cut, and the pass gives them up.
#[test]
fn a_pass_gives_up_the_guesses_that_the_mixer_will_not_cut() {
    let dir = unique_dir("db-pass-given-up");
    let mut letters = Letters(0x2545_F491_4F6C_DD1D);
    let repeat = b"ACCTG".repeat(60);
    let subjects: Vec<_> = (0..200)
        .map(|s| {
            let mut own = letters.take(25_000);
            own[9_000..9_000 + repeat.len()].copy_from_slice(&repeat);
            (format!("s{s}"), own)
        })
        .collect();
    let queries: Vec<_> = (0..6 + 155 + 50)
        .map(|query| {
            let mut own = letters.take(QUERY);
            if query < 6 {
                own[300..300 + repeat.len()].copy_from_slice(&repeat);
            } else {
                let from = 11_000 + 17 * query;
                own[500..700].copy_from_slice(&subjects[query % 200].1[from..from + 200]);
            }
            (format!("q{query}"), own)
        })
        .collect();
    let input = Input { dir, queries };
    std::fs::write(input.dir.path().join("db.fa"), fasta(&subjects)).unwrap();
    make_database(input.dir.path());
    input.write_queries();
    let options = [
        "-outfmt",
        "6",
        "-dust",
        "no",
        "-ungapped",
        "-max_target_seqs",
        "3",
    ];
    let (run, passes) = same(&input, &options, &[("CHUNK_SIZE", "140000")]);
    assert_eq!(run.code, Some(0), "{}", run.messages);
    let given_up = Passes {
        passes: 1,
        guesses: 2,
        taken: 0,
        refused: 0,
        dropped: 2,
    };
    assert_eq!(passes, given_up);
    assert!(run.stdout.len() > 20_000);
}

#[test]
fn what_a_later_batch_reports_comes_at_its_place() {
    let env = [("BATCH_SIZE", "20000")];
    // A query without letters in the third batch.
    let mut input = Input::new("db-pass-empty", 120, |_| true);
    input.queries[50].1.clear();
    input.write_queries();
    let (run, passes) = same(&input, &["-outfmt", "7"], &env);
    assert!(run.messages.contains("q50"), "{}", run.messages);
    assert!(run.code == Some(0) && passes.taken > 0, "{passes:?}");
    // Batches without letters: the search ends there, after the reports of the batches before.
    let mut letterless = Input::new("db-pass-letterless", 70, |_| true);
    for query in &mut letterless.queries[46..] {
        query.1.clear();
    }
    letterless.write_queries();
    let (run, _) = same(&letterless, &["-outfmt", "6"], &env);
    assert!(run.code != Some(0) || !run.messages.is_empty());
    // A reader error in the third batch, also where the records are read as the loop takes them.
    for count in [60, 200] {
        let input = Input::new("db-pass-error", count, |_| true);
        let mut text = fasta(&input.queries[..55]);
        text.extend_from_slice(b">bad\n@@@@\n");
        text.extend(fasta(&input.queries[55..]));
        std::fs::write(input.dir.path().join("q.fa"), text).unwrap();
        let (run, passes) = same(&input, &["-outfmt", "6"], &env);
        assert!(run.code != Some(0), "{}", run.messages);
        assert!(run.stdout.len() > 1_000, "{}", run.messages);
        assert!(passes.passes > 0, "{passes:?}");
    }
    // An id of an earlier batch again (outfmt 5 keeps the scope of the run).
    let mut repeated = Input::new("db-pass-repeat", 120, |_| true);
    repeated.queries[60].0 = "q3".into();
    repeated.write_queries();
    for format in ["5", "6"] {
        same(&repeated, &["-outfmt", format, "-parse_deflines"], &env);
    }
}
