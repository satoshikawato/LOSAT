//! BLASTP's two-hit ungapped extension inlined into the fused seed loop with sentinel-stopped walks
//! (`LOSAT_X_BPUNGAPSENT`, `src/algorithm/blastp/x_ungapped_sent.rs`, module header) on whole
//! searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1155
//! The switch is in the strict set (on unless it is `0`).
//! The path gives the extension's result of the closure it replaces (the module's argument), so
//! the property under test is that the report does not depend on it, for subjects read from FASTA
//! (`-subject`) and from a database (`-db`), whose buffers carry the sentinels in different ways.
//! That reports equal NCBI's is the business of the BLASTP fixtures. The default run is compared
//! with the run of `LOSAT_X_BPUNGAPSENT=0` (the closure the path replaces), and `LOSAT_X_REACH`
//! shows that the default run took the path (new side). blastp-fast (word size 5, the compressed
//! tables) and the other word sizes (`-word_size` 2, 4, 6, 7) take the same path; so do queries
//! and subjects with the letters of the highest codes (U, *, O, J: 24 to 27, below the path's
//! bound of 32; a query's O is read as X, with a warning, and so is the O of a `-subject` FASTA
//! subject, so their highest code is J's 27; database subjects keep O's 26), and X-drops on either side of the path's bound of 127
//! (`-xdrop_ungap`), where the default and `=0` runs must still agree. The scans of ranges take the
//! path too: `-subject` sequences with lower-case letters under `-lcase_masking` and database
//! sequences with `-db_soft_mask` masks, on the scan's diagonal table, and `-db_hard_mask` sequences
//! kept apart because their masks overlap or are out of order, or that follow such a sequence
//! (`db_search/dbmaskp`'s `ov_*`), on tables of their own.
//!
//! The queries are the first 30 proteins of AP027131 (a query block of 30 contexts), the subjects
//! the first 150 proteins of the related AP027133, so there are long walks and HSPs; the variants
//! run on the first 5 and 40.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

mod temp_support;
use temp_support::TempPath;

mod reach_support;

const OFF: (&str, &str) = ("LOSAT_X_BPUNGAPSENT", "0");

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// A path in the temporary directory that no other test of this process uses.
fn temp_path(tag: &str) -> PathBuf {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    std::env::temp_dir().join(format!(
        "losat_blastp_ungap_sent_{}_{}_{tag}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ))
}

/// The first `n` records of a FASTA file, as text.
fn head(name: &str, n: usize) -> String {
    let text = std::fs::read_to_string(fixture(name)).expect("read fixture");
    let mut out = String::new();
    let mut records = 0;
    for line in text.lines() {
        if line.starts_with('>') {
            records += 1;
            if records > n {
                break;
            }
        }
        out.push_str(line);
        out.push('\n');
    }
    assert_eq!(records, n + 1, "{name} has more than {n} records");
    out
}

/// The inputs of the searches, removed when dropped.
struct Inputs {
    dir: PathBuf,
    query: PathBuf,
    subject: PathBuf,
    db: PathBuf,
}

impl Inputs {
    fn new() -> Self {
        Self::of(head("AP027131.faa", 30), head("AP027133.faa", 150))
    }

    /// The inputs of the given query and subject FASTA texts.
    fn of(query_text: String, subject_text: String) -> Self {
        let dir = temp_path("inputs");
        std::fs::create_dir_all(&dir).unwrap();
        let query = dir.join("query.faa");
        let subject = dir.join("subject.faa");
        std::fs::write(&query, query_text).unwrap();
        std::fs::write(&subject, subject_text).unwrap();
        let db = dir.join("db");
        let (mut command, _log) = losat(&[]);
        let made = command
            .arg("makeblastdb")
            .arg("-in")
            .arg(&subject)
            .args(["-dbtype", "prot", "-out"])
            .arg(&db)
            .output()
            .expect("run LOSAT makeblastdb");
        assert!(
            made.status.success(),
            "makeblastdb: {}",
            String::from_utf8_lossy(&made.stderr)
        );
        Inputs {
            dir,
            query,
            subject,
            db,
        }
    }
}

impl Drop for Inputs {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

/// The binary with `env` as its only variables that choose a code path. `LOSAT_BLASTX_WORKER_LOG`
/// names a file of its own: a binary built with the `blastx-worker-probe` feature (`cargo test
/// --all-features`, as in CI) needs that file name as soon as a search has more than one thread,
/// and it selects nothing.
fn losat(env: &[(&str, &str)]) -> (Command, TempPath) {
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
    let log = TempPath::keep_on_failure(temp_path("worker.log"));
    command
        .env("LOSAT_BLASTX_WORKER_LOG", &log)
        .envs(env.iter().copied());
    (command, log)
}

struct Run {
    /// The worker log of the search: kept when the test panics, removed with the run otherwise.
    _log: TempPath,
    stdout: Vec<u8>,
    stderr: String,
    code: Option<i32>,
}

impl Run {
    /// Standard error without the diagnostic lines (`[TIMING]`).
    fn messages(&self) -> String {
        self.stderr
            .lines()
            .filter(|line| !line.starts_with("[TIMING]"))
            .map(|line| format!("{line}\n"))
            .collect()
    }
}

fn blastp(args: &[&str], env: &[(&str, &str)]) -> Run {
    let (mut command, log) = losat(env);
    let output = command
        .arg("blastp")
        .args(args)
        .output()
        .expect("run LOSAT");
    Run {
        _log: log,
        stdout: output.stdout,
        stderr: String::from_utf8_lossy(&output.stderr).into_owned(),
        code: output.status.code(),
    }
}

/// Default and `=0` give the same report, on `-subject` and `-db` at 1 and 2 threads; the
/// default run takes the path.
#[test]
fn reports_do_not_depend_on_the_sentinel_extension() {
    let inputs = Inputs::new();
    let query = inputs.query.to_str().unwrap();
    let subject = inputs.subject.to_str().unwrap();
    let db = inputs.db.to_str().unwrap();
    for (source, target) in [("-subject", subject), ("-db", db)] {
        for threads in ["1", "2"] {
            let args = [
                "-query",
                query,
                source,
                target,
                "-outfmt",
                "6",
                "-evalue",
                "10",
                "-num_threads",
                threads,
            ];
            let reach = reach_support::Reach::new("bpungapsent");
            let on = blastp(&args, &[reach.var()]);
            assert_eq!(on.code, Some(0), "{source} n{threads}: {}", on.stderr);
            assert!(!on.stdout.is_empty(), "{source} n{threads}: no hits");
            let (new, _) = reach.sides("LOSAT_X_BPUNGAPSENT");
            assert!(new, "{source} n{threads}: the path was not taken");
            let off = blastp(&args, &[OFF]);
            assert_eq!(off.code, Some(0), "{source} n{threads} off: {}", off.stderr);
            assert!(
                off.stdout == on.stdout,
                "{source} n{threads} off: report differs"
            );
            assert_eq!(off.messages(), on.messages(), "{source} n{threads} off");
        }
    }
}

/// `text` with every `every`-th letter of its sequence lines replaced in turn by the letters of
/// the highest codes (U 24, * 25, O 26, J 27; NCBIstdaa), the closest to the path's bound of 32.
/// In a query and in a `-subject` FASTA subject, O is read as X (21; a query's with a warning), so
/// their highest code is J's; a database subject keeps O (26, as makeblastdb writes it).
fn with_high_codes(text: &str, every: usize) -> String {
    let mut out = String::new();
    let mut at = 0usize;
    for line in text.lines() {
        if line.starts_with('>') {
            out.push_str(line);
        } else {
            for c in line.chars() {
                at += 1;
                out.push(if at.is_multiple_of(every) {
                    ['U', '*', 'O', 'J'][at / every % 4]
                } else {
                    c
                });
            }
        }
        out.push('\n');
    }
    out
}

/// The default run and the run of `LOSAT_X_BPUNGAPSENT=0` give the same report, standard error
/// and exit status; `taken` (when given) is whether the default run took the path. The default
/// run reports hits (an empty report would compare nothing). Returns the sides that the default
/// run took: the path, the closure it replaces.
fn assert_same(what: &str, args: &[&str], taken: Option<bool>) -> (bool, bool) {
    let reach = reach_support::Reach::new("bpungapsent-v");
    let on = blastp(args, &[reach.var()]);
    assert_eq!(on.code, Some(0), "{what}: {}", on.stderr);
    assert!(!on.stdout.is_empty(), "{what}: an empty report");
    let sides = reach.sides("LOSAT_X_BPUNGAPSENT");
    if let Some(taken) = taken {
        assert_eq!(sides.0, taken, "{what}: the path taken");
    }
    let off = blastp(args, &[OFF]);
    assert_eq!(off.code, on.code, "{what} off: {}", off.stderr);
    assert!(off.stdout == on.stdout, "{what} off: report differs");
    assert_eq!(off.messages(), on.messages(), "{what} off");
    sides
}

/// blastp-fast (word size 5, the compressed tables) takes the sentinel walks: the same report as
/// with `LOSAT_X_BPUNGAPSENT=0`, on `-subject` and `-db` at 1 and 2 threads, and with
/// `-ungapped`.
#[test]
fn blastp_fast_reports_do_not_depend_on_the_sentinel_extension() {
    let inputs = Inputs::new();
    let query = inputs.query.to_str().unwrap();
    let subject = inputs.subject.to_str().unwrap();
    let db = inputs.db.to_str().unwrap();
    for (source, target) in [("-subject", subject), ("-db", db)] {
        for threads in ["1", "2"] {
            let args = [
                "-query",
                query,
                source,
                target,
                "-task",
                "blastp-fast",
                "-outfmt",
                "6",
                "-evalue",
                "10",
                "-num_threads",
                threads,
            ];
            assert_same(&format!("fast {source} n{threads}"), &args, Some(true));
        }
    }
    let args = [
        "-query",
        query,
        "-subject",
        subject,
        "-task",
        "blastp-fast",
        "-ungapped",
        "-comp_based_stats",
        "F",
        "-outfmt",
        "6",
    ];
    assert_same("fast -ungapped", &args, Some(true));
}

/// Every word size takes the path: the table of single letters with `-word_size` 2 and 4, the
/// compressed tables with 6 and 7; and the letters of the highest codes, in the query and the
/// subjects, on both tables.
#[test]
fn other_word_sizes_and_high_codes_take_the_path() {
    let inputs = Inputs::of(head("AP027131.faa", 5), head("AP027133.faa", 40));
    let query = inputs.query.to_str().unwrap();
    let subject = inputs.subject.to_str().unwrap();
    let db = inputs.db.to_str().unwrap();
    for (task, word) in [
        ("blastp", "2"),
        ("blastp", "4"),
        ("blastp-fast", "6"),
        ("blastp-fast", "7"),
    ] {
        for (source, target) in [("-subject", subject), ("-db", db)] {
            let args = [
                "-query",
                query,
                source,
                target,
                "-task",
                task,
                "-word_size",
                word,
                "-outfmt",
                "6",
            ];
            assert_same(
                &format!("{task} -word_size {word} {source}"),
                &args,
                Some(true),
            );
        }
    }
    let high = Inputs::of(
        with_high_codes(&head("AP027131.faa", 5), 37),
        with_high_codes(&head("AP027133.faa", 40), 53),
    );
    let query = high.query.to_str().unwrap();
    let subject = high.subject.to_str().unwrap();
    let db = high.db.to_str().unwrap();
    for task in ["blastp", "blastp-fast"] {
        for (source, target) in [("-subject", subject), ("-db", db)] {
            for threads in ["1", "2"] {
                let args = [
                    "-query",
                    query,
                    source,
                    target,
                    "-task",
                    task,
                    "-outfmt",
                    "6",
                    "-num_threads",
                    threads,
                ];
                assert_same(
                    &format!("high codes {task} {source} n{threads}"),
                    &args,
                    Some(true),
                );
            }
        }
    }
}

/// X-drops on either side of the path's bound (`-xdrop_ungap` in bits; about 58.2 bits is 127 for
/// BLOSUM62's ungapped lambda, and each query's lambda moves it a little): a block whose X-drops
/// are all in 1..=127 takes the path, another runs the reference closure, and both give the
/// report of `=0`. Far from the bound the side is asserted; near it only the agreement.
#[test]
fn xdrop_at_the_bound_gives_the_reports_of_the_reference() {
    let inputs = Inputs::of(head("AP027131.faa", 3), head("AP027133.faa", 40));
    let query = inputs.query.to_str().unwrap();
    for task in ["blastp", "blastp-fast"] {
        for (xdrop, taken) in [
            ("0.5", Some(true)),
            ("40", Some(true)),
            ("57.5", None),
            ("58", None),
            ("58.25", None),
            ("58.5", None),
            ("58.75", None),
            ("59", None),
            ("60", None),
            ("80", Some(false)),
        ] {
            let args = [
                "-query",
                query,
                "-subject",
                inputs.subject.to_str().unwrap(),
                "-task",
                task,
                "-xdrop_ungap",
                xdrop,
                "-outfmt",
                "6",
            ];
            assert_same(&format!("{task} -xdrop_ungap {xdrop}"), &args, taken);
        }
    }
}

/// `text` with `run` letters of every `every` of its sequence lines in lower case.
fn with_lower_case_runs(text: &str, every: usize, run: usize) -> String {
    let mut out = String::new();
    let mut at = 0usize;
    for line in text.lines() {
        if line.starts_with('>') {
            out.push_str(line);
        } else {
            for c in line.chars() {
                out.push(if at % every < run {
                    c.to_ascii_lowercase()
                } else {
                    c
                });
                at += 1;
            }
        }
        out.push('\n');
    }
    out
}

/// `-subject` sequences with lower-case letters under `-lcase_masking` are scanned over the ranges
/// between them: every subject's candidates take the path, for both kinds of lookup table, other
/// word sizes and another matrix, at 1 and 2 threads; with an X-drop past the path's bound they
/// take the closure it replaces.
#[test]
fn lower_case_subjects_take_the_path() {
    let inputs = Inputs::of(
        head("AP027131.faa", 5),
        with_lower_case_runs(&head("AP027133.faa", 40), 90, 15),
    );
    let query = inputs.query.to_str().unwrap();
    let subject = inputs.subject.to_str().unwrap();
    for (options, sides) in [
        (&["-task", "blastp"][..], (true, false)),
        (&["-task", "blastp-fast"], (true, false)),
        (&["-word_size", "2"], (true, false)),
        (&["-matrix", "BLOSUM45"], (true, false)),
        (&["-xdrop_ungap", "80"], (false, true)),
    ] {
        for threads in ["1", "2"] {
            let mut args = vec!["-query", query, "-subject", subject, "-lcase_masking"];
            args.extend(["-outfmt", "6", "-num_threads", threads]);
            args.extend(options);
            let what = format!("lower case {options:?} n{threads}");
            assert_eq!(assert_same(&what, &args, None), sides, "{what}: the sides");
        }
    }
}

/// Databases with masks: `-db_soft_mask` sequences scanned over the ranges between the masks
/// (`ps5`), and `-db_hard_mask` sequences whose masks overlap or that follow such a sequence, kept
/// apart and scanned over their ranges on NCBI's table of each query batch (`ov_th10`, `ov_zt`;
/// `ov_atha` with another matrix than BLOSUM62), take the path.
#[test]
fn masked_databases_take_the_path() {
    let masked = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/dbmaskp");
    let far = ["-evalue", "1000", "-comp_based_stats", "0"];
    for (db, query, mask, options) in [
        ("ps5", "qp.faa", "-db_soft_mask", &[][..]),
        ("ps5", "qp.faa", "-db_soft_mask", &["-task", "blastp-fast"]),
        ("ps5", "qp.faa", "-db_soft_mask", &["-matrix", "BLOSUM45"]),
        ("ov_th10", "qzt.faa", "-db_hard_mask", &far),
        ("ov_zt", "qzt.faa", "-db_hard_mask", &far),
        (
            "ov_atha",
            "qova.faa",
            "-db_hard_mask",
            &["-matrix", "BLOSUM45"],
        ),
    ] {
        let (db_path, query) = (masked.join(db), masked.join(query));
        let mut args = vec!["-db", db_path.to_str().unwrap()];
        args.extend([
            "-query",
            query.to_str().unwrap(),
            mask,
            "21",
            "-outfmt",
            "6",
        ]);
        args.extend(options);
        let what = format!("{db} {mask} {options:?}");
        let sides = assert_same(&what, &args, None);
        assert_eq!(sides, (true, false), "{what}: the sides");
    }
}
