//! The gapped stages of a blastn subject run per query on the search pool (`LOSAT_X_QGROUPPAR`,
//! `src/algorithm/blastn/blast_engine/x_qgroup_par.rs`) on whole searches.
//!
//! The switch is in the strict set (on unless it is `0`). It chooses between two LOSAT code paths
//! with the same result: the preliminary gapped loop and the traceback of the subject run on the
//! owner thread over all queries in one order, or per query on the pool. So the property under
//! test is that the report does not depend on it: for megablast, blastn, dc-megablast and
//! blastn-short with several queries (pieces of LC738874, or of LC738868 itself for megablast and
//! dc-megablast, with microsatellites, runs of `N`, lower case letters, a poly-A query, one of 20
//! letters and one of 300 `N` followed by 400 letters) against LC738868 at 1 and 4 threads, the
//! searches with `LOSAT_X_QGROUPPAR=0` and by default give the same bytes. The same holds with
//! several query batches and for batches split into query chunks. With
//! `LOSAT_X_STATS` the counters show which form ran: per query at 4 threads, the owner loop where
//! one query holds most of the HSPs. That the bytes equal NCBI's is the business of the blastn
//! fixtures.
//!
//! `LOSAT_X_BNQGANY` (strict set) extends them to every subject, also the subjects that the pool
//! searches in parallel and the chunks of a subject above 5 Mb searched as tasks: the traceback per
//! query, the preliminary loop per query once another thread is idle. Its tests
//! search `-subject` with four records of LC738868, a database of many sequences
//! (LC738868, LC738874 in 20 records, random records with targets, copies of some targets), and
//! databases with a random subject of 5,100,000 letters (two chunks), alone and with a short one:
//! the report and standard error at 2, 4 and 16 threads, by default and with
//! `LOSAT_X_BNQGANY=0` (at 4 threads also with `LOSAT_X_QGROUPPAR=0`), are those at one thread.
//! `LOSAT_X_STATS` and `LOSAT_X_REACH` show that the new form's stages ran by default (their
//! preliminary loops cut or not, as threads were idle) and not with either switch `=0`.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

mod reach_support;
mod temp_support;
use temp_support::{unique_dir, worker_log_if_unset, TempPath};

const OFF: (&str, &str) = ("LOSAT_X_QGROUPPAR", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");
const QGANY_OFF: (&str, &str) = ("LOSAT_X_BNQGANY", "0");
/// The chunks of a long subject as tasks of the pool, also where one chunk has most of its letters.
const CHUNK_TASKS: (&str, &str) = ("LOSAT_X_BNFEWSUBJ", "0");
/// One query batch for every query of a proof (the mixer's batch sizes depend on the subjects'
/// length).
const ONE_BATCH: (&str, &str) = ("BATCH_SIZE", "1000000");

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// The letters of the first record of a FASTA file.
fn letters(name: &str) -> Vec<u8> {
    std::fs::read(fasta(name))
        .expect("read FASTA")
        .split(|&byte| byte == b'\n')
        .skip(1)
        .flat_map(|line| {
            line.iter()
                .copied()
                .filter(|byte| !byte.is_ascii_whitespace())
        })
        .collect()
}

/// A file name in the temporary directory that no other test of this process uses.
fn temp_path(tag: &str) -> PathBuf {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    std::env::temp_dir().join(format!(
        "losat_qgrouppar_{}_{}_{tag}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ))
}

/// A query file removed when dropped.
struct Queries(PathBuf);

/// The FASTA text of `records` (title, letters), 61 letters a line.
fn fasta_text(records: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut text = Vec::new();
    for (title, seq) in records {
        text.extend_from_slice(format!(">{title}\n").as_bytes());
        for line in seq.chunks(61) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
        if seq.is_empty() {
            text.push(b'\n');
        }
    }
    text
}

impl Queries {
    /// A FASTA file of `records` (queries, or the records of a `-subject`).
    fn write(records: &[(String, Vec<u8>)]) -> Self {
        let path = temp_path("queries.fa");
        std::fs::write(&path, fasta_text(records)).expect("write the queries");
        Queries(path)
    }

    /// 24 pieces of LC738874 of 900 to 4,500 letters, every third with a microsatellite, every
    /// fourth with a run of `N`s and lower case letters, then a poly-A query, one of 20 letters
    /// and one of 300 `N` followed by 400 letters: 27 queries.
    fn pieces() -> Self {
        Self::pieces_of("LC738874.fasta", 0)
    }

    /// The same kind of 27 queries cut from the subject itself (LC738868, 3,000 letters further
    /// on, which keeps a repeat region of the subject from holding most of the HSPs), so that
    /// megablast and dc-megablast find HSPs for most of them.
    fn subject_pieces() -> Self {
        Self::pieces_of("LC738868.fasta", 3_000)
    }

    fn pieces_of(name: &str, shift: usize) -> Self {
        Self::write(&piece_records(name, shift))
    }

    /// One query of 120,000 letters of LC738874 and two of 1,000: the long query holds most of the
    /// HSPs, so the owner loop stays.
    fn one_long() -> Self {
        let genome = letters("LC738874.fasta");
        Self::write(&[
            ("long".into(), genome[10_000..130_000].to_vec()),
            ("small1".into(), genome[150_000..151_000].to_vec()),
            ("small2".into(), genome[170_000..171_000].to_vec()),
        ])
    }
}

/// The records of `Queries::pieces_of`: 24 pieces of the first record of `name` (from `shift` on)
/// and three odd queries.
fn piece_records(name: &str, shift: usize) -> Vec<(String, Vec<u8>)> {
    let genome = letters(name);
    let mut records = Vec::new();
    for i in 0..24usize {
        let start = i * 11_000 + 137 * i + shift;
        let len = 900 + (i * 1_531) % 3_600;
        let mut seq = genome[start..start + len].to_vec();
        if i % 3 == 0 {
            let at = len / 3;
            let unit: &[u8] = [b"CA".as_slice(), b"GAA", b"T", b"ACGGT"][(i / 3) % 4];
            let run: Vec<u8> = unit.iter().copied().cycle().take(180).collect();
            seq.splice(at..at, run);
        }
        if i % 4 == 0 {
            let at = len / 2;
            seq.splice(at..at, std::iter::repeat_n(b'N', 25));
            for byte in &mut seq[at + 40..at + 140] {
                *byte = byte.to_ascii_lowercase();
            }
        }
        records.push((format!("piece{i}"), seq));
    }
    records.push(("polyA".into(), vec![b'A'; 700]));
    records.push(("short".into(), b"ACGTACGTACGTTTGACAGT".to_vec()));
    let mut mostly_n = vec![b'N'; 300];
    mostly_n.extend_from_slice(&genome[5_000..5_400]);
    records.push(("mostlyN".into(), mostly_n));
    records
}

impl Drop for Queries {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// What a search runs against: `-subject` with a FASTA file, or `-db` with a database's name.
#[derive(Clone, Copy)]
enum Target<'a> {
    Subject(&'a Path),
    Db(&'a Path),
}

/// One search of the queries against `target`, `-outfmt outfmt` on standard output, with the given
/// variables as its only `LOSAT_*` variables (and `BATCH_SIZE` / `CHUNK_SIZE`) that choose a code
/// path. `LOSAT_BLASTX_WORKER_LOG` stays: a binary built with the `blastx-worker-probe` feature
/// (`cargo test --all-features`, as in CI) needs that file name as soon as a search has more than
/// one thread, and it selects nothing; without the caller's value a file of the test is named.
/// Returns the report and the standard error.
fn search(
    queries: &Queries,
    target: Target<'_>,
    extra: &[&str],
    outfmt: &str,
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        let text = name.to_string_lossy();
        if (text.starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG")
            || matches!(&*text, "BATCH_SIZE" | "CHUNK_SIZE" | "OVERLAP_CHUNK_SIZE")
        {
            command.env_remove(name);
        }
    }
    let _log = worker_log_if_unset(&mut command, "blastn_qgroup_par_worker");
    let (flag, path) = match target {
        Target::Subject(path) => ("-subject", path),
        Target::Db(path) => ("-db", path),
    };
    let output = command
        .arg("blastn")
        .arg("-query")
        .arg(&queries.0)
        .arg(flag)
        .arg(path)
        .args(extra)
        .args(["-outfmt", outfmt])
        .args(["-num_threads", &threads.to_string()])
        .envs(switches.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "{extra:?} {switches:?} threads {threads}: {stderr}"
    );
    (output.stdout, stderr)
}

/// One search of the queries against LC738868 (`-subject`), `-outfmt 6` (`search`).
fn blastn(
    queries: &Queries,
    extra: &[&str],
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let subject = fasta("LC738868.fasta");
    search(
        queries,
        Target::Subject(subject.as_path()),
        extra,
        "6",
        threads,
        switches,
    )
}

/// A number of the `[X_STATS] QGROUPPAR` line of `stderr`.
fn field(stderr: &str, line_start: &str, name: &str) -> u64 {
    let line = stderr
        .lines()
        .find(|line| line.starts_with(line_start))
        .unwrap_or_else(|| panic!("no {line_start} line:\n{stderr}"));
    line.split_whitespace()
        .find_map(|word| word.strip_prefix(name))
        .and_then(|value| value.parse().ok())
        .unwrap_or_else(|| panic!("no {name} in: {line}"))
}

/// The `(prelim, traceback)` stages that ran per query, from the `[X_STATS] QGROUPPAR` line of
/// `stderr`; `(0, 0)` when the line is not printed (no stage was planned).
fn stats_counts(stderr: &str) -> (u64, u64) {
    let at = "[X_STATS] QGROUPPAR ";
    if !stderr.lines().any(|line| line.starts_with(at)) {
        return (0, 0);
    }
    (
        field(stderr, at, "prelim="),
        field(stderr, at, "traceback="),
    )
}

/// The preliminary stages under `LOSAT_X_BNQGANY` that could be cut for an idle thread, from the
/// `[X_STATS] QGROUPPAR` line of `stderr`: run to their end (`uncut=`) or cut (`cut=`; which of the
/// two depends on when a thread was idle). 0 when the line is not printed.
fn cuttable_stages(stderr: &str) -> u64 {
    let at = "[X_STATS] QGROUPPAR ";
    if !stderr.lines().any(|line| line.starts_with(at)) {
        return 0;
    }
    field(stderr, at, "uncut=") + field(stderr, at, "cut=")
}

/// For one task: the search with the switch off at one thread, then off at 4 threads, and by
/// default and by default with `LOSAT_X_STATS` at 1 and 4 threads, all with the same bytes; all but
/// the runs with `LOSAT_X_STATS` write nothing to standard error, those the counters of the stages
/// that ran per query, none at one thread. Returns the counts at 4 threads.
fn check_task(queries: &Queries, task: &str, extra: &[&str], env: &[(&str, &str)]) -> (u64, u64) {
    let mut args = vec!["-task", task];
    args.extend_from_slice(extra);
    let with = |more: &[(&'static str, &'static str)]| -> Vec<(&str, &str)> {
        env.iter().chain(more).copied().collect()
    };
    let (expected, expected_stderr) = blastn(queries, &args, 1, &with(&[OFF]));
    assert!(!expected.is_empty(), "{task}: no hits");
    assert_eq!(expected_stderr, "", "{task}");
    let mut counts = (0, 0);
    for threads in [1, 4] {
        // At one thread the search with the switch off is `expected` itself.
        if threads > 1 {
            let (report, stderr) = blastn(queries, &args, threads, &with(&[OFF]));
            assert!(report == expected, "{task} threads {threads}: off differs");
            assert_eq!(stderr, "", "{task} threads {threads}");
        }
        let (report, stderr) = blastn(queries, &args, threads, &with(&[]));
        assert!(
            report == expected,
            "{task} threads {threads}: default differs"
        );
        assert_eq!(stderr, "", "{task} threads {threads}");
        let (report, stderr) = blastn(queries, &args, threads, &with(&[STATS]));
        assert!(
            report == expected,
            "{task} threads {threads}: default with statistics differs"
        );
        let stages = stats_counts(&stderr);
        if threads == 1 {
            assert_eq!(stages, (0, 0), "{task}");
        } else {
            counts = stages;
        }
    }
    counts
}

#[test]
fn megablast_stages_per_query() {
    let (prelim, traceback) = check_task(&Queries::subject_pieces(), "megablast", &[], &[]);
    assert!(prelim > 0 && traceback > 0, "{prelim} {traceback}");
}

#[test]
fn blastn_stages_per_query() {
    let (prelim, traceback) = check_task(&Queries::pieces(), "blastn", &[], &[]);
    assert!(prelim > 0 && traceback > 0, "{prelim} {traceback}");
}

#[test]
fn dc_megablast_stages_per_query() {
    let (prelim, traceback) = check_task(&Queries::subject_pieces(), "dc-megablast", &[], &[]);
    assert!(prelim > 0 && traceback > 0, "{prelim} {traceback}");
}

// blastn-short at `-evalue 10` instead of the task's 1000. At 10 every query keeps its hits and a
// search writes 53,000 rows in 1.5 CPU s instead of 359,000 in 6-8 s. At 4 threads the second of
// the two batches runs both stages per query; the first (piece0-2, piece2 with about two thirds of
// its HSPs) keeps the owner loop. At 1000 the poly-A query holds more than a quarter of the second
// batch's traceback HSPs, so that traceback keeps the owner loop too.
#[test]
fn blastn_short_stages_per_query() {
    let (prelim, traceback) =
        check_task(&Queries::pieces(), "blastn-short", &["-evalue", "10"], &[]);
    assert!(prelim > 0 && traceback > 0, "{prelim} {traceback}");
}

// Lower-case masking and other scores (other cutoffs per context).
#[test]
fn masking_and_other_scores() {
    let queries = Queries::pieces();
    check_task(
        &queries,
        "megablast",
        &["-lcase_masking", "-dust", "no"],
        &[],
    );
    check_task(
        &queries,
        "blastn",
        &[
            "-reward",
            "2",
            "-penalty",
            "-3",
            "-gapopen",
            "5",
            "-gapextend",
            "2",
        ],
        &[],
    );
}

// Several batches (`BATCH_SIZE`), on whose pool the stages run per query, and a batch split into
// query chunks.
#[test]
fn several_and_split_batches() {
    let queries = Queries::pieces();
    let (_, traceback) = check_task(&queries, "blastn", &[], &[("BATCH_SIZE", "20000")]);
    assert!(traceback > 0, "{traceback}");
    check_task(
        &queries,
        "megablast",
        &[],
        &[("BATCH_SIZE", "1000000"), ("CHUNK_SIZE", "7000")],
    );
}

// One query with most of the HSPs keeps the owner loop (counted as `owner=`), and the report is
// the same; the pieces run per query at 4 threads and on the owner at 1 thread (no pool).
#[test]
fn stats_show_which_form_ran() {
    let stats = "[X_STATS] QGROUPPAR ";
    let long = Queries::one_long();
    let args = ["-task", "megablast"];
    let (expected, _) = blastn(&long, &args, 1, &[OFF]);
    let (report, stderr) = blastn(&long, &args, 4, &[STATS]);
    assert!(report == expected, "one long query: the report differs");
    assert!(field(&stderr, stats, "owner=") > 0, "{stderr}");
    assert_eq!(field(&stderr, stats, "traceback="), 0, "{stderr}");

    let pieces = Queries::pieces();
    let args = ["-task", "blastn"];
    let (_, stderr) = blastn(&pieces, &args, 4, &[STATS]);
    assert!(field(&stderr, stats, "prelim=") > 0, "{stderr}");
    assert!(field(&stderr, stats, "traceback_queries=") > 1, "{stderr}");
    // At one thread no stage is planned, so the line is not printed.
    let (_, stderr) = blastn(&pieces, &args, 1, &[STATS]);
    assert!(!stderr.contains(stats), "{stderr}");
}

/// `count` random letters (A, C, G, T) from `seed`: splitmix64, 32 letters a value. (The 31-bit
/// generator of `blastn_few_subj.rs` repeats its bits 16-17 every 262,144 letters, which would
/// give a long random subject repeats.)
fn random_letters(seed: u64, count: usize) -> Vec<u8> {
    let mut state = seed;
    let mut letters = Vec::with_capacity(count);
    while letters.len() < count {
        state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut value = state;
        value = (value ^ (value >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        value = (value ^ (value >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        value ^= value >> 31;
        for _ in 0..32usize.min(count - letters.len()) {
            letters.push(b"ACGT"[(value & 3) as usize]);
            value >>= 2;
        }
    }
    letters
}

/// A nucleotide database of `records` made with `LOSAT makeblastdb` in a directory of its own,
/// which is removed when the value is dropped.
struct Db {
    dir: TempPath,
}

impl Db {
    fn make(label: &str, records: &[(String, Vec<u8>)]) -> Db {
        let dir = unique_dir(label);
        let input = dir.path().join("subjects.fna");
        std::fs::write(&input, fasta_text(records)).expect("write the subjects");
        let output = Command::new(env!("CARGO_BIN_EXE_losat"))
            .arg("makeblastdb")
            .arg("-in")
            .arg(&input)
            .args(["-dbtype", "nucl"])
            .arg("-out")
            .arg(dir.path().join("subjects"))
            .output()
            .expect("run LOSAT makeblastdb");
        assert!(
            output.status.success(),
            "makeblastdb: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        Db { dir }
    }

    /// The database's name (`-db`).
    fn name(&self) -> PathBuf {
        self.dir.path().join("subjects")
    }
}

/// LC738868 in four records of 76,502 letters (a `-subject` file): near-equal lengths, so that at
/// 4 threads the pool searches them in parallel (not one at a time under LOSAT_X_BNFEWSUBJ).
fn four_records() -> Queries {
    let genome = letters("LC738868.fasta");
    let records: Vec<(String, Vec<u8>)> = genome
        .chunks(genome.len().div_ceil(4))
        .enumerate()
        .map(|(k, part)| (format!("LC738868_{k}"), part.to_vec()))
        .collect();
    Queries::write(&records)
}

/// Four random records of 100,000 letters (`r0` to `r3`) and their 32 targets of 2,000 letters, 8
/// in each record at 2,000 + 12,000 j: the targets as queries give one HSP each (megablast's words
/// of 28 letters find nothing else in random letters), so a record has 8 queries of equal weight
/// and its stages can run per query.
fn random_records() -> (Vec<(String, Vec<u8>)>, Vec<(String, Vec<u8>)>) {
    let mut records = Vec::new();
    let mut targets = Vec::new();
    for r in 0..4u64 {
        let letters = random_letters(0xD1B4_2078_0000_0000 + r, 100_000);
        for j in 0..8usize {
            let at = 2_000 + j * 12_000;
            targets.push((format!("r{r}t{j}"), letters[at..at + 2_000].to_vec()));
        }
        records.push((format!("r{r}"), letters));
    }
    (records, targets)
}

/// A database of many sequences: LC738868 whole, LC738874 in 20 records, the `random` records and
/// copies of 2,400 letters around the first 6 targets of `r0` (sequences of one kept HSP each).
fn many_sequences(random: &[(String, Vec<u8>)]) -> Db {
    let mut records = vec![("LC738868".to_string(), letters("LC738868.fasta"))];
    let other = letters("LC738874.fasta");
    for (k, part) in other.chunks(other.len().div_ceil(20)).enumerate() {
        records.push((format!("LC738874_{k}"), part.to_vec()));
    }
    records.extend(random.iter().cloned());
    for j in 0..6usize {
        let at = 2_000 + j * 12_000;
        records.push((
            format!("copy{j}"),
            random[0].1[at - 200..at + 2_200].to_vec(),
        ));
    }
    Db::make("losat-qgany-many", &records)
}

/// A random subject of 5,100,000 letters, searched in two chunks (`MAX_DBSEQ_LEN` is 5,000,000,
/// `src/core/subject_split.rs`), and its 16 targets of 2,000 letters, 8 in each chunk (at 100,000
/// + 600,000 j and at 5,002,000 + 12,000 j).
fn long_subject() -> (Vec<u8>, Vec<(String, Vec<u8>)>) {
    let long = random_letters(0xD1B4_2078_1000_0000, 5_100_000);
    let mut targets = Vec::new();
    for j in 0..8usize {
        for (chunk, at) in [(0, 100_000 + j * 600_000), (1, 5_002_000 + j * 12_000)] {
            targets.push((format!("c{chunk}t{j}"), long[at..at + 2_000].to_vec()));
        }
    }
    (long, targets)
}

/// The search of `queries` against `target` with `args` and `-outfmt outfmt` at one thread, then
/// at each of `threads` by default and with `LOSAT_X_BNQGANY=0`, and at 4 threads also with
/// `LOSAT_X_QGROUPPAR=0`: each run gives the report and the standard error of the run at one
/// thread.
fn same_reports(
    queries: &Queries,
    target: Target<'_>,
    args: &[&str],
    outfmt: &str,
    threads: &[u32],
) {
    let (expected, expected_stderr) = search(queries, target, args, outfmt, 1, &[]);
    assert!(!expected.is_empty(), "{args:?} outfmt {outfmt}: no report");
    let arms: [&[(&str, &str)]; 3] = [&[], &[QGANY_OFF], &[OFF]];
    for &count in threads {
        let arms = if count == 4 { &arms[..] } else { &arms[..2] };
        for arm in arms {
            let (report, stderr) = search(queries, target, args, outfmt, count, arm);
            let what = format!("{args:?} outfmt {outfmt} threads {count} {arm:?}");
            assert!(
                report == expected,
                "{what}: the report differs from one thread's"
            );
            assert_eq!(stderr, expected_stderr, "{what}: standard error differs");
        }
    }
}

// EXPERIMENT (LOSAT_X_BNQGANY): `-subject` with four records of LC738868, which the pool searches
// in parallel: megablast and dc-megablast with pieces of the subject at 2, 4 and 16 threads, and
// megablast pairwise and commented tabular at 4 threads, give one thread's report; the switch's
// new side runs at 4 threads.
#[test]
fn several_subject_records_megablast_and_dc_megablast() {
    let subjects = four_records();
    let target = Target::Subject(subjects.0.as_path());
    let queries = Queries::subject_pieces();
    for task in ["megablast", "dc-megablast"] {
        same_reports(&queries, target, &["-task", task], "6", &[2, 4, 16]);
    }
    for outfmt in ["0", "7"] {
        same_reports(&queries, target, &["-task", "megablast"], outfmt, &[4]);
    }
    let reach = reach_support::Reach::new("qgany-subject");
    let _ = search(
        &queries,
        target,
        &["-task", "megablast"],
        "6",
        4,
        &[reach.var()],
    );
    let sides = reach.sides("LOSAT_X_BNQGANY");
    assert!(sides.0, "sides {sides:?}");
}

// EXPERIMENT (LOSAT_X_BNQGANY): the four records of LC738868 with blastn and blastn-short (at
// `-evalue 10`, as `blastn_short_stages_per_query`) and pieces of LC738874.
#[test]
fn several_subject_records_blastn_and_blastn_short() {
    let subjects = four_records();
    let target = Target::Subject(subjects.0.as_path());
    let queries = Queries::pieces();
    same_reports(&queries, target, &["-task", "blastn"], "6", &[2, 4, 16]);
    same_reports(
        &queries,
        target,
        &["-task", "blastn-short", "-evalue", "10"],
        "6",
        &[2, 4, 16],
    );
}

// EXPERIMENT (LOSAT_X_BNQGANY): a database of many sequences (LC738868, LC738874 in 20 records,
// random records and copies of their targets) with the pieces of a genome and the random targets
// as queries: megablast and dc-megablast (and megablast pairwise and commented tabular at 4
// threads) and blastn give one thread's report. With the random targets alone in one batch, at 4
// threads the preliminary stages could be cut for an idle thread, traceback stages run per query
// (`LOSAT_X_STATS`) and the switch's new side runs by default; with `LOSAT_X_BNQGANY=0` or
// `LOSAT_X_QGROUPPAR=0` neither happens and the switch marks no side.
#[test]
fn a_database_of_many_sequences() {
    let (random, targets) = random_records();
    let db = many_sequences(&random);
    let name = db.name();
    let target = Target::Db(name.as_path());
    let mut mixed = piece_records("LC738868.fasta", 3_000);
    mixed.extend(targets.iter().cloned());
    let queries = Queries::write(&mixed);
    for task in ["megablast", "dc-megablast"] {
        same_reports(&queries, target, &["-task", task], "6", &[2, 4, 16]);
    }
    for outfmt in ["0", "7"] {
        same_reports(&queries, target, &["-task", "megablast"], outfmt, &[4]);
    }
    let mut mixed = piece_records("LC738874.fasta", 0);
    mixed.extend(targets.iter().cloned());
    same_reports(
        &Queries::write(&mixed),
        target,
        &["-task", "blastn"],
        "6",
        &[2, 4, 16],
    );

    let target_queries = Queries::write(&targets);
    let args = ["-task", "megablast"];
    let reach = reach_support::Reach::new("qgany-db");
    let (expected, stderr) = search(
        &target_queries,
        target,
        &args,
        "6",
        4,
        &[ONE_BATCH, STATS, reach.var()],
    );
    let (stages, traceback) = (cuttable_stages(&stderr), stats_counts(&stderr).1);
    assert!(
        stages > 0 && traceback > 0,
        "{stages} {traceback}: {stderr}"
    );
    let sides = reach.sides("LOSAT_X_BNQGANY");
    assert!(sides.0, "sides {sides:?}");
    for off in [QGANY_OFF, OFF] {
        let reach = reach_support::Reach::new("qgany-db-off");
        let (report, stderr) = search(
            &target_queries,
            target,
            &args,
            "6",
            4,
            &[ONE_BATCH, STATS, off, reach.var()],
        );
        assert!(report == expected, "{off:?}: the report differs");
        assert_eq!(stats_counts(&stderr), (0, 0), "{off:?}: {stderr}");
        assert_eq!(cuttable_stages(&stderr), 0, "{off:?}: {stderr}");
        assert_eq!(reach.sides("LOSAT_X_BNQGANY"), (false, false), "{off:?}");
    }
}

// EXPERIMENT (LOSAT_X_BNQGANY): a database of a short sequence and a random subject of 5,100,000
// letters (two chunks, searched as tasks), the subject's targets as queries: megablast and blastn
// give one thread's report.
#[test]
fn a_long_subject_in_chunks_with_a_short_one() {
    let (long, targets) = long_subject();
    let near = long[5_002_500..5_003_500].to_vec();
    let db = Db::make(
        "losat-qgany-two",
        &[("near".to_string(), near), ("long".to_string(), long)],
    );
    let name = db.name();
    let target = Target::Db(name.as_path());
    let queries = Queries::write(&targets);
    for task in ["megablast", "blastn"] {
        same_reports(&queries, target, &["-task", task], "6", &[2, 4, 16]);
    }
}

// EXPERIMENT (LOSAT_X_BNQGANY): a database of the random subject of 5,100,000 letters alone, the
// subject's targets as queries: megablast and dc-megablast give one thread's report. In one batch
// at 4 threads, with the chunks as tasks (`CHUNK_TASKS`), their preliminary stages could be cut for
// an idle thread by default (`uncut=` and `cut=`; the switch's new side from the chunk tasks, its
// reference side from the one subject searched on the owner) and not with `LOSAT_X_BNQGANY=0`,
// which marks no side.
#[test]
fn a_long_subject_alone_in_chunks() {
    let (long, targets) = long_subject();
    let db = Db::make("losat-qgany-long", &[("long".to_string(), long)]);
    let name = db.name();
    let target = Target::Db(name.as_path());
    let queries = Queries::write(&targets);
    for task in ["megablast", "dc-megablast"] {
        same_reports(&queries, target, &["-task", task], "6", &[2, 4, 16]);
    }
    let args = ["-task", "megablast"];
    let reach = reach_support::Reach::new("qgany-long");
    let (expected, stderr) = search(
        &queries,
        target,
        &args,
        "6",
        4,
        &[ONE_BATCH, STATS, CHUNK_TASKS, reach.var()],
    );
    assert!(cuttable_stages(&stderr) > 0, "{stderr}");
    assert_eq!(reach.sides("LOSAT_X_BNQGANY"), (true, true));
    let reach = reach_support::Reach::new("qgany-long-off");
    let (report, stderr) = search(
        &queries,
        target,
        &args,
        "6",
        4,
        &[ONE_BATCH, STATS, CHUNK_TASKS, QGANY_OFF, reach.var()],
    );
    assert!(report == expected, "the report differs with the switch off");
    assert_eq!(stats_counts(&stderr).0, 0, "{stderr}");
    assert_eq!(cuttable_stages(&stderr), 0, "{stderr}");
    assert_eq!(reach.sides("LOSAT_X_BNQGANY"), (false, false));
}
