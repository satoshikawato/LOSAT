//! The seed stages of blastn chunks with the idle threads of the pool (`LOSAT_X_BNUNITS`,
//! `src/algorithm/blastn/blast_engine/x_bnunits.rs`), on whole searches.
//!
//! The switch is in the strict set (on unless it is `0`). On a pool of two threads or more every
//! chunk in the scope of the strips or partitioned stages (PAIRPAR, PAIRPARNA, PAIRPARDISC,
//! PAIRPARDISCARR) whose scan is more than one strip takes helpers, the claimants of its own
//! subject that offer themselves and the idle threads: its stage runs with those it finds at the
//! chunk's start, or from the grid point of the scan where one came, or not at all, and takes more
//! while it has strips to hand out; the subjects and the chunks stay tasks of the pool. With `=0` the stages take only a chunk that one
//! subject's owner searches by itself, in LOSAT_X_BNFEWSUBJ's shapes (`x_few_subj.rs`). Both are
//! LOSAT shapes of one search with one result, so the property under test is that the report does
//! not depend on the switch or on the thread count: each case's default search at 2 and 4 threads
//! (16 once) gives the bytes of the search at one thread and of the search with `=0` at the
//! largest count. With `LOSAT_X_STATS` the `[X_STATS] BNUNITS` line shows that the new path ran:
//! it counts every chunk in the stages' scope once, whatever its stage (`chunks=`, the same on
//! every run), and where the thread count is more than the threads that the search's subjects and
//! chunk tasks can hold at once, a long chunk of the last subject finds an idle thread (no thread
//! counts as idle while a subject is left to claim, and the claim of the last one ends that before
//! its search), so `at_start + splits` is more than zero, but on a full machine another subject's
//! look-ahead can hold every free thread for the whole of that chunk: the search is then repeated,
//! and one of `STAGE_TRIES` runs has to show a stage (elsewhere a stage at the start or a split
//! depends on the timing and is not checked; the bytes are). The search with `=0` has no idle
//! count and prints no such line. That those bytes equal NCBI's is the business of the fixtures
//! (`tests/blastn_regression_fixtures.py`): this file has no frozen NCBI bytes.
//!
//! The cases: the four tasks (megablast, dc-megablast and blastn on two subjects of about 300 kb,
//! blastn-short on a query block of more than 8000 letters, which PAIRPARNA needs); a subject of
//! two chunks (5 Mb and 0.2 Mb) by megablast and dc-megablast, and with lowercase stretches and
//! `-lcase_masking` (the stages cover a masked chunk's scan ranges); a query of 3,000 letters with
//! the diagonal array (PAIRPARDISCARR) in `-outfmt` 0, 5, 6 and 7; the subject of two chunks and
//! two others at 16 threads; 27 queries against a subject of two chunks (the per-query stages,
//! LOSAT_X_QGROUPPAR, under `=0`'s shape); query chunks (`CHUNK_SIZE`); and two databases made by
//! `losat makeblastdb`: a pyani-like one (a 1 kb and a long sequence, the query cut into 1,020
//! letter fragments, ANIb's options) and a Kaptive-like one (a long sequence and 40 short ones,
//! with masks for `-db_soft_mask`); and, for the ordered claim of a subject's chunks (stage D1,
//! `x_bnunits::x_claim_chunks`), a database subject of three chunks by megablast and dc-megablast,
//! with `-db_hard_mask`, and a subject of three chunks with `-lcase_masking`, at 2 and 16 threads,
//! a database subject of two chunks with a MegaBLAST index at 16 (chunks without a stage), and a
//! database subject of five chunks and a short one at 2 threads, unmasked and with
//! `-db_hard_mask` (the claim takes the chunks after a full batch); and, for a claimant that joins
//! its own subject's open chunk or else claims at once (stage D2c, `XChunkClaims::next_claim`), the
//! subject of three chunks among 40 short ones, as `-db` and as `-subject`, at 2 and 16 threads.
//! The line's `offers=` is 0 where no subject's chunks go to the ordered claim, and `joined=` is
//! above 0 only where a stage ran. Where a subject's chunks go to
//! the ordered claim, the line's `live_max=` is at least 1 (the lists alive at once); elsewhere it
//! is 0. For look-ahead on the batch's board (stage D2a, `x_bnunits::x_ahead_loop`), LC738874
//! against LC738868 alone at 2 and 16 threads (541 HSPs: both loops have look-ahead), where the
//! board's helpers ran at 16 threads;
//! in every case the line's `ahead_scratch_max=` (the board's scratches alive at once) is below the
//! threads, one of which is the loop's owner. Cut from the plan's matrix (DESIGN.md of line PAUD D2)
//! for the time of a debug build: the word sizes are the tasks' own (7 and 11 for blastn-short and blastn, no `-word_size`), 3
//! threads, 16 threads beyond four cases, `-db` beyond blastn and megablast, the other outfmts
//! beyond the diagonal array's case, and the masks beyond one task each.
//!
//! The query is LC738874 (287 kb, longer than 8000 letters: the stages take the diagonal hash),
//! and pieces of it. The subjects are LC738868 and LC738869 (two records), one record of 5.2 Mb
//! (LC738868, pseudo-random bases, LC738869, pseudo-random bases: two chunks of `MAX_DBSEQ_LEN`),
//! and pieces of them, written per call.

use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::TempFile;

const OFF: (&str, &str) = ("LOSAT_X_BNUNITS", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

fn letters(name: &str) -> String {
    std::fs::read_to_string(fasta(name))
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect()
}

/// The binary with no `LOSAT_*` variable that chooses a code path. `LOSAT_BLASTX_WORKER_LOG`
/// stays: a binary built with the `blastx-worker-probe` feature (`cargo test --all-features`, as in
/// CI) needs that file name as soon as a search has more than one thread, and it selects nothing.
fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
}

/// A FASTA file of `records` (name, letters) in a directory of its own (tests of this binary run in
/// parallel), removed with the file when the value is dropped (kept when the test panics).
fn subject_file(records: &[(&str, String)]) -> TempFile {
    let path = TempFile::keep_on_failure("losat-blastn-bnunits", "subject.fasta");
    let mut text = String::new();
    for (name, letters) in records {
        text.push('>');
        text.push_str(name);
        text.push('\n');
        for line in letters.as_bytes().chunks(80) {
            text.push_str(std::str::from_utf8(line).unwrap());
            text.push('\n');
        }
    }
    std::fs::write(&path, text).unwrap();
    path
}

/// A nucleotide database `db` made by `losat makeblastdb` from `records`, with `-mask_data` of
/// `masks` (ASN.1 text) when given, next to its FASTA file (the returned file, whose directory is
/// removed with it).
fn database(records: &[(&str, String)], masks: Option<&str>) -> (TempFile, PathBuf) {
    let input = subject_file(records);
    let dir = input.parent().unwrap().to_path_buf();
    let db = dir.join("db");
    let mut command = losat();
    command
        .arg("makeblastdb")
        .arg("-in")
        .arg(&input)
        .args(["-dbtype", "nucl", "-out"])
        .arg(&db);
    if let Some(masks) = masks {
        let path = dir.join("masks.asnt");
        std::fs::write(&path, masks).unwrap();
        command.arg("-mask_data").arg(path);
    }
    let output = command.output().expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    (input, db)
}

/// The ASN.1 text for `makeblastdb -mask_data` of `masks` (the local id of a sequence is its
/// ordinal from 1 in a FASTA file without `-parse_seqids`; ranges from and to, both included), in
/// the form of `blastn_db_soft_long.rs`, whose masks `-db_soft_mask 11` reads.
fn mask_data(masks: &[(u32, &[(usize, usize)])]) -> String {
    let locations: Vec<String> = masks
        .iter()
        .map(|(id, ranges)| {
            let items: Vec<String> = ranges
                .iter()
                .map(|(from, to)| {
                    format!(
                        "        {{\n          from {from},\n          to {to},\n          id local id {id}\n        }}"
                    )
                })
                .collect();
            format!("      packed-int {{\n{}\n      }}", items.join(",\n"))
        })
        .collect();
    format!(
        "Blast-db-mask-info ::= {{\n  algo-id 2,\n  algo-program dust,\n  algo-options \"bnunits\",\n  \
         masks {{\n    masks {{\n{}\n    }},\n    more FALSE\n  }}\n}}\n",
        locations.join(",\n")
    )
}

/// LC738868 and LC738869, two records of one 5 Mb unit each.
fn two_subjects() -> TempFile {
    subject_file(&[
        ("LC738868", letters("LC738868.fasta")),
        ("LC738869", letters("LC738869.fasta")),
    ])
}

/// 5,200,000 letters (two chunks): LC738868, pseudo-random bases, LC738869, pseudo-random bases.
fn long_letters() -> String {
    let (first, second) = (letters("LC738868.fasta"), letters("LC738869.fasta"));
    let filler = 5_200_000 - first.len() - second.len();
    let mut state: u32 = 12345;
    let mut random = (0..filler).map(|_| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12345) & 0x7fff_ffff;
        b"ACGT"[((state >> 16) & 3) as usize] as char
    });
    let mut letters = first;
    letters.extend(random.by_ref().take(filler / 2));
    letters.push_str(&second);
    letters.extend(random);
    assert_eq!(letters.len(), 5_200_000);
    letters
}

/// One record of `long_letters`.
fn long_subject() -> TempFile {
    subject_file(&[("long", long_letters())])
}

/// `letters` with 2,000 lowercase letters every 50 kb (from 10 kb on): masks for
/// `-lcase_masking`.
fn lowercase_stretches(letters: &str) -> String {
    let mut text = letters.to_string();
    let mut at = 10_000;
    while at + 2000 <= text.len() {
        let stretch = text[at..at + 2000].to_ascii_lowercase();
        text.replace_range(at..at + 2000, &stretch);
        at += 50_000;
    }
    text
}

/// What a search searches: `-subject <file>` or `-db <name>`.
#[derive(Clone, Copy)]
enum Target<'a> {
    Subject(&'a Path),
    Db(&'a Path),
}

/// One search: the query, the target, the task and the other arguments (`-outfmt 6` unless they
/// name one), and variables of every run that are not switches (`CHUNK_SIZE`).
struct Search<'a> {
    query: &'a Path,
    target: Target<'a>,
    args: &'a [&'a str],
    env: &'a [(&'a str, &'a str)],
}

impl Search<'_> {
    /// The search at `threads` threads with `switches`: the report on standard output and the
    /// standard error.
    fn run(&self, threads: u32, switches: &[(&str, &str)]) -> (Vec<u8>, String) {
        let mut command = losat();
        command.arg("blastn").arg("-query").arg(self.query);
        match self.target {
            Target::Subject(subject) => command.arg("-subject").arg(subject),
            Target::Db(db) => command.arg("-db").arg(db),
        };
        command.args(self.args);
        if !self.args.contains(&"-outfmt") {
            command.args(["-outfmt", "6"]);
        }
        let output = command
            .args(["-num_threads", &threads.to_string()])
            .envs(self.env.iter().copied())
            .envs(switches.iter().copied())
            .output()
            .expect("run LOSAT");
        let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
        assert!(
            output.status.success(),
            "{:?} {switches:?} threads {threads}: {stderr}",
            self.args
        );
        (output.stdout, stderr)
    }
}

/// Panics with the first line where `report` differs from `expected` (`what`: the search).
fn assert_same(report: &[u8], expected: &[u8], what: &str) {
    if report == expected {
        return;
    }
    let (report, expected) = (
        String::from_utf8_lossy(report),
        String::from_utf8_lossy(expected),
    );
    let line = report
        .lines()
        .zip(expected.lines())
        .position(|(a, b)| a != b)
        .unwrap_or_else(|| report.lines().count().min(expected.lines().count()));
    panic!(
        "{what}: the report differs at line {}:\n got:      {:?}\n expected: {:?}",
        line + 1,
        report.lines().nth(line),
        expected.lines().nth(line)
    );
}

/// The counts of the `[X_STATS] BNUNITS` line of `stderr`: the chunks in the stages' scope on a
/// pool and those whose stage ran from the start, from a split and not at all (`chunks=`,
/// `at_start=`, `splits=`, `none=`), and the most chunk hit lists of the ordered claims alive at
/// once (`live_max=`), and the most look-ahead scratches of one query batch's board alive at once
/// (`ahead_scratch_max=`, stage D2a), and the participants that joined a stage after its start and
/// the claimants' offers that a stage took up (`joined=`, `offers=`, stage D2c); zeros without the
/// line (no such chunk, no claim and no board scratch).
fn bnunits(stderr: &str) -> [u64; 8] {
    let Some(line) = stderr
        .lines()
        .find(|line| line.starts_with("[X_STATS] BNUNITS "))
    else {
        return [0; 8];
    };
    [
        "chunks=",
        "at_start=",
        "splits=",
        "none=",
        "live_max=",
        "ahead_scratch_max=",
        "joined=",
        "offers=",
    ]
    .map(|name| {
        line.split_whitespace()
            .find_map(|field| field.strip_prefix(name))
            .and_then(|value| value.parse().ok())
            .unwrap_or_else(|| panic!("no {name} in: {line}"))
    })
}

/// The searches of one case, each with the report of the search at one thread (`expected`): the
/// default search with LOSAT_X_STATS at each count of `threads`, whose `[X_STATS] BNUNITS` line
/// counts `chunks` chunks (`None`: some), a chunk list of an ordered claim (`live_max=` at least
/// 1: a subject of more than one chunk job, whose chunks go to the claim at two threads or more,
/// `x_bnunits::x_claim_chunks`) and, where the count is more than `busy` (the most threads the
/// search's subjects and chunk tasks hold at once), a stage at the start or from a split, and
/// fewer look-ahead board scratches at once than threads (`ahead_scratch_max=`, stage D2a), no late
/// participant (`joined=`) without a stage and no offer taken up (`offers=`) without an ordered
/// claim, whose claimants make them (stage D2c); then the search with `LOSAT_X_BNUNITS=0` at the largest count, without the line. Returns
/// `expected` and the standard error of the search with `=0`.
fn check(
    search: &Search<'_>,
    threads: &[u32],
    chunks: Option<u64>,
    busy: u32,
) -> (Vec<u8>, String) {
    check_claims(search, threads, chunks, busy, true)
}

/// `check` for a case whose subjects are one chunk job each: no ordered claim (`live_max=0`).
fn check_unclaimed(
    search: &Search<'_>,
    threads: &[u32],
    chunks: Option<u64>,
    busy: u32,
) -> (Vec<u8>, String) {
    check_claims(search, threads, chunks, busy, false)
}

/// The runs in which a stage has to show where the thread count leaves a thread free (the module
/// text): on a full machine another subject's look-ahead can hold those threads in one of them.
const STAGE_TRIES: usize = 3;

/// `check`, with an ordered claim on every run at two threads or more (`claimed`) or with none.
fn check_claims(
    search: &Search<'_>,
    threads: &[u32],
    chunks: Option<u64>,
    busy: u32,
    claimed: bool,
) -> (Vec<u8>, String) {
    let what = search.args.join(" ");
    let (expected, stderr) = search.run(1, &[]);
    assert!(!expected.is_empty(), "{what}: no hits");
    if search.env.is_empty() {
        assert_eq!(stderr, "", "{what}");
    }
    for &count in threads {
        let (report, stderr) = search.run(count, &[STATS]);
        assert_same(&report, &expected, &format!("{what} at {count} threads"));
        let [counted, at_start, splits, _, live_max, ahead_scratch_max, joined, offers] =
            bnunits(&stderr);
        assert!(
            ahead_scratch_max < u64::from(count),
            "{what} at {count} threads: as many board scratches at once as threads: {stderr}"
        );
        assert!(
            joined == 0 || at_start + splits > 0,
            "{what} at {count} threads: a late participant without a stage: {stderr}"
        );
        assert!(
            claimed || offers == 0,
            "{what} at {count} threads: an offer without an ordered claim: {stderr}"
        );
        match chunks {
            Some(chunks) => assert_eq!(counted, chunks, "{what} at {count} threads: {stderr}"),
            None => assert!(counted > 0, "{what} at {count} threads: {stderr}"),
        }
        if claimed {
            assert!(
                live_max >= 1,
                "{what} at {count} threads: no ordered claim: {stderr}"
            );
        } else {
            assert_eq!(
                live_max, 0,
                "{what} at {count} threads: an ordered claim: {stderr}"
            );
        }
        if count > busy {
            let staged = at_start + splits > 0
                || (1..STAGE_TRIES).any(|_| {
                    let (report, stderr) = search.run(count, &[STATS]);
                    assert_same(&report, &expected, &format!("{what} at {count} threads"));
                    let [_, at_start, splits, ..] = bnunits(&stderr);
                    at_start + splits > 0
                });
            assert!(
                staged,
                "{what} at {count} threads: no stage ran in {STAGE_TRIES} runs: {stderr}"
            );
        }
    }
    let most = *threads.iter().max().unwrap();
    let (report, stderr) = search.run(most, &[OFF, STATS]);
    assert_same(
        &report,
        &expected,
        &format!("{what} at {most} threads with {OFF:?}"),
    );
    assert_eq!(bnunits(&stderr), [0; 8], "{what} with {OFF:?}: {stderr}");
    (expected, stderr)
}

/// LC738874 against the two subjects (one chunk each, two subjects' searches at once).
fn two_subjects_case(task_args: &[&str]) {
    let (query, subject) = (fasta("LC738874.fasta"), two_subjects());
    let search = Search {
        query: &query,
        target: Target::Subject(&subject),
        args: task_args,
        env: &[],
    };
    check_unclaimed(&search, &[2, 4], Some(2), 2);
}

#[test]
fn two_subjects_megablast() {
    two_subjects_case(&["-task", "megablast"]);
}

// Look-ahead on the batch's board (stage D2a, `x_bnunits::x_ahead_loop`): LC738874 against LC738868 alone by
// megablast, whose report holds 541 HSPs (more than twice the look-ahead window of 16, so the
// traceback loop and the preliminary loop have look-ahead): the one-thread report at 2 and 16
// threads and with `=0`, and at 16 threads, where the other threads have no subject, look-ahead
// helpers ran (a scratch of the board was alive), at most one scratch at once per thread beside the
// loop's owner.
#[test]
fn look_ahead_units_on_one_subject() {
    let query = fasta("LC738874.fasta");
    let subject = subject_file(&[("LC738868", letters("LC738868.fasta"))]);
    let search = Search {
        query: &query,
        target: Target::Subject(&subject),
        args: &["-task", "megablast"],
        env: &[],
    };
    let (expected, _) = check_unclaimed(&search, &[2, 16], Some(1), 1);
    let hsps = expected.iter().filter(|&&byte| byte == b'\n').count();
    assert!(hsps >= 2 * 16, "{hsps} HSPs: no look-ahead");
    let (_, stderr) = search.run(16, &[STATS]);
    let ahead_scratch_max = bnunits(&stderr)[5];
    assert!(
        (1..=15).contains(&ahead_scratch_max),
        "16 threads: {ahead_scratch_max} board scratches at once: {stderr}"
    );
}

#[test]
fn two_subjects_dc_megablast() {
    two_subjects_case(&["-task", "dc-megablast"]);
}

#[test]
fn two_subjects_blastn() {
    two_subjects_case(&["-task", "blastn"]);
}

// blastn-short (word size 7, PAIRPARNA) on a query block of more than 8000 letters (9,000 letters
// of LC738874: the diagonal hash, without which the stage does not run), with blastn-short's
// expect value of short queries cut to 1e-5 (as in `blastn_db_soft_long.rs`).
#[test]
fn blastn_short_on_a_query_block_of_more_than_8000_letters() {
    let query = subject_file(&[(
        "piece",
        letters("LC738874.fasta")[100_000..109_000].to_string(),
    )]);
    let subject = two_subjects();
    let search = Search {
        query: &query,
        target: Target::Subject(&subject),
        args: &["-task", "blastn-short", "-evalue", "1e-5"],
        env: &[],
    };
    check_unclaimed(&search, &[2, 4], Some(2), 2);
}

// One subject of two chunks, 5 Mb and 0.2 Mb: its owner and its two chunk tasks hold three
// threads at most, so at 4 threads a stage runs at the start of a chunk or from a split; at 2
// threads the short chunk ends early and the long one may split.
fn a_subject_of_two_chunks(task: &str) {
    let (query, subject) = (fasta("LC738874.fasta"), long_subject());
    let search = Search {
        query: &query,
        target: Target::Subject(&subject),
        args: &["-task", task],
        env: &[],
    };
    check(&search, &[2, 4], Some(2), 3);
}

#[test]
fn a_subject_of_two_chunks_megablast() {
    a_subject_of_two_chunks("megablast");
}

#[test]
fn a_subject_of_two_chunks_dc_megablast() {
    a_subject_of_two_chunks("dc-megablast");
}

// `-lcase_masking` on the subject of two chunks with lowercase stretches (many scan ranges per
// chunk, which the stages and the splits cover): the masks change the report, which is the
// one-thread one at 2 and 4 threads and with `=0`.
#[test]
fn lowercase_masking_on_a_subject_of_two_chunks() {
    let query = fasta("LC738874.fasta");
    let subject = subject_file(&[("long", lowercase_stretches(&long_letters()))]);
    let args = ["-task", "megablast", "-lcase_masking"];
    let search = Search {
        query: &query,
        target: Target::Subject(&subject),
        args: &args,
        env: &[],
    };
    let (expected, _) = check(&search, &[2, 4], Some(2), 3);
    let unmasked = Search {
        args: &args[..2],
        ..search
    };
    let (report, _) = unmasked.run(1, &[]);
    assert!(report != expected, "the masks change nothing");
}

// A query block of at most 8000 letters with both strands has the diagonal array, whose stages
// are LOSAT_X_PAIRPARDISCARR's: dc-megablast of 3,000 letters of LC738874 against the two subjects,
// in the tabular, pairwise, XML and commented tabular reports.
#[test]
fn a_short_query_with_the_diagonal_array_in_four_report_formats() {
    let query = subject_file(&[(
        "piece",
        letters("LC738874.fasta")[100_000..103_000].to_string(),
    )]);
    let subject = two_subjects();
    for outfmt in ["0", "5", "6", "7"] {
        let search = Search {
            query: &query,
            target: Target::Subject(&subject),
            args: &["-task", "dc-megablast", "-outfmt", outfmt],
            env: &[],
        };
        check_unclaimed(&search, &[4], Some(2), 2);
    }
}

// The subject of two chunks, LC738869 and LC738868 (four chunks; three subjects' searches and two
// chunk tasks at most) at 16 threads, more than a CI runner has cores.
#[test]
fn a_long_subject_and_two_others_at_16_threads() {
    let (first, second) = (letters("LC738868.fasta"), letters("LC738869.fasta"));
    let query = fasta("LC738874.fasta");
    let subject = subject_file(&[
        ("long", long_letters()),
        ("LC738869", second),
        ("LC738868", first),
    ]);
    for task in ["dc-megablast", "megablast"] {
        let search = Search {
            query: &query,
            target: Target::Subject(&subject),
            args: &["-task", task],
            env: &[],
        };
        check(&search, &[16], Some(4), 5);
    }
}

// 27 queries of 10 kb cut from LC738868 (3,000 letters on, as `blastn_qgroup_par.rs` cuts them)
// against a record of 4,990,000 pseudo-random bases and LC738868 (two chunks; the hits in the
// second), blastn at 4 threads: the one-thread report by default and with `=0`, whose shape runs
// the per-query gapped stages (LOSAT_X_QGROUPPAR, strict set) on the chunks after the first of a
// subject its owner searches by itself (LOSAT_X_BNFEWSUBJ), as the counters of `LOSAT_X_STATS`
// show.
#[test]
fn per_query_stages_on_a_later_chunk_give_the_one_thread_report() {
    let first = letters("LC738868.fasta");
    let pieces: Vec<(String, String)> = (0..27)
        .map(|i| {
            let start = 3000 + i * 10_000;
            (format!("p{i}"), first[start..start + 10_000].to_string())
        })
        .collect();
    let pieces: Vec<(&str, String)> = pieces
        .iter()
        .map(|(name, letters)| (name.as_str(), letters.clone()))
        .collect();
    let query = subject_file(&pieces);
    let mut state: u32 = 12345;
    let mut letters_of_tail: String = (0..4_990_000)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12345) & 0x7fff_ffff;
            b"ACGT"[((state >> 16) & 3) as usize] as char
        })
        .collect();
    letters_of_tail.push_str(&first);
    let subject = subject_file(&[("tail", letters_of_tail)]);
    let search = Search {
        query: &query,
        target: Target::Subject(&subject),
        args: &["-task", "blastn"],
        env: &[],
    };
    // The query batches (BLASTN's batch-size mixer) each search the tail's two chunks: their count
    // depends on the first batch's extensions, so `chunks=` is only checked to be above 0.
    let (_, stderr) = check(&search, &[4], None, 3);
    let prefix = "[X_STATS] QGROUPPAR prelim=";
    let line = stderr
        .lines()
        .find(|line| line.starts_with(prefix))
        .unwrap_or_else(|| panic!("no QGROUPPAR line:\n{stderr}"));
    let prelim: u64 = line[prefix.len()..]
        .split_whitespace()
        .next()
        .and_then(|value| value.parse().ok())
        .unwrap_or_else(|| panic!("{line}"));
    assert!(prelim >= 2, "{line}");
}

// A query split into query chunks (`CHUNK_SIZE`, as NCBI reads it): the batch's own call has no
// lookup table (its traceback only); each query chunk's call has the stages. The report is the
// one-thread one (the calls' chunks are counted; whether they run at once is not this test's).
#[test]
fn query_chunks_give_the_one_thread_report() {
    let (query, subject) = (fasta("LC738874.fasta"), two_subjects());
    let search = Search {
        query: &query,
        target: Target::Subject(&subject),
        args: &["-task", "megablast"],
        env: &[("CHUNK_SIZE", "100000")],
    };
    check_unclaimed(&search, &[4], None, u32::MAX);
}

// pyani-like (ANIb): a database of a 1 kb sequence and a long one (LC738868), the query (LC738874)
// cut into 1,020 letter fragments (about 280 records), blastn with ANIb's options.
#[test]
fn a_pyani_like_database() {
    let long = letters("LC738868.fasta");
    let short = long[50_000..51_000].to_string();
    let (_input, db) = database(&[("short1k", short), ("LC738868", long)], None);
    let query_letters = letters("LC738874.fasta");
    let fragments: Vec<(String, String)> = query_letters
        .as_bytes()
        .chunks(1020)
        .enumerate()
        .map(|(i, piece)| {
            (
                format!("frag{i}"),
                std::str::from_utf8(piece).unwrap().to_string(),
            )
        })
        .collect();
    let fragments: Vec<(&str, String)> = fragments
        .iter()
        .map(|(name, letters)| (name.as_str(), letters.clone()))
        .collect();
    let query = subject_file(&fragments);
    let search = Search {
        query: &query,
        target: Target::Db(&db),
        args: &[
            "-task",
            "blastn",
            "-xdrop_gap_final",
            "150",
            "-dust",
            "no",
            "-evalue",
            "1e-15",
        ],
        env: &[],
    };
    check_unclaimed(&search, &[2, 4], None, 2);
}

// Kaptive-like: a database of a long sequence (LC738869, first) and 40 short ones (2,000 letters
// of LC738868 every 7,000), with masks on the long one and on the second short one, made by
// `makeblastdb -mask_data` from ASN.1 text (as in `blastn_db_soft_long.rs`), searched with
// `-db_soft_mask`: 41 one-chunk subjects, more than the threads, so whether a stage runs at the
// start or from a split depends on the timing; the masks change the report.
#[test]
fn a_kaptive_like_database_with_db_soft_mask() {
    let first = letters("LC738868.fasta");
    let mut records = vec![("long".to_string(), letters("LC738869.fasta"))];
    records.extend((0..40).map(|i| {
        (
            format!("s{i}"),
            first[i * 7000..i * 7000 + 2000].to_string(),
        )
    }));
    let records: Vec<(&str, String)> = records
        .iter()
        .map(|(name, letters)| (name.as_str(), letters.clone()))
        .collect();
    let masks: [(u32, &[(usize, usize)]); 2] =
        [(1, &[(0, 99_999), (150_000, 150_999)]), (3, &[(0, 1999)])];
    let masks = mask_data(&masks);
    let (_input, db) = database(&records, Some(masks.as_str()));
    let query = fasta("LC738874.fasta");
    let args = ["-task", "megablast", "-db_soft_mask", "11"];
    let search = Search {
        query: &query,
        target: Target::Db(&db),
        args: &args,
        env: &[],
    };
    let (expected, _) = check_unclaimed(&search, &[2, 4], None, u32::MAX);
    let unmasked = Search {
        args: &args[..2],
        ..search
    };
    let (report, _) = unmasked.run(1, &[]);
    assert!(report != expected, "the masks change nothing");
}

// Stage D1 (`x_bnunits::x_claim_chunks`): the chunks of a subject that go to the pool are
// claimed in order by the subject's thread and the pool's, and each list is merged as it comes in
// chunk order. The subject of three chunks: `long_letters` twice (10.4 Mb; the hits of the first
// copy again in the second, so a chunk lost or merged out of order changes the report).
fn three_chunk_letters() -> String {
    let once = long_letters();
    let mut letters = once.clone();
    letters.push_str(&once);
    letters
}

// A database of the subject of three chunks, by megablast and dc-megablast at 2 and 16 threads:
// the one-thread report by default and with `=0`.
#[test]
fn a_database_subject_of_three_chunks() {
    let (_input, db) = database(&[("long3", three_chunk_letters())], None);
    let query = fasta("LC738874.fasta");
    for task in ["megablast", "dc-megablast"] {
        let search = Search {
            query: &query,
            target: Target::Db(&db),
            args: &["-task", task],
            env: &[],
        };
        check(&search, &[2, 16], Some(3), 4);
    }
}

/// The subject of three chunks (`three_chunk_letters`) after 20 short subjects and before 20 more:
/// pieces of LC738868 every 7,000 letters, 2,000 and 400 letters long by turns. A dc-megablast scan
/// (step 1) of 2,000 letters is four strips of `MIN_STRIP` (512 grid points), which a stage can
/// share, and one of 400 letters a single strip, which it cannot.
fn three_chunks_among_short_subjects() -> Vec<(String, String)> {
    let pieces = letters("LC738868.fasta");
    let short = |i: usize| {
        let (start, length) = (i * 7000, if i.is_multiple_of(2) { 2000 } else { 400 });
        (format!("s{i}"), pieces[start..start + length].to_string())
    };
    let mut records: Vec<(String, String)> = (0..20).map(short).collect();
    records.push(("long3".to_string(), three_chunk_letters()));
    records.extend((20..40).map(short));
    records
}

/// LC738874 against `three_chunks_among_short_subjects` by dc-megablast at 2 and 16 threads: the
/// long subject's chunks go to the ordered claim, and each of the 43 chunks is counted once. The
/// short subjects keep the threads busy, so whether a stage runs depends on the timing.
fn three_chunks_among_short_subjects_case(target: Target<'_>) {
    let query = fasta("LC738874.fasta");
    let search = Search {
        query: &query,
        target,
        args: &["-task", "dc-megablast"],
        env: &[],
    };
    check(&search, &[2, 16], Some(43), u32::MAX);
}

/// Stage D2c (`x_bnunits::XChunkClaims::next_claim`) in a pass over a database: a claimant of the
/// long subject offers itself to that subject's open chunk or claims the next one at once, while
/// the short subjects' chunks start, share their scans and end around it. Guards the report: a
/// chunk lost, searched twice or merged out of order, a strip lost or folded twice when a
/// participant joins a stage late, or a list that depends on who helped, differs from the
/// one-thread report or from that of `=0`; a claimant that is never woken hangs the search. (That
/// no other subject's chunk holds up a claim is a matter of time, not of the report: the unit tests
/// of `x_bnunits.rs` have it.)
#[test]
fn a_database_subject_of_three_chunks_among_short_subjects() {
    let records = three_chunks_among_short_subjects();
    let records: Vec<(&str, String)> = records
        .iter()
        .map(|(name, letters)| (name.as_str(), letters.clone()))
        .collect();
    let (_input, db) = database(&records, None);
    three_chunks_among_short_subjects_case(Target::Db(&db));
}

/// The same subjects as `-subject`: guards the same in the pass over the records of a FASTA file,
/// which is not the database's (`x_db_stream`).
#[test]
fn a_fasta_subject_of_three_chunks_among_short_subjects() {
    let records = three_chunks_among_short_subjects();
    let records: Vec<(&str, String)> = records
        .iter()
        .map(|(name, letters)| (name.as_str(), letters.clone()))
        .collect();
    let subject = subject_file(&records);
    three_chunks_among_short_subjects_case(Target::Subject(&subject));
}

// `-db_hard_mask` on the database subject of three chunks with masks that cut it into five
// ranges (the hard-masked instance, `HARD`: its chunks are the ranges', and they make three jobs
// of 3.99, 2.89 and 3.35 Mb, `next_chunk_batch`): the mask at 5.3 Mb lies in the second copy's
// LC738868 and drops its hits there (the others lie in filler), so the masks change the report,
// which is the one-thread one at 2 and 16 threads and with `=0`.
#[test]
fn db_hard_mask_on_a_database_subject_of_three_chunks() {
    let masks: [(u32, &[(usize, usize)]); 1] = [(
        1,
        &[
            (1_000_000, 1_009_999),
            (4_000_000, 4_099_999),
            (5_300_000, 5_309_999),
            (7_000_000, 7_049_999),
        ],
    )];
    let masks = mask_data(&masks);
    let (_input, db) = database(&[("long3", three_chunk_letters())], Some(masks.as_str()));
    let query = fasta("LC738874.fasta");
    let args = ["-task", "megablast", "-db_hard_mask", "11"];
    let search = Search {
        query: &query,
        target: Target::Db(&db),
        args: &args,
        env: &[],
    };
    let (expected, _) = check(&search, &[2, 16], None, 5);
    let unmasked = Search {
        args: &args[..2],
        ..search
    };
    let (report, _) = unmasked.run(1, &[]);
    assert!(report != expected, "the masks change nothing");
}

// `-lcase_masking` on the subject of three chunks with lowercase stretches (`-subject`), by
// megablast at 2 and 16 threads.
#[test]
fn lowercase_masking_on_a_subject_of_three_chunks() {
    let query = fasta("LC738874.fasta");
    let subject = subject_file(&[("long3", lowercase_stretches(&three_chunk_letters()))]);
    let args = ["-task", "megablast", "-lcase_masking"];
    let search = Search {
        query: &query,
        target: Target::Subject(&subject),
        args: &args,
        env: &[],
    };
    check(&search, &[2, 16], Some(3), 4);
}

// A database subject of two chunks with a MegaBLAST index (`-use_index true`): its chunks go to the
// ordered claim but to no stage (`chunks=0`; the indexed word finder replaces the scan). The
// one-thread report at 16 threads and with `=0`.
#[test]
fn an_indexed_database_subject_of_two_chunks() {
    let (_input, db) = database(&[("long", long_letters())], None);
    let output = losat()
        .arg("makembindex")
        .arg("-input")
        .arg(&db)
        .output()
        .expect("run losat makembindex");
    assert!(
        output.status.success(),
        "makembindex: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let query = fasta("LC738874.fasta");
    let search = Search {
        query: &query,
        target: Target::Db(&db),
        args: &["-task", "megablast", "-use_index", "true"],
        env: &[],
    };
    check(&search, &[16], Some(0), 16);
}

// The claim takes the chunks after a full batch (`prelim_subject::x_claim_subject_chunks`): a
// database of `long_letters` four times and LC738868 once more (21.1 Mb, five chunks; the hits of
// the first copy again in each later one, and LC738868's at the end, in the fifth chunk, the one
// the rest cuts) and LC738868, by megablast at 2 threads, whose batches hold four jobs: the first
// batch goes to the claim with the fifth job cut after it, unmasked (a job per chunk) and with
// `-db_hard_mask` (six ranges, five jobs of 3.99-4.80 Mb: `x_cut_rest_jobs`; the mask at 15.7 Mb
// lies in the fourth copy's LC738868 and drops its hits there, so the masks change the report; the
// fourth and fifth ranges make one job; the sixth range, the rest's job, holds the fourth copy's
// LC738869 and the last LC738868). The long subject's claim runs inside the pass
// over the database (`x_db_stream`, which finds the registry on the pool). Catches a chunk of the
// rest lost, searched twice or merged out of order: each report is the one-thread one and that of
// `=0`, and the rest's job has hits.
#[test]
fn the_claim_takes_the_chunks_after_a_full_batch() {
    let records = [
        (
            "long4",
            long_letters().repeat(4) + &letters("LC738868.fasta"),
        ),
        ("LC738868", letters("LC738868.fasta")),
    ];
    let query = fasta("LC738874.fasta");
    let (_input, db) = database(&records, None);
    let search = Search {
        query: &query,
        target: Target::Db(&db),
        args: &["-task", "megablast"],
        env: &[],
    };
    let (unmasked, _) = check(&search, &[2], None, 2);
    let masks: [(u32, &[(usize, usize)]); 1] = [(
        1,
        &[
            (4_000_000, 4_009_999),
            (8_000_000, 8_009_999),
            (12_000_000, 12_009_999),
            (15_700_000, 15_709_999),
            (16_300_000, 16_309_999),
        ],
    )];
    let masks = mask_data(&masks);
    let (_masked_input, masked_db) = database(&records, Some(masks.as_str()));
    let search = Search {
        query: &query,
        target: Target::Db(&masked_db),
        args: &["-task", "megablast", "-db_hard_mask", "11"],
        env: &[],
    };
    let (masked, _) = check(&search, &[2], None, 2);
    assert!(masked != unmasked, "the masks change nothing");
}

/// A chunk whose gapped loop takes its initial hits in more than one piece
/// (`prelim_hsp_list::x_give_back_hits`: 65,536 at a time): a query of 30 copies of a 200-letter
/// unit and a subject of 2,300, so that every pair of copies is an HSP of its own (69,000, which
/// the report's lines show). Pseudo-random letters follow each copy, 50 in the query and 100 in the
/// subject: with as many in both, the next pair of copies lies on the same diagonal and the
/// traceback's extension joins the two. Catches a hit lost, read
/// twice or taken out of order where one piece ends and the next begins.
#[test]
fn more_initial_hits_than_the_gapped_loop_takes_at_once() {
    let mut state: u32 = 2_026;
    let mut random = |n: usize| -> String {
        (0..n)
            .map(|_| {
                state = state.wrapping_mul(1_103_515_245).wrapping_add(12345) & 0x7fff_ffff;
                b"ACGT"[((state >> 16) & 3) as usize] as char
            })
            .collect()
    };
    let unit = random(200);
    let mut copies = |n: usize, between: usize| -> String {
        (0..n).map(|_| unit.clone() + &random(between)).collect()
    };
    let (query, subject) = (
        subject_file(&[("copies30", copies(30, 50))]),
        subject_file(&[("copies2300", copies(2_300, 100))]),
    );
    let search = Search {
        query: &query,
        target: Target::Subject(&subject),
        args: &["-task", "megablast", "-dust", "no"],
        env: &[],
    };
    let (expected, _) = check_unclaimed(&search, &[2], Some(1), 1);
    let lines = expected.iter().filter(|&&byte| byte == b'\n').count();
    assert!(lines > 65_536, "{lines} HSPs");
}
