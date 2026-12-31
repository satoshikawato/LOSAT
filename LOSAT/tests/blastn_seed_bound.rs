//! The seed bound of blastn's exact ungapped extension (`LOSAT_X_BNSEEDBOUND`, `SeedBound` in
//! `src/algorithm/blastn/x_ungap_count.rs`) and the form in which the word finders ask it
//! (`LOSAT_X_BNFLANKS`), on whole searches.
//!
//! Both switches are in the strict set (on unless they are `0`). With the bound, a seed whose score
//! cannot reach the ungapped cutoff, by an upper bound from the matches and mismatches among the
//! eight letters on each side of its word, is not extended: it gets the failed extension's record,
//! as the extension would have given it. With `LOSAT_X_BNFLANKS` the seed is first held against the
//! largest X-drop and the smallest cutoff of all contexts, on subject letters unpacked once for the
//! seeds of a word, and then, if it is left, against its context's own; at `0` against its context's
//! alone. With `LOSAT_X_BNSEEDBOUND` at `0` every seed is extended, as in the reference code. So the
//! property under test is that the search does not depend on them: the report, the standard error
//! and the exit status of each search equal those with either at `0`. The cases (one and two
//! threads, unless they say otherwise):
//! - `-task blastn-short` (reward 1, penalty -3, where the bound rejects most seeds) with a query
//!   block that takes the diagonal hash (at two threads the strips of `LOSAT_X_PAIRPARNA`) and one
//!   that takes the diagonal array, `-task blastn -word_size 7`, and blastn-short with reward 2 and
//!   penalty -3; at one thread blastn-short in two-hit mode (`-window_size 40`: the bound asks only
//!   for a word within the window of its diagonal's last hit, the second word of a pair, which runs
//!   no off-diagonal search) on both query files;
//! - contexts whose cutoffs differ, one of them too short for a word, and seeds at both ends of the
//!   subject; subjects with no room, or room for one seed, between their ends; and a database whose
//!   sequences each have cutoffs of their own, on the array and, at one and four threads, on the hash;
//! - at four threads, a database whose sequences the workers search without the history of the
//!   one-thread diagonal hash (`src/algorithm/blastn/blast_engine/diag_spec.rs`), so that the
//!   hand-over scans some of them a second time, and one of them is searched again: against one
//!   thread as well, whose decisions the check of the rejected seeds' inserts has to give; and the
//!   same database in two-hit mode, at one and four threads.
//!
//! Under `LOSAT_X_STATS` the searches print the seeds that the bound rejected (`[X_STATS]
//! BNSEEDBOUND rejected=N`): none with it at `0`, and the same number, more than none, whichever way
//! it is asked; and with `LOSAT_X_BNFLANKS` which of the two questions rejected them (`[X_STATS]
//! BNFLANKS batch=N context=N extended=N`). That the bytes equal NCBI's is the business of the
//! blastn-short fixtures (`tests/blastn_regression_fixtures.py`).
//!
//! The inputs are those of `tests/blastn_pairpar_na.rs`: one subject (LC738868) and short queries
//! cut from it, 820 queries of 19,673 letters (the diagonal hash) or 100 24-mers (the array), every
//! third one reverse-complemented and every fortieth with its first ten letters in lower case; the
//! query files and subjects of the other cases are cut from it too.

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::OnceLock;

const OFF: (&str, &str) = ("LOSAT_X_BNSEEDBOUND", "0");
const FLANKS_OFF: (&str, &str) = ("LOSAT_X_BNFLANKS", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

/// The letters of the subject fixture LC738868 (306,008 bases, no ambiguity).
fn subject_letters() -> Vec<u8> {
    let text = std::fs::read(fixture("LC738868.fasta")).expect("subject fixture");
    text.split(|&b| b == b'\n')
        .skip(1)
        .flatten()
        .copied()
        .filter(u8::is_ascii_alphabetic)
        .map(|b| b.to_ascii_uppercase())
        .collect()
}

/// A query file written once per test binary: `count` queries cut from the subject at evenly
/// spaced offsets, of the lengths `length(i)`, every third one reverse-complemented, and every
/// fortieth with its first ten letters in lower case.
fn query_file(name: &str, count: usize, length: impl Fn(usize) -> usize) -> PathBuf {
    let subject = subject_letters();
    let step = (subject.len() - 40) / count;
    let mut text = String::new();
    for i in 0..count {
        let len = length(i);
        let mut seq = subject[i * step..i * step + len].to_vec();
        if i % 3 == 1 {
            seq = reverse_complement(&seq);
        }
        if i % 40 == 7 {
            seq[..10].make_ascii_lowercase();
        }
        text.push_str(&format!(
            ">{name}_{i}\n{}\n",
            String::from_utf8(seq).unwrap()
        ));
    }
    write_file(&format!("{name}.fa"), &text)
}

/// The file `name` with `text` in this process's directory.
fn write_file(name: &str, text: &str) -> PathBuf {
    // One directory per process: nextest runs each test in a process of its own, and a
    // process that wrote these files again while another one's search read them cut its input.
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("blastn_seed_bound")
        .join(std::process::id().to_string());
    std::fs::create_dir_all(&dir).expect("work directory");
    let file = dir.join(name);
    std::fs::write(&file, text).expect("input file");
    file
}

/// 600 24-mers, then 200 queries of 18 to 30 letters, then 20 more 24-mers (19,673 letters: a
/// query block over 8000 letters takes the diagonal hash).
fn queries() -> &'static PathBuf {
    static FILE: OnceLock<PathBuf> = OnceLock::new();
    FILE.get_or_init(|| {
        query_file("short", 820, |i| {
            if (600..800).contains(&i) {
                18 + (i * 7) % 13
            } else {
                24
            }
        })
    })
}

/// 100 24-mers (2,400 letters: a query block under 8000 letters takes the diagonal array).
fn few_queries() -> &'static PathBuf {
    static FILE: OnceLock<PathBuf> = OnceLock::new();
    FILE.get_or_init(|| query_file("few", 100, |_| 24))
}

/// LOSAT with the given variables as its only `LOSAT_*` variables. `LOSAT_BLASTX_WORKER_LOG` stays: a
/// binary built with the `blastx-worker-probe` feature (`cargo test --all-features`, as in CI)
/// needs that file name as soon as a search has more than one thread, and it selects nothing.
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

/// One search of `query` against `target` (`-subject` or `-db` with its path), `-outfmt 6` on
/// standard output. Returns the report, the standard error and the exit status.
fn blastn(
    query: &Path,
    target: (&str, &Path),
    args: &[&str],
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String, Option<i32>) {
    let output = losat(switches)
        .arg("blastn")
        .arg("-query")
        .arg(query)
        .arg(target.0)
        .arg(target.1)
        .args(args)
        .args(["-outfmt", "6"])
        .args(["-num_threads", &threads.to_string()])
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    (output.stdout, stderr, output.status.code())
}

/// The count `N` of the line `[X_STATS] BNSEEDBOUND rejected=N` in `stderr`, if it has one.
fn rejected(stderr: &str) -> Option<u64> {
    stderr.lines().find_map(|line| {
        line.strip_prefix("[X_STATS] BNSEEDBOUND rejected=")
            .map(|count| count.parse().expect("a count"))
    })
}

/// The seeds that the batch's thresholds and the contexts' own rejected, from the line `[X_STATS]
/// BNFLANKS batch=N context=N extended=N` in `stderr`, if it has one.
fn flanks(stderr: &str) -> Option<(u64, u64)> {
    let line = stderr
        .lines()
        .find_map(|line| line.strip_prefix("[X_STATS] BNFLANKS batch="))?;
    let (batch, rest) = line.split_once(" context=").expect("the contexts' count");
    let (context, _) = rest.split_once(" extended=").expect("the extended seeds");
    Some((batch.parse().unwrap(), context.parse().unwrap()))
}

/// Which of the two questions of `LOSAT_X_BNFLANKS` reject seeds in a case.
#[derive(Clone, Copy, Debug, PartialEq)]
enum By {
    Batch,
    Context,
    Both,
}

/// For one query file, target and options: at each of `thread_counts`, the search with the
/// switches on (no variable) gives the report, standard error and exit status of the search with
/// either at `0`, and the report has hits. Under `LOSAT_X_STATS` the three give the same report
/// again; the search without the bound prints no count of rejected seeds, the other two the same
/// count, more than none (the line is printed only then, so a search whose bound rejected nothing
/// fails here), and with `LOSAT_X_BNFLANKS` the questions named by `by` rejected them.
fn check_on(query: &Path, target: (&str, &Path), args: &[&str], thread_counts: &[u32], by: By) {
    for &threads in thread_counts {
        let at = format!("{args:?} threads {threads}");
        let off = blastn(query, target, args, threads, &[OFF]);
        assert_eq!(off.2, Some(0), "{at}: {}", off.1);
        assert!(!off.0.is_empty(), "{at}: no hits");
        let off_stats = blastn(query, target, args, threads, &[OFF, STATS]);
        assert_eq!(off_stats.2, Some(0), "{at}");
        assert!(off_stats.0 == off.0, "{at}: the report under LOSAT_X_STATS");
        assert_eq!(rejected(&off_stats.1), None, "{at}: a count at 0");

        let mut counts = Vec::new();
        for switches in [&[][..], &[FLANKS_OFF]] {
            let on = blastn(query, target, args, threads, switches);
            assert!(
                on == off,
                "{at} {switches:?}: the search differs with the bound: {} / {}",
                on.1,
                off.1
            );
            let on_stats = blastn(query, target, args, threads, &[switches, &[STATS]].concat());
            assert_eq!(on_stats.2, Some(0), "{at} {switches:?}");
            assert!(on_stats.0 == off.0, "{at}: the report under LOSAT_X_STATS");
            let count = rejected(&on_stats.1);
            assert!(count > Some(0), "{at}: no rejected seeds: {}", on_stats.1);
            counts.push((count, flanks(&on_stats.1)));
        }
        assert_eq!(counts[0].0, counts[1].0, "{at}: the seeds rejected");
        assert_eq!(counts[1].1, None, "{at}: LOSAT_X_BNFLANKS counts at 0");
        let (batch, context) = counts[0].1.expect("the counts of LOSAT_X_BNFLANKS");
        assert_eq!(Some(batch + context), counts[0].0, "{at}");
        let found = match (batch > 0, context > 0) {
            (true, true) => By::Both,
            (true, false) => By::Batch,
            _ => By::Context,
        };
        assert_eq!(found, by, "{at}: batch {batch} context {context}");
    }
}

/// `check_on` of a search against LC738868 at e-value 0.001, where the cutoff is the same in every
/// context (the gap trigger's), so that the batch's thresholds reject what a context's would.
fn check(query: &Path, task_args: &[&str], thread_counts: &[u32]) {
    let subject = fixture("LC738868.fasta");
    let args = [task_args, &["-evalue", "0.001"]].concat();
    let target = ("-subject", subject.as_path());
    check_on(query, target, &args, thread_counts, By::Batch);
}

/// Reward 1 and penalty -3: the raw ungapped X-drop (about 10 at the default 20 bits) is far below
/// `x_limit` (24, eight mismatches), so a seed with a few mismatches in a row next to its word on
/// each side is rejected, as most chance seeds of these short queries are (870,914 at 1 and 2
/// threads in a debug build of the change).
#[test]
fn blastn_short_gives_the_same_search_on_the_diagonal_hash() {
    check(queries(), &["-task", "blastn-short"], &[1, 2]);
}

/// As above, on the diagonal array (109,596 rejected at 1 and 2 threads).
#[test]
fn blastn_short_gives_the_same_search_on_the_diagonal_array() {
    check(few_queries(), &["-task", "blastn-short"], &[1, 2]);
}

/// `-task blastn` scores reward 2 and penalty -3; its `x_limit` is 24 too and the raw X-drop a
/// little under it at the default 20 bits, so only a seed whose eight cells on each side are all
/// mismatches is rejected: few, but more than none (8,754 at 1 and 2 threads).
#[test]
fn blastn_word_7_gives_the_same_search() {
    check(queries(), &["-task", "blastn", "-word_size", "7"], &[1, 2]);
}

/// Reward 2 and penalty -3 under blastn-short's word of 7, as `blastn_word_7_gives_the_same_search`
/// (9,372 rejected at 1 and 2 threads).
#[test]
fn blastn_short_reward_2_gives_the_same_search() {
    check(
        queries(),
        &["-task", "blastn-short", "-reward", "2", "-penalty", "-3"],
        &[1, 2],
    );
}

/// Two-hit mode (`na_scan::scan_na_lookup` with a window above 0, a seed without an off-diagonal hit):
/// a word within the window of its diagonal's last hit (the second word of a pair; no
/// off-diagonal search) is bounded as a one-hit word is, and blastn-short's 1/-3 rejects 3,229
/// such seeds on the diagonal hash at one thread (fewer than one-hit mode: most words are the
/// first of their diagonal and fail without an extension).
#[test]
fn blastn_short_two_hit_gives_the_same_search_on_the_diagonal_hash() {
    check(
        queries(),
        &["-task", "blastn-short", "-window_size", "40"],
        &[1],
    );
}

/// As above, on the diagonal array (460 rejected at one thread).
#[test]
fn blastn_short_two_hit_gives_the_same_search_on_the_diagonal_array() {
    check(
        few_queries(),
        &["-task", "blastn-short", "-window_size", "40"],
        &[1],
    );
}

/// Queries of unequal lengths, so that a high e-value gives their contexts unequal cutoffs: `count`
/// of 18 to 30 letters, one of 1,500, the subject's first and last 24 letters (seeds without eight
/// letters on one side), and one of 5, shorter than a word, whose contexts are not valid.
fn mixed_queries(name: &str, count: usize) -> PathBuf {
    let file = query_file(name, count, |i| 18 + (i * 7) % 13);
    let subject = subject_letters();
    let mut text = std::fs::read_to_string(&file).unwrap();
    for (id, piece) in [
        ("long", &subject[5000..6500]),
        ("first", &subject[..24]),
        ("last", &subject[subject.len() - 24..]),
        ("tiny", &subject[70..75]),
    ] {
        text.push_str(&format!(">{id}\n{}\n", String::from_utf8_lossy(piece)));
    }
    write_file(&format!("{name}.fa"), &text)
}

/// Contexts with cutoffs of their own on the diagonal hash: some seeds that the smallest cutoff
/// leaves are rejected by their context's.
#[test]
fn contexts_with_unequal_cutoffs_give_the_same_search_on_the_diagonal_hash() {
    let subject = fixture("LC738868.fasta");
    check_on(
        &mixed_queries("mixed", 400),
        ("-subject", &subject),
        &["-task", "blastn-short", "-evalue", "10"],
        &[1, 2],
        By::Both,
    );
}

/// As above on the diagonal array, and at an e-value where the smallest cutoff is not above the
/// word's score: the batch's thresholds then reject nothing, and the contexts decide alone.
#[test]
fn contexts_with_unequal_cutoffs_give_the_same_search_on_the_diagonal_array() {
    let subject = fixture("LC738868.fasta");
    let query = mixed_queries("few_mixed", 60);
    for (evalue, by) in [("10", By::Both), ("1000", By::Context)] {
        check_on(
            &query,
            ("-subject", &subject),
            &["-task", "blastn-short", "-evalue", evalue],
            &[1],
            by,
        );
    }
}

/// Subjects of 22 letters (no seed has eight letters on each side of its word), 23 (one has) and
/// 3,000, which start with the first query, so that its seeds lie at both ends of the short ones.
#[test]
fn short_subjects_give_the_same_search() {
    let letters = subject_letters();
    let text: String = [22, 23, 3000]
        .iter()
        .map(|&n| format!(">s{n}\n{}\n", String::from_utf8_lossy(&letters[..n])))
        .collect();
    let subjects = write_file("ends_subject.fa", &text);
    check_on(
        few_queries(),
        ("-subject", &subjects),
        &["-task", "blastn-short", "-evalue", "0.001"],
        &[1, 2],
        By::Batch,
    );
}

/// The database `name` of `fasta`, beside it.
fn make_database(fasta: &Path, name: &str) -> PathBuf {
    let db = fasta.with_file_name(name);
    let made = losat(&[])
        .args(["makeblastdb", "-dbtype", "nucl", "-in"])
        .arg(fasta)
        .arg("-out")
        .arg(&db)
        .output()
        .expect("run LOSAT");
    assert!(made.status.success(), "{made:?}");
    db
}

/// A database whose alias file states a total length of 0: NCBI then computes the cutoffs of each
/// sequence from its own length (blast_engine.c:1434-1443), and the thresholds of all contexts are
/// the sequence's. The second sequence is short, with a lower cutoff than the first one's, and holds
/// copies of the queries with a letter inserted in the middle: their ungapped halves of 12 letters
/// are saved under its own cutoff only, and the gapped alignments through them are reported.
#[test]
fn sequences_with_cutoffs_of_their_own_give_the_same_search() {
    let letters = subject_letters();
    let step = (letters.len() - 40) / 100;
    let mut own = Vec::new();
    for i in (0..60).step_by(3) {
        let copy = &letters[i * step..i * step + 24];
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        own.extend_from_slice(&copy[..12]);
        own.push(other(copy[12]));
        own.extend_from_slice(&copy[12..]);
        own.push(other(copy[23]));
    }
    let text = format!(
        ">whole\n{}\n>own\n{}\n",
        String::from_utf8_lossy(&letters),
        String::from_utf8_lossy(&own)
    );
    let fasta = write_file("own_db.fa", &text);
    make_database(&fasta, "own_db");
    write_file("own.nal", "TITLE own\nDBLIST own_db\nNSEQ 2\nLENGTH 0\n");
    let db = fasta.with_file_name("own");
    let args = ["-task", "blastn-short", "-evalue", "0.01"];
    check_on(few_queries(), ("-db", &db), &args, &[1, 2], By::Batch);
    // The same on the diagonal hash, at 4 threads also without the history of the one-thread table.
    check_on(queries(), ("-db", &db), &args, &[1, 4], By::Batch);
    let report = blastn(few_queries(), ("-db", &db), &args, 1, &[]).0;
    let gapped = String::from_utf8(report)
        .unwrap()
        .lines()
        .filter(|line| {
            line.split('\t').nth(1) == Some("own") && line.split('\t').nth(5) == Some("1")
        })
        .count();
    assert!(
        gapped > 5,
        "{gapped} gapped alignments of the second sequence"
    );
}

/// The calls of `[TIMING] <stage>: ...s (calls=N)` in `stderr` (LOSAT_TIMING), added up.
fn calls(stderr: &str, stage: &str) -> u64 {
    let label = format!("[TIMING] {stage}: ");
    let counts = stderr
        .lines()
        .filter_map(|line| line.strip_prefix(&label)?.split_once("(calls="))
        .map(|(_, count)| count.trim_end_matches(')').parse::<u64>().expect("a count"));
    counts.sum()
}

/// The search of the database `db` at four threads, whose workers search all sequences but the first
/// without the history of the one-thread diagonal hash: `check_on`, and against one thread the
/// report and the ungapped extensions of `LOSAT_TIMING`, which a hand-over makes those of one thread,
/// with the bound asked either way. The hand-over replays a chunk's notes
/// (`[X_STATS] DIAGSPEC ... replayed=N repaired=N ... again=N`), and with `differs` some decision of
/// it was not one thread's. The inserts of the seeds that the bound rejects are part of what it
/// checks.
fn check_history(query: &Path, db: &Path, by: By, differs: bool) {
    const TIMING: (&str, &str) = ("LOSAT_TIMING", "1");
    let target = ("-db", db);
    let args = ["-task", "blastn-short", "-evalue", "10"];
    check_on(query, target, &args, &[4], by);

    let one_thread = blastn(query, target, &args, 1, &[TIMING]);
    let extended = calls(&one_thread.1, "ungapped_extend");
    assert!(extended > 0, "{}", one_thread.1);
    for switches in [&[][..], &[FLANKS_OFF]] {
        let timed = blastn(query, target, &args, 4, &[switches, &[TIMING]].concat());
        assert!(timed.0 == one_thread.0, "{switches:?}: one thread's report");
        assert_eq!(
            calls(&timed.1, "ungapped_extend"),
            extended,
            "{switches:?}: the ungapped extensions of four threads and of one"
        );
        let stats = blastn(query, target, &args, 4, &[switches, &[STATS]].concat()).1;
        assert!(rejected(&stats) > Some(0), "{switches:?}: {stats}");
        let line = stats
            .lines()
            .find_map(|line| line.strip_prefix("[X_STATS] DIAGSPEC "))
            .unwrap_or_else(|| panic!("{switches:?}: no replay: {stats}"));
        let count = |name: &str| {
            let of = |field: &str| {
                field
                    .split_once('=')
                    .filter(|(key, _)| *key == name)?
                    .1
                    .parse()
                    .ok()
            };
            line.split(' ')
                .find_map(of)
                .unwrap_or_else(|| panic!("no {name}: {line}"))
        };
        let (replayed, other): (u64, u64) = (count("replayed"), count("repaired") + count("again"));
        assert!(replayed > 0, "{switches:?}: {line}");
        assert_eq!(other != 0, differs, "{switches:?}: {line}");
    }
}

/// Four sequences, each longer than the one before: a longer sequence makes more cells in a bucket
/// than the sequences before it left there, so its notes are replayed, and every decision turns out
/// to be one thread's.
#[test]
fn database_sequences_whose_notes_are_replayed_give_the_same_search() {
    let letters = subject_letters();
    let mut text = String::new();
    let mut start = 0;
    for length in [10_000, 40_000, 80_000, 160_000] {
        let piece = String::from_utf8_lossy(&letters[start..start + length]);
        text.push_str(&format!(">s{length}\n{piece}\n"));
        start += length;
    }
    let db = make_database(&write_file("history_db.fa", &text), "history_db");
    check_history(queries(), &db, By::Both, false);
    // Two hits: a worker's hash lacks the history too, and decides alike without it.
    let args = [
        "-task",
        "blastn-short",
        "-window_size",
        "40",
        "-evalue",
        "10",
    ];
    check_on(queries(), ("-db", &db), &args, &[1, 4], By::Both);
    let report = |threads| blastn(queries(), ("-db", &db), &args, threads, &[]).0;
    assert!(report(4) == report(1), "two hits: one thread's report");
}

/// The hit-dense queries and sequences of `tests/blastn_diag_history.rs`: the second sequence's
/// decisions are not one thread's.
#[test]
fn a_database_sequence_with_other_decisions_gives_the_same_search() {
    let dense = |name: &str| {
        let file = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/diag_history")
            .join(name);
        std::fs::read_to_string(file).expect("fixture")
    };
    let query = write_file("dense_query.fa", &dense("query.fa"));
    let db = make_database(&write_file("dense_db.fa", &dense("db.fa")), "dense_db");
    check_history(&query, &db, By::Batch, true);
}
