//! BLASTX's memory at many threads on whole searches: the workers' diagonal tables kept one per
//! thread (`LOSAT_X_BXDIAGKEEP`), the lookup tables' neighbour lists shared and their vectors kept
//! between builds (the pooled build, graduated 2026-10-27; not in a search on one thread,
//! `LOSAT_X_BXPOOLN1`), at most K query batches or chunks searched at a time
//! (`LOSAT_X_BXUNITCAP[=K]`), and the capped units'
//! threads filled with few subjects too (tasks of fewer subjects, each query batch prepared outside
//! the cap: `LOSAT_X_BXCAPFILL`), their lookup tables built on the threads the cap leaves them
//! (`LOSAT_X_BXBUILDPAR`), and the fused loop's context table made once per lookup table
//! (`LOSAT_X_BXCTXONCE`; `src/algorithm/blastx/x_bx_mem.rs`, `src/algorithm/tblastx/lookup/x_lut_direct.rs`,
//! `src/algorithm/blastx/x_seed_diag.rs`), a batch end making no more composition-redo workers
//! than it has matches (`LOSAT_X_BXKAPPAFIT`, `src/algorithm/blastx/runtime.rs`), the redo's
//! matches made ahead as a flow instead of in fork-join batches (`LOSAT_X_BXREDOFLOW`,
//! `src/algorithm/blastx/runtime/kappa_batch.rs`), and the tree and DP memory of the gapped stage
//! kept from subject to subject and handed from one capped task to the next (`LOSAT_X_BXGAPKEEP`,
//! `src/algorithm/blastx/preliminary.rs`).
//!
//! They are in the strict set (on unless `=0`). They change which
//! thread computes what, and the vectors the tables are built on, not what is computed, so the
//! property under test is that the report does not depend on them: standard output equals that of
//! the same search with all of them `=0`, for several query batches (the batch flow,
//! `LOSAT_X_BXFLOW`) and for one query split into chunks (the chunk waves, `LOSAT_X_BXPAR`), with
//! the cap acting (`LOSAT_X_BXUNITCAP=2` at 4 threads; its built-in K = 8 needs 9 threads or more),
//! not acting, and with each part off. `LOSAT_X_REACH` shows that the cap acted, and that with
//! `LOSAT_X_BXCAPFILL=0` it does not act where K units would leave threads without a task (too few
//! subjects). That a pooled
//! table equals the reference table is a unit test of `x_lut_direct.rs`; that the bytes equal
//! NCBI's is the business of the BLASTX fixtures and the campaign's comparison runs.
//!
//! The queries are pieces of AP027131; the subjects are its 595 proteins (more than the subject
//! flow's 64, fewer than `LOSAT_X_BXCHUNKFLOW` needs, so a split query's chunks are searched in
//! waves), or the first few of them.

#![cfg(feature = "parallel")]

use std::path::{Path, PathBuf};
use std::process::Command;

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// The binary with no `LOSAT_*` variable that chooses a code path. `LOSAT_BLASTX_WORKER_LOG`
/// stays: a binary built with the `blastx-worker-probe` feature (`cargo test
/// --all-features`, as in CI) needs that file name as soon as a search has more than one
/// thread, and it selects nothing.
fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
}

/// A directory of this test process and test (nextest runs each test in a process of its own).
fn temp_dir(test: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "losat-blastx-unit-cap-{test}-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// The letters of AP027131.
fn genome() -> String {
    std::fs::read_to_string(fixture("AP027131.fasta"))
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(str::chars)
        .filter(|c| !c.is_ascii_whitespace())
        .collect()
}

/// `pieces` queries of `length` letters of AP027131 from position 100,000, 20,000 letters apart
/// (closer where that would pass the end), and the first `proteins` proteins of AP027131, as files.
fn inputs(dir: &Path, pieces: usize, length: usize, proteins: usize) -> (PathBuf, PathBuf) {
    inputs_from(dir, 100_000, pieces, length, proteins)
}

/// `inputs` with the pieces from position `from` (the first proteins lie at the genome's start).
fn inputs_from(
    dir: &Path,
    from: usize,
    pieces: usize,
    length: usize,
    proteins: usize,
) -> (PathBuf, PathBuf) {
    let genome = genome();
    let step = ((genome.len() - from - length) / pieces).min(20_000);
    let mut text = String::new();
    for piece in 0..pieces {
        let start = from + piece * step;
        text.push_str(&format!(
            ">piece{piece} AP027131 {start}-{}\n{}\n",
            start + length,
            &genome[start..start + length]
        ));
    }
    let query = dir.join("query.fna");
    std::fs::write(&query, text).unwrap();
    let set = dir.join(format!("set{proteins}.faa"));
    let text = std::fs::read_to_string(fixture("AP027131.faa")).unwrap();
    let mut kept = String::new();
    let mut records = 0;
    for line in text.lines() {
        if line.starts_with('>') {
            records += 1;
        }
        if records > proteins {
            break;
        }
        kept.push_str(line);
        kept.push('\n');
    }
    std::fs::write(&set, kept).unwrap();
    (query, set)
}

/// The set's `losat makeblastdb` database.
fn database(dir: &Path, set: &Path) -> String {
    let db = dir.join("set").to_str().unwrap().to_string();
    let output = losat()
        .arg("makeblastdb")
        .arg("-in")
        .arg(set)
        .args(["-dbtype", "prot", "-out", &db])
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    db
}

/// One search at `threads` threads; returns standard output.
fn blastx(query: &Path, args: &[&str], threads: u32, env: &[(&str, &str)]) -> Vec<u8> {
    let output = losat()
        .arg("blastx")
        .arg("-query")
        .arg(query)
        .args(args)
        .args(["-num_threads", &threads.to_string()])
        .envs(env.iter().copied())
        .output()
        .expect("run LOSAT");
    assert!(
        output.status.success(),
        "{args:?} {env:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    output.stdout
}

/// `blastx` with `LOSAT_X_STATS`: the report and `[pooled, own, lent, kept, reused]` of the one
/// `[X_STATS] WIDEPOOL` line (`LOSAT_X_WIDEPOOL`, `src/algorithm/tblastx/lookup/x_pair_lut_wide.rs`:
/// the joint builds that took the pool's buffers, those that made their own, the lists' buffers
/// the pool lent, the backbones and overflows of dropped tables kept for the next build, and those
/// a build took).
fn blastx_wide_pool(
    query: &Path,
    args: &[&str],
    threads: u32,
    env: &[(&str, &str)],
) -> (Vec<u8>, [u64; 5]) {
    let (report, stderr) = blastx_stats(query, args, threads, env);
    let counts = stats_counts(
        &stderr,
        "WIDEPOOL",
        ["pooled", "own", "lent", "kept", "reused"],
    );
    (report, counts)
}

/// `blastx` with `LOSAT_X_STATS`: standard output and standard error.
fn blastx_stats(
    query: &Path,
    args: &[&str],
    threads: u32,
    env: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let output = losat()
        .arg("blastx")
        .arg("-query")
        .arg(query)
        .args(args)
        .args(["-num_threads", &threads.to_string()])
        .env("LOSAT_X_STATS", "1")
        .envs(env.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(output.status.success(), "{args:?} {env:?}: {stderr}");
    (output.stdout, stderr)
}

/// The numbers of the one `[X_STATS] line` line's `fields`.
fn stats_counts<const N: usize>(stderr: &str, line: &str, fields: [&str; N]) -> [u64; N] {
    let prefix = format!("[X_STATS] {line} ");
    let lines: Vec<&str> = stderr
        .lines()
        .filter(|line| line.starts_with(&prefix))
        .collect();
    assert_eq!(lines.len(), 1, "one {line} line:\n{stderr}");
    fields.map(|field| {
        lines[0]
            .split_whitespace()
            .find_map(|word| word.strip_prefix(field)?.strip_prefix('='))
            .unwrap_or_else(|| panic!("no {field} in {}", lines[0]))
            .parse()
            .expect("a number")
    })
}

/// `blastx` with `LOSAT_X_STATS`: the report and `[started, made]` of the `[X_STATS] BXGAPKEEP`
/// line (`src/algorithm/blastx/preliminary.rs`: the gapped stages started and the scratches made
/// for them).
fn blastx_gap_keep(
    query: &Path,
    args: &[&str],
    threads: u32,
    env: &[(&str, &str)],
) -> (Vec<u8>, [u64; 2]) {
    let (report, stderr) = blastx_stats(query, args, threads, env);
    let counts = stats_counts(&stderr, "BXGAPKEEP", ["started", "made"]);
    (report, counts)
}

/// The sides of `LOSAT_X_BXUNITCAP` one search reached (`LOSAT_X_REACH`): (own path, reference).
fn cap_sides(dir: &Path, query: &Path, args: &[&str], env: &[(&str, &str)]) -> (bool, bool) {
    sides(dir, query, args, 4, env, "LOSAT_X_BXUNITCAP")
}

/// The sides of `switch` one search at `threads` threads reached: (own path, reference).
fn sides(
    dir: &Path,
    query: &Path,
    args: &[&str],
    threads: u32,
    env: &[(&str, &str)],
    switch: &str,
) -> (bool, bool) {
    let reach = dir.join(format!("reach-{}-{threads}", env.len()));
    let _ = std::fs::remove_dir_all(&reach);
    let mut env = env.to_vec();
    let reach_text = reach.to_str().unwrap().to_string();
    env.push(("LOSAT_X_REACH", &reach_text));
    blastx(query, args, threads, &env);
    let mut sides = (false, false);
    for file in std::fs::read_dir(&reach).unwrap() {
        let text = std::fs::read_to_string(file.unwrap().path()).unwrap();
        for line in text.lines() {
            let fields: Vec<&str> = line.split('\t').collect();
            if fields[0] == switch {
                sides.0 |= fields[1] == "1";
                sides.1 |= fields[2] == "1";
            }
        }
    }
    sides
}

const ALL_OFF: &[(&str, &str)] = &[
    ("LOSAT_X_BXBUILDPAR", "0"),
    ("LOSAT_X_BXCAPFILL", "0"),
    ("LOSAT_X_BXCTXONCE", "0"),
    ("LOSAT_X_BXDIAGKEEP", "0"),
    ("LOSAT_X_BXGAPKEEP", "0"),
    ("LOSAT_X_BXKAPPAFIT", "0"),
    ("LOSAT_X_BXPOOLN1", "0"),
    ("LOSAT_X_BXREDOFLOW", "0"),
    ("LOSAT_X_BXUNITCAP", "0"),
    ("LOSAT_X_WIDEPOOL", "0"),
];

#[test]
fn several_query_batches_give_the_report_without_the_switches() {
    let dir = temp_dir("batches");
    // Eight queries of 4,000 letters: four query batches of 10,002 bases or more for the batch
    // flow at 4 threads.
    let (query, set) = inputs(&dir, 8, 4_000, 595);
    let args = ["-subject", set.to_str().unwrap(), "-outfmt", "6"];
    let reference = blastx(&query, &args, 4, ALL_OFF);
    assert!(
        reference.iter().filter(|&&b| b == b'\n').count() > 20,
        "too few hits to test"
    );
    for env in [
        &[][..],
        &[("LOSAT_X_BXUNITCAP", "2")][..],
        &[("LOSAT_X_BXUNITCAP", "3")][..],
        &[("LOSAT_X_BXUNITCAP", "2"), ("LOSAT_X_BXDIAGKEEP", "0")][..],
        &[("LOSAT_X_BXUNITCAP", "2"), ("LOSAT_X_BXBUILDPAR", "0")][..],
        &[("LOSAT_X_BXUNITCAP", "3"), ("LOSAT_X_BXCTXONCE", "0")][..],
        &[("LOSAT_X_BXUNITCAP", "2"), ("LOSAT_X_BXKAPPAFIT", "0")][..],
    ] {
        assert!(
            blastx(&query, &args, 4, env) == reference,
            "{env:?}: report differs"
        );
    }
    // The cap acts with K below the thread count and only with the workers' tables kept; then
    // the capped batches build their tables on two tasks each.
    assert_eq!(
        cap_sides(&dir, &query, &args, &[("LOSAT_X_BXUNITCAP", "2")]),
        (true, false)
    );
    assert_eq!(
        sides(
            &dir,
            &query,
            &args,
            4,
            &[("LOSAT_X_BXUNITCAP", "2")],
            "LOSAT_X_BXBUILDPAR"
        ),
        (true, false)
    );
    assert_eq!(cap_sides(&dir, &query, &args, &[]), (false, true));
    assert_eq!(
        cap_sides(
            &dir,
            &query,
            &args,
            &[("LOSAT_X_BXUNITCAP", "2"), ("LOSAT_X_BXDIAGKEEP", "0")]
        ),
        (false, true)
    );
    // 40 proteins: without LOSAT_X_BXCAPFILL the subject flow does not run (64 subjects or
    // fewer), so a capped batch would search on one thread, and the cap does not act. With it the
    // capped batches' subjects run as tasks of 5 (f = 4 tasks for each of the 2 threads a batch is
    // left), each batch prepared ahead, and the cap acts; the report is the same. With it the cap
    // acts for one protein too (one task: the cap holds wherever there are more threads than K),
    // with the same report; without it the old rule leaves one protein uncapped. The pieces start
    // at the genome's start, where the 40 proteins lie.
    let (query, few) = inputs_from(&dir, 0, 8, 4_000, 40);
    let args = ["-subject", few.to_str().unwrap(), "-outfmt", "6"];
    let cap2 = [("LOSAT_X_BXUNITCAP", "2")];
    assert_eq!(
        cap_sides(&dir, &query, &args, &[cap2[0], ("LOSAT_X_BXCAPFILL", "0")]),
        (false, true)
    );
    assert_eq!(cap_sides(&dir, &query, &args, &cap2), (true, false));
    assert_eq!(
        sides(&dir, &query, &args, 4, &cap2, "LOSAT_X_BXCAPFILL"),
        (true, false)
    );
    let reference = blastx(&query, &args, 4, ALL_OFF);
    assert!(
        reference.iter().filter(|&&b| b == b'\n').count() > 5,
        "40 proteins: too few hits to test"
    );
    for env in [
        &cap2[..],
        &[cap2[0], ("LOSAT_X_BXCAPFILL", "2")][..],
        &[("LOSAT_X_BXUNITCAP", "3"), ("LOSAT_X_BXCAPFILL", "8")][..],
    ] {
        assert!(
            blastx(&query, &args, 4, env) == reference,
            "40 proteins {env:?}: report differs"
        );
    }
    let (query, one) = inputs(&dir, 8, 4_000, 1);
    let args = ["-subject", one.to_str().unwrap(), "-outfmt", "6"];
    assert_eq!(cap_sides(&dir, &query, &args, &cap2), (true, false));
    assert_eq!(
        sides(&dir, &query, &args, 4, &cap2, "LOSAT_X_BXCAPFILL"),
        (true, false)
    );
    assert_eq!(
        cap_sides(&dir, &query, &args, &[cap2[0], ("LOSAT_X_BXCAPFILL", "0")]),
        (false, true)
    );
    assert!(
        blastx(&query, &args, 4, &cap2) == blastx(&query, &args, 4, ALL_OFF),
        "1 protein: report differs"
    );
    // Forty queries: sixteen batches, more than the capped flow reads ahead of the writing with
    // K = 2 (`flow_bound`), so the reader waits and batches are spawned by searches that end.
    let (query, set) = inputs(&dir, 40, 4_000, 595);
    let args = ["-subject", set.to_str().unwrap(), "-outfmt", "6"];
    let reference = blastx(&query, &args, 4, ALL_OFF);
    assert!(
        blastx(&query, &args, 4, &[("LOSAT_X_BXUNITCAP", "2")]) == reference,
        "forty queries: report differs"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_split_query_gives_the_report_without_the_switches() {
    let dir = temp_dir("split");
    // 45,000 letters: a query split into chunks (blastx/split.rs), searched in waves of two with
    // LOSAT_X_BXUNITCAP=2, each chunk's 1,711 subjects as tasks on the pool.
    let (query, set) = inputs(&dir, 1, 45_000, 595);
    let args = ["-subject", set.to_str().unwrap(), "-outfmt", "6"];
    let reference = blastx(&query, &args, 4, ALL_OFF);
    assert!(
        reference.iter().filter(|&&b| b == b'\n').count() > 20,
        "too few hits to test"
    );
    for env in [
        &[][..],
        &[("LOSAT_X_BXUNITCAP", "2")][..],
        &[("LOSAT_X_BXUNITCAP", "2"), ("LOSAT_X_BXBUILDPAR", "0")][..],
    ] {
        assert!(
            blastx(&query, &args, 4, env) == reference,
            "{env:?}: report differs"
        );
    }
    assert_eq!(
        cap_sides(&dir, &query, &args, &[("LOSAT_X_BXUNITCAP", "2")]),
        (true, false)
    );
    // The chunks' tasks hand the tree and DP memory of the gapped stage on (LOSAT_X_BXGAPKEEP): at
    // most one scratch per thread for the whole query, whose chunks have about 38 tasks each.
    let (report, [started, made]) =
        blastx_gap_keep(&query, &args, 4, &[("LOSAT_X_BXUNITCAP", "2")]);
    assert!(report == reference);
    assert!(
        started > 4 && (1..=4).contains(&made),
        "{made} scratches for {started} starts"
    );
    // A database: the chunks' subject tasks read their subjects as blocks.
    let db = database(&dir, &set);
    let args = ["-db", db.as_str(), "-outfmt", "6"];
    assert!(
        blastx(&query, &args, 4, &[("LOSAT_X_BXUNITCAP", "2")])
            == blastx(&query, &args, 4, ALL_OFF),
        "-db: report differs"
    );
    // Without LOSAT_X_BXCAPFILL, 20 proteins make two tasks of 16 per chunk: two chunks at a time
    // give four threads a task, and the cap acts on the chunk waves (not on the batch flow, whose
    // batch has no subject flow with 64 subjects or fewer); 10 proteins make one task, and it acts
    // nowhere. With it, 10 proteins make five tasks of 2 per chunk (and the batch flow's subject
    // flow tasks of 2): the cap acts on both, and the report is the same.
    let cap2 = [("LOSAT_X_BXUNITCAP", "2")];
    let fill0 = [cap2[0], ("LOSAT_X_BXCAPFILL", "0")];
    let (query, twenty) = inputs(&dir, 1, 45_000, 20);
    let args = ["-subject", twenty.to_str().unwrap(), "-outfmt", "6"];
    assert_eq!(cap_sides(&dir, &query, &args, &fill0), (true, true));
    let (query, ten) = inputs(&dir, 1, 45_000, 10);
    let args = ["-subject", ten.to_str().unwrap(), "-outfmt", "6"];
    assert_eq!(cap_sides(&dir, &query, &args, &fill0), (false, true));
    assert_eq!(cap_sides(&dir, &query, &args, &cap2), (true, false));
    assert!(
        blastx(&query, &args, 4, &cap2) == blastx(&query, &args, 4, ALL_OFF),
        "10 proteins: report differs"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// `LOSAT_X_BXW4CAP` (the 4-letter lookup table's units at a time, built-in K = 1,
/// `blastx/x_bx_mem.rs`): with `-word_size 4` the built-in cap acts at 4 threads (K = 1 below the
/// threads), each unit's table built in 4 parts, also for a batch of one subject task; the report
/// equals that of `=0` (K = 8: no cap at 4 threads) and of all the switches off, for several query
/// batches and for a split query. Its own K holds with any number of subjects: one subject at 4
/// threads and 8 subjects at 16 threads are capped at K = 1 too (no `ceil(threads / subjects)`
/// clause for this table: Owner, 2026-11-14). The switch holds the compressed lookup table's units
/// the same way since 2026-11-30 (Owner; `tests/blastx_fast_flat.rs`). The tables built in
/// buffers of their own (`LOSAT_X_WIDEPOOL=0`) give the same report too.
#[test]
fn four_letter_tables_give_the_report_without_their_cap() {
    let dir = temp_dir("w4");
    let w4_off = [("LOSAT_X_BXW4CAP", "0")];
    let (query, set) = inputs(&dir, 8, 4_000, 595);
    let args = [
        "-word_size",
        "4",
        "-subject",
        set.to_str().unwrap(),
        "-outfmt",
        "6",
    ];
    let reference = blastx(&query, &args, 4, &w4_off);
    assert!(
        reference.iter().filter(|&&b| b == b'\n').count() > 20,
        "too few hits to test"
    );
    // The builds took the pool's buffers by default only (`[X_STATS] WIDEPOOL`), and the pool lent
    // some where it keeps any (64-bit Linux with glibc): a build's ranges, more than its threads,
    // take the lists' buffers the ranges before gave back. There too, by default only, a dropped
    // table's mapped backbone and overflow are kept, and the next batch's build takes them.
    let keeps = cfg!(all(
        target_os = "linux",
        target_env = "gnu",
        target_pointer_width = "64"
    ));
    for (env, pooled) in [
        (&[][..], true),
        (ALL_OFF, false),
        (&[("LOSAT_X_WIDEPOOL", "0")][..], false),
    ] {
        let (report, [builds, own, lent, kept, reused]) = blastx_wide_pool(&query, &args, 4, env);
        assert!(report == reference, "{env:?}: report differs");
        if pooled {
            assert!(
                builds > 0 && own == 0,
                "{env:?}: {builds} pooled, {own} own"
            );
            assert_eq!(lent > 0, keeps, "{env:?}: {lent} lent");
            assert_eq!(
                (kept > 0, reused > 0),
                (keeps, keeps),
                "{env:?}: {kept} kept, {reused} reused"
            );
        } else {
            assert!(
                builds == 0 && own > 0 && lent == 0 && kept == 0 && reused == 0,
                "{env:?}: {builds} pooled, {own} own, {lent} lent, {kept} kept, {reused} reused"
            );
        }
    }
    assert_eq!(
        sides(&dir, &query, &args, 4, &[], "LOSAT_X_BXW4CAP"),
        (true, false)
    );
    assert_eq!(cap_sides(&dir, &query, &args, &[]), (true, false));
    assert_eq!(cap_sides(&dir, &query, &args, &w4_off), (false, true));
    assert_eq!(
        sides(&dir, &query, &args, 4, &[], "LOSAT_X_BXBUILDPAR"),
        (true, false)
    );
    // 40 proteins: one subject task per batch (64 or fewer), which the 4-letter cap still leaves
    // all four threads (the build in 4 parts and the tasks of LOSAT_X_BXCAPFILL).
    let (query, few) = inputs_from(&dir, 0, 8, 4_000, 40);
    let args = [
        "-word_size",
        "4",
        "-subject",
        few.to_str().unwrap(),
        "-outfmt",
        "6",
    ];
    assert_eq!(
        sides(&dir, &query, &args, 4, &[], "LOSAT_X_BXW4CAP"),
        (true, false)
    );
    assert!(
        blastx(&query, &args, 4, &[]) == blastx(&query, &args, 4, &w4_off),
        "40 proteins: report differs"
    );
    // One protein at 4 threads and 8 proteins at 16: K stays 1, so the cap acts with few subjects
    // too.
    for (proteins, threads) in [(1, 4), (8, 16)] {
        let (query, few) = inputs(&dir, 8, 4_000, proteins);
        let args = [
            "-word_size",
            "4",
            "-subject",
            few.to_str().unwrap(),
            "-outfmt",
            "6",
        ];
        assert_eq!(
            sides(&dir, &query, &args, threads, &[], "LOSAT_X_BXW4CAP"),
            (true, false),
            "{proteins} proteins at {threads} threads"
        );
        assert_eq!(
            sides(&dir, &query, &args, threads, &[], "LOSAT_X_BXUNITCAP"),
            (true, false),
            "{proteins} proteins at {threads} threads"
        );
        assert!(
            blastx(&query, &args, threads, &[]) == blastx(&query, &args, threads, &w4_off),
            "{proteins} proteins at {threads} threads: report differs"
        );
    }
    // A split query: the chunk waves of one chunk at a time, each chunk's subjects as tasks.
    let (query, set) = inputs(&dir, 1, 45_000, 595);
    let args = [
        "-word_size",
        "4",
        "-subject",
        set.to_str().unwrap(),
        "-outfmt",
        "6",
    ];
    assert_eq!(cap_sides(&dir, &query, &args, &[]), (true, false));
    assert!(
        blastx(&query, &args, 4, &[]) == blastx(&query, &args, 4, &w4_off),
        "split query: report differs"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// `LOSAT_X_BXKAONCE` (a query batch's Karlin blocks computed once, `blastx/search.rs`): the report
/// equals that without it. The reuse runs in the serial chunk loop for every batch that is not
/// split, so several queries are searched at one thread (the loop) and at four, eight and sixteen
/// (the batch flow); a split query's chunks compute their own blocks (one thread: the chunk loop).
/// `LOSAT_TIMING`'s `ka_once` shows where the kept blocks served: every batch of the several
/// queries, no chunk of the split query, and nothing with `=0`.
#[test]
fn several_queries_give_the_report_without_ka_once() {
    let dir = temp_dir("ka-once");
    let off = [("LOSAT_X_BXKAONCE", "0")];
    for (pieces, length, threads, split) in [
        (4, 4_000, &[1, 4, 8, 16][..], false),
        (1, 45_000, &[1][..], true),
    ] {
        let (query, set) = inputs(&dir, pieces, length, 595);
        let args = ["-subject", set.to_str().unwrap(), "-outfmt", "6"];
        for &threads in threads {
            let (reference, off_timing) = blastx_timed(&query, &args, threads, &off);
            assert!(
                reference.iter().filter(|&&b| b == b'\n').count() > 20,
                "too few hits to test"
            );
            let (report, timing) = blastx_timed(&query, &args, threads, &[]);
            assert!(
                report == reference,
                "{pieces} x {length} letters, {threads} threads: report differs"
            );
            let [batches, kept] = timing_sums(&timing, "blastx_batch", ["batches", "ka_once"]);
            assert!(batches > 0, "{pieces} x {length} letters: no batch counted");
            assert_eq!(
                kept,
                if split { 0 } else { batches },
                "{pieces} x {length} letters, {threads} threads: batches that took the kept blocks"
            );
            assert_eq!(
                timing_sums(&off_timing, "blastx_batch", ["ka_once"]),
                [0],
                "{pieces} x {length} letters, {threads} threads, =0: kept blocks taken"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// `LOSAT_X_BXPOOLN1` (a search on one thread builds and frees its lookup tables without the pool,
/// `tblastx/lookup/x_lut_direct.rs`): at one thread the report equals that without it, for several
/// query batches (one table each) and for a split query (a table per chunk); `LOSAT_X_REACH` shows
/// that it acts at one thread and not at four, eight or sixteen (where both build pooled).
#[test]
fn queries_give_the_report_without_pool_n1() {
    let dir = temp_dir("pool-n1");
    let off = [("LOSAT_X_BXPOOLN1", "0")];
    for (pieces, length) in [(4, 4_000), (1, 45_000)] {
        let (query, set) = inputs(&dir, pieces, length, 595);
        let args = ["-subject", set.to_str().unwrap(), "-outfmt", "6"];
        let reference = blastx(&query, &args, 1, &off);
        assert!(
            reference.iter().filter(|&&b| b == b'\n').count() > 20,
            "too few hits to test"
        );
        assert!(
            blastx(&query, &args, 1, &[]) == reference,
            "{pieces} x {length} letters: report differs"
        );
        for threads in [1, 4, 8, 16] {
            assert_eq!(
                sides(&dir, &query, &args, threads, &[], "LOSAT_X_BXPOOLN1"),
                (threads == 1, threads > 1),
                "{pieces} x {length} letters, {threads} threads: sides"
            );
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn few_subjects_give_the_report_without_kappa_fit() {
    // Eight pieces against 3, 10 and 40 proteins at 2, 4 and 8 threads: batch ends with fewer
    // matches than threads (each match on a redo worker of its own) and with as many or more (one
    // per thread), both from LOSAT_X_BXKAPPAFIT's one formula `min(threads, matches)`. The report
    // equals the search with LOSAT_X_BXKAPPAFIT=0 (one per thread) and with all the switches off.
    // LOSAT_TIMING's counts of the batch ends (`blastx_batch_end_*`) show the workers: with =0 one
    // per thread for each batch end whose redo runs on the pool, with the switch never more, and
    // never more than the matches.
    let dir = temp_dir("kappa-fit");
    let off = [("LOSAT_X_BXKAPPAFIT", "0")];
    for proteins in [3, 10, 40] {
        let (query, few) = inputs_from(&dir, 0, 8, 4_000, proteins);
        let args = ["-subject", few.to_str().unwrap(), "-outfmt", "6"];
        let reference = blastx(&query, &args, 4, ALL_OFF);
        assert!(
            reference.iter().filter(|&&b| b == b'\n').count() > 2,
            "{proteins}: too few hits to test"
        );
        for threads in [2, 4, 8] {
            for env in [&[][..], &off[..]] {
                let (report, timing) = blastx_timed(&query, &args, threads, env);
                assert!(
                    report == reference,
                    "{proteins} proteins, {threads} threads, {env:?}: report differs"
                );
                let [matches, pool_ends, workers] = timing_sums(
                    &timing,
                    "blastx_batch_end",
                    ["matches", "pool_ends", "workers"],
                );
                let per_thread = pool_ends * u64::from(threads);
                if env.is_empty() {
                    assert!(
                        workers <= per_thread.min(matches),
                        "{proteins} proteins, {threads} threads: {workers} workers for \
                         {pool_ends} batch ends on the pool, {matches} matches"
                    );
                } else {
                    assert_eq!(
                        workers, per_thread,
                        "{proteins} proteins, {threads} threads, =0: workers of {pool_ends} batch \
                         ends on the pool"
                    );
                }
            }
        }
    }
    // One query of 9,000 letters against the first 3 proteins: one batch end, on the pool, with 3
    // matches. The switch's own side at 4 and 8 threads (3 workers, against 4 and 8 with =0), the
    // formula's other side at 2 (2 workers, as =0).
    let (query, few) = inputs_from(&dir, 0, 1, 9_000, 3);
    let args = ["-subject", few.to_str().unwrap(), "-outfmt", "6"];
    for threads in [2, 4, 8] {
        let (reference, off_timing) = blastx_timed(&query, &args, threads, &off);
        assert!(
            reference.iter().filter(|&&b| b == b'\n').count() > 2,
            "1 x 9,000 against 3: too few hits to test"
        );
        let (report, timing) = blastx_timed(&query, &args, threads, &[]);
        assert!(
            report == reference,
            "1 x 9,000 against 3, {threads} threads: report differs"
        );
        let names = ["matches", "pool_ends", "workers"];
        assert_eq!(
            timing_sums(&timing, "blastx_batch_end", names),
            [3, 1, 3_u64.min(u64::from(threads))],
            "1 x 9,000 against 3, {threads} threads: (matches, batch ends on the pool, workers)"
        );
        assert_eq!(
            timing_sums(&off_timing, "blastx_batch_end", names),
            [3, 1, u64::from(threads)],
            "1 x 9,000 against 3, {threads} threads, =0: (matches, batch ends on the pool, workers)"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// One search at `threads` threads with `LOSAT_TIMING`: (standard output, standard error).
fn blastx_timed(
    query: &Path,
    args: &[&str],
    threads: u32,
    env: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let output = losat()
        .arg("blastx")
        .arg("-query")
        .arg(query)
        .args(args)
        .args(["-num_threads", &threads.to_string()])
        .envs(env.iter().copied())
        .env("LOSAT_TIMING", "1")
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "{args:?} {env:?}: LOSAT_TIMING run failed: {stderr}"
    );
    (output.stdout, stderr)
}

/// The counts `names` of the `[TIMING] <kind>_side:` and `<kind>_alone:` lines of `LOSAT_TIMING`
/// in `stderr`, each summed over both lines.
fn timing_sums<const N: usize>(stderr: &str, kind: &str, names: [&str; N]) -> [u64; N] {
    let heads = [
        format!("[TIMING] {kind}_side:"),
        format!("[TIMING] {kind}_alone:"),
    ];
    let count = |line: &str, name: &str| -> u64 {
        let field = line
            .split(&format!("{name}="))
            .nth(1)
            .unwrap_or_else(|| panic!("the line counts {name}: {line}"));
        let digits: String = field.chars().take_while(char::is_ascii_digit).collect();
        digits.parse().unwrap()
    };
    let mut sums = [0; N];
    let mut lines = 0;
    for line in stderr
        .lines()
        .filter(|line| heads.iter().any(|head| line.starts_with(head.as_str())))
    {
        lines += 1;
        for (sum, name) in sums.iter_mut().zip(names) {
            *sum += count(line, name);
        }
    }
    assert_eq!(lines, 2, "the {kind}_side and _alone lines of LOSAT_TIMING");
    sums
}

/// The counts of the composition redo in one search, summed over both `[TIMING]
/// blastx_batch_end_*` lines of `LOSAT_TIMING`: (matches, reused, serial, ahead).
fn redo_counts(
    query: &Path,
    args: &[&str],
    threads: u32,
    env: &[(&str, &str)],
) -> (u64, u64, u64, u64) {
    let (_, stderr) = blastx_timed(query, args, threads, env);
    let [matches, reused, serial, ahead] = timing_sums(
        &stderr,
        "blastx_batch_end",
        ["matches", "reused", "serial", "ahead"],
    );
    (matches, reused, serial, ahead)
}

#[test]
fn the_redo_flow_gives_the_report_of_one_thread() {
    // One query of 9,000 letters (one batch searched with the pool inside) against 40 and 595
    // proteins, and eight of 4,000 against 40 (the batch flow: three batch ends of about 70
    // matches each), with the X-drop redo of the default and with -use_sw_tback (cutoff-score
    // mode: the matches are redone ahead). Two rows with a short hit list end the redo early
    // for most matches while the flow's ring of matches ahead wraps: 1 x 9,000 x 595
    // -use_sw_tback -max_target_seqs 3 (205 matches) and 8 x 4,000 x 595 -max_target_seqs 1
    // (about 1,000). The report at 2, 4 and 8 threads with the composition redo's flow
    // (LOSAT_X_BXREDOFLOW) and with its fork-join batches (=0) equals the report at one thread.
    let dir = temp_dir("redo-flow");
    let rows: [(usize, usize, usize, &[&str]); 6] = [
        (1, 9_000, 40, &[]),
        (1, 9_000, 40, &["-use_sw_tback"]),
        (1, 9_000, 595, &[]),
        (8, 4_000, 40, &[]),
        (1, 9_000, 595, &["-use_sw_tback", "-max_target_seqs", "3"]),
        (8, 4_000, 595, &["-max_target_seqs", "1"]),
    ];
    for (pieces, length, proteins, extra) in rows {
        let (query, set) = inputs_from(&dir, 0, pieces, length, proteins);
        let mut args = vec!["-subject", set.to_str().unwrap(), "-outfmt", "6"];
        args.extend_from_slice(extra);
        let reference = blastx(&query, &args, 1, &[]);
        assert!(
            reference.iter().filter(|&&b| b == b'\n').count() > 2,
            "{pieces} x {length} against {proteins} {extra:?}: too few hits to test"
        );
        for threads in [2, 4, 8] {
            for env in [&[][..], &[("LOSAT_X_BXREDOFLOW", "0")][..]] {
                assert!(
                    blastx(&query, &args, threads, env) == reference,
                    "{pieces} x {length} against {proteins} {extra:?}, {threads} threads, \
                     {env:?}: report differs"
                );
            }
        }
    }
    // The flow ran: it made matches ahead; with =0 the batches did and the flow none.
    let (query, set) = inputs_from(&dir, 0, 1, 9_000, 595);
    let args = ["-subject", set.to_str().unwrap(), "-outfmt", "6"];
    assert!(redo_counts(&query, &args, 4, &[]).3 > 0);
    assert_eq!(
        redo_counts(&query, &args, 4, &[("LOSAT_X_BXREDOFLOW", "0")]).3,
        0
    );
    // Early termination with the flow, in the two rows with a short hit list: the loop's test in
    // stream order skipped some matches (reused + serial < matches), and the flow redid ahead only
    // matches that the filling heaps still let through (`XPending` of runtime/kappa_batch.rs: each
    // match offered ahead with a best E-value at or below the cutoff counts as an entry of its
    // query's heap). The matches it redid ahead and the loop did not take (ahead - reused) are at
    // most one per thread: none in each of 12 runs on 4 CPUs (2, 4 and 8 threads, twice). The guess
    // on the heaps as they were (empty when the whole window was offered) left up to 36 / 101 / 173
    // of 1 x 9,000 at 2 / 4 / 8 threads, where the loop redoes 32 of 205 matches (up to 6 times one
    // thread's time, hours under `-C instrument-coverage`), and 167 and 339 of 8 x 4,000 at 8
    // threads. The flow still redid ahead matches that the loop took (reused, summed).
    for (pieces, length, extra) in [
        (1, 9_000, &["-use_sw_tback", "-max_target_seqs", "3"][..]),
        (8, 4_000, &["-max_target_seqs", "1"][..]),
    ] {
        let (query, set) = inputs_from(&dir, 0, pieces, length, 595);
        let mut args = vec!["-subject", set.to_str().unwrap(), "-outfmt", "6"];
        args.extend_from_slice(extra);
        let mut reused = 0;
        for threads in [2, 4, 8] {
            let counts = redo_counts(&query, &args, threads, &[]);
            assert!(
                counts.1 + counts.2 < counts.0,
                "{pieces} x {length} {extra:?}, {threads} threads: no early termination {counts:?}"
            );
            assert!(
                counts.3 <= counts.1 + u64::from(threads),
                "{pieces} x {length} {extra:?}, {threads} threads: the flow redid ahead matches \
                 the loop left {counts:?} (matches, reused, serial, ahead)"
            );
            reused += counts.1;
        }
        assert!(
            reused > 0,
            "{pieces} x {length} {extra:?}: the flow redid no match ahead that the loop took"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}
