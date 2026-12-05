//! BLASTN's sort of the initial hits by score in place (`LOSAT_X_BNSORTINPLACE`,
//! `x_sort_ungapped_hits` in `src/algorithm/blastn/blast_engine/run.rs`) on whole searches.
//!
//! The switch is in the strict set (on unless it is `0`). It chooses between two LOSAT code paths
//! with the same result: the hits of a subject chunk numbered in the order they were saved and
//! sorted in place on their keys and that number, or (`0`) the stable sort of the same hits with
//! the comparator (a mapped scratch with LOSAT_X_BNMAPPED, `sort_by`'s for the query groups of
//! LOSAT_X_QGROUPPAR). So the property under test is that the report does not depend on it:
//! megablast with `-word_size 11` of pieces of the Sakai genome against a database of the EDL933
//! genome (5.5 Mbp: two chunks of the subject, `MAX_DBSEQ_LEN`, searched as a chunk batch at 4
//! threads), gapped and `-ungapped`, and against a 1 Mbp piece of EDL933 as `-subject`, where
//! twelve queries hold the hits in about equal parts (the gapped stage runs per query in the second
//! query batch, LOSAT_X_QGROUPPAR), gives the same bytes with `LOSAT_X_BNSORTINPLACE=0` and by
//! default at 1 and 4 threads, and nothing on standard error. With `LOSAT_X_STATS` the counter of
//! the in-place sorts shows that they ran by default and not with `0`. No NCBI output is frozen
//! for these inputs: that the bytes equal NCBI's is the business of the blastn fixtures, which run
//! the same sort.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:306-310

use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::{unique_dir, worker_log_if_unset, TempPath};

const OFF: (&str, &str) = ("LOSAT_X_BNSORTINPLACE", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");
const LINE: &str = "[X_STATS] BNSORTINPLACE ";

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

/// The letters of the one record of the FASTA fixture `name`.
fn genome(name: &str) -> Vec<u8> {
    let text = std::fs::read(fixture(name)).expect("read FASTA");
    text.split(|&byte| byte == b'\n')
        .skip(1)
        .flat_map(|line| {
            line.iter()
                .copied()
                .filter(|byte| !byte.is_ascii_whitespace())
        })
        .collect()
}

/// Writes `records` (title, letters) as FASTA to `path`.
fn write_fasta(path: &Path, records: &[(String, &[u8])]) {
    let mut text = Vec::new();
    for (title, letters) in records {
        text.extend(format!(">{title}\n").bytes());
        for line in letters.chunks(70) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    std::fs::write(path, text).expect("write FASTA");
}

/// Pieces of Sakai of `len` letters from `starts`.
fn sakai_pieces(path: &Path, starts: &[usize], len: usize) {
    let sakai = genome("Sakai.fna");
    let records: Vec<(String, &[u8])> = starts
        .iter()
        .map(|&start| (format!("sakai_{start}"), &sakai[start..start + len]))
        .collect();
    write_fasta(path, &records);
}

/// One megablast search with `-word_size 11` and `-outfmt 6` of `queries` against `subject`
/// (`-db` or `-subject` and its path) with `extra` arguments, with `vars` as its only `LOSAT_*`
/// variables (and no `BATCH_SIZE` / `CHUNK_SIZE`). `LOSAT_BLASTX_WORKER_LOG` stays: a binary built
/// with the `blastx-worker-probe` feature (`cargo test --all-features`, as in CI) needs that file
/// name as soon as a search has more than one thread, and it selects nothing; without the caller's
/// value a file of the test is named. Returns the report and the standard error.
fn megablast(
    queries: &Path,
    subject: (&str, &Path),
    extra: &[&str],
    threads: u32,
    vars: &[(&str, &str)],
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
    let _log = worker_log_if_unset(&mut command, "blastn_sort_in_place_worker");
    let output = command
        .arg("blastn")
        .args(["-task", "megablast", "-word_size", "11"])
        .arg("-query")
        .arg(queries)
        .arg(subject.0)
        .arg(subject.1)
        .args(extra)
        .args(["-outfmt", "6"])
        .args(["-num_threads", &threads.to_string()])
        .envs(vars.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "{extra:?} {vars:?} threads {threads}: {stderr}"
    );
    (output.stdout, stderr)
}

/// A number of a line of `stderr` that starts with `line_start`, or `None` without that line.
fn field(stderr: &str, line_start: &str, name: &str) -> Option<u64> {
    let line = stderr.lines().find(|line| line.starts_with(line_start))?;
    Some(
        line.split_whitespace()
            .find_map(|word| word.strip_prefix(name))
            .and_then(|value| value.parse().ok())
            .unwrap_or_else(|| panic!("no {name} in: {line}")),
    )
}

/// The search with the switch off at one thread, then by default at 1 and 4 threads and off at 4
/// threads, all with the same bytes and nothing on standard error; then with `LOSAT_X_STATS` at 4
/// threads by default (in-place sorts counted, the same bytes) and off (no in-place sort). Returns
/// the standard error of the run with `LOSAT_X_STATS` by default.
fn check(queries: &Path, subject: (&str, &Path), extra: &[&str]) -> String {
    let (expected, stderr) = megablast(queries, subject, extra, 1, &[OFF]);
    assert!(!expected.is_empty(), "{extra:?}: no hits");
    assert_eq!(stderr, "", "{extra:?}");
    for (threads, vars) in [(1, &[][..]), (4, &[][..]), (4, &[OFF][..])] {
        let (report, stderr) = megablast(queries, subject, extra, threads, vars);
        assert_eq!(stderr, "", "{extra:?} {vars:?} threads {threads}");
        assert!(
            report == expected,
            "{extra:?} {vars:?} threads {threads}: the report differs from the one with the switch off at one thread"
        );
    }
    let (report, stats) = megablast(queries, subject, extra, 4, &[STATS]);
    assert!(report == expected, "{extra:?} with LOSAT_X_STATS");
    let sorts = field(&stats, LINE, "sorts=").unwrap_or(0);
    let hits = field(&stats, LINE, "hits=").unwrap_or(0);
    assert!(
        sorts > 0 && hits > 0,
        "{extra:?}: no in-place sort:\n{stats}"
    );
    let (report, off_stats) = megablast(queries, subject, extra, 4, &[OFF, STATS]);
    assert!(report == expected, "{extra:?} off with LOSAT_X_STATS");
    assert_eq!(
        field(&off_stats, LINE, "sorts="),
        None,
        "{extra:?}: in-place sorts with the switch off:\n{off_stats}"
    );
    stats
}

/// A nucleotide database of EDL933 made with `losat makeblastdb` in `dir`; returns its name.
fn edl933_database(dir: &TempPath) -> PathBuf {
    let name = dir.join("edl933");
    let output = Command::new(env!("CARGO_BIN_EXE_losat"))
        .arg("makeblastdb")
        .arg("-in")
        .arg(fixture("EDL933.fna"))
        .args(["-dbtype", "nucl"])
        .arg("-out")
        .arg(&name)
        .output()
        .expect("run losat makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    name
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:53-54 (`MAX_DBSEQ_LEN`),
// c++/src/algo/blast/core/blast_engine.c:503-578 (the chunk loop)
// Megablast of five pieces of Sakai (20 to 30 kb, one near the end of the genome) against a
// database of EDL933, whose 5.5 Mbp are searched in two chunks: the hits of each chunk are sorted
// in place by default, and the reports, gapped and `-ungapped`, are those of the stable sort.
#[test]
fn megablast_against_a_database_over_5_mbp_reports_the_same_with_the_in_place_sort() {
    let dir = unique_dir("blastn-sort-in-place-db");
    let db = edl933_database(&dir);
    let queries = dir.join("queries.fna");
    sakai_pieces(
        &queries,
        &[10_000, 1_000_000, 2_500_000, 4_000_000, 5_400_000],
        25_000,
    );
    check(&queries, ("-db", &db), &[]);
    check(&queries, ("-db", &db), &["-ungapped"]);
}

// No NCBI counterpart (EXPERIMENT LOSAT_X_QGROUPPAR): twelve pieces of Sakai of 8 kb from its
// first 850 kb against the first 1 Mbp of EDL933 as `-subject` at 4 threads: the second query
// batch's eleven queries hold about equal parts of its hits (none more than a quarter; with six
// pieces each batch had three, so the owner loop ran), so its gapped stage runs per query on the
// pool, each query's hits numbered before they are grouped and sorted in place by its task. The
// report is the stable sort's.
#[test]
fn megablast_per_query_groups_report_the_same_with_the_in_place_sort() {
    let dir = unique_dir("blastn-sort-in-place-qgroup");
    let subject = dir.join("edl933_1m.fna");
    let edl933 = genome("EDL933.fna");
    write_fasta(&subject, &[("edl933_1m".into(), &edl933[..1_000_000])]);
    let queries = dir.join("queries.fna");
    let starts: Vec<usize> = (0..12).map(|k| 10_000 + k * 75_000).collect();
    sakai_pieces(&queries, &starts, 8_000);
    let stats = check(&queries, ("-subject", &subject), &[]);
    let prelim = field(&stats, "[X_STATS] QGROUPPAR ", "prelim=").unwrap_or(0);
    assert!(
        prelim > 0,
        "the gapped stage did not run per query:\n{stats}"
    );
}
