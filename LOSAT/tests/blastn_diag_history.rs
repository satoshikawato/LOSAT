//! Megablast on a database, a subject set or one long subject at every thread count gives the report of one thread, which is NCBI
//! BLAST+ 2.17.0's report with `-num_threads 1` (Owner decision DB-3, 2026-10-13,
//! `docs/decisions/OWNER_DECISIONS.md`).
//!
//! In one-hit mode the diagonal hash (`DiagHashTable`, `src/algorithm/blastn/blast_engine/run.rs`;
//! na_ungapped.c:361-449) keeps the cells of the sequences searched before on its chains: between
//! sequences only its offset moves (blast_extend.c:162-182), so the old cells decide like no cell,
//! but an insert takes them over from the head of the chain, and the cells of the sequence stand in
//! the order they were made until the bucket's old cells run out; on a chain without old cells a
//! new cell goes to the head. Which stale cell an insert takes changes which later hits on a
//! diagonal are inside an earlier extension, so the count of ungapped extensions of a sequence
//! depends on how many cells each bucket held when its search began. NCBI's one thread searches
//! the database's sequences in ordinal order on one table (blast_engine.c:1003, 1407-1426).
//!
//! Inputs (`tests/fixtures/diag_history/`, made by `gen.py` there): 20 hit-dense queries of 255
//! letters, copies of one template, so that the copies' diagonals on one subject copy share a
//! bucket, and two subjects of 100 template copies each; after them 7,250 random queries of 200
//! letters (made here) that place the cuts of the later query batches. The first batch's count of
//! saved initial hits sizes the second batch (blastn_app.cpp:296-297, `CBatchSizeMixer`), so a
//! change of that count moves a query from the third batch into the second, which `-outfmt 11`
//! shows (one archive record per batch). At more than one thread the database is cut into blocks
//! of one sequence each, so `s2` can be searched by another thread than `s1`.
//!
//! The tests compare, at two threads and more, the `-outfmt 11` archive (its version identifier
//! masked) and the count of ungapped extensions of each batch (`LOSAT_TIMING`) with one thread's.
//! On the database's inputs NCBI BLAST+ 2.17.0 `blastn -num_threads 1` wrote the archive LOSAT writes at one
//! thread, its version identifier masked (checked 2026-12-25; the 9 MB archive is not kept here).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:361-449, 832-948
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:159-182

use std::ffi::OsStr;
use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::{unique_dir, worker_log_if_unset};

/// The binary with no `LOSAT_*` variable that chooses a code path (`LOSAT_BLASTX_WORKER_LOG`
/// stays, as in `blastn_db_search.rs`).
fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
}

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/diag_history")
        .join(name)
}

/// xorshift64*: the random queries' letters, the same on every host.
struct Prng(u64);

impl Prng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    fn letter(&mut self) -> u8 {
        b"ACGT"[(self.next() >> 62) as usize]
    }
}

/// The query file: the hit-dense queries, then `count` random queries `r<i>` of 200 letters.
fn queries(count: usize) -> Vec<u8> {
    let mut fasta = std::fs::read(fixture("query.fa")).unwrap();
    let mut prng = Prng(0x9e37_79b9_7f4a_7c15);
    for index in 0..count {
        let letters: Vec<u8> = (0..200).map(|_| prng.letter()).collect();
        fasta.extend_from_slice(format!(">r{index}\n").as_bytes());
        for line in letters.chunks(80) {
            fasta.extend_from_slice(line);
            fasta.push(b'\n');
        }
    }
    fasta
}

/// The archive with its version identifier masked (`ident "..."`), and the count of ungapped
/// extensions of each query batch (`[TIMING] ungapped_extend: ...s (calls=N)`), of the queries in
/// `dir` against `subjects` (`-db` or `-subject` with its file) with the variables `switches`.
fn search(
    dir: &Path,
    subjects: [&OsStr; 2],
    threads: usize,
    switches: &[(&str, &str)],
) -> (Vec<u8>, Vec<u64>) {
    let out = dir.join(format!("t{threads}.asn"));
    let mut command = losat();
    command
        .args(["blastn", "-task", "megablast", "-query"])
        .arg(dir.join("query.fa"))
        .args(subjects)
        .args([
            "-outfmt",
            "11",
            "-num_threads",
            &threads.to_string(),
            "-out",
        ])
        .arg(&out)
        .env("LOSAT_TIMING", "1")
        .envs(switches.iter().copied());
    let _log = worker_log_if_unset(&mut command, "diag-history");
    let output = command.output().expect("run losat blastn");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "blastn at {threads} threads: {stderr}"
    );
    let calls: Vec<u64> = stderr
        .lines()
        .filter_map(|line| line.strip_prefix("[TIMING] ungapped_extend: "))
        .map(|rest| {
            let count = rest.split("(calls=").nth(1).unwrap().trim_end_matches(')');
            count.parse().unwrap()
        })
        .collect();
    assert!(
        !calls.is_empty(),
        "no ungapped_extend line at {threads} threads: {stderr}"
    );
    let text = String::from_utf8(std::fs::read(&out).unwrap()).unwrap();
    let mut masked = String::with_capacity(text.len());
    let mut rest = text.as_str();
    while let Some(at) = rest.find("ident \"") {
        let (head, tail) = rest.split_at(at + "ident \"".len());
        masked.push_str(head);
        masked.push_str("X\"");
        rest = &tail[tail.find('"').unwrap() + 1..];
    }
    masked.push_str(rest);
    (masked.into_bytes(), calls)
}

/// The searches at `threads` threads with each of `switches` give one thread's archive and counts.
fn matches_one_thread(
    dir: &Path,
    subjects: [&OsStr; 2],
    threads: &[usize],
    switches: &[&[(&str, &str)]],
) {
    let (one_archive, one_calls) = search(dir, subjects, 1, &[]);
    for &threads in threads {
        for switches in switches {
            let (archive, calls) = search(dir, subjects, threads, switches);
            assert_eq!(
                calls, one_calls,
                "ungapped extensions per batch at {threads} threads, {switches:?} (left) and at \
                 one thread (right)"
            );
            assert!(
                archive == one_archive,
                "the -outfmt 11 archive at {threads} threads, {switches:?}, differs from one \
                 thread's"
            );
        }
    }
}

#[test]
fn megablast_db_every_thread_count_matches_one_thread() {
    let dir = unique_dir("losat-diag-history");
    std::fs::write(dir.join("query.fa"), queries(7_250)).unwrap();
    let made = losat()
        .args(["makeblastdb", "-dbtype", "nucl", "-in"])
        .arg(fixture("db.fa"))
        .arg("-out")
        .arg(dir.join("db"))
        .output()
        .expect("run losat makeblastdb");
    assert!(
        made.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&made.stderr)
    );
    let db = dir.join("db");
    matches_one_thread(
        &dir,
        [OsStr::new("-db"), db.as_os_str()],
        &[2, 3, 4],
        &[&[]],
    );
}

/// The same two sequences as `-subject`: the subjects are tasks of the pool, handed over while the
/// next ones are searched (LOSAT_X_BNSTREAM) or all together after the search (`=0`).
#[test]
fn megablast_subject_every_thread_count_matches_one_thread() {
    let dir = unique_dir("losat-diag-history-subject");
    std::fs::write(dir.join("query.fa"), queries(7_250)).unwrap();
    let subject = fixture("db.fa");
    matches_one_thread(
        &dir,
        [OsStr::new("-subject"), subject.as_os_str()],
        &[2, 3, 4],
        &[&[("LOSAT_X_BNSTREAM", "1")], &[("LOSAT_X_BNSTREAM", "0")]],
    );
}

/// One subject of three chunks (5,000,000 letters each at most, 100 of them shared with the chunk
/// before; blast_engine.c:478-536), whose first two hold the two sequences at a multiple of 512, 17
/// and 18 letters from the chunk's start, so that their diagonals take the buckets, and the scan's
/// steps (17 letters with a 12-letter lookup word, 18 with an 11-letter one) the words, that they
/// have at a chunk's start: the chunks are tasks of the pool, and one thread searches them in order
/// on one table.
#[test]
fn megablast_long_subject_every_thread_count_matches_one_thread() {
    let dir = unique_dir("losat-diag-history-long");
    std::fs::write(dir.join("query.fa"), queries(7_250)).unwrap();
    let db = std::fs::read_to_string(fixture("db.fa")).unwrap();
    let sequences: Vec<String> = db
        .split('>')
        .skip(1)
        .map(|record| record.lines().skip(1).collect())
        .collect();
    let mut prng = Prng(0xd1b5_4a32_d192_ed03);
    let mut letters: Vec<u8> = (0..10_400_000).map(|_| prng.letter()).collect();
    for (chunk, sequence) in sequences.iter().enumerate() {
        let at = chunk * (5_000_000 - 100) + 512 * 17 * 18;
        letters[at..at + sequence.len()].copy_from_slice(sequence.as_bytes());
    }
    let mut fasta = b">long\n".to_vec();
    for line in letters.chunks(80) {
        fasta.extend_from_slice(line);
        fasta.push(b'\n');
    }
    let subject = dir.join("long.fa");
    std::fs::write(&subject, fasta).unwrap();
    matches_one_thread(
        &dir,
        [OsStr::new("-subject"), subject.as_os_str()],
        &[2, 4],
        &[&[]],
    );
}
