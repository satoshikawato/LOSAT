//! Megablast on a database, a subject set or one long subject at every thread count gives the
//! report of one thread, which is NCBI BLAST+ 2.17.0's report with `-num_threads 1` (Owner decision
//! DB-3, 2026-10-13, `docs/decisions/OWNER_DECISIONS.md`).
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
//! masked) and the counts of scans, ungapped and gapped extensions of each batch (`LOSAT_TIMING`)
//! with one thread's. On the database's inputs NCBI BLAST+ 2.17.0 `blastn -num_threads 1` wrote the
//! archive LOSAT writes at one thread, its version identifier masked (checked 2026-12-25; the 9 MB
//! archive is not kept here).
//!
//! `megablast_strips_...` can fail when a seed stage in strips folds as on a table with the history
//! (`HISTORY` in `x_pair_seed.rs`), where such a stage meets a dense part, which depends on when
//! threads are idle (seen once: 3,877 ungapped extensions at three threads, 3,879 at one). With the
//! code before the check (dev 276e749556) every other test here fails but two, which guard the check
//! itself: `megablast_partly_indexed_db_...` fails when an indexed chunk leaves its counts for
//! the next one (`drop_counts`), `megablast_db_second_scan_that_passes_...` when a second scan
//! leaves its own.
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

/// The task of the searches that name no other options.
const MEGABLAST: &[&str] = &["-task", "megablast"];

/// The archive's file of a search at `threads` threads (`run`).
fn archive(dir: &Path, threads: usize) -> PathBuf {
    dir.join(format!("t{threads}.asn"))
}

/// Runs `blastn` on the queries in `dir` against `subjects` (`-db` or `-subject` with its file) with
/// the options `options` and the variables `variables`, which writes the `-outfmt 11` archive
/// `archive`: its exit status and its standard error.
fn run(
    dir: &Path,
    options: &[&str],
    subjects: [&OsStr; 2],
    threads: usize,
    variables: &[(&str, &str)],
) -> (std::process::ExitStatus, String) {
    let mut command = losat();
    command
        .arg("blastn")
        .args(options)
        .arg("-query")
        .arg(dir.join("query.fa"))
        .args(subjects)
        .args([
            "-outfmt",
            "11",
            "-num_threads",
            &threads.to_string(),
            "-out",
        ])
        .arg(archive(dir, threads))
        .envs(variables.iter().copied());
    let _log = worker_log_if_unset(&mut command, "diag-history");
    let output = command.output().expect("run losat blastn");
    (
        output.status,
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

/// The archive with its version identifier masked (`ident "..."`), and the counts of each query
/// batch (`[TIMING] <stage>: ...s (calls=N)`: scans, ungapped extensions, gapped extensions), of
/// the queries in `dir` against `subjects` (`-db` or `-subject` with its file) with the options
/// `options` and the variables `switches`; and the chunks whose seed stage ran in strips on several
/// threads (`[TIMING] x_pairpar_seed: chunks=N`).
fn search(
    dir: &Path,
    options: &[&str],
    subjects: [&OsStr; 2],
    threads: usize,
    switches: &[(&str, &str)],
) -> (Vec<u8>, [Vec<u64>; 3], u64) {
    let (status, stderr) = run(
        dir,
        options,
        subjects,
        threads,
        &[switches, &[("LOSAT_TIMING", "1")]].concat(),
    );
    assert!(status.success(), "blastn at {threads} threads: {stderr}");
    let calls = ["scan_lookup", "ungapped_extend", "gapped_extend"].map(|stage| {
        let calls: Vec<u64> = stderr
            .lines()
            .filter_map(|line| line.strip_prefix(&format!("[TIMING] {stage}: ")))
            .map(|rest| {
                let count = rest.split("(calls=").nth(1).unwrap().trim_end_matches(')');
                count.parse().unwrap()
            })
            .collect();
        assert!(
            !calls.is_empty(),
            "no {stage} line at {threads} threads: {stderr}"
        );
        calls
    });
    let stages = stderr
        .lines()
        .filter_map(|line| line.strip_prefix("[TIMING] x_pairpar_seed: chunks="))
        .map(|rest| rest.split(' ').next().unwrap().parse::<u64>().unwrap())
        .sum();
    let text = String::from_utf8(std::fs::read(archive(dir, threads)).unwrap()).unwrap();
    let mut masked = String::with_capacity(text.len());
    let mut rest = text.as_str();
    while let Some(at) = rest.find("ident \"") {
        let (head, tail) = rest.split_at(at + "ident \"".len());
        masked.push_str(head);
        masked.push_str("X\"");
        rest = &tail[tail.find('"').unwrap() + 1..];
    }
    masked.push_str(rest);
    (masked.into_bytes(), calls, stages)
}

/// The searches at `threads` threads with each of `switches` give one thread's archive and counts.
/// Returns how many chunks of them had their seed stage in strips on several threads.
fn matches_one_thread(
    dir: &Path,
    options: &[&str],
    subjects: [&OsStr; 2],
    threads: &[usize],
    switches: &[&[(&str, &str)]],
) -> u64 {
    let (one_archive, one_calls, _) = search(dir, options, subjects, 1, &[]);
    let mut all_stages = 0;
    for &threads in threads {
        for switches in switches {
            let (archive, calls, stages) = search(dir, options, subjects, threads, switches);
            all_stages += stages;
            assert_eq!(
                calls, one_calls,
                "scans, ungapped and gapped extensions per batch, {options:?}, at {threads} \
                 threads, {switches:?} (left) and at one thread (right)"
            );
            assert!(
                archive == one_archive,
                "the -outfmt 11 archive, {options:?}, at {threads} threads, {switches:?}, differs \
                 from one thread's"
            );
        }
    }
    all_stages
}

/// The database's blocks handed over while later ones are searched, and in rounds
/// (`LOSAT_X_BNDBSTREAM=0`).
const STREAM_AND_ROUNDS: &[&[(&str, &str)]] = &[&[], &[("LOSAT_X_BNDBSTREAM", "0")]];

/// Runs a program of the binary that makes a database or its index.
fn make(command: &mut Command) {
    let made = command.output().expect("run losat");
    assert!(
        made.status.success(),
        "{command:?}: {}",
        String::from_utf8_lossy(&made.stderr)
    );
}

/// The database `out` of the sequences in `fasta`, with the masks of the file `masks` (number 11).
fn make_database(fasta: &Path, out: &Path, masks: Option<&Path>) {
    let mut command = losat();
    command
        .args(["makeblastdb", "-dbtype", "nucl", "-in"])
        .arg(fasta)
        .arg("-out")
        .arg(out);
    if let Some(masks) = masks {
        command.arg("-mask_data").arg(masks);
    }
    make(&mut command);
}

/// The letters of the fixture's two sequences.
fn dense_sequences() -> Vec<String> {
    let db = std::fs::read_to_string(fixture("db.fa")).unwrap();
    db.split('>')
        .skip(1)
        .map(|record| record.lines().skip(1).collect())
        .collect()
}

/// `length` random letters whose first chunks (5,000,000 letters each at most, 100 of them shared
/// with the chunk before; blast_engine.c:478-536) hold the sequences of `dense` at a multiple of
/// 512, 17 and 18 letters from the chunk's start, so that their diagonals take the buckets, and the
/// scan's steps (17 letters with a 12-letter lookup word, 18 with an 11-letter one) the words, that
/// they have at a chunk's start.
fn long_sequence(prng: &mut Prng, length: usize, dense: &[String]) -> Vec<u8> {
    let mut letters: Vec<u8> = (0..length).map(|_| prng.letter()).collect();
    for (chunk, sequence) in dense.iter().enumerate() {
        let at = chunk * (5_000_000 - 100) + 512 * 17 * 18;
        letters[at..at + sequence.len()].copy_from_slice(sequence.as_bytes());
    }
    letters
}

/// Writes the FASTA file `path` of `sequences`, named by their numbers from 1.
fn write_fasta<S: AsRef<[u8]>>(path: &Path, sequences: &[S]) {
    let mut fasta = Vec::new();
    for (index, letters) in sequences.iter().enumerate() {
        fasta.extend_from_slice(format!(">{}\n", index + 1).as_bytes());
        for line in letters.as_ref().chunks(80) {
            fasta.extend_from_slice(line);
            fasta.push(b'\n');
        }
    }
    std::fs::write(path, fasta).unwrap();
}

#[test]
fn megablast_db_every_thread_count_matches_one_thread() {
    let dir = unique_dir("losat-diag-history");
    std::fs::write(dir.join("query.fa"), queries(7_250)).unwrap();
    let db = dir.join("db");
    make_database(&fixture("db.fa"), &db, None);
    matches_one_thread(
        &dir,
        MEGABLAST,
        [OsStr::new("-db"), db.as_os_str()],
        &[2, 3, 4],
        STREAM_AND_ROUNDS,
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
        MEGABLAST,
        [OsStr::new("-subject"), subject.as_os_str()],
        &[2, 3, 4],
        &[&[("LOSAT_X_BNSTREAM", "1")], &[("LOSAT_X_BNSTREAM", "0")]],
    );
}

/// The hit-dense queries against the database of `sequences` at 2, 3 and 4 threads.
fn short_db_matches_one_thread(label: &str, sequences: &[&str]) {
    let dir = unique_dir(label);
    std::fs::write(dir.join("query.fa"), queries(0)).unwrap();
    let (fasta, db) = (dir.join("db.fa"), dir.join("db"));
    write_fasta(&fasta, sequences);
    make_database(&fasta, &db, None);
    matches_one_thread(
        &dir,
        MEGABLAST,
        [OsStr::new("-db"), db.as_os_str()],
        &[2, 3, 4],
        &[&[]],
    );
}

/// 40 letters without a hit.
const TINY: &str = "GCTTAACGGATCCATTGCAGTCAAGGTACCTTGACGATCA";

/// A first sequence without a hit before the two dense ones: the first sequence, whose history is
/// known, leaves no cell, so the second starts from empty chains and is checked like any other.
/// Both dense ones are searched again. (Dev bc7b0f199c fails: 3,882 ungapped extensions at two
/// threads, 3,884 at one.)
#[test]
fn megablast_db_after_a_tiny_first_sequence_matches_one_thread() {
    let dense = dense_sequences();
    short_db_matches_one_thread("losat-diag-history-tiny", &[TINY, &dense[0], &dense[1]]);
}

/// The first 2,000 letters of each dense sequence: the second one's reach is above what the first
/// one's few cells allow, and the second scan finds every decision to be the one-thread one, so
/// nothing is searched again (from a build that counts them; the longer pieces are). It guards the
/// second scan's own effects: hits and counts it must not add. (Dev bc7b0f199c passes, 191 ungapped
/// extensions at one and two threads.)
#[test]
fn megablast_db_second_scan_that_passes_matches_one_thread() {
    let dense = dense_sequences();
    short_db_matches_one_thread(
        "losat-diag-history-second-scan",
        &[&dense[0][..2000], &dense[1][..2000]],
    );
}

/// One subject of three chunks, whose first two hold the two sequences (`long_sequence`): the chunks
/// are tasks of the pool, and one thread searches them in order on one table.
#[test]
fn megablast_long_subject_every_thread_count_matches_one_thread() {
    let dir = unique_dir("losat-diag-history-long");
    std::fs::write(dir.join("query.fa"), queries(7_250)).unwrap();
    let mut prng = Prng(0xd1b5_4a32_d192_ed03);
    let letters = long_sequence(&mut prng, 10_400_000, &dense_sequences());
    let subject = dir.join("long.fa");
    write_fasta(&subject, &[letters]);
    matches_one_thread(
        &dir,
        MEGABLAST,
        [OsStr::new("-subject"), subject.as_os_str()],
        &[2, 4],
        &[&[]],
    );
}

/// A tiny first sequence and one of three chunks (`long_sequence`), as a database and as subjects:
/// the chunks of the second are tasks of the pool, and are checked at its hand-over and merged after it
/// (`diag_spec.rs`).
#[test]
fn megablast_long_sequence_after_a_tiny_one_matches_one_thread() {
    let dir = unique_dir("losat-diag-history-tiny-long");
    std::fs::write(dir.join("query.fa"), queries(7_250)).unwrap();
    let mut prng = Prng(0xd1b5_4a32_d192_ed03);
    let letters = long_sequence(&mut prng, 10_400_000, &dense_sequences());
    let subjects = dir.join("subjects.fa");
    write_fasta(&subjects, &[TINY.as_bytes(), &letters]);
    let db = dir.join("db");
    make_database(&subjects, &db, None);
    for (option, file) in [("-db", &db), ("-subject", &subjects)] {
        matches_one_thread(
            &dir,
            MEGABLAST,
            [OsStr::new(option), file.as_os_str()],
            &[2, 4],
            &[&[]],
        );
    }
}

/// The counts of `[X_STATS] DIAGSPEC second_scans=N again=N letters=N`: the sequences and chunks
/// searched again on the one-thread table, and their letters.
fn searched_again(stderr: &str) -> (u64, u64) {
    let counts = stderr
        .lines()
        .find_map(|line| line.strip_prefix("[X_STATS] DIAGSPEC second_scans="))
        .unwrap_or_else(|| panic!("no second scan: {stderr}"));
    let (_, counts) = counts.split_once(" again=").expect("again=");
    let (again, letters) = counts.split_once(" letters=").expect("letters=");
    (again.parse().unwrap(), letters.parse().unwrap())
}

/// Puts parts of two new random queries, `b1` and `b2`, of 520 letters into the second and the
/// third chunk of `letters` (`long_sequence`), and returns the queries. The filter of
/// `-subject_besthit` removes a hit whose query range lies within three letters of a better one's.
/// Of the parts X (1-498), A (11-500) and C (14-502), A removes C, and X removes A but not C. `b1`
/// has A and C in the earlier chunk, so X alone is left; `b2` has X there, so X and C are left. One
/// filter after the last chunk, or the chunks in another order, leaves X and C of `b1`; the
/// filter's margin inside one chunk before the merge, X alone of `b2`.
fn best_hit_parts(prng: &mut Prng, letters: &mut [u8]) -> Vec<u8> {
    const X: std::ops::Range<usize> = 0..498;
    const A: std::ops::Range<usize> = 10..500;
    const C: std::ops::Range<usize> = 13..502;
    let (earlier, later) = (7_000_000, 10_200_000);
    let mut fasta = Vec::new();
    for (name, parts) in [
        ("b1", [(earlier, A), (earlier + 2_000, C), (later, X)]),
        (
            "b2",
            [(earlier + 4_000, X), (later + 2_000, A), (later + 4_000, C)],
        ),
    ] {
        let query: Vec<u8> = (0..520).map(|_| prng.letter()).collect();
        for (at, part) in parts {
            letters[at + part.start..at + part.end].copy_from_slice(&query[part.clone()]);
            // (No alignment goes on past a part far enough to change what is removed.)
            let around = (part.start.saturating_sub(8)..part.start).chain(part.end..part.end + 8);
            for index in around {
                letters[at + index] = if query[index] == b'A' { b'C' } else { b'A' };
            }
        }
        fasta.extend_from_slice(format!(">{name}\n").as_bytes());
        fasta.extend_from_slice(&query);
        fasta.push(b'\n');
    }
    fasta
}

/// Short and long sequences in turn, as a database and as subjects: a tiny one, one of three chunks
/// with the first dense sequence in the second, a short one, and one of two chunks with the second
/// dense sequence in the second. The chunks with a dense sequence decide otherwise than on the
/// one-thread table, and they alone are searched again: at least their letters, and fewer than
/// those of the first long sequence. Sixteen threads can have both long sequences in work at once.
/// Any thread merges and finishes a long sequence after its hand-over: with `-subject_besthit` the
/// filter after each chunk, with `-ungapped` the re-evaluation on the sequence's letters. Two
/// queries (`best_hit_parts`) have parts in two chunks of the first long sequence, whose best hits
/// show the order of the chunks and the filter between them. `LOSAT_X_BNUNITS=0` searches by
/// batches of chunks, `LOSAT_X_BNREAD=0` gives the hand-over the whole sequence,
/// `LOSAT_X_BNHANDANY=0` has one thread hand every sequence over, and without the two streams the
/// results are handed over when they are all there. On a database cut short in its first long
/// sequence, whose last byte is read with its block, the search ends with one thread's error.
#[test]
fn megablast_short_and_long_sequences_in_turn_match_one_thread() {
    let dir = unique_dir("losat-diag-history-turns");
    let mut prng = Prng(0x5851_f42d_4c95_7f2d);
    let dense = dense_sequences();
    let mut first = long_sequence(
        &mut prng,
        10_400_000,
        &[String::new(), dense[0].clone(), String::new()],
    );
    let best_hit_queries = best_hit_parts(&mut prng, &mut first);
    std::fs::write(
        dir.join("query.fa"),
        [queries(0), best_hit_queries].concat(),
    )
    .unwrap();
    let second = long_sequence(&mut prng, 5_400_000, &[String::new(), dense[1].clone()]);
    let subjects = dir.join("subjects.fa");
    write_fasta(
        &subjects,
        &[
            TINY.as_bytes(),
            &first,
            &dense[0].as_bytes()[..2000],
            &second,
        ],
    );
    let db = dir.join("db");
    make_database(&subjects, &db, None);
    let output = losat()
        .args("blastn -task megablast -subject_besthit -num_threads 1 -outfmt".split(' '))
        .args(["6 qseqid sseqid qstart qend", "-query"])
        .arg(dir.join("query.fa"))
        .arg("-db")
        .arg(&db)
        .output()
        .expect("run losat blastn");
    let table = String::from_utf8(output.stdout).unwrap();
    let best: Vec<&str> = table.lines().filter(|row| row.starts_with('b')).collect();
    assert_eq!(best, ["b1\t2\t1\t498", "b2\t2\t1\t498", "b2\t2\t14\t502"]);
    let switches: &[&[(&str, &str)]] = &[
        &[],
        &[("LOSAT_X_BNUNITS", "0")],
        &[("LOSAT_X_BNREAD", "0")],
        &[("LOSAT_X_BNHANDANY", "0")],
        &[("LOSAT_X_BNDBSTREAM", "0"), ("LOSAT_X_BNSTREAM", "0")],
    ];
    for (option, file) in [("-db", &db), ("-subject", &subjects)] {
        let target = [OsStr::new(option), file.as_os_str()];
        for options in [
            MEGABLAST,
            &["-task", "megablast", "-ungapped"],
            &["-task", "megablast", "-subject_besthit"],
            &["-task", "megablast", "-subject_besthit", "-ungapped"],
        ] {
            matches_one_thread(&dir, options, target, &[2, 4, 16], switches);
        }
        for switches in switches {
            let stderr = run(
                &dir,
                MEGABLAST,
                target,
                4,
                &[*switches, &[("LOSAT_X_STATS", "1")]].concat(),
            )
            .1;
            let (again, letters) = searched_again(&stderr);
            assert!(again >= 2, "{option} {switches:?}: {again} searched again");
            // (The chunk of 5,000,000 letters of the first long sequence, the last one of the second.)
            assert!(
                (5_400_000..first.len() as u64).contains(&letters),
                "{option} {switches:?}: {letters} letters searched again, {again} times"
            );
        }
    }

    // (Four letters a byte: inside the first long sequence.)
    let nsq = db.with_extension("nsq");
    let bytes = std::fs::read(&nsq).unwrap();
    std::fs::write(&nsq, &bytes[..2_000_000]).unwrap();
    let target = [OsStr::new("-db"), db.as_os_str()];
    let failed = |threads| {
        let (status, stderr) = run(&dir, MEGABLAST, target, threads, &[]);
        assert!(!status.success(), "a damaged database at {threads} threads");
        (status.code(), stderr)
    };
    let one_thread = failed(1);
    assert!(!one_thread.1.is_empty());
    for threads in [2, 4, 16] {
        assert_eq!(failed(threads), one_thread, "{threads} threads");
    }
}

/// Three long sequences of two chunks each between short ones, of which the later two end with an
/// error after their chunks are searched: every thread count ends with one thread's exit status and
/// message.
/// - The merge of their two lists is refused (PD-LOSAT-NCBI-DEFECTS 1.21): a match of 120,000
///   letters over the chunks' border, at a reward of 30,000, has a score over `Int4`. The message
///   names the first of them.
/// - The re-evaluation of `-ungapped`, which needs the ambiguity data, which the search of the chunks
///   does not read, finds a count past their end.
#[test]
fn an_error_after_the_search_of_a_long_sequence_matches_one_thread() {
    let dir = unique_dir("losat-diag-history-errors");
    let mut prng = Prng(0x3c6e_f372_fe94_f82b);
    let query: Vec<u8> = (0..120_000).map(|_| prng.letter()).collect();
    std::fs::write(dir.join("query.fa"), [b">q\n", &query[..], b"\n"].concat()).unwrap();
    let mut long = |length: usize, at: usize, part: &[u8]| {
        let mut letters: Vec<u8> = (0..length).map(|_| prng.letter()).collect();
        letters[at..at + part.len()].copy_from_slice(part);
        letters[2_000_000..2_000_100].fill(b'N');
        letters
    };
    let border = 5_000_000 - query.len() / 2;
    let sequences = [
        TINY.as_bytes().to_vec(),
        long(5_300_000, 1_000_000, &query[..500]),
        query[..1_000].to_vec(),
        long(5_400_000, border, &query),
        long(5_200_000, border, &query),
        query[..1_000].to_vec(),
    ];
    let subjects = dir.join("subjects.fa");
    write_fasta(&subjects, &sequences);
    let db = dir.join("db");
    make_database(&subjects, &db, None);
    let switches: &[&[(&str, &str)]] = &[
        &[],
        &[("LOSAT_X_BNUNITS", "0")],
        &[("LOSAT_X_BNHANDANY", "0")],
        &[("LOSAT_X_BNDBSTREAM", "0"), ("LOSAT_X_BNSTREAM", "0")],
    ];
    let fails = |options: &[&str], target: [&OsStr; 2]| {
        let failed = |threads, switches| {
            let (status, stderr) = run(&dir, options, target, threads, switches);
            assert!(!status.success(), "{options:?} at {threads} threads");
            (status.code(), stderr)
        };
        let one_thread = failed(1, &[]);
        for threads in [2, 4, 16] {
            for switches in switches {
                let got = failed(threads, switches);
                assert_eq!(got, one_thread, "{threads} threads, {switches:?}");
            }
        }
        one_thread.1
    };

    let options = "-task megablast -ungapped -dust no -reward 30000 -penalty -30000";
    let options: Vec<&str> = options.split(' ').collect();
    for (option, file) in [("-db", &db), ("-subject", &subjects)] {
        let message = fails(&options, [OsStr::new(option), file.as_os_str()]);
        assert!(message.contains("sequence of OID 3"), "{option}: {message}");
    }

    // The counts of the ambiguity data of the two sequences: their places are the last of the three
    // lists of offsets in the version 5 index, after its three texts, the number of sequences, their
    // total length and the longest one's.
    let index = std::fs::read(db.with_extension("nin")).unwrap();
    let number = |at: usize| u32::from_be_bytes(index[at..at + 4].try_into().unwrap()) as usize;
    let texts = (0..3).fold(12, |at, _| at + 4 + number(at));
    assert_eq!(number(texts), sequences.len());
    let ambiguities = texts + 16 + 2 * 4 * (sequences.len() + 1);
    let nsq = db.with_extension("nsq");
    let mut bytes = std::fs::read(&nsq).unwrap();
    for ordinal in [3, 4] {
        let at = number(ambiguities + 4 * ordinal);
        // (The top bit is the format of the entries, which stays.)
        assert_eq!(bytes[at], 0x80, "entries of eight bytes");
        bytes[at..at + 4].fill(0xff);
    }
    std::fs::write(&nsq, bytes).unwrap();
    let options = ["-task", "megablast", "-ungapped", "-dust", "no"];
    let message = fails(&options, [OsStr::new("-db"), db.as_os_str()]);
    assert!(!message.is_empty());
}

/// Two sequences of two chunks each after a tiny one, with one dense sequence each, late in the long
/// chunk (at a multiple of 512, 17, 18 and 26 letters, as in `long_sequence`): by then the threads
/// that searched the short chunks are idle and take strips of the long chunk's seed stage, on a
/// table without the one-thread history. The second sequence's decisions depend on the cells that the
/// first one leaves. The count asserted is that of all stages in strips: a sequence searched again on
/// a table with the history runs some too, so it does not show by itself that one ran without.
#[test]
fn megablast_strips_without_the_history_match_one_thread() {
    let dir = unique_dir("losat-diag-history-strips");
    std::fs::write(dir.join("query.fa"), queries(7_250)).unwrap();
    let mut prng = Prng(0x8b72_e1f0_5c3d_9a46);
    let mut sequences = vec![TINY.as_bytes().to_vec()];
    for (length, dense) in [5_300_000, 5_400_000].iter().zip(dense_sequences()) {
        let mut letters: Vec<u8> = (0..*length).map(|_| prng.letter()).collect();
        let at = 512 * 17 * 18 * 26;
        letters[at..at + dense.len()].copy_from_slice(dense.as_bytes());
        sequences.push(letters);
    }
    let subjects = dir.join("subjects.fa");
    write_fasta(&subjects, &sequences);
    let db = dir.join("db");
    make_database(&subjects, &db, None);
    for (option, file) in [("-db", &db), ("-subject", &subjects)] {
        let stages = matches_one_thread(
            &dir,
            MEGABLAST,
            [OsStr::new(option), file.as_os_str()],
            &[2, 3, 4],
            &[&[]],
        );
        assert!(stages > 0, "{option}: no seed stage ran in strips");
    }
}

/// A database of two sequences of two chunks each, whose chunks hold the two dense sequences
/// (`long_sequence`), with masks stored in ascending order, one of them in every dense sequence. A
/// worker's sequence hands over several chunks: those of its own loop, or those that other tasks of
/// the pool searched, one for each hard range with `-db_hard_mask`.
fn long_database(dir: &Path) -> PathBuf {
    std::fs::write(dir.join("query.fa"), queries(7_250)).unwrap();
    let dense = dense_sequences();
    let mut prng = Prng(0xa076_1d64_78bd_642f);
    let sequences: Vec<Vec<u8>> = [5_300_000, 5_400_000]
        .iter()
        .map(|&length| long_sequence(&mut prng, length, &dense))
        .collect();
    let fasta = dir.join("long.fa");
    write_fasta(&fasta, &sequences);
    // 26 letters, inside each dense sequence and in three places without one.
    let starts = [170_000, 1_000_000, 2_500_000, 4_000_000, 5_170_000];
    let locations: Vec<String> = (1..=sequences.len())
        .map(|id| {
            let items: Vec<String> = starts
                .iter()
                .map(|from| format!("{{ from {from}, to {}, id local id {id} }}", from + 25))
                .collect();
            format!("packed-int {{ {} }}", items.join(", "))
        })
        .collect();
    let masks = dir.join("masks.asnt");
    std::fs::write(
        &masks,
        format!(
            "Blast-db-mask-info ::= {{ algo-id 2, algo-program dust, algo-options \"long\", \
             masks {{ masks {{ {} }}, more FALSE }} }}\n",
            locations.join(", ")
        ),
    )
    .unwrap();
    let db = dir.join("long");
    make_database(&fasta, &db, Some(&masks));
    db
}

#[test]
fn megablast_long_db_every_thread_count_matches_one_thread() {
    let dir = unique_dir("losat-diag-history-long-db");
    let db = long_database(&dir);
    matches_one_thread(
        &dir,
        MEGABLAST,
        [OsStr::new("-db"), db.as_os_str()],
        &[2, 4],
        STREAM_AND_ROUNDS,
    );
}

#[test]
fn megablast_long_db_hard_mask_every_thread_count_matches_one_thread() {
    let dir = unique_dir("losat-diag-history-long-hard");
    let db = long_database(&dir);
    for options in ["", " -subject_besthit", " -subject_besthit -ungapped"] {
        let options = format!("-task megablast -db_hard_mask 11{options}");
        matches_one_thread(
            &dir,
            &options.split(' ').collect::<Vec<_>>(),
            [OsStr::new("-db"), db.as_os_str()],
            &[2, 4],
            &[&[]],
        );
    }
}

#[test]
fn megablast_long_db_soft_mask_every_thread_count_matches_one_thread() {
    let dir = unique_dir("losat-diag-history-long-soft");
    let db = long_database(&dir);
    matches_one_thread(
        &dir,
        &["-task", "megablast", "-db_soft_mask", "11"],
        [OsStr::new("-db"), db.as_os_str()],
        &[2, 4],
        &[&[]],
    );
}

/// The re-evaluation of an `-ungapped` search's HSPs by units of a long sequence (each the HSPs that
/// start in one stretch of 5,000,000 letters): a sequence of three stretches with ambiguity letters,
/// whose queries are cuts of it with letters drawn again, two of them over the ends of stretches,
/// as are a run of N and a mask, one at each end of the sequence, as a database, with and without
/// `-db_hard_mask`, and as a subject. (That the one-thread list is the whole sequence's:
/// `units_of_a_sequence_give_the_list_of_the_whole_sequence`; NCBI's rows: `blastn_ungapped_db.rs`.)
#[test]
fn megablast_ungapped_long_sequence_every_thread_count_matches_one_thread() {
    const LENGTH: usize = 10_400_000;
    const CUT: usize = 600;
    let dir = unique_dir("losat-diag-history-long-ungapped");
    let mut prng = Prng(0x6c62_272e_07bb_0142);
    let mut sequence: Vec<u8> = (0..LENGTH).map(|_| prng.letter()).collect();
    let mut cuts = vec![0, 4_999_700, 9_999_650, LENGTH - CUT];
    cuts.extend((0..60).map(|i| 20_000 + i * 171_000));
    let mut text = Vec::new();
    for (index, &cut) in cuts.iter().enumerate() {
        text.extend_from_slice(format!(">c{index}\n").as_bytes());
        for &letter in &sequence[cut..cut + CUT] {
            let drawn = prng.next().is_multiple_of(40);
            text.push(if drawn { prng.letter() } else { letter });
        }
        text.push(b'\n');
        // One ambiguity letter in each cut, and a run of N in every third.
        sequence[cut + 200] = b"RYKMSWBDHVN"[index % 11];
        if index % 3 == 0 {
            sequence[cut + 420..cut + 431].fill(b'N');
        }
    }
    sequence[4_999_994..5_000_007].fill(b'N');
    std::fs::write(dir.join("query.fa"), text).unwrap();
    let fasta = dir.join("long.fa");
    write_fasta(&fasta, &[&sequence]);
    let locations: Vec<String> = [
        (20_100, 20_140),
        (4_999_900, 5_000_030),
        (9_999_990, 10_000_020),
    ]
    .iter()
    .map(|(from, to)| format!("packed-int {{ {{ from {from}, to {to}, id local id 1 }} }}"))
    .collect();
    let masks = dir.join("masks.asnt");
    std::fs::write(
        &masks,
        format!(
            "Blast-db-mask-info ::= {{ algo-id 2, algo-program dust, algo-options \"long\", \
             masks {{ masks {{ {} }}, more FALSE }} }}\n",
            locations.join(", ")
        ),
    )
    .unwrap();
    let db = dir.join("long");
    make_database(&fasta, &db, Some(&masks));
    let ungapped = ["-task", "megablast", "-ungapped"];
    let hard = [&ungapped[..], &["-db_hard_mask", "11"]].concat();
    let mut archives = Vec::new();
    for (options, subjects) in [
        (&ungapped[..], [OsStr::new("-db"), db.as_os_str()]),
        (&hard, [OsStr::new("-db"), db.as_os_str()]),
        (&ungapped, [OsStr::new("-subject"), fasta.as_os_str()]),
    ] {
        matches_one_thread(&dir, options, subjects, &[2, 4, 16], &[&[]]);
        archives.push(std::fs::read_to_string(archive(&dir, 1)).unwrap());
    }
    // Every cut is found, in more than one HSP where its ambiguity letters part it; the masks
    // change the list.
    for archive in &archives {
        assert!(archive.matches("dendiag").count() >= cuts.len());
    }
    assert!(archives[0] != archives[1], "the hard masks change the HSPs");
}

/// A word that the lookup table holds whole (no mini-extension, `na_scan.rs`), with more than 8,000
/// query letters over both strands in the first batch, so that the search keeps the hash.
#[test]
fn blastn_word_7_every_thread_count_matches_one_thread() {
    let dir = unique_dir("losat-diag-history-word-7");
    std::fs::write(dir.join("query.fa"), queries(7_250)).unwrap();
    let db = dir.join("db");
    make_database(&fixture("db.fa"), &db, None);
    matches_one_thread(
        &dir,
        &["-task", "blastn", "-word_size", "7", "-evalue", "1e-10"],
        [OsStr::new("-db"), db.as_os_str()],
        &[2, 4],
        &[&[]],
    );
}

/// An alias of a volume with a megablast index and one without: the sequences of the first have
/// initial hits that no scan finds, and no sequence of the second searched again takes back their
/// gapped extensions.
#[test]
fn megablast_partly_indexed_db_every_thread_count_matches_one_thread() {
    let dir = unique_dir("losat-diag-history-index");
    std::fs::write(dir.join("query.fa"), queries(7_250)).unwrap();
    let indexed = dir.join("indexed.fa");
    let dense = dense_sequences();
    let sequences: Vec<&String> = dense.iter().cycle().take(40).collect();
    write_fasta(&indexed, &sequences);
    make_database(&indexed, &dir.join("indexed"), None);
    make(
        losat()
            .args(["makembindex", "-iformat", "blastdb", "-input"])
            .arg(dir.join("indexed")),
    );
    make_database(&fixture("db.fa"), &dir.join("plain"), None);
    std::fs::write(
        dir.join("both.nal"),
        "TITLE both\nDBLIST \"indexed\" \"plain\"\n",
    )
    .unwrap();
    let db = dir.join("both");
    matches_one_thread(
        &dir,
        &["-task", "megablast", "-use_index", "true"],
        [OsStr::new("-db"), db.as_os_str()],
        &[2, 3, 4],
        &[&[]],
    );
}
