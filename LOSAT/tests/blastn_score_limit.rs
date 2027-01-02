//! An alignment whose score passes 2^31 - 2 ends the search with an error, in every task, with
//! `-db` and `-subject` and with one thread and more; NCBI BLAST+ 2.17.0 writes no hit or a small
//! score, since its `Int4` sum wraps (NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2868-2874,3014).
//! One letter less gives the hit, which NCBI's megablast loses from a score of 2^30 on.

use std::path::Path;
use std::process::Output;

use crate::support::run_local::Files;
use crate::support::{self, unique_dir};
use losat::api::Program;

fn losat(dir: &Path, args: &[&str]) -> Output {
    support::losat()
        .current_dir(dir)
        .args(args)
        .output()
        .expect("losat runs")
}

/// `letters` letters without a period.
fn sequence(letters: usize) -> Vec<u8> {
    let mut state = 1u32;
    let mut next = || {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        b"ACGT"[(state >> 30) as usize]
    };
    (0..letters).map(|_| next()).collect()
}

fn write_fasta(path: &Path, records: &[(&str, &[u8])]) {
    let mut text = Vec::new();
    for (name, letters) in records {
        text.extend_from_slice(format!(">{name}\n").as_bytes());
        for line in letters.chunks(80) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
    }
    std::fs::write(path, text).unwrap();
}

/// A FASTA file and a database of one sequence of `letters` letters.
fn write_inputs(dir: &Path, name: &str, letters: usize) {
    let file = format!("{name}.fa");
    write_fasta(&dir.join(&file), &[(name, &sequence(letters))]);
    let made = losat(
        dir,
        &["makeblastdb", "-in", &file, "-dbtype", "nucl", "-out", name],
    );
    assert!(made.status.success(), "{made:?}");
}

const ERROR: &str = "LOSAT engine error: The score of an alignment is 2147483647 or more";

/// The greedy extension with gap costs of 0, megablast's default.
const GREEDY_ZERO: &[&str] = &["-task megablast"];
/// Every other extension.
const OTHERS: &[&str] = &[
    "-task blastn -gapopen 98298 -gapextend 65532",
    "-task dc-megablast -gapopen 98298 -gapextend 65532",
    "-task megablast -gapopen 98298 -gapextend 65532",
    "-task megablast -no_greedy -gapopen 98298 -gapextend 65532",
    "-task blastn -ungapped",
    "-task blastn -ungapped -word_size 7",
];

/// The search of `name` against itself.
fn search(dir: &Path, name: &str, how: &str, subject: &str, scores: (usize, i32)) -> Output {
    let (reward, penalty) = scores;
    let line = format!(
        "blastn -query {name}.fa {subject} {how} -reward {reward} -penalty {penalty} \
         -evalue 1e-20 -dust no -strand plus"
    );
    let mut args: Vec<&str> = line.split_whitespace().collect();
    args.extend(["-outfmt", "6 qstart qend score"]);
    losat(dir, &args)
}

#[test]
fn a_score_past_the_limit_ends_the_search_with_an_error() {
    let dir = unique_dir("blastn_score_limit");
    // The last length whose score fits, the first whose score does not, and one past 2^32.
    for (hows, scores, lengths) in [
        (GREEDY_ZERO, (16_383, -32_766), [131_080, 131_081, 262_200]),
        (OTHERS, (32_766, -32_766), [65_540, 65_541, 131_100]),
    ] {
        for letters in lengths {
            let name = format!("s{letters}");
            write_inputs(dir.path(), &name, letters);
            for how in hows {
                for subject in [format!("-subject {name}.fa"), format!("-db {name}")] {
                    for threads in [1, 4] {
                        let subject = format!("{subject} -num_threads {threads}");
                        let output = search(dir.path(), &name, how, &subject, scores);
                        let stdout = String::from_utf8_lossy(&output.stdout);
                        let stderr = String::from_utf8_lossy(&output.stderr);
                        let what = format!("{letters} {how} {subject}: {stdout}{stderr}");
                        if letters == lengths[0] {
                            assert!(output.status.success(), "{what}");
                            let row = format!("1\t{letters}\t{}", letters * scores.0);
                            assert_eq!(stdout.lines().next(), Some(row.as_str()), "{what}");
                        } else {
                            assert_eq!(output.status.code(), Some(3), "{what}");
                            assert_eq!(stdout, "", "{what}");
                            assert!(stderr.contains(ERROR), "{what}");
                        }
                    }
                }
            }
        }
    }
}

/// An X-drop past `Int4` lets the walk of q3 pass the two sentinels before it, whose sum wraps to
/// 2^31 - 1, the mark of a score past the limit: a short hit, which the search scores again.
#[test]
fn a_short_hit_whose_score_wraps_to_the_limit_is_no_error() {
    let dir = unique_dir("blastn_score_limit_wrap");
    let queries = [
        ("q1", &b"GGATCACAGTCTACACTGCT"[..]),
        ("q2", b"GTTCCGTGTCTATACGAGG"),
        ("q3", b"GAGTCCGAGGAGAGGGTGCTTCAG"),
    ];
    let subject = b"GGATCACAGTCTACACTGCTCCACTCCAACCCCGGCCCCTAGAGTCCGAGGAGAGGGTGCTTCAG";
    write_fasta(&dir.path().join("q.fa"), &queries);
    write_fasta(&dir.path().join("s.fa"), &[("s", subject)]);
    let line = "blastn -task blastn-short -ungapped -xdrop_ungap 1e10 -strand plus -dust no \
                -query q.fa -subject s.fa";
    let mut args: Vec<&str> = line.split_whitespace().collect();
    args.extend(["-outfmt", "6 qseqid qstart qend sstart send score"]);
    let output = losat(dir.path(), &args);
    assert_eq!(String::from_utf8_lossy(&output.stderr), "");
    assert_eq!(
        String::from_utf8_lossy(&output.stdout),
        "q1\t1\t20\t1\t20\t20\nq3\t1\t24\t42\t65\t24\n"
    );
}

/// The same for a hit of 80,005 letters, more than `Int4` holds the score of at every reward, under a
/// reward that cannot take it past the limit. `BATCH_SIZE` puts the three queries in one batch.
#[test]
fn a_long_hit_whose_score_wraps_to_the_limit_is_no_error() {
    let dir = unique_dir("blastn_score_limit_wrap_long");
    let subject = sequence(80_005);
    let mut middle = subject[19_999..60_002].to_vec();
    for letter in middle.iter_mut().skip(1).step_by(2) {
        *letter = match *letter {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
    }
    let queries = [
        ("q1", &subject[..19_998]),
        ("q2", &middle[..]),
        ("q3", &subject[60_003..]),
    ];
    write_fasta(&dir.path().join("q.fa"), &queries);
    write_fasta(&dir.path().join("s.fa"), &[("s", &subject)]);
    for threads in ["1", "4"] {
        let line = "blastn -task blastn -word_size 10 -ungapped -xdrop_ungap 1e10 -reward 1 \
                    -penalty -3 -strand plus -dust no -evalue 1e-20 -query q.fa -subject s.fa";
        let mut args: Vec<&str> = line.split_whitespace().collect();
        args.extend(["-num_threads", threads]);
        args.extend(["-outfmt", "6 qseqid qstart qend sstart send score"]);
        let output = support::losat()
            .current_dir(dir.path())
            .env("BATCH_SIZE", "100000")
            .args(&args)
            .output()
            .expect("losat runs");
        assert_eq!(String::from_utf8_lossy(&output.stderr), "", "{threads}");
        assert_eq!(
            String::from_utf8_lossy(&output.stdout),
            "q1\t1\t19998\t1\t19998\t19998\nq3\t1\t20002\t60004\t80005\t20002\n",
            "{threads}"
        );
    }
}

/// The scoring of `OTHERS`, for a search whose query is not its subject.
const SCORING: &str =
    "-reward 32766 -penalty -32766 -gapopen 98298 -gapextend 65532 -evalue 1e-20 \
                       -dust no -strand plus";

/// Two runs of 40,000 matches around 30 mismatches: the preliminary X-drop (30 bits) ends an
/// extension between them, the final one (100 bits) does not, so only the traceback passes the limit.
#[test]
fn a_score_that_only_the_traceback_takes_past_the_limit_is_an_error() {
    let dir = unique_dir("blastn_score_limit_traceback");
    let query = sequence(80_000);
    let mut subject = query.clone();
    for letter in &mut subject[40_000..40_030] {
        *letter = if *letter == b'A' { b'C' } else { b'A' };
    }
    write_fasta(&dir.path().join("q.fa"), &[("q", &query)]);
    write_fasta(&dir.path().join("s.fa"), &[("s", &subject)]);
    let run = |more: &str| {
        let line =
            format!("blastn -task blastn -query q.fa -subject s.fa {SCORING} -outfmt 6 {more}");
        losat(dir.path(), &line.split_whitespace().collect::<Vec<_>>())
    };
    let output = run("");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(3), "{stderr}");
    assert!(stderr.contains(ERROR), "{stderr}");
    // With the preliminary X-drop the two runs stay two hits, each below the limit.
    let output = run("-xdrop_gap_final 30");
    assert!(output.status.success(), "{output:?}");
    assert_eq!(output.stdout.iter().filter(|&&b| b == b'\n').count(), 2);
}

/// The outfmt 0 output and the messages of a search that ends with the error.
fn error_output(dir: &Path, query: &str, subject: &str, threads: usize, chunk: &str) -> Output {
    let line = format!(
        "blastn -task megablast -query {query}.fa -subject {subject}.fa {SCORING} \
         -num_threads {threads}"
    );
    let output = support::losat()
        .current_dir(dir)
        .env("CHUNK_SIZE", chunk)
        .args(line.split_whitespace())
        .output()
        .expect("losat runs");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.code(), Some(3), "{threads}: {stderr}");
    assert!(stderr.contains(ERROR), "{threads}: {stderr}");
    output
}

/// 60,000 letters of the alignment lie in the subject's first chunk (5,000,000 letters) and 50,100
/// in its second, so that the score passes the limit only where the lists of the chunks merge.
#[test]
fn a_score_that_two_subject_chunks_take_past_the_limit_is_the_error() {
    let dir = unique_dir("blastn_score_limit_subject_chunks");
    let subject = sequence(5_050_000);
    write_fasta(&dir.path().join("s.fa"), &[("s", &subject)]);
    write_fasta(&dir.path().join("q.fa"), &[("q", &subject[4_940_000..])]);
    for threads in [1, 4] {
        error_output(dir.path(), "q", "s", threads, "");
    }
}

/// The same for two chunks of the query, 55,050 letters each (a query is cut where it holds
/// `CHUNK_SIZE` less the overlap of 100 twice): what the search without them writes.
#[test]
fn a_score_that_two_query_chunks_take_past_the_limit_is_the_error() {
    let dir = unique_dir("blastn_score_limit_query_chunks");
    write_fasta(&dir.path().join("q.fa"), &[("q", &sequence(110_000))]);
    for threads in [1, 4] {
        let split = error_output(dir.path(), "q", "q", threads, "50000");
        let whole = error_output(dir.path(), "q", "q", threads, "");
        assert_eq!((split.stdout, split.stderr), (whole.stdout, whole.stderr));
    }
}

/// The library gives the error too, and the thread pool runs the next search.
#[test]
fn the_library_returns_the_error() {
    let dir = unique_dir("blastn_score_limit_library");
    let options: Vec<&str> = SCORING.split_whitespace().collect();
    let run = |letters: usize| {
        let path = dir.path().join(format!("{letters}.fa"));
        write_fasta(&path, &[("s", &sequence(letters))]);
        let mut options = options.clone();
        options.extend(["-task", "blastn", "-num_threads", "4"]);
        Files::new(Program::Blastn, &path, &path).try_collect(&["6 qend score"], &options)
    };
    let Err(error) = run(65_541) else {
        panic!("a score past the limit")
    };
    assert!(error.to_string().contains(ERROR), "{error}");
    run(65_540).expect("a score below the limit");
}
