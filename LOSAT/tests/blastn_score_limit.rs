//! An alignment whose score passes 2^31 - 2 ends the search with an error, in every task, with
//! `-db` and `-subject` and with one thread and more; NCBI BLAST+ 2.17.0 writes no hit or a small
//! score, since its `Int4` sum wraps (NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2868-2874,3014).
//! One letter less gives the hit, which NCBI's megablast loses from a score of 2^30 on.

use std::fmt::Write as _;
use std::path::Path;
use std::process::{Command, Output};

mod temp_support;

fn losat(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_losat"))
        .current_dir(dir)
        .args(args)
        .output()
        .expect("losat runs")
}

/// A FASTA file and a database of one sequence of `letters` letters.
fn write_inputs(dir: &Path, name: &str, letters: usize) {
    let mut state = 1u32;
    let mut text = format!(">{name}\n");
    for at in 1..=letters {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        text.push(char::from(b"ACGT"[(state >> 30) as usize]));
        if at % 80 == 0 {
            text.push('\n');
        }
    }
    writeln!(text).unwrap();
    let file = format!("{name}.fa");
    std::fs::write(dir.join(&file), text).unwrap();
    let made = losat(
        dir,
        &["makeblastdb", "-in", &file, "-dbtype", "nucl", "-out", name],
    );
    assert!(made.status.success(), "{made:?}");
}

/// The greedy extension with gap costs of 0, megablast's default.
const GREEDY_ZERO: &[&str] = &["-task megablast"];
/// Every other extension.
const OTHERS: &[&str] = &[
    "-task blastn -gapopen 98298 -gapextend 65532",
    "-task dc-megablast -gapopen 98298 -gapextend 65532",
    "-task megablast -gapopen 98298 -gapextend 65532",
    "-task megablast -no_greedy -gapopen 98298 -gapextend 65532",
    "-task blastn -ungapped",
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
    let dir = temp_support::unique_dir("blastn_score_limit");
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
                            let error = "LOSAT engine error: The score of an alignment is \
                                         2147483647 or more";
                            assert!(stderr.contains(error), "{what}");
                        }
                    }
                }
            }
        }
    }
}
