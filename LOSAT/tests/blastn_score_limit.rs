//! An alignment whose score passes 2^31 - 2 ends the search with an error, in every task, with
//! `-db` and `-subject` and with one thread and more; NCBI BLAST+ 2.17.0 writes no hit, since its
//! `Int4` sum wraps (NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2868-2874,3014).
//! One letter less, or a smaller reward, gives the hit.

use std::fmt::Write as _;
use std::path::Path;
use std::process::{Command, Output};

#[path = "temp_support/mod.rs"]
#[allow(dead_code)]
mod temp_support;

const REWARD: usize = 32_766;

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

/// The searches of `name` against itself with the gap costs of the task's aligner.
fn searches(name: &str, reward: usize) -> Vec<Vec<String>> {
    let gaps = format!("-gapopen {} -gapextend {}", 3 * reward, 2 * reward);
    let mut all = Vec::new();
    for how in [
        format!("-task blastn {gaps}"),
        format!("-task dc-megablast {gaps}"),
        format!("-task megablast {gaps}"),
        "-task megablast".to_string(),
        format!("-task megablast -no_greedy {gaps}"),
        "-task blastn -ungapped".to_string(),
    ] {
        for subject in [format!("-subject {name}.fa"), format!("-db {name}")] {
            for threads in [1, 4] {
                let line = format!(
                    "blastn -query {name}.fa {subject} {how} -num_threads {threads} -reward {reward} \
                     -penalty -{reward} -evalue 1e-20 -dust no -strand plus"
                );
                let mut args: Vec<String> = line.split_whitespace().map(String::from).collect();
                args.extend(["-outfmt".to_string(), "6 qstart qend score".to_string()]);
                all.push(args);
            }
        }
    }
    all
}

#[test]
fn a_score_past_the_limit_ends_the_search_with_an_error() {
    let dir = temp_support::unique_dir("blastn_score_limit");
    // The last score that fits, the first that does not, and one past 2^32.
    for (name, letters, reward, fits) in [
        ("fits", 65_540, REWARD, true),
        ("past", 65_541, REWARD, false),
        ("wraps", 131_100, REWARD, false),
        ("scaled", 131_100, 1, true),
    ] {
        write_inputs(dir.path(), name, letters);
        for args in searches(name, reward) {
            let args: Vec<&str> = args.iter().map(String::as_str).collect();
            let output = losat(dir.path(), &args);
            let stdout = String::from_utf8_lossy(&output.stdout);
            let stderr = String::from_utf8_lossy(&output.stderr);
            if fits {
                assert!(output.status.success(), "{args:?}: {stderr}");
                let row = format!("1\t{letters}\t{}", letters * reward);
                assert_eq!(stdout.lines().next(), Some(row.as_str()), "{args:?}");
            } else {
                assert_eq!(output.status.code(), Some(3), "{args:?}: {stdout}{stderr}");
                assert_eq!(stdout, "", "{args:?}");
                let error = "LOSAT engine error: The score of an alignment is 2147483647 or more";
                assert!(stderr.contains(error), "{args:?}: {stderr}");
            }
        }
    }
}
