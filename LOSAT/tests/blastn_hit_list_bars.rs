//! Searches in which most subjects are worse than what the full hit lists of all their queries
//! hold: with several threads their HSPs are dropped before the hand-over in subject order
//! (`src/algorithm/blastn/blast_engine/hit_list_bars.rs`), with one thread every list reaches the
//! hit list. The reports are the same.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3243-3298
//!
//! The subjects are 400 copies of 1,500 letters of LC738874 with 0 to 159 changed letters each, in no
//! order of their similarity, so the hit lists (10 preliminary lists at `-max_target_seqs 1`) go on
//! taking better subjects, and meet equal ones, until late. The queries are all 1,500 letters, whose
//! best e-values compare as equal to 0, and eight pieces of 150 letters, whose e-values do not. A
//! second file has one more query of 3,000 letters: with more than 8,000 letters on both strands a
//! search keeps its diagonals in a hash table, whose hand-over has its own path, not in an array.

use crate::support::nucl::{genome, push_record, Prng};
use crate::support::{argument, losat, makeblastdb, scratch, LosatCommand};

const SUBJECTS: usize = 400;

#[test]
fn the_report_is_the_same_when_rejected_lists_do_not_wait() {
    let dir = scratch("losat-hit-list-bars");
    let genome = genome("LC738874.fasta").to_ascii_uppercase();
    let letters = &genome[20_000..21_500];
    let mut random = Prng(0x9e37_79b9_7f4a_7c15);
    let mut text = Vec::new();
    for i in 0..SUBJECTS {
        let mut copy = letters.to_vec();
        for _ in 0..random.below(160) {
            let at = random.below(copy.len());
            copy[at] = random.letter();
        }
        push_record(&mut text, format!("s{i}").as_bytes(), &copy, 70);
    }
    let subjects = dir.join("subjects.fna");
    std::fs::write(&subjects, text).unwrap();
    let db = makeblastdb(&subjects, "nucl", &dir.join("subjects"), &[]);

    let mut text = Vec::new();
    push_record(&mut text, b"whole", letters, 70);
    for (i, piece) in letters.chunks(150).take(8).enumerate() {
        push_record(&mut text, format!("piece{i}").as_bytes(), piece, 70);
    }
    let array = dir.join("array.fna");
    std::fs::write(&array, &text).unwrap();
    push_record(&mut text, b"long", &genome[20_000..23_000], 70);
    let hash = dir.join("hash.fna");
    std::fs::write(&hash, text).unwrap();

    let subjects = argument(&subjects);
    for (queries, target) in [
        (&array, ["-subject", &subjects]),
        (&array, ["-db", &db]),
        (&hash, ["-subject", &subjects]),
        (&hash, ["-db", &db]),
    ] {
        for task in ["megablast", "blastn", "dc-megablast", "blastn-short"] {
            let search = |threads: u32, extra: &[&str]| {
                losat()
                    .args(["blastn", "-task", task, "-outfmt", "6"])
                    .query(queries)
                    .args(target)
                    .args(["-evalue", "1e-5"])
                    .args(extra)
                    .threads(threads)
                    .ok()
            };
            let rows = |report: &str, query: &str| {
                let start = format!("{query}\t");
                let subjects = report.lines().filter(|line| line.starts_with(&start));
                let subjects = subjects.map(|line| line.split('\t').nth(1).unwrap());
                subjects.collect::<std::collections::HashSet<_>>().len()
            };
            let all = search(1, &[]).text();
            for query in ["whole", "piece3"] {
                let found = rows(&all, query);
                assert!(found > SUBJECTS / 2, "{target:?} {task} {query}: {found}");
            }
            for extra in [
                &["-max_target_seqs", "1"][..],
                &["-max_target_seqs", "7"],
                &["-max_target_seqs", "1", "-ungapped", "-qcov_hsp_perc", "40"],
            ] {
                let one_thread = search(1, extra);
                assert!(rows(&one_thread.text(), "whole") > 0, "{task} {extra:?}");
                for threads in [2, 8] {
                    let what = format!("{queries:?} {target:?} {task} {extra:?} threads {threads}");
                    assert!(search(threads, extra) == one_thread, "{what}");
                }
            }
        }
    }
}
