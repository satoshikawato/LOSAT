//! BLASTN at a `-window_size` just below 2^30: the position of a hit in the subject decides nothing.
//!
//! NCBI BLAST+ 2.17.0 keeps the end of the last hit on a diagonal as window plus position in 31
//! bits. From a sum of 2^30 on the field comes back negative, and each hit that needs two words is
//! lost without a message. LOSAT reports those hits (`PD-LOSAT-NCBI-DEFECTS exception
//! #2766`): a window that holds
//! the whole subject gives the report of any other such window.
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-71
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:674,841
//!
//! The query has over 8,000 letters, so its diagonals are in the hash: the array would take 2^30
//! entries at this window. Before the change LOSAT lost the hits after position 2 * (2^30 -
//! window), 40,000 here, where its sum of a last hit and the window passed 2^31 - 1.

use crate::support::{argument, fasta, letters, losat, scratch, write_fasta, LosatCommand};

#[test]
fn a_window_near_2_to_the_30_finds_the_hits_far_into_a_subject() {
    let dir = scratch("blastn-window-positions");
    let text = letters(&fasta("LC738874.fasta"));
    let query = write_fasta(dir.join("query.fna"), &[("q", &text[100_000..109_800])], 60);
    let subject = fasta("LC738868.fasta");
    for task in ["blastn", "megablast", "dc-megablast", "blastn-short"] {
        for threads in ["1", "4"] {
            let rows = |window: &str| {
                let out = losat()
                    .args(["blastn", "-task", task, "-query", &argument(&query)])
                    .args(["-subject", &argument(&subject), "-window_size", window])
                    .args(["-outfmt", "6", "-num_threads", threads])
                    .ok();
                String::from_utf8(out.stdout).unwrap()
            };
            let whole = rows("1000000");
            let case = format!("{task}, {threads} threads");
            let far = whole.lines().any(|row| {
                let start = row.split('\t').nth(8).expect("sstart");
                start.parse::<u32>().unwrap() > 40_000
            });
            assert!(far, "{case}: no hit far into the subject\n{whole}");
            assert_eq!(rows("1073721824"), whole, "{case}");
        }
    }
}
