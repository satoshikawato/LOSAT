//! The copy of the hits in the branch-free scans of a protein lookup table (`LOSAT_X_TBXCELLCOPY`,
//! `src/algorithm/tblastx/x_scan_bf.rs` `x_copy_block`) on whole searches of tblastx, tblastn and
//! blastx.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:48-131
//! The switch is in the strict set (on unless it is `0`) and acts wherever a compacted table is
//! scanned, the group tables of tblastx's short queries, and in the branch-free scan of a table of
//! the full backbone, which tblastn and blastx's direct seed loop use at word sizes 2 and 4. The
//! scans give the pairs, the return value and `s_range` of `=0` on every call (the lib tests
//! `x_scan_compact_equals_ncbi_scan_on_made_tables` and
//! `x_scan_subject_bf_and_compact_equal_ncbi_scan_on_random_subjects`), so the property under test
//! is that the report does not depend on it: one query and several, at 1 and 4 threads, at every
//! word size of tblastx and at 2 and 4 of the others. The counter `[X_STATS] TBXCELLCOPY` shows
//! that the default's scans copied this way and that `=0`'s did not. Two letters have few words: of
//! tblastx's tables only the shortest query's is compacted there. That reports equal NCBI's is the
//! business of the programs' fixtures. A build without the `parallel` feature runs the one-thread
//! cases only.
//!
//! tblastx's queries are five pieces of 1,500 bases of AP027131, and for `-word_size 2` 60 bases of
//! the subject, the first 40,000 of AP027133, which is tblastn's subject too. tblastn's queries are
//! the first protein of AP027131 and its first 20; blastx's are 300 bases of AP027131 and its five
//! pieces, its subjects the first 100 proteins.

use crate::support::{argument, fasta, first_records, losat, records, scratch, write_fasta};
use crate::support::{LosatCommand, Run};

const OFF: (&str, &str) = ("LOSAT_X_TBXCELLCOPY", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

/// The report does not depend on the copy, which the default's scans use and `=0`'s do not.
#[test]
fn reports_do_not_depend_on_the_cell_copy() {
    let dir = scratch("losat_tblastx_cell_copy");
    let (title, letters) = records(&fasta("AP027131.fasta")).swap_remove(0);
    let pieces: Vec<_> = (0..5)
        .map(|k| 10_000 * k..10_000 * k + 1_500)
        .map(|at| (format!("{title} {}", at.start), &letters[at]))
        .collect();
    let (subject_title, subject) = records(&fasta("AP027133.fasta")).swap_remove(0);
    let one = argument(&write_fasta(dir.join("one.fna"), &pieces[..1], 60));
    let five = argument(&write_fasta(dir.join("five.fna"), &pieces, 60));
    let short = [(format!("{subject_title} short"), &subject[20_000..20_060])];
    let short = argument(&write_fasta(dir.join("short.fna"), &short, 60));
    let subject = argument(&write_fasta(
        dir.join("subject.fna"),
        &[(subject_title, &subject[..40_000])],
        60,
    ));
    let proteins = |name: &str, count: usize| {
        let path = dir.join(name);
        std::fs::write(&path, first_records(&fasta("AP027131.faa"), count)).unwrap();
        argument(&path)
    };
    let (protein, twenty) = (proteins("protein.faa", 1), proteins("twenty.faa", 20));
    let hundred = proteins("hundred.faa", 100);
    let bases = [(format!("{title} bases"), &letters[4_000..4_300])];
    let bases = argument(&write_fasta(dir.join("bases.fna"), &bases, 60));
    // (program, query, subject, word size, whether its scans copy this way).
    for (program, query, subject, word_size, copies) in [
        ("tblastx", &short, &subject, "2", true),
        ("tblastx", &five, &subject, "2", false),
        ("tblastx", &one, &subject, "3", true),
        ("tblastx", &five, &subject, "3", true),
        ("tblastx", &one, &subject, "4", true),
        ("tblastx", &five, &subject, "4", true),
        ("tblastn", &protein, &subject, "2", true),
        ("tblastn", &twenty, &subject, "2", true),
        ("tblastn", &protein, &subject, "4", true),
        ("tblastn", &twenty, &subject, "4", true),
        ("blastx", &bases, &hundred, "2", true),
        ("blastx", &five, &hundred, "2", true),
        ("blastx", &bases, &hundred, "4", true),
        ("blastx", &five, &hundred, "4", true),
    ] {
        for threads in ["1", "4"] {
            // A build without the `parallel` feature refuses four threads.
            if threads == "4" && !cfg!(feature = "parallel") {
                continue;
            }
            let case = format!("{program} {query} -word_size {word_size} n{threads}");
            let run = |env: &[(&str, &str)]| -> Run {
                let run = losat()
                    .args([program, "-query", query, "-subject", subject])
                    .args(["-word_size", word_size, "-num_threads", threads])
                    .args(["-outfmt", "6", "-evalue", "1e6", "-seg", "no"])
                    .vars(env)
                    .run();
                assert_eq!(run.code, Some(0), "{case} {env:?}: {}", run.stderr);
                run
            };
            let on = run(&[]);
            assert!(!on.stdout.is_empty(), "{case}: no hits");
            // The counted runs: the copy only with the switch on.
            let counted = run(&[STATS]);
            assert!(counted.stdout == on.stdout, "{case}: counted");
            let calls = counted.stats("TBXCELLCOPY");
            assert_eq!(!calls.is_empty(), copies, "{case}: {calls:?}");
            let off = run(&[STATS, OFF]);
            assert!(off.stdout == on.stdout, "{case}: the report differs");
            assert!(
                off.stats("TBXCELLCOPY").is_empty(),
                "{case}: counted with =0"
            );
        }
    }
}
