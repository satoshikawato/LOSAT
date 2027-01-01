//! The copy of the hits in TBLASTX's scan of its compacted group tables (`LOSAT_X_TBXCELLCOPY`,
//! `src/algorithm/tblastx/x_scan_bf.rs` `x_copy_block`) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:48-131
//! The switch is in the strict set (on unless it is `0`) and acts wherever a compacted table is
//! scanned: the group tables of short queries. Its scan gives the pairs, the return value and
//! `s_range` of `=0` on every call (the lib tests
//! `x_scan_compact_equals_ncbi_scan_on_made_tables` and
//! `x_scan_subject_bf_and_compact_equal_ncbi_scan_on_random_subjects`), so the property under test
//! is that the report does not depend on it: one query and five, at every word size of tblastx, at
//! 1 and 4 threads. The counter `[X_STATS] TBXCELLCOPY` shows that the default's scans copied this
//! way and that `=0`'s did not. Two letters have few words: only the table of the shortest query is
//! compacted there. That reports equal NCBI's is the business of the
//! TBLASTX fixtures. A build without the `parallel` feature runs the one-thread cases only.
//!
//! The queries are five pieces of 1,500 bases of AP027131, and for `-word_size 2` 60 bases of the
//! subject, the first 40,000 of AP027133.

use crate::support::{argument, fasta, losat, records, scratch, write_fasta, LosatCommand, Run};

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
    // (query, word size, whether its tables are compacted).
    for (query, word_size, compacted) in [
        (&short, "2", true),
        (&five, "2", false),
        (&one, "3", true),
        (&five, "3", true),
        (&one, "4", true),
        (&five, "4", true),
    ] {
        for threads in ["1", "4"] {
            // A build without the `parallel` feature refuses four threads.
            if threads == "4" && !cfg!(feature = "parallel") {
                continue;
            }
            let case = format!("{query} -word_size {word_size} n{threads}");
            let run = |env: &[(&str, &str)]| -> Run {
                let run = losat()
                    .args(["tblastx", "-query", query, "-subject", &subject])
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
            assert_eq!(!calls.is_empty(), compacted, "{case}: {calls:?}");
            let off = run(&[STATS, OFF]);
            assert!(off.stdout == on.stdout, "{case}: the report differs");
            assert!(
                off.stats("TBXCELLCOPY").is_empty(),
                "{case}: counted with =0"
            );
        }
    }
}
