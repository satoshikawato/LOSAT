//! tblastn's lookup tables built without chains (`LOSAT_X_TBNLUTLEAN`, in the strict set;
//! `src/algorithm/tblastx/lookup/x_lut_direct.rs` `x_build_lean`) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:461-467
//! The switch builds each query batch's table with the count, layout and fill passes of the other
//! protein programs' in-place builder, every temporary freed by the build; the table is the chain
//! builder's (the unit test `lean_table_equals_reference_for_thresholds_masks_matrices_and_word_lengths`
//! compares them cell by cell), so a search with it gives the report of the chain builder
//! (`LOSAT_X_TBNLUTLEAN=0`). These tests compare the reports at the word-finder settings
//! LOSAT's TBLASTN takes (BLOSUM62 word size 3 threshold 13; BLOSUM45 word size 2 threshold 16;
//! BLOSUM62 word size 4 threshold 11, whose table the joint builder of 32-bit indices makes) and
//! read the `[X_STATS] TBNLUTLEAN lean= chain=` line (`LOSAT_X_STATS=1`): every table lean by
//! default, every table with chains with `=0`.
//!
//! The queries are the first protein of `tests/fasta/PemoMJNVA.faa` and all 115 of them (four
//! query batches); the subject is `tests/fasta/MelaMJNV.fasta`.

use std::path::Path;

use crate::support::{fasta, first_records, losat, scratch, LosatCommand};

/// One TBLASTN run against `MelaMJNV.fasta` (`-outfmt 6` on standard output) with `options` and
/// `variables` and `LOSAT_X_STATS`. Returns the report and the standard error.
fn tblastn(
    query: &Path,
    options: &[&str],
    threads: usize,
    variables: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let run = losat()
        .arg("tblastn")
        .query(query)
        .subject(fasta("MelaMJNV.fasta"))
        .args(["-outfmt", "6"])
        .args(options)
        .threads(threads)
        .env("LOSAT_X_STATS", "1")
        .vars(variables)
        .ok();
    (run.stdout, run.stderr)
}

/// `[lean, chain]` of the one `[X_STATS] TBNLUTLEAN` line of `stderr`.
fn builds(stderr: &str) -> [u64; 2] {
    let lines: Vec<_> = stderr
        .lines()
        .filter(|line| line.starts_with("[X_STATS] TBNLUTLEAN "))
        .collect();
    assert_eq!(lines.len(), 1, "one TBNLUTLEAN line per process:\n{stderr}");
    ["lean", "chain"].map(|field| {
        lines[0]
            .split_whitespace()
            .find_map(|word| word.strip_prefix(field)?.strip_prefix('='))
            .unwrap_or_else(|| panic!("no {field} in {}", lines[0]))
            .parse()
            .expect("a number")
    })
}

/// The default's report is the chain builder's (`=0`) at both settings, at one and four threads,
/// and the default builds every table lean, `=0` every table with chains.
#[test]
fn the_lean_tables_give_the_chain_builders_report() {
    // The two query files: the first protein of `PemoMJNVA.faa` and the whole file.
    let dir = scratch("tblastn_lut_lean");
    let all = fasta("PemoMJNVA.faa");
    let one = dir.join("one.faa");
    std::fs::write(&one, first_records(&all, 1)).expect("query file");
    let (one, all): (&Path, &Path) = (&one, &all);
    let blosum45: &[&str] = &[
        "-matrix",
        "BLOSUM45",
        "-gapopen",
        "14",
        "-gapextend",
        "2",
        "-word_size",
        "2",
        "-threshold",
        "16",
        "-window_size",
        "60",
        "-comp_based_stats",
        "0",
    ];
    // Words of 4 letters, whose backbone index is wider than the lean builder's 16 bits: the joint
    // builder (item X2e of line RG; before, the chain builder, 1.12x NCBI's memory at
    // `-threshold 1`), on the pool at four threads.
    let word4: &[&str] = &["-word_size", "4", "-threshold", "11"];
    for (query, options) in [
        (all, &[][..]),
        (one, &[][..]),
        (all, blosum45),
        (one, word4),
        (all, word4),
    ] {
        for threads in [1, 4] {
            let (lean, lean_err) = tblastn(query, options, threads, &[]);
            let (chain, chain_err) =
                tblastn(query, options, threads, &[("LOSAT_X_TBNLUTLEAN", "0")]);
            assert!(!lean.is_empty(), "{options:?}: the search finds hits");
            assert_eq!(
                lean, chain,
                "{options:?}, {threads} threads: the reports differ"
            );
            let [built, chains] = builds(&lean_err);
            assert!(built > 0 && chains == 0, "default: {lean_err}");
            assert_eq!(
                builds(&chain_err),
                [0, built],
                "=0 builds as many tables, with chains: {chain_err}"
            );
        }
    }
}
