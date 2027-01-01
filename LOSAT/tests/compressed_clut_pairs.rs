//! The neighbouring words of the compressed lookup tables take the cells of their two innermost
//! positions from a row per pair of query letters (`src/algorithm/tblastx/lookup/x_clut_direct.rs`
//! `XPairRow`, `XWords::neighbors`, `neighbors_below_last`) on whole searches of the three programs
//! that build those tables.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1019-1053
//! A query offset gets the same cells as from NCBI's loops, in another order within the offset,
//! which changes no table (the lib tests `paired_cells_are_the_loops_cells` and
//! `pair_tables_hold_every_matrix` compare the cells and the rows with the loops'), so the property
//! under test is that the report and the messages are those of the reference compressed table
//! (`LOSAT_X_BPCLUT=0`), which is built by the loops: blastp `-task blastp-fast`, blastx `-task
//! blastx-fast` and tblastn `-task tblastn-fast` (word size 5), blastx and tblastn with `-word_size
//! 6` (tblastn's table is built in waves, blastx's for a query of this length in one pass), at 1
//! and 2 threads (the serial builders and the pool's). That reports equal NCBI's is the business of
//! the programs' fixtures.
//!
//! With `LOSAT_X_STATS` the `[X_STATS] CLUTPAIRS tables= rows=` line counts the pair tables and the
//! rows the searches made, so the default is shown to read the rows; the reference table prints no
//! such line. `LOSAT_X_STATS` changes neither the report nor the other messages. A build without
//! the `parallel` feature runs the one-thread cases only.
//!
//! The proteins are the first 30 of AP027131 (queries) and the first 150 of the related AP027133
//! (subjects); the nucleotide sequences are the first 30,000 bases of AP027131 (blastx's query)
//! and the first 60,000 of AP027133 (tblastn's subject).

use crate::support::nucl::RelatedGenomes;
use crate::support::{argument, counts, losat, LosatCommand, Run};

const REFERENCE_TABLE: (&str, &str) = ("LOSAT_X_BPCLUT", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

/// Standard error without the `[X_STATS]` lines.
fn messages(run: &Run) -> String {
    run.stderr
        .lines()
        .filter(|line| !line.starts_with("[X_STATS]"))
        .map(|line| format!("{line}\n"))
        .collect()
}

/// The numbers after `tables=` and `rows=` in the `[X_STATS] CLUTPAIRS` line, or `None` without
/// that line.
fn pairs(run: &Run) -> Option<(u64, u64)> {
    counts(&run.stderr, "[X_STATS] CLUTPAIRS ", ["tables", "rows"])
        .map(|[tables, rows]| (tables, rows))
}

/// `program` with `args` and `env`.
fn run(program: &str, args: &[&str], env: &[(&str, &str)]) -> Run {
    losat().arg(program).args(args).vars(env).run()
}

/// The default and the reference table give the same report and messages for the compressed tables
/// of blastp, blastx and tblastn, at 1 and 2 threads; the default reads pair rows, the reference
/// table none.
#[test]
fn compressed_table_reports_are_those_of_the_reference_table() {
    let inputs = RelatedGenomes::new("losat_compressed_clut_pairs");
    let (proteins, subjects) = (argument(&inputs.proteins), argument(&inputs.subjects));
    let (genome, subject_genome) = (argument(&inputs.genome), argument(&inputs.subject_genome));
    let cases: Vec<(&str, Vec<&str>)> = vec![
        (
            "blastp",
            vec![
                "-task",
                "blastp-fast",
                "-query",
                &proteins,
                "-subject",
                &subjects,
            ],
        ),
        (
            "blastx",
            vec![
                "-task",
                "blastx-fast",
                "-query",
                &genome,
                "-subject",
                &subjects,
            ],
        ),
        (
            "blastx",
            vec!["-word_size", "6", "-query", &genome, "-subject", &subjects],
        ),
        (
            "tblastn",
            vec![
                "-task",
                "tblastn-fast",
                "-query",
                &proteins,
                "-subject",
                &subject_genome,
            ],
        ),
        (
            "tblastn",
            vec![
                "-word_size",
                "6",
                "-query",
                &proteins,
                "-subject",
                &subject_genome,
            ],
        ),
    ];
    for (program, case_args) in &cases {
        for threads in ["1", "2"] {
            // A build without the `parallel` feature refuses two threads.
            if threads == "2" && !cfg!(feature = "parallel") {
                continue;
            }
            let case = format!("{program} {} n{threads}", case_args[..2].join(" "));
            let mut args = case_args.clone();
            args.extend(["-outfmt", "6", "-evalue", "10", "-num_threads", threads]);
            let on = run(program, &args, &[]);
            assert_eq!(on.code, Some(0), "{case}: {}", on.stderr);
            assert!(!on.stdout.is_empty(), "{case}: no hits");
            assert_eq!(
                pairs(&on),
                None,
                "{case}: a CLUTPAIRS line without LOSAT_X_STATS"
            );
            let counted = run(program, &args, &[STATS]);
            assert_eq!(counted.code, Some(0), "{case} stats: {}", counted.stderr);
            assert!(counted.stdout == on.stdout, "{case} stats: report differs");
            assert_eq!(messages(&counted), on.stderr, "{case} stats: messages");
            let (tables, rows) = pairs(&counted)
                .unwrap_or_else(|| panic!("{case}: no CLUTPAIRS line: {}", counted.stderr));
            assert!(
                tables >= 1 && rows >= 1,
                "{case}: tables {tables} rows {rows}"
            );
            let reference = run(program, &args, &[REFERENCE_TABLE, STATS]);
            let msg = format!("{case} reference table: {}", reference.stderr);
            assert_eq!(reference.code, Some(0), "{msg}");
            assert!(reference.stdout == on.stdout, "{msg}: report differs");
            assert_eq!(messages(&reference), on.stderr, "{msg}: messages");
            assert_eq!(pairs(&reference), None, "{msg}: pair rows read");
        }
    }
}
