//! `LOSAT_X_PSIARCH` (`BlastpApp::search_cuts`, `src/algorithm/blastp/args.rs`) through the
//! library API (`run_collect`) and the grouping that the Web adapter reads
//! (`web_adapter::psiblast_search_cuts`). With the switch on (the default), psiblast's archive
//! (outfmt 11) after a format that cuts a copy of the hit lists after the round's PSSM joins that
//! format's search, which keeps the lists before the cut for it (`report_prep::UncutLists`); with
//! `LOSAT_X_PSIARCH=0` the archive has a search of its own.
//!
//! The property under test: the grouping differs (so the joined search runs), and every part of
//! the call's outcome (the reports, the hit records, the rounds, the diagnostics) is the same under
//! both settings, at one round and at three, where the cut drops subjects (`-max_target_seqs 2`),
//! and with a query whose reader posts the first format writes. The switch is read at each call,
//! so this file holds one test: no other test of its process reads the environment while it
//! changes the switch.

use losat::api::{read_inputs, run_collect, validate, Inputs, Outcome, Program};
use losat::web_adapter::{psiblast_search_cuts, ListCut};

const SWITCH: &str = "LOSAT_X_PSIARCH";
const QUERY: &str = "tests/fasta/psiblast/ps5_pk.faa";
const DATABASE: &str = "tests/db_search/paja";

/// The query of `QUERY` with a hyphen and a digit in its sequence: posts of the reader that the
/// first format of a search writes once and the archive keeps of its queries.
fn query_with_posts() -> Vec<u8> {
    let text = std::fs::read(QUERY).unwrap();
    let line = text.iter().position(|&b| b == b'\n').unwrap() + 1;
    let mut posted = text[..line].to_vec();
    posted.extend_from_slice(b"M-1");
    posted.extend_from_slice(&text[line..]);
    posted
}

fn outcome(query: &[u8], iterations: &str, formats: &[&str]) -> Outcome {
    let options = [
        "-num_iterations",
        iterations,
        "-inclusion_ethresh",
        "5",
        "-max_target_seqs",
        "2",
    ];
    let search = validate(Program::Psiblast, &options).unwrap();
    let (records, _) = read_inputs(&search, query, b"").unwrap();
    let inputs = Inputs::database(&records, DATABASE).named(QUERY, "ignored");
    run_collect(&search, inputs, formats).unwrap()
}

#[test]
fn the_archive_joining_a_search_changes_no_output() {
    std::env::remove_var(SWITCH);
    use ListCut::{AfterPssm, Uncut};
    assert_eq!(psiblast_search_cuts(&[6, 11]), [AfterPssm, AfterPssm]);
    assert_eq!(psiblast_search_cuts(&[11, 6]), [Uncut, AfterPssm]);
    assert_eq!(
        psiblast_search_cuts(&[6, 11, 18]),
        [AfterPssm, Uncut, Uncut]
    );
    std::env::set_var(SWITCH, "0");
    assert_eq!(psiblast_search_cuts(&[6, 11]), [AfterPssm, Uncut]);
    assert_eq!(psiblast_search_cuts(&[11, 6]), [Uncut, AfterPssm]);
    std::env::remove_var(SWITCH);

    for (query, name) in [
        (std::fs::read(QUERY).unwrap(), "plain"),
        (query_with_posts(), "with posts"),
    ] {
        for iterations in ["1", "3"] {
            for formats in [&["6", "11"][..], &["0", "6", "7", "11"], &["7", "11", "0"]] {
                let context = format!("{name}, -num_iterations {iterations}, {formats:?}");
                let joined = outcome(&query, iterations, formats);
                std::env::set_var(SWITCH, "0");
                let own = outcome(&query, iterations, formats);
                std::env::remove_var(SWITCH);
                assert_eq!(joined.reports.len(), formats.len(), "{context}");
                for ((a, b), outfmt) in joined.reports.iter().zip(&own.reports).zip(formats) {
                    assert!(a == b, "{context}: -outfmt {outfmt}");
                }
                assert!(joined.hsps == own.hsps, "{context}: hit records");
                assert!(joined.rounds == own.rounds, "{context}: rounds");
                assert!(
                    joined.query_stats == own.query_stats,
                    "{context}: query stats"
                );
                assert_eq!(
                    String::from_utf8_lossy(&joined.diagnostics),
                    String::from_utf8_lossy(&own.diagnostics),
                    "{context}: diagnostics"
                );
                assert!(joined == own, "{context}: the outcome");
            }
        }
    }
}
