//! The reap of contained HSPs after tblastn's composition-based redo with an index by subject start
//! (`LOSAT_X_TBNREAPIDX`, `src/algorithm/tblastn/kappa/x_reap_index.rs`) on a whole search.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): on unless it is `0`. A match whose redo
//! gives `X_REAP_INDEX_FROM` (32) HSPs or more takes the index; shorter lists keep NCBI's loop
//! (`s_HitlistReapContained`, `blast_kappa.c` 224-273). The kept HSPs are the loop's (the unit tests
//! of `x_reap_index.rs` compare them on random lists), so the property under test is that the report
//! does not depend on the switch; that reports equal NCBI's is the business of the fixture
//! comparisons. `LOSAT_X_REACH` shows the side each run took; whether the index removes an HSP is
//! the unit tests' business (their random lists remove more than 10,000). Input: AP027131 proteins
//! BDV02435.1, BDV02433.1, BDV02434.1 and BDV02232.1 (redo lists of 32 or more against the AP027133
//! genome: the index) and BDV02287.1 (a short list: NCBI's loop).

use std::path::Path;

use crate::support::{fasta, losat, scratch, LosatCommand, Reach};

const SWITCH: &str = "LOSAT_X_TBNREAPIDX";
const OFF: (&str, &str) = ("LOSAT_X_TBNREAPIDX", "0");

/// The records of a FASTA fixture with the given identifiers, in that order.
fn records(fixture: &str, ids: &[&str]) -> String {
    let text = std::fs::read_to_string(fasta(fixture)).expect("FASTA");
    let mut out = String::new();
    for id in ids {
        let start = text
            .match_indices('>')
            .map(|(at, _)| at)
            .find(|&at| text[at + 1..].split_whitespace().next() == Some(id))
            .unwrap_or_else(|| panic!("{id} not in {fixture}"));
        let end = text[start + 1..]
            .find('>')
            .map_or(text.len(), |at| start + 1 + at);
        out.push_str(&text[start..end]);
    }
    out
}

/// One search (`-outfmt 6`); returns the report and the sides of the switch the run took.
fn search(query: &Path, threads: u32, switches: &[(&str, &str)]) -> (Vec<u8>, (bool, bool)) {
    let reach = Reach::new("tblastn_reap_idx");
    let mut variables = switches.to_vec();
    variables.push(reach.var());
    let run = losat()
        .arg("tblastn")
        .query(query)
        .subject(fasta("AP027133.fasta"))
        .args(["-outfmt", "6"])
        .threads(threads)
        .vars(&variables)
        .ok();
    (run.stdout, reach.sides(SWITCH))
}

/// The default report equals `=0`'s at 1 and 2 threads, the default takes both the index and NCBI's
/// loop, and `=0` records no side.
#[test]
fn tblastn_reap_with_the_index_gives_the_same_report() {
    let dir = scratch("losat-tblastn-reap-idx");
    let query = dir.join("q.faa");
    let text = records(
        "AP027131.faa",
        &[
            "BDV02435.1",
            "BDV02433.1",
            "BDV02434.1",
            "BDV02232.1",
            "BDV02287.1",
        ],
    );
    std::fs::write(&query, text).unwrap();
    for threads in [1, 2] {
        let (off, off_side) = search(&query, threads, &[OFF]);
        assert!(!off.is_empty(), "threads {threads}: no hits");
        assert_eq!(off_side, (false, false), "threads {threads}: =0's side");
        let (report, side) = search(&query, threads, &[]);
        assert_eq!(side, (true, true), "threads {threads}: default's side");
        assert_eq!(report, off, "threads {threads}: against =0");
    }
}
