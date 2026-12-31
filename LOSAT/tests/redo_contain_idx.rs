//! The composition-based redo's kept alignments with an index by subject start
//! (`LOSAT_X_REDOCONTAINIDX`, `src/core/composition_adjustment/x_align_index.rs`) on whole blastp,
//! blastx and tblastn searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): on unless it is `0`. In a redo, a
//! query's list of kept alignments moves into the index once it holds `X_INDEX_FROM` (32)
//! alignments; shorter lists stay NCBI's list. `s_IsContained` and `s_WithDistinctEnds`
//! (`redo_alignment.c` 385-450, 965-996) then look only at the alignments whose subject range can
//! meet the new one; the answers, and the final list with its order, are the list's (the unit
//! tests of `x_align_index.rs` compare them call by call on random lists). So the property under
//! test is that the report does not depend on the switch; that reports equal NCBI's is the business
//! of the fixture comparisons. `LOSAT_X_REACH` shows the side each run took. Inputs, each with a
//! (query, subject) match whose redo keeps more than 32 alignments:
//! - blastp: WSSV proteins YP_009220644.1 (103 HSPs against PajaWSV BDT63508.1), YP_009220531.1
//!   and YP_009220475.1 against PajaWSV BDT63508.1 and BDT63501.1 (short lists: the reference side);
//! - tblastn: AP027131 proteins BDV02435.1, BDV02433.1, BDV02434.1 and BDV02232.1 against the
//!   AP027133 genome (33-40 HSPs each);
//! - blastx: bases 356,000-400,000 of AP027131 against AP027133 proteins BDV03502.1, BDV03503.1,
//!   BDV03665.1 and BDV03795.1.

use std::path::Path;

use crate::support::{
    fasta, letters, losat, record_texts, scratch, write_fasta, LosatCommand, Reach,
};

const SWITCH: &str = "LOSAT_X_REDOCONTAINIDX";
const OFF: (&str, &str) = ("LOSAT_X_REDOCONTAINIDX", "0");

/// The records of a FASTA fixture with the given identifiers, in that order.
fn records(fixture: &str, ids: &[&str]) -> String {
    let texts = record_texts(&fasta(fixture));
    ids.iter()
        .map(|id| {
            texts
                .iter()
                .find(|record| record[1..].split_whitespace().next() == Some(id))
                .unwrap_or_else(|| panic!("{id} not in {fixture}"))
                .as_str()
        })
        .collect()
}

/// Writes `text` as the file `name` of `dir`.
fn write(dir: &Path, name: &str, text: &str) -> std::path::PathBuf {
    let path = dir.join(name);
    std::fs::write(&path, text).unwrap();
    path
}

/// One search (`-outfmt 6`); returns the report and the sides of the switch the run took.
fn search(
    program: &str,
    query: &Path,
    subject: &Path,
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, (bool, bool)) {
    let reach = Reach::new("redo_contain_idx");
    let run = losat()
        .arg(program)
        .query(query)
        .subject(subject)
        .args(["-outfmt", "6"])
        .threads(threads)
        .vars(switches)
        .vars(&[reach.var()])
        .ok();
    (run.stdout, reach.sides(SWITCH))
}

/// The default report equals `=0`'s at 1 and 2 threads, the default takes the index (and the
/// list where `reference` says so), and `=0` records no side.
fn same_report(program: &str, query: &Path, subject: &Path, reference: bool) {
    for threads in [1, 2] {
        let (off, off_side) = search(program, query, subject, threads, &[OFF]);
        assert!(!off.is_empty(), "{program} threads {threads}: no hits");
        assert_eq!(
            off_side,
            (false, false),
            "{program} threads {threads}: =0's side"
        );
        let (report, side) = search(program, query, subject, threads, &[]);
        assert_eq!(
            side,
            (true, reference),
            "{program} threads {threads}: default's side"
        );
        assert_eq!(report, off, "{program} threads {threads}: against =0");
    }
}

#[test]
fn blastp_with_the_index_gives_the_same_report() {
    let inputs = scratch("losat-redo-contain-idx-blastp");
    let query = write(
        &inputs,
        "q.faa",
        &records(
            "WSSV.faa",
            &["YP_009220644.1", "YP_009220531.1", "YP_009220475.1"],
        ),
    );
    let subject = write(
        &inputs,
        "s.faa",
        &records("PajaWSV.faa", &["BDT63508.1", "BDT63501.1"]),
    );
    same_report("blastp", &query, &subject, true);
}

#[test]
fn tblastn_with_the_index_gives_the_same_report() {
    let inputs = scratch("losat-redo-contain-idx-tblastn");
    let query = write(
        &inputs,
        "q.faa",
        &records(
            "AP027131.faa",
            &["BDV02435.1", "BDV02433.1", "BDV02434.1", "BDV02232.1"],
        ),
    );
    same_report("tblastn", &query, &fasta("AP027133.fasta"), false);
}

#[test]
fn blastx_with_the_index_gives_the_same_report() {
    let inputs = scratch("losat-redo-contain-idx-blastx");
    let bases = &letters(&fasta("AP027131.fasta")).into_bytes()[356_000..400_000];
    let query = write_fasta(
        inputs.join("q.fa"),
        &[("AP027131.fasta_356000_400000", bases)],
        70,
    );
    let subject = write(
        &inputs,
        "s.faa",
        &records(
            "AP027133.faa",
            &["BDV03502.1", "BDV03503.1", "BDV03665.1", "BDV03795.1"],
        ),
    );
    same_report("blastx", &query, &subject, true);
}
