//! The table of the batch loop's refusal classes (`tests/fixtures/batch_run/classes.tsv`, `rows`),
//! which the unit tests of `blastinput::batch_run` (`blastinput/batch_run_tests.rs`: each program
//! row's frozen case, the `Fake` rows) and the scan of the programs on the loop
//! (`source_scans_tests.rs`) both use, read by both through `#[path]`: one copy, outside the source
//! directory of either crate once the shared layer and the programs are two crates.
//!
//! No NCBI counterpart: test plumbing.
#![expect(
    clippy::duplicate_mod,
    reason = "the shared layer's tests and the programs' tests both load it through #[path]: twice in the one crate until the crate split, once in each crate after it (the split drops this)"
)]

/// The table of refusal classes: `program class stage batch case`.
const CLASSES: &str = include_str!("../fixtures/batch_run/classes.tsv");

/// The rows of the table: `program class stage batch case`.
pub(super) fn rows() -> Vec<[&'static str; 5]> {
    CLASSES
        .lines()
        .filter(|line| !line.starts_with('#') && !line.starts_with("program\t"))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            fields
                .try_into()
                .unwrap_or_else(|fields| panic!("not 5 columns: {fields:?}"))
        })
        .collect()
}
