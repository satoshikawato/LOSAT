//! The programs whose arguments NCBI's reader reads into their options and the test of an
//! argument's element in a program's XML: the helpers of `ncbi_xmlhelp`'s tests
//! (`ncbi_xmlhelp_tests.rs`: the filter) and of the tests against the programs' readers
//! (`dispatch/core_tests/ncbi_xmlhelp.rs`), read by both through `#[path]`: one copy, outside the
//! source directory of either crate once the shared layer and the programs are two crates.
//!
//! No NCBI counterpart: test plumbing.
#![expect(
    clippy::duplicate_mod,
    reason = "the shared layer's tests and the programs' tests both load it through #[path]: twice in the one crate until the crate split, once in each crate after it (the split drops this)"
)]

use crate::ncbi_xmlhelp::argument_start;

/// The programs whose arguments NCBI's reader reads into their options (`cli::reader`).
pub(crate) fn reader_programs() -> impl Iterator<Item = &'static str> {
    crate::cli::reader::TOOLS.iter().map(|tool| tool.program)
}

/// Whether `xml` has the element of the argument `name`.
pub(crate) fn has_argument(xml: &str, name: &str) -> bool {
    xml.split_inclusive('\n')
        .filter_map(argument_start)
        .any(|(_, found)| found == name)
}
