//! Standard amino-acid lookup uses the same table type and builders as
//! the other protein searches. The compressed table keeps its own module.

pub use crate::algorithm::aa::lookup::*;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_aalookup.h:186-267
pub mod compressed;

// Integration with TBLASTX's six-frame translation.
#[cfg(test)]
mod lookup_tests;
