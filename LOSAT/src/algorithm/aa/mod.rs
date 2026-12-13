//! Amino-acid search primitives used by the plain, translated and profile
//! searches. Callers own the order of batches, iteration state and output.
//! Within `algorithm`, only `common` sits below this layer. The standard
//! amino-acid lookup table and query frames are shared with TBLASTX.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:217-228
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3936-3953

pub(crate) mod alignment;
pub(crate) mod app;
pub(crate) mod counts;
pub(crate) mod encoding;
pub(crate) mod extension;
pub(crate) mod gapalign;
pub(crate) mod hsp;
pub(crate) mod lookup;
pub(crate) mod query_split;
pub(crate) mod x_prelim_compact;
pub(crate) mod x_redo_subjects;
pub(crate) mod x_seed_fused;
pub(crate) mod x_ungapped_fast;
