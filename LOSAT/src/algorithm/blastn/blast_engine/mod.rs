//! BLASTN search coordination and execution
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c
//!            c++/src/algo/blast/core/blast_engine.c
//!
//! This module contains the main `run()` function that coordinates the BLASTN
//! search process:
//! - Query and subject sequence reading
//! - Lookup table construction
//! - Seed finding with two-hit extension
//! - HSP filtering and output generation
//!
//! # Module Structure
//!
//! - `run` - Main run() function for BLASTN search

mod run;

#[cfg(losat_fuzz)]
pub(crate) use run::load_index;

// Re-export the main run function
pub(crate) use run::repeat_search_hits;
pub use run::run;
pub use run::run_local;
pub(crate) use run::QueryBatchSizes;
pub(crate) use run::{run_local_database, run_local_letters, HeldBlastn};
// What a BLASTN query batch decides once from its queries (`FormatObserver::batch_shape`).
pub(crate) use run::BatchShape;
// The MegaBLAST index files that the search's loader reads (`report::log_inputs`, line WQA D26).
pub(crate) use run::{index_volume_names, old_style_names, volume_super_header};
// LOSAT_X_BNLUTDROP (graduated), EXPERIMENT (LOSAT_X_QGROUPPAR, LOSAT_X_BNQPACK, LOSAT_X_QPREPPAR,
// LOSAT_X_BNTBRANGELOG, LOSAT_X_BNSORTINPLACE, LOSAT_X_BNREAD, LOSAT_X_DIAGLV, LOSAT_X_BNUNITS):
// the summary lines `main` prints at exit (no NCBI counterpart).
pub use run::x_bn_read_print_summary;
pub use run::x_bn_sort_print_summary;
pub use run::x_bnunits_print_summary;
pub use run::x_diag_lv_print_summary;
pub use run::x_diag_spec_print_summary;
pub use run::x_lut_drop_print_summary;
pub use run::x_qgroup_par_print_summary;
pub use run::x_query_drop_print_summary;
pub use run::x_query_prep_par_print_summary;
pub use run::x_tb_range_print_summary;
// ABI v1 (`web_api::v1_blastn`) checks a search without subjects as the CLI does.
#[cfg(losat_web_abi_v1)]
pub(crate) use run::check_subjects_not_empty;
// The end of a query reading and NCBI's message for a sequence without letters, shared with
// TBLASTX (port plan step S5).
pub(crate) use crate::blastinput::query_batch::{QueryReading, NO_DATA_MESSAGE};
#[cfg(test)]
mod megablast_xdrop_tests;
