//! Search programs depend on shared kernels. The amino-acid kernels in
//! `aa` have no dependency on the BLASTP driver or profile searches.
//! `psi_profile` owns iteration state and PSSM I/O below the drivers.
//! `psiblast` converts user options and starts the shared BLASTP driver.
//! All algorithm directories are ordered by tests/check_program_edges.py.
//! Each listed dependency must descend the order in addition to being reviewed.

pub(crate) mod aa;
pub(crate) mod psi_profile;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastp_args.cpp:71-115
pub mod blastn;
pub mod blastp;
pub mod common;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/phi_lookup.c:388-688
// PHI-BLAST (psiblast `-phi_pattern`): the pattern, its scans, statistics, alignments and engine.
pub mod phi_search;
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/psiblast_args.cpp:47-51
pub mod deltablast;
pub mod psiblast;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_program.c:46-47
// The search of a query given as a PSSM (psiblast `-in_pssm`): its kernels and stages.
pub mod pssm_search;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_program.c:73-74
// The search of a profile database (rpsblast): its scan, word finders, stages and engine.
pub mod rps_search;
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/rpsblast_args.cpp:77-79
pub mod rpsblast;
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/rpstblastn_args.cpp:48-50
pub mod rpstblastn;
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/tblastn_args.cpp:45-62
pub mod tblastn;
pub mod tblastx;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastx_args.cpp:47-55
pub mod blastx;

#[cfg(test)]
mod mapped_row_range_tests;
