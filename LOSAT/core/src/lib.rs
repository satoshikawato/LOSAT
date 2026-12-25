//! The base layer of LOSAT: sequences, ids, databases, input, reports, statistics and the
//! shared command-line layer. An internal crate of `losat` (LOSAT/src), which re-exports
//! these modules at their old paths: use `losat`. Its items change with every release.

// The NCBI BLAST+ release that LOSAT's output follows. This is the one place in the code that
// names the release: `-version` says "output compatible with blast 2.17.0", and `crate::wording`
// maps NCBI's version statement (`BLASTN 2.17.0+` in the freezes) to LOSAT's (`BLASTN (LOSAT
// 0.2.0)`, the Owner 2026-11-21 「Q1=B」). NCBI's frozen `-help` texts of every program that has
// one (the search programs' `help.txt`, `blastdbcmd/help.txt`, `writedb/makeblastdb_help.txt`)
// and its `-xmlhelp` files carry it too and are printed through that mapping.
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:81-83
// NCBI reference (598d8ae6): c++/include/algo/blast/api/version.hpp:53-62
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastfmtutil.cpp:60-64 (report headers)
// NCBI reference (598d8ae6): c++/src/corelib/version.cpp:732-739 (`-version`)
//
// `ncbi_blast_release!()`: NCBI's package version (`GetPackageVersion().Print()`, "2.17.0"),
// which LOSAT's `-version` names after `output compatible with blast` (LOSAT's own `Package:`
// version is `CARGO_PKG_VERSION`). A macro, so that `concat!` builds constants with it.
macro_rules! ncbi_blast_release {
    () => {
        "2.17.0"
    };
}

/// NCBI's package version (`GetPackageVersion().Print()`, "2.17.0"), which LOSAT's `-version`
/// names after `output compatible with blast` (LOSAT's own `Package:` version is
/// `CARGO_PKG_VERSION`).
#[doc(hidden)]
pub const NCBI_BLAST_RELEASE: &str = ncbi_blast_release!();
/// What NCBI's `CBlastVersion::Print()` writes ("2.17.0+"): the version in NCBI's report headers,
/// XML and JSON version, archive ident, SAM's `@PG VN` and `-version`, where LOSAT writes its own
/// (`crate::wording::LOSAT_VERSION`, `REPORT_VERSION`); the mapping of NCBI's freezes reads it.
#[doc(hidden)]
pub const NCBI_BLAST_VERSION: &str = concat!(ncbi_blast_release!(), "+");

#[doc(hidden)]
pub mod common;
#[doc(hidden)]
pub mod sequence;
#[doc(hidden)]
pub mod utils;

#[doc(hidden)]
pub mod config;
#[doc(hidden)]
pub mod report;
#[doc(hidden)]
pub mod stats;

#[doc(hidden)]
pub mod blastinput;
#[doc(hidden)]
pub mod core;
// NCBI objtools/blast/seqdb_reader (CSeqDB): reader of BLAST database volumes.
#[doc(hidden)]
pub mod seqdb;
// NCBI objects/seqloc (CSeq_id), objects/blastdb (CBlast_def_line_set) and the id helpers
// of objtools/align_format: the Seq-ids of database sequences.
#[doc(hidden)]
pub mod seqid;

/// The mask readers and writers of NCBI's masking tools (`dustmasker`, `segmasker`,
/// `windowmasker`, `convert2blastmask`); makembindex reads its sequences through them too.
#[doc(hidden)]
pub mod seqmasks_io;
// NCBI objmgr/: the object manager's index of a Seq-entry's annotations as the entry joins a scope
// (psiblast and tblastn `-in_pssm`, makeblastdb's ASN.1 input).
#[doc(hidden)]
pub mod objmgr;
// NCBI objtools/blast/seqdb_writer (CWriteDB) and c++/src/app/blastdb/makeblastdb.cpp:
// writer of BLAST database volumes.
#[doc(hidden)]
pub mod writedb;

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp and c++/src/corelib/ncbiargs.cpp: the application and argument reader of
// blastdbcmd, dustmasker, segmasker, windowmasker, convert2blastmask, makembindex, makeprofiledb,
// blastdb_aliastool, blastdbcheck and blast_formatter.
#[doc(hidden)]
pub mod ncbi_app;
// NCBI reference (598d8ae6): c++/src/corelib/ncbiexpt.cpp: the reports of NCBI's exceptions (`CException::what()`).
#[doc(hidden)]
pub mod ncbi_exception;
// LOSAT's own words in place of NCBI's names and toolkit internals in messages, and the one
// mapping of NCBI's frozen messages to LOSAT's (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 12):
// hidden, outside the public API, for the tests and LOSAT Web's adapter.
#[doc(hidden)]
pub mod wording;
// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp: the number conversions of `NStr`.
#[doc(hidden)]
pub mod ncbi_str;
// NCBI reference (598d8ae6): c++/src/corelib/version.cpp: what `-version` and the full versions print (`CVersionAPI`).
#[doc(hidden)]
pub mod ncbi_version;
// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp: what `-xmlhelp` prints (`CArgDescriptions::PrintUsageXml`).
#[doc(hidden)]
pub mod ncbi_xmlhelp;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:332-349: shared string-valued filtering arguments.
#[doc(hidden)]
pub mod cli;

// The type of `api::FastaRecord`: private, so that rustdoc inlines its re-exports (record.rs).
#[doc(hidden)]
pub mod record;
