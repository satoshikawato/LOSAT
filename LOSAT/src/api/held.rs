//! The databases that the searches of a library call, or of a run of LOSAT Web, share (line
//! LIB-SESSION, PR A: `Held`).
//!
//! A run (the command line's, or one library call: `api::run`, `api::run_collect`,
//! `api::run_to_file`, `api::run_batches`) opens the database of `-db` once, at its first search,
//! and each later search of the run reads that one object: the formats of another hit list
//! (`api::run::search_groups`), an archive's search alone (`api::alone::rerun_archives`), a later
//! format's search alone (`ReportOutputs::alone_stop_errors`), the formats searched apart
//! (`ReportOutputs::search_spans_apart`) and each query batch of `api::run_batches`. A run of
//! LOSAT Web shares them in the same way over the searches of its format groups and its archive's
//! search alone (`web_adapter::RunDatabases`). NCBI's application opens one `CSeqDB` and one
//! `CLocalDbAdapter` per run, which each query batch reads.
//!
//! Each program's database type has its slot, typed (no `Any`), of the one held type
//! (`algorithm::common::held_database::HeldDatabase`); the slot is filled by the
//! program's own opening of its database, the one function that opens it for the command line too
//! (`blastp`'s `open_search_database`). What a search changes in a held database is given back
//! its opening's values before the next search (`seqdb::held`, `held_database`'s reuse proof), so
//! each search reads it as a fresh opening, except a later query batch of `api::run_batches`,
//! which keeps what the batches before it posted and read, as NCBI's one `CSeqDB` does
//! (`SeqDb::begin_search`).

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:173-220
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_db_adapter.cpp:125-170
/// The databases of a run, one slot per program's database type (module doc), which each
/// program's search takes (`run::search_database`). LOSAT Web's adapter makes a run's
/// (`web_adapter::RunDatabases`) and names no slot.
#[derive(Default)]
pub struct HeldDatabases {
    /// BLASTP's and psiblast's (`blastp::blast_engine::HeldBlastp`).
    pub(crate) blastp: crate::algorithm::blastp::blast_engine::HeldBlastp,
    /// BLASTN's, megablast's too, and the total that BLASTN's mixer reads for its first batch
    /// size (`blastn::blast_engine::HeldBlastn`).
    pub(crate) blastn: crate::algorithm::blastn::blast_engine::HeldBlastn,
    /// BLASTX's (`blastx::database::HeldBlastx`).
    pub(crate) blastx: crate::algorithm::blastx::database::HeldBlastx,
    /// TBLASTN's (`tblastn::HeldTblastn`).
    pub(crate) tblastn: crate::algorithm::tblastn::HeldTblastn,
    /// TBLASTX's, and that of a TBLASTX strategy run by another application, with the total that
    /// BLASTN's mixer reads there (`tblastx::blast_engine::HeldTblastx`).
    pub(crate) tblastx: crate::algorithm::tblastx::blast_engine::HeldTblastx,
    /// BLASTN's repeat search of `-filtering_db` with the database it holds
    /// (`blastn::repeat_filter::RepeatFilter`), made by the run's first search
    /// (`BlastnArgs::resolve_held_repeat_filter`) and read by every batch and chunk of each.
    pub(crate) repeats:
        Option<std::sync::Arc<crate::algorithm::blastn::repeat_filter::RepeatFilter>>,
}
