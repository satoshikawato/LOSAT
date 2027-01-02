//! The databases that the searches of a library call, or of a run of LOSAT Web, share (line
//! LIB-SESSION, PR A: `Held`).
//!
//! A run (the command line's, or one library call: `api::run`, `api::run_collect`,
//! `api::run_to_file`, `api::run_batches`) opens the database of `-db` once, at its first search,
//! and each later search of the run reads that one object: the formats of another hit list
//! (`api::run::search_groups`), an archive's search alone (`api::alone::rerun_archives`), the run
//! alone of a format that the call's search cannot serve
//! (`ReportOutputs::search_formats_alone`), the formats searched apart
//! (`ReportOutputs::search_spans_apart`) and each query batch of `api::run_batches`. A run of
//! LOSAT Web shares them in the same way over the searches of its format groups and its formats'
//! runs alone (`web_adapter::RunDatabases`). A search that is refused right after its opening,
//! before it starts, can give no database back; the next search then opens it again. NCBI's application
//! opens one `CSeqDB` and one `CLocalDbAdapter` per run, which each query batch reads. The database
//! of `-filtering_db` is not among them: each repeat search opens it and closes it again, as
//! NCBI's (`blastn::blast_engine::repeat_search_hits`).
//!
//! Each program's database type has its slot, typed (no `Any`), of the one held type
//! (`algorithm::common::held_database::HeldDatabase`); the slot is filled by the
//! program's own opening of its database, the one function that opens it for the command line too
//! (`blastp`'s `open_search_database`). What a search changes in a held database is given back
//! its opening's values before the next search (`seqdb::held`, `held_database`'s reuse proof), so
//! each search reads it as a fresh opening, except a later query batch of `api::run_batches`,
//! which keeps what the batches before it posted and read, as NCBI's one `CSeqDB` does
//! (`SeqDb::begin_search`). deltablast's domain database (`-rpsdb`) has a slot too, which its
//! searches take with their arguments (`blastp::blast_engine::DomainRun`), a `-subject` search's
//! too; the files `.wcounts` and `.obsr` of its profiles are opened by each search.
//!
//! The calls of a session (`api::open_session`) share them as the searches of one run do: the
//! session's opening fills the slot of its program ([`HeldDatabases::set_only_opens`]), and a call
//! that finds the database's files changed on disk empties the slots first
//! (`HeldStart::begin_call`).

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:173-220
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_db_adapter.cpp:125-170
/// The databases of a run, one slot per program's database type (module doc), which each
/// program's search takes (`run::search_database`). LOSAT Web's adapter makes a run's
/// (`web_adapter::RunDatabases`) and names no slot.
#[derive(Default)]
pub struct HeldDatabases {
    /// BLASTP's, psiblast's and rpsblast's (`blastp::blast_engine::HeldBlastp`).
    pub(crate) blastp: crate::algorithm::blastp::blast_engine::HeldBlastp,
    /// BLASTN's, megablast's too, and the total that BLASTN's mixer reads for its first batch
    /// size (`blastn::blast_engine::HeldBlastn`).
    pub(crate) blastn: crate::algorithm::blastn::blast_engine::HeldBlastn,
    /// BLASTX's and rpstblastn's (`blastx::database::HeldBlastx`).
    pub(crate) blastx: crate::algorithm::blastx::database::HeldBlastx,
    /// TBLASTN's (`tblastn::HeldTblastn`).
    pub(crate) tblastn: crate::algorithm::tblastn::HeldTblastn,
    /// TBLASTX's, and that of a TBLASTX strategy run by another application, with the total that
    /// BLASTN's mixer reads there (`tblastx::blast_engine::HeldTblastx`).
    pub(crate) tblastx: crate::algorithm::tblastx::blast_engine::HeldTblastx,
    /// deltablast's domain database (`-rpsdb`), beside its `-db` in `blastp`, which its searches
    /// take with their arguments (`start::give_domain_run`).
    pub(crate) domain: crate::algorithm::blastp::blast_engine::DomainRun,
}

impl HeldDatabases {
    /// Whether the next searches end once their database is open
    /// (`common::held_database::HeldDatabase::set_only_opens`): the opening of a session
    /// (`api::open_session`) sets it for its one search. Whichever slot the search's program reads
    /// has it.
    pub(super) fn set_only_opens(&mut self, only: bool) {
        let HeldDatabases {
            blastp,
            blastn,
            blastx,
            tblastn,
            tblastx,
            // The opening search ends before the domain search, which opens it.
            domain: _,
        } = self;
        blastp.set_only_opens(only);
        blastn.set_only_opens(only);
        blastx.set_only_opens(only);
        tblastn.set_only_opens(only);
        tblastx.set_only_opens(only);
    }

    /// Starts a session's call, a run of its own on the databases of the calls before: without the
    /// error of an opening that no search of the call before took
    /// (`common::held_database::HeldDatabase::drop_failed_opening`), and with a domain database
    /// that no search of the run has opened yet (`DomainRun::begin_run`).
    pub(super) fn begin_run(&mut self) {
        let HeldDatabases {
            blastp,
            blastn,
            blastx,
            tblastn,
            tblastx,
            domain,
        } = self;
        blastp.drop_failed_opening();
        blastn.drop_failed_opening();
        blastx.drop_failed_opening();
        tblastn.drop_failed_opening();
        tblastx.drop_failed_opening();
        domain.begin_run();
    }
}
