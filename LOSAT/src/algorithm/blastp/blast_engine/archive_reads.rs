//! The reads of the subjects that psiblast's PSSMs make at the boundaries between rounds, kept
//! for the archive that shares another format's search (`LOSAT_X_PSIARCH`,
//! `BlastpArgs::archive_joins`, DESIGN of line PSIR).
//!
//! The joined search writes the archive round by round. At each boundary after a round the
//! search's PSSM is made of the reads that the first format's reports leave; the archive's own
//! run would make it of its own reads. Where they cannot differ the archive goes on in the
//! shared search; where they may, the round driver stops it (`ArchiveDiverged`) and the caller
//! runs it alone (`api::archive_rerun`).
//!
//! No NCBI counterpart: NCBI's psiblast writes one format per run.

/// What the call has read of its subjects over the rounds so far (R of the design), kept in
/// `run_queries` for a call whose search shares its lists with an archive (`PsiRoundIo::
/// archive_reads`). One owner of the verdict at a boundary.
#[derive(Debug, Default)]
pub(crate) struct ArchiveReads {}

impl ArchiveReads {
    /// A call's reads before its first boundary.
    pub(crate) fn new() -> Self {
        ArchiveReads {}
    }

    /// Whether the PSSM made at this boundary is the one the archive's own run would make.
    /// `true` only where that is proven.
    ///
    /// Stub of step 1 of line PSIR: it proves nothing, so every boundary says "may differ" and
    /// the archive runs alone from the first boundary on (the bytes of `LOSAT_X_PSIARCH=0`,
    /// without the speedup). Step 2 replaces it with the check of the PSSM's reads.
    pub(crate) fn boundary(&mut self) -> bool {
        false
    }
}
