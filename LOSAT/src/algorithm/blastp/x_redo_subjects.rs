//! The composition redo of a `-db` search reads the subject of each match from the database when
//! it redoes the match, as NCBI does, instead of a copy of every listed subject made before the
//! redo (graduated 2026-10-27; the switch was `LOSAT_X_BPREDODBSUBJ`). A copy of the residues of
//! every subject of the preliminary hit lists (the listed subjects) would, with the UniRef50
//! database, list 70,701 subjects of 50.8 MB of residues for the first query batch (91 queries) of
//! 100 at 32 threads, all in the main heap until the batch's reports end, where the search reaches
//! its peak of anonymous memory (v4-D12 s3 probe, workstation); the final hit lists hold 38,230 of
//! those subjects.
//!
//! `ListedSubjects::x_list` keeps the ordinal ids and the lengths of the listed
//! subjects (read from the index: the estimate of `LOSAT_X_BPREDOLPT`, `x_job_costs`, reads the
//! lengths before a window's matches are redone). Every redo path (the one-thread loop, the two
//! query-parallel paths and `x_redo_par.rs`) and the first Newton problems of the Newton lanes
//! read a match's subject with `SeqDb::read_sequence` (`XRedoSubjects::read`): the stored residues
//! that the copy holds, so the redo computes the same values. Each read is dropped after its match:
//! the first Newton problems read a match ahead of its redo, and the redo reads it again (keeping
//! the reads ahead for the redo raised the maximum resident set of the UniRef50 `uniref50.04`
//! search at 8 threads from 53.6 to 60.3 MiB, medians of 3, against 53.9 MiB for the copy: v4-D12
//! s5m3, workstation). The one-thread loop reads after the early termination test, as NCBI does,
//! and after the first Newton problems; the parallel paths read the matches that they compute ahead
//! of the test's replay. A read that finds a pyrrolysine (O) or a gap character sets the subject's
//! flag (`ListedSubjects::x_recounted`).
//! The block that the read returns holds the sentinel bytes of the sequence file on both sides of
//! the residues, where the copy holds `NCBISTDAA_GAP`; the redo reads the residues only, and SEG
//! makes its own copy of a range (`build_subject_range_data`); PHI-BLAST's traceback reads the
//! residues and the sentinel after them (`XRedoSubject::residues_and_sentinel`). After the redo,
//! `ListedSubjects::x_read_shown` reads the subjects of the final hit lists again for the reports
//! (NCBI reads them again when it formats the Seq-aligns): their lengths are kept for every listed
//! subject, and their residues where a report reads them: where every report is tabular rows of the
//! default fields or Seq-aligns, which read the letters only to recount the HSPs whose query has an
//! O or whose subject has an O or a gap character (`recount_shown_identities`), a subject with a
//! pyrrolysine (O) or a gap character and every subject of an HSP whose query has an O (the others
//! are not read again: the redo of a match reads its subject before the subject can reach a final
//! hit list, so the flags of those subjects are set); every subject of the final hit lists when a
//! report renders the alignments (outfmt 0, XML, tabular fields other than the default ones, the
//! hits of the library API); every listed
//! subject when the reports make records (`ListedSubjects::read_titles`: `LOSAT_X_BPLISTEDLEAN=0`).
//! No report reads the letters of a subject left without residues.
//!
//! A reader error of the redo's reads is the error that `ListedSubjects::read` gives for the same
//! read (`database_error`); it is reached in the redo, where NCBI reaches its own reads, and only
//! for a subject that the redo reads. Only a database changed after its preliminary read can fail
//! there.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1381-1385, cited above
//! `ListedSubjects::read`: NCBI's redo fetches each match's sequence from the database in the
//! encoding of the search.
//!
//! It acts for every task of BLASTP with `-db`.

use std::sync::atomic::{AtomicBool, Ordering};

use anyhow::Result;

use super::encoding::EncodedProtein;
use crate::algorithm::common::db_mask_search::{mask_protein_letters, SubjectMasks};
use crate::seqdb::{SeqDb, SequenceBlock, XPooledBlock};

/// The stored residues of pyrrolysine (O) and of the gap character (`blast_engine.rs` `STORED_O`,
/// `STORED_GAP`).
const STORED_O: u8 = 26;
const STORED_GAP: u8 = 0;

// No NCBI counterpart: how LOSAT's redo reaches its subjects.
/// The subjects that the redo reads, by the index that its hit lists name them with.
#[derive(Clone, Copy)]
pub(crate) enum XRedoSubjects<'a> {
    /// The encoded subject set (`-subject`).
    Encoded(&'a [EncodedProtein]),
    /// A database's listed subjects, by rank, read when a match is redone.
    Database(XDbSubjects<'a>),
}

/// A database's listed subjects as the redo reads them.
#[derive(Clone, Copy)]
pub(crate) struct XDbSubjects<'a> {
    pub(crate) db: &'a SeqDb,
    /// The listed ordinal ids, by rank (`ListedSubjects::ordinals`).
    pub(crate) ordinals: &'a [u32],
    /// Their numbers of residues, by rank (`ListedSubjects::x_lengths`).
    pub(crate) lengths: &'a [u32],
    /// The program that the refusals name.
    pub(crate) program: &'static str,
    /// Whether a read found a pyrrolysine (O) or a gap character, by rank
    /// (`ListedSubjects::x_recounted`). The redo of a match reads its subject before it can reach a
    /// final hit list.
    pub(crate) recounted: &'a [AtomicBool],
    /// `-db_hard_mask`: the algorithm whose masks every read writes `X` over
    /// ([`XDbSubjects::mask_hard`]); `None` otherwise.
    pub(crate) hard_mask: Option<i32>,
}

/// A subject as the redo reads it: its residues, without the sentinels
/// ([`XRedoSubject::residues`]), and for PHI-BLAST's traceback the residues followed by the
/// sentinel after them ([`XRedoSubject::residues_and_sentinel`]).
pub(crate) enum XRedoSubject<'a> {
    /// An encoded subject (`EncodedProtein::aa_seq`): its residues, and the residues followed by
    /// the sentinel after them, two slices of the one `aa_seq` (`XRedoSubjects::read`; one
    /// field for each, so that `residues` reads as it did before the second came).
    Encoded {
        residues: &'a [u8],
        residues_and_sentinel: &'a [u8],
    },
    /// The sequence read from the database (`XDbSubjects::read`; returns a pooled buffer to
    /// `utils::x_mapped::X_BYTES` on drop).
    Read(XPooledBlock),
}

impl XRedoSubject<'_> {
    /// The residues, without the sentinels.
    #[inline]
    pub(crate) fn residues(&self) -> &[u8] {
        match self {
            Self::Encoded { residues, .. } => residues,
            Self::Read(block) => block.protein(0),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1791-1803
    // NCBI's traceback reads a database subject in place: its letters and the file's byte after
    // them.
    /// The residues followed by the sentinel byte after them, where the subject holds them: the
    /// encoded subject's trailing sentinel, or the byte that follows the letters in the database's
    /// sequence file (NUL in a well-formed volume; the byte that the preliminary stage read after
    /// them in its block). With `-db_hard_mask` the residues carry the masks
    /// (`XDbSubjects::mask_hard`). PHI-BLAST's traceback reads the subject from here
    /// (`phi_hooks::phi_traceback`; `psiblast` has no `-db_hard_mask`, so there the letters are
    /// the file's, as NCBI's traceback reads them). A database subject has a byte before it in
    /// the file: the preliminary stage refuses a protein at offset 0 of the file
    /// (`Volume::x_protein_read_range`), and the traceback reads only the subjects that stage
    /// kept, so `protein_with_sentinels` has the byte it needs.
    #[inline]
    pub(crate) fn residues_and_sentinel(&self) -> &[u8] {
        match self {
            Self::Encoded {
                residues_and_sentinel,
                ..
            } => residues_and_sentinel,
            Self::Read(block) => &block.protein_with_sentinels(0)[1..],
        }
    }
}

impl<'a> XRedoSubjects<'a> {
    /// The number of subjects.
    #[cfg(any(
        test,
        all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )
    ))]
    pub(crate) fn len(&self) -> usize {
        match self {
            Self::Encoded(subjects) => subjects.len(),
            Self::Database(subjects) => subjects.ordinals.len(),
        }
    }

    /// The number of residues of the subject `s_idx`, if there is one.
    #[cfg_attr(
        all(
            not(test),
            not(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))
        ),
        expect(
            dead_code,
            reason = "used only with `parallel` threads (x_redo_par) and by unit tests; it keeps `XDbSubjects::lengths` read in every build"
        )
    )]
    pub(crate) fn aa_len(&self, s_idx: usize) -> Option<usize> {
        match self {
            Self::Encoded(subjects) => subjects.get(s_idx).map(|subject| subject.aa_len),
            Self::Database(subjects) => subjects.lengths.get(s_idx).map(|&length| length as usize),
        }
    }

    /// The subject `s_idx` (which the subjects hold).
    #[inline]
    pub(crate) fn read(&self, s_idx: u32) -> Result<XRedoSubject<'a>> {
        match self {
            Self::Encoded(subjects) => {
                let subject = &subjects[s_idx as usize];
                Ok(XRedoSubject::Encoded {
                    residues: &subject.aa_seq[1..subject.aa_seq.len() - 1],
                    residues_and_sentinel: &subject.aa_seq[1..],
                })
            }
            Self::Database(subjects) => subjects.read(s_idx).map(XRedoSubject::Read),
        }
    }
}

impl XDbSubjects<'_> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1381-1385, cited above
    // `ListedSubjects::read`: the redo fetches each match's sequence from the database.
    /// Reads the subject of rank `rank`.
    #[inline(never)]
    fn read(&self, rank: u32) -> Result<XPooledBlock> {
        let ordinal = self.ordinals[rank as usize];
        // No NCBI counterpart (only where the bytes are kept; NCBI reads the subject in its
        // mapping of the volume): a long sequence reuses an idle resident buffer of `X_BYTES`
        // (`SeqDb::x_read_sequence_pooled`) and returns it when the `XPooledBlock` drops (including
        // on a `mask_hard` error); a smaller sequence is read into a new buffer.
        let mut block = self.db.x_read_sequence_pooled(ordinal).map_err(|error| {
            crate::algorithm::common::database::database_error(error, self.program)
        })?;
        if x_has_recounted_residue(block.protein(0)) {
            self.recounted[rank as usize].store(true, Ordering::Relaxed);
        }
        if let Some(algo_id) = self.hard_mask {
            self.mask_hard(&mut block, rank, algo_id)?;
        }
        Ok(block)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:328-353 and
    // c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1631-1636
    // With `-db_hard_mask`, each fetch after the preliminary stage (the composition-based redo,
    // the traceback) is a copy with `X` over the sequence's masks. The reports read the stored
    // letters again (`ListedSubjects::x_read_shown`) and count the identities and positives of
    // the subject's HSPs on them.
    /// Writes `X` over the residues of the subject of rank `rank` in `block` that the stored masks
    /// of the algorithm `algo_id` cover, and marks the subject for the recount of its HSPs on the
    /// stored letters (`recount_shown_identities`) when it has masks.
    #[cold]
    #[inline(never)]
    fn mask_hard(&self, block: &mut SequenceBlock, rank: u32, algo_id: i32) -> Result<()> {
        let ordinal = self.ordinals[rank as usize];
        let mut reader = SubjectMasks::with_window(1);
        let masks = reader.of(
            self.db,
            ordinal,
            algo_id,
            crate::algorithm::common::database::database_error_of,
            self.program,
        )?;
        if !masks.is_empty() {
            mask_protein_letters(block.protein_mut(0), masks);
            self.recounted[rank as usize].store(true, Ordering::Relaxed);
        }
        Ok(())
    }
}

/// Whether stored residues hold a residue that the reports read again to recount its HSPs
/// (`recount_shown_identities`): a pyrrolysine (O) or a gap character.
pub(crate) fn x_has_recounted_residue(residues: &[u8]) -> bool {
    residues.contains(&STORED_O) || residues.contains(&STORED_GAP)
}
