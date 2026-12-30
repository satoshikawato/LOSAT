//! The titles of a report's subjects, by the subject index that the report's HSPs use (the rank
//! for a database's listed sequences), as their owner holds them: a report does not copy the
//! titles of the whole set.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:497-498
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2273
//! NCBI's formatter makes a subject's definition line from its Bioseq each time it writes it.

use std::sync::Arc;

use crate::blastinput::fasta_reader::FastaRecord;

/// The titles by subject index.
#[derive(Clone, Copy)]
pub enum SubjectTitles<'a> {
    /// Those of the records (`records[s_idx].title`): a `-subject` set, or a database's listed
    /// sequences read as records.
    Records(&'a [FastaRecord]),
    /// The titles alone (blastp's `LOSAT_X_BPLISTEDLEAN`: the sequences in no final hit list
    /// share one empty title).
    Shared(&'a [Arc<[u8]>]),
}

impl<'a> SubjectTitles<'a> {
    /// No titles.
    pub(crate) const NONE: Self = Self::Shared(&[]);

    /// The title of the subject `s_idx`, if it has one here.
    pub(crate) fn get(self, s_idx: usize) -> Option<&'a [u8]> {
        match self {
            Self::Records(records) => records.get(s_idx).map(|record| &record.title[..]),
            Self::Shared(titles) => titles.get(s_idx).map(|title| &title[..]),
        }
    }

    pub(crate) fn len(self) -> usize {
        match self {
            Self::Records(records) => records.len(),
            Self::Shared(titles) => titles.len(),
        }
    }
}
