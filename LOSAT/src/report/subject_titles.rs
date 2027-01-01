//! The titles of a report's subjects, by the subject index that the report's HSPs use (the rank
//! for a database's listed sequences), as their owner holds them: a report does not copy the
//! titles of the whole set.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:497-498
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2273
//! NCBI's formatter makes a subject's definition line from its Bioseq each time it writes it.

use std::sync::Arc;

use crate::blastinput::fasta_reader::FastaRecord;

use super::db_subject::ParsedSubject;

/// The stored title of a database's subject as its owner holds it until the reports are written.
#[derive(Clone, Debug)]
pub enum SubjectTitle {
    /// Its own text: the title of a sequence without parsed Seq-ids, or of one that no report
    /// shows (empty).
    Text(Arc<[u8]>),
    /// The title of the first definition line of this record
    /// ([`ParsedSubject::first_title`]), not copied: the record that the run holds for the
    /// subject's reports. Where the run puts another record in its place, the title changes with
    /// it ([`Self::let_go`], or the title of the new record), as it would keep the whole record.
    Record(Arc<ParsedSubject>),
}

impl SubjectTitle {
    /// The title of a subject that no report shows.
    pub(crate) fn empty() -> Self {
        Self::Text(Arc::from(&b""[..]))
    }

    /// The same title as its own text, where the run drops the record that holds it.
    pub(crate) fn let_go(&mut self) {
        if let Self::Record(record) = self {
            *self = record.first_title().into();
        }
    }

    /// The texts `titles` as a report's titles.
    #[cfg(test)]
    pub(crate) fn texts(titles: &[Arc<[u8]>]) -> Vec<Self> {
        titles.iter().cloned().map(Self::Text).collect()
    }
}

impl From<Vec<u8>> for SubjectTitle {
    fn from(title: Vec<u8>) -> Self {
        Self::Text(Arc::from(title))
    }
}

impl From<&[u8]> for SubjectTitle {
    fn from(title: &[u8]) -> Self {
        Self::Text(Arc::from(title))
    }
}

impl From<&Arc<ParsedSubject>> for SubjectTitle {
    fn from(record: &Arc<ParsedSubject>) -> Self {
        Self::Record(Arc::clone(record))
    }
}

impl std::ops::Deref for SubjectTitle {
    type Target = [u8];

    #[inline]
    fn deref(&self) -> &[u8] {
        match self {
            Self::Text(title) => title,
            Self::Record(record) => record.first_title(),
        }
    }
}

// As many bytes by rank as the text's pointer and length.
const _: () = assert!(std::mem::size_of::<SubjectTitle>() == std::mem::size_of::<Arc<[u8]>>());

/// The titles by subject index.
#[derive(Clone, Copy)]
pub enum SubjectTitles<'a> {
    /// Those of the records (`records[s_idx].title`): a `-subject` set, or a database's listed
    /// sequences read as records.
    Records(&'a [FastaRecord]),
    /// The titles alone (blastp's `LOSAT_X_BPLISTEDLEAN`: the sequences in no final hit list
    /// share one empty title).
    Shared(&'a [SubjectTitle]),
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
