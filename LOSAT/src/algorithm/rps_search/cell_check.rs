//! LOSAT's check of the hits that a volume's lookup table lists (`.loo`), made of a cell when a
//! query of the run first has its word. NCBI reads them unchecked, and outside its buffers where
//! one names a position that no profile has; `makeprofiledb` writes no such table.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:450-550
//!
//! A search asks for the table before it scans a query's context, outside the scan's loop, so a
//! run reads the lists of the words that its queries have and no others (a volume of CDD lists some
//! 21 MB of hits). A table that is bad in cells that no query uses is searched, as NCBI searches
//! it.

use anyhow::Result;

use super::scan::{subject_words, RpsTable};
use super::score_check::CheckedMarks;
use crate::seqdb::rps::{refused_database, RpsVolumeFiles};

/// The check of the cells of a volume's table.
#[derive(Clone, Copy)]
pub(crate) struct CellCheck<'a> {
    pub(crate) files: &'a RpsVolumeFiles,
    /// The cells whose hits a search of the run has found inside the rows and in ascending order;
    /// `None` for a volume that the set-up has not checked: every question reads the hits.
    pub(crate) checked: Option<&'a CheckedMarks>,
    /// The program of LOSAT's refusals.
    pub(crate) program: &'static str,
}

impl<'a> CellCheck<'a> {
    /// The table for a scan of `subject` (a context's letters), or the refusal of the first of its
    /// words whose cell lists a hit outside the profiles' rows.
    ///
    /// It is the file's own table unless a word's cell lists its hits not in ascending order, as
    /// the scan needs them (`RpsWordList::make`): then it is the sorted copy
    /// (`RpsVolumeFiles::sorted_table`), which gives the scan the same hits. Such a cell gets no
    /// mark, so every scan that has its word, in this mapping of the volume or a later one, comes
    /// to the copy, and the marks need no order between threads: a thread that does not see a mark
    /// yet checks the cell again, with the same result.
    #[inline(never)]
    pub(crate) fn table_for(&self, subject: &[u8]) -> Result<RpsTable<'a>> {
        let refused = |what: String| anyhow::anyhow!(refused_database(&what, self.program));
        let pv = self.files.pv();
        let mut ascending = true;
        for word in subject_words(subject) {
            if pv[word / 64] >> (word % 64) & 1 == 0
                || self.checked.is_some_and(|checked| checked.contains(word))
            {
                continue;
            }
            if !self.files.check_cell(word).map_err(refused)? {
                ascending = false;
            } else if let Some(checked) = self.checked {
                checked.insert(word);
            }
        }
        let (cells, overflow) = if ascending {
            self.files.file_table()
        } else {
            self.files.sorted_table().map_err(refused)?
        };
        Ok(RpsTable {
            cells,
            overflow,
            pv,
        })
    }

    /// The table as the file has it, for a scan that takes a word's hits in the order of its cell
    /// (`wordfinder::RpsScanPlan`).
    pub(crate) fn file_table(&self) -> RpsTable<'a> {
        let (cells, overflow) = self.files.file_table();
        RpsTable {
            cells,
            overflow,
            pv: self.files.pv(),
        }
    }
}

#[cfg(test)]
#[path = "cell_check_tests.rs"]
mod tests;
