//! How each format of a call that writes several reads the subjects in its run alone, a process of
//! its own in NCBI, and which formats so need a model of that run beside the call's, which is that
//! of its first format.

use super::database::{prefetch_seqs_limit, CopyReads, PrefetchFormat};

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753 (cited at
// `database::FormatBatches`)
/// What decides which subjects the run alone of a format loads, and where: two formats of a call
/// whose values are [`AloneReads::alike`] make the same loads, so the texts of the one's are the
/// other's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct AloneReads {
    /// The format as its batches' prefetch asks it.
    pub(crate) batches: PrefetchFormat,
    /// How its reports read the copies of one record.
    pub(crate) copies: CopyReads,
}

impl AloneReads {
    /// Of a format of a program whose reports all read each copy of a record (BLASTN, TBLASTN).
    pub(crate) fn of_each_copy(batches: PrefetchFormat) -> Self {
        AloneReads {
            batches,
            copies: CopyReads::Each,
        }
    }

    /// Whether the runs alone of the two formats make the same loads at the limit `limit`: their
    /// batches prefetch alike and they read the copies of a record alike.
    pub(crate) fn alike(self, other: AloneReads, limit: Option<i32>) -> bool {
        self.batches.batches_as(other.batches, limit) && self.copies == other.copies
    }

    /// The run of its own, by the format's index in the call, of each of the call's formats
    /// `formats` (in order) that reads otherwise than the first; `None` for the others. A format
    /// that is given one writes none of the texts of the first format's reads, but those of its
    /// own run's (`report::diag_log::Posts::other_answer`, `write_own`, `led_by`). The one owner
    /// of that for the programs whose formats each are a throw answer of their own (BLASTN,
    /// BLASTX, TBLASTN and TBLASTX). A call of one format asks no environment.
    pub(crate) fn own_runs(
        formats: impl ExactSizeIterator<Item = AloneReads>,
    ) -> Vec<Option<usize>> {
        if formats.len() < 2 {
            return vec![None; formats.len()];
        }
        let limit = prefetch_seqs_limit();
        let mut first = None;
        formats
            .enumerate()
            .map(|(index, format)| {
                let first = *first.get_or_insert(format);
                (!format.alike(first, limit)).then_some(index)
            })
            .collect()
    }
}
