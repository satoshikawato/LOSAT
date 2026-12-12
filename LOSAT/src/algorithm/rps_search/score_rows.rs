//! Shared score rows for a multi-query RPS volume.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:184-190
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:938-1017
//!
//! The word finder's extensions often visit the same profile regions for
//! hundreds of different frames. In a bucket of 2,048 positions, each
//! direction of an extension reads one score from each 112-byte row. With
//! repeated PSSM rows, the same bucket can be addressed by 4 KiB of row
//! numbers plus a dictionary shared by the volume's workers. No score,
//! profile position, or sentinel is removed from the logical matrix.

use crate::algorithm::pssm_search::rows::PssmRows;
use crate::core::blast_util::BLASTAA_SIZE;
use crate::seqdb::rps::RPS_BUCKET_SIZE;
use std::collections::hash_map::Entry;
use std::collections::HashMap;

type Row = [i32; BLASTAA_SIZE];

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:184-190
/// The row number at every concatenated position, and the complete original
/// Int4 rows. Only the number is narrowed. The dictionary includes every
/// letter (ambiguities and stop included) in the equality comparison.
pub(super) struct SharedScoreRows {
    ids: Vec<u16>,
    values: Vec<Row>,
}

impl SharedScoreRows {
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1131-1158
    /// Build once before distributing the frames. Keep the direct mapped
    /// matrix for short batches, matrices fitting a bucket, and volumes
    /// without enough repeated rows. These tests only select a representation.
    pub(super) fn for_volume(rows: &[Row], frame_letters: usize) -> Option<Self> {
        if frame_letters < RPS_BUCKET_SIZE {
            return None;
        }
        Self::build(rows)
    }

    /// Iterative DELTA searches the same volume over many single-query calls.
    /// Keep at most 8 MiB of row indices for such a run, plus the existing
    /// limit of 65,536 complete rows. Larger volumes use the original mapping.
    pub(super) fn for_domain(rows: &[Row]) -> Option<Self> {
        if rows.len() > 4 * 1024 * 1024 {
            return None;
        }
        Self::build(rows)
    }

    fn build(rows: &[Row]) -> Option<Self> {
        if rows.len() <= RPS_BUCKET_SIZE {
            return None;
        }
        // Keep at most a quarter as many distinct rows and at most 2^16.
        // A high-diversity matrix abandons the build after a bounded prefix.
        let max_values = (rows.len() / 4).min(usize::from(u16::MAX) + 1);
        let mut map = HashMap::<&Row, u16>::new();
        let mut values = Vec::new();
        let mut ids = Vec::new();
        for row in rows {
            let id = match map.entry(row) {
                Entry::Occupied(entry) => *entry.get(),
                Entry::Vacant(entry) => {
                    if values.len() == max_values {
                        return None;
                    }
                    let id = values.len() as u16;
                    values.push(*row);
                    entry.insert(id);
                    id
                }
            };
            ids.push(id);
        }
        // The search retains no hash table and does no hashing per query.
        Some(Self { ids, values })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:938-1017
impl PssmRows for SharedScoreRows {
    #[inline(always)]
    fn row(&self, pos: usize) -> &Row {
        let id = usize::from(self.ids[pos]);
        // SAFETY: for_volume writes an id only after appending its row.
        // Both vectors are private and immutable for the whole search.
        unsafe { self.values.get_unchecked(id) }
    }

    #[inline(always)]
    fn len(&self) -> usize {
        self.ids.len()
    }
}

#[cfg(test)]
#[path = "score_rows_tests.rs"]
mod tests;
