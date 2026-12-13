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

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:184-190
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:938-1017
// The read-only matrix used by ungapped extension. A dictionary stores
// only its distinct values. With many distinct rows the same layout
// instead holds one row per concatenated position. Only the storage is
// narrower: convert back to Int4 before any addition or comparison.
// Keep all scores of any one position together on a 64-byte cache line.
#[repr(align(64))]
struct ShortRow([i16; BLASTAA_SIZE]);

pub(super) struct PackedScoreRows {
    values: Vec<ShortRow>,
}

impl PackedScoreRows {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1131-1158
    // One allocation per active volume, independent of the thread count.
    // Check even the gap, stop and sentinel columns. An unrepresentable
    // score, a large mapping or a failed reservation leaves the existing
    // Int4 path intact. DELTA uses its retained domain dictionary.
    pub(super) fn for_volume(
        rows: &[Row],
        shared: Option<&SharedScoreRows>,
        frame_letters: usize,
    ) -> Option<Self> {
        const MAX_BYTES: usize = 48 * 1024 * 1024;
        if frame_letters < RPS_BUCKET_SIZE || rows.len() <= RPS_BUCKET_SIZE {
            return None;
        }
        let source = shared.map_or(rows, |bank| bank.values.as_slice());
        if source.len() > MAX_BYTES / std::mem::size_of::<ShortRow>() {
            return None;
        }
        let mut values = Vec::new();
        values.try_reserve_exact(source.len()).ok()?;
        for row in source {
            let mut packed = [0i16; BLASTAA_SIZE];
            for (dst, &value) in packed.iter_mut().zip(row) {
                *dst = i16::try_from(value).ok()?;
            }
            values.push(ShortRow(packed));
        }
        Some(Self { values })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1104-1157
    #[inline(always)]
    pub(super) fn score(&self, index: usize, residue: u8) -> i32 {
        i32::from(self.values[index].0[usize::from(residue)])
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:184-190
// Select the position-to-row mapping once per frame through dispatch on
// the source type. Dictionary order is that of SharedScoreRows::build.
pub(super) trait PackedIndex: PssmRows {
    fn packed_index(&self, pos: usize) -> usize;
}

impl PackedIndex for SharedScoreRows {
    #[inline(always)]
    fn packed_index(&self, pos: usize) -> usize {
        usize::from(self.ids[pos])
    }
}

impl PackedIndex for super::RpsRowsWhole<'_> {
    #[inline(always)]
    fn packed_index(&self, pos: usize) -> usize {
        pos
    }
}

#[cfg(test)]
#[path = "score_rows_tests.rs"]
mod tests;
