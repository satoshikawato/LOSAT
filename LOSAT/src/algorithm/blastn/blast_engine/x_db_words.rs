//! Read elision for a *previously searched* block of this open, immutable database.
//! The first pass takes every normal read and search. Only a complete prior block can
//! be excluded, and a positive or unknown result always runs the unmodified kernel.
//! No database filter, search-space reduction, new scan stride or new seed rule.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1443
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1624-1667

use super::super::mb_index_seeds::IndexSeeds;
use super::super::prelim_subject::ScanBatch;
use crate::algorithm::blastn::disc_lookup::{compute_discontiguous_index, DiscTemplateType};
use crate::algorithm::blastn::lookup::{NaLookupTable, PvDirectLookup, TwoStageLookup};
use crate::seqdb::{BlockRange, SeqDb, SequenceBlock};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1624-1667
#[derive(Clone, Copy)]
enum Table<'a> {
    Megablast(&'a IndexSeeds<'a>),
    TwoStage(&'a TwoStageLookup),
    Direct(&'a PvDirectLookup),
    Standard(&'a NaLookupTable),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:707-726
// A single presence vector covers both templates. A key for the other template
// can keep an extra block, never remove a block with a match.
#[derive(Clone, Copy)]
struct Shape {
    width: usize,
    first: DiscTemplateType,
    second: DiscTemplateType,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:2202-2273
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_nalookup.h:540-588
impl Shape {
    // All starts, including those across a word-finder chunk boundary, but never
    // across two subjects. Read only the ncbi2na symbols, not the final length bits.
    fn enumerate(self, packed: &[u8], length: usize, mut push: impl FnMut(u64) -> bool) -> bool {
        if !(1..=21).contains(&self.width) || length.div_ceil(4) > packed.len() {
            return false;
        }
        let mask = (1u64 << (2 * self.width)) - 1;
        let mut word = 0u64;
        for i in 0..length {
            let code = (packed[i / 4] >> (6 - 2 * (i % 4))) & 3;
            word = ((word << 2) | u64::from(code)) & mask;
            if i + 1 < self.width {
                continue;
            }
            if self.first == DiscTemplateType::Contiguous {
                if !push(word) {
                    return false;
                }
            } else {
                if !push(u64::from(compute_discontiguous_index(word, self.first))) {
                    return false;
                }
                if self.second != DiscTemplateType::Contiguous
                    && !push(u64::from(compute_discontiguous_index(word, self.second)))
                {
                    return false;
                }
            }
        }
        true
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1420-1443
#[derive(Clone, Copy)]
pub(in super::super) struct Probe<'a> {
    table: Table<'a>,
    shape: Shape,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1624-1667
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1420-1443
impl<'a> Probe<'a> {
    pub(in super::super) fn new(scan: &ScanBatch<'a>, special: bool) -> Option<Self> {
        // Preserve per-subject calculations, mask reads and all diagnostic paths.
        if special
            || scan.batch.db_mask.is_some()
            || scan.neg_window != 0
            || scan.diagnostics
            || scan.batch.verbose
            || scan.timing_enabled
        {
            return None;
        }
        let mut shape = Shape {
            width: scan.lut_word_length,
            first: DiscTemplateType::Contiguous,
            second: DiscTemplateType::Contiguous,
        };
        let table = if let Some(index) = scan.batch.mb_index {
            Table::Megablast(index)
        } else if let Some(two) = scan.two_stage_lookup_ref {
            if let Some(disc) = two.disc() {
                if !matches!(shape.width, 16 | 18 | 21)
                    || disc.template_type == DiscTemplateType::Contiguous
                    || (disc.two_templates
                        && disc.second_template_type == DiscTemplateType::Contiguous)
                {
                    return None;
                }
                shape.first = disc.template_type;
                if disc.two_templates {
                    shape.second = disc.second_template_type;
                }
            }
            Table::TwoStage(two)
        } else if let Some(direct) = scan.pv_direct_lookup_ref {
            Table::Direct(direct)
        } else {
            // A parent with no table (e.g. split input) cannot reject a block.
            Table::Standard(scan.na_lookup_ref?)
        };
        Some(Self { table, shape })
    }

    // No NCBI counterpart: an internal key for the exact subject-word encoding.
    // The presence vector and its compression belong to the current query only.
    fn scheme(self) -> [u64; 4] {
        if matches!(self.table, Table::Megablast(_)) {
            return [2, 0, 0, 0];
        }
        [
            1,
            self.shape.width as u64,
            self.shape.first as u64,
            self.shape.second as u64,
        ]
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:41-79,1386-1418
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:859-875
    pub(super) fn excludes(self, db: &SeqDb, range: BlockRange) -> bool {
        db.word_index
            .excludes(range, self.scheme(), |key| match self.table {
                Table::Megablast(index) => !index.verified_empty(key as u32),
                Table::TwoStage(table) => table.has_hits(key),
                Table::Direct(table) => table.has_hits(key),
                Table::Standard(table) => !table.get_hits_checked(key).is_empty(),
            })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1432
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    // Revisit the block in memory only when the cache requests it, after all of
    // its original reads and decodes succeeded. Never cache the stop marker.
    pub(super) fn record(self, db: &SeqDb, range: BlockRange, block: &SequenceBlock) {
        if block.stopped_at_negative() || block.len() != range.len() as usize {
            return;
        }
        db.word_index.record(range, self.scheme(), |words| {
            for i in 0..block.len() {
                let Ok((packed, length)) = block.nucleotide_packed_len(i) else {
                    return false;
                };
                if length == 0 {
                    continue;
                }
                if matches!(self.table, Table::Megablast(_)) {
                    // Cache only validated ordinals, never the prior query's decision.
                    words.push(u64::from(range.first_ordinal + i as u32));
                    if words.failed() {
                        return false;
                    }
                } else if !self.shape.enumerate(packed, length, |key| {
                    words.push(key);
                    !words.failed()
                }) {
                    return false;
                }
            }
            true
        });
    }
}

#[cfg(test)]
#[path = "x_db_words_tests.rs"]
mod tests;
