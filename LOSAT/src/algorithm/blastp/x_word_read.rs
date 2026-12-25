//! Serial protein database passes. Keep the SeqDb's ordinal namespace and original lengths.
//! Only a previous validated read can cover an ordinal. No sequence bytes are cached here.
use crate::algorithm::tblastx::lookup::x_word_gate::Gate;
use crate::seqdb::{word_index::Words, BlockRange, SeqDb};
use anyhow::Result;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1458
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83-115,269-312
// No NCBI counterpart for the cache. Store the database keys, never the match decisions of a
// particular lookup (not even during PSI iterations or across chunks of a split query).
type Fill<'a> = dyn Fn(&[u8], &mut Words) -> bool + 'a;
pub(crate) struct ProteinWords<'a> {
    pub(crate) scheme: [u64; 4],
    pub(crate) advance: bool,
    pub(crate) hit: &'a dyn Fn(u64) -> bool,
    pub(crate) fill: &'a Fill<'a>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-505
// Both protein lookup variants have to retain the short, clamped first word. Such a subject
// goes to the existing scan every time. O and X stay distinct where the lookup distinguishes them.
pub(crate) fn with_gate<R>(
    program: u64,
    gate: Gate<'_>,
    run: impl FnOnce(&ProteinWords<'_>) -> R,
) -> R {
    let hit = |key| gate.accepts(key);
    let fill = |letters: &[u8], words: &mut Words| {
        if letters.len() < gate.width() {
            return false;
        }
        for key in gate.keys(letters) {
            words.push(key);
            if words.failed() {
                return false;
            }
        }
        true
    };
    run(&ProteinWords {
        scheme: [program, gate.width() as u64, gate.scheme(), 0],
        advance: true,
        hit: &hit,
        fill: &fill,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1458
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:286-298
// Split only within a block that SeqDb already cut at volume boundaries and excluded OIDs.
// A run of retained ordinals uses a single normal sequence read. Empty runs replay the reader's
// signed protein lengths; their diagonal exits and sink calls still occur in ordinal order.
pub(crate) enum Run<'a> {
    Read(BlockRange),
    Empty(u32, &'a [i32]),
}

impl ProteinWords<'_> {
    pub(crate) fn remember(&self, db: &SeqDb, ordinal: u32, letters: &[u8]) {
        db.word_index
            .record(ordinal, self.scheme, |words| (self.fill)(letters, words));
    }

    pub(crate) fn visit(
        &self,
        db: &SeqDb,
        range: BlockRange,
        mut apply: impl FnMut(Run<'_>) -> Result<()>,
    ) -> Result<()> {
        // A single planning buffer is bounded independently of even a damaged offset array.
        if range.len() > 1 << 20 {
            return apply(Run::Read(range));
        }
        let skip: Vec<bool> = (range.first_ordinal..range.end_ordinal())
            .map(|oid| db.word_index.excludes(oid, self.scheme, self.hit))
            .collect();
        visit_selected(db, range, &skip, apply)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1432
pub(crate) fn visit_selected(
    db: &SeqDb,
    range: BlockRange,
    skip: &[bool],
    mut apply: impl FnMut(Run<'_>) -> Result<()>,
) -> Result<()> {
    if skip.len() != range.len() as usize || !skip.contains(&true) {
        return apply(Run::Read(range));
    }
    let lengths = match db.x_protein_lengths_i32_range(range) {
        Ok(lengths) if lengths.len() == skip.len() => lengths,
        _ => return apply(Run::Read(range)),
    };
    visit_runs(range, skip, &lengths, apply)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1432
fn visit_runs(
    range: BlockRange,
    skip: &[bool],
    lengths: &[i32],
    mut apply: impl FnMut(Run<'_>) -> Result<()>,
) -> Result<()> {
    let mut start = 0;
    for group in skip.chunk_by(|a, b| a == b) {
        let end = start + group.len();
        let first_ordinal = range.first_ordinal + start as u32;
        if group[0] {
            apply(Run::Empty(first_ordinal, &lengths[start..end]))?;
        } else {
            apply(Run::Read(BlockRange {
                volume: range.volume,
                first: range.first + start as u32,
                end: range.first + end as u32,
                first_ordinal,
            }))?;
        }
        start = end;
    }
    Ok(())
}

#[cfg(test)]
#[path = "x_word_read_tests.rs"]
mod tests;
