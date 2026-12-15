//! The query-anchored rows of a database subject that shows a shorter holder's letters (line DBID
//! hr-2): each segment reads what NCBI's `GetSeqString` reads of the holder's vector
//! (`Sequences::size`, `AlnMap::seq_string`), as outfmt 0's rows do
//! (`row_letters::shown_subject_row`).

use super::aln_vec::{AlnMap, MapBuffers, WideRows};
use super::{Denseg, Mask, SeqKey, Sequences, DENSEG_GAP};
use crate::core::subject_pos::WidePositions;

/// A query and a subject's holder, whose vector has `size` letters where the subject is held.
struct Held {
    query: &'static [u8],
    holder: &'static [u8],
    size: Option<u64>,
}

impl Sequences for Held {
    fn letters(&self, seq: SeqKey, from: u64, to: u64, out: &mut Vec<u8>) {
        let letters = match seq {
            SeqKey::Query => self.query,
            SeqKey::Subject(_) => self.holder,
            SeqKey::Row(_) => unreachable!("no query row of another sequence"),
        };
        let end = (to as usize + 1).min(letters.len());
        out.extend_from_slice(letters.get(from as usize..end).unwrap_or_default());
    }

    fn size(&self, seq: SeqKey) -> Option<u64> {
        match seq {
            SeqKey::Query => None,
            SeqKey::Subject(_) => self.size,
            SeqKey::Row(_) => unreachable!("no query row of another sequence"),
        }
    }

    fn label(&self, _seq: SeqKey, _out: &mut Vec<u8>) {}

    fn masks(&self, _seq: SeqKey, _out: &mut Vec<Mask>) {}

    // No masks (`masks`), so `fill_loc_list` asks no relation.
    fn rows_match(&self, a: SeqKey, b: SeqKey) -> bool {
        a == b
    }
}

/// Query 0..=8 against subject 0..=7 on the strand `plus` of the subject: 4 aligned columns, one
/// query letter against a gap, 4 aligned columns (on the minus strand the first segment reads
/// the subject's 4..=7, the last its 0..=3).
fn denseg(plus: bool) -> Denseg {
    let subject = if plus {
        [0, DENSEG_GAP, 4]
    } else {
        [4, DENSEG_GAP, 0]
    };
    Denseg {
        ids: vec![SeqKey::Query, SeqKey::Subject(0)],
        lens: vec![4, 1, 4],
        starts: vec![0, subject[0], 4, subject[1], 5, subject[2]],
        wide: WidePositions::default(),
        plus: vec![true, plus],
        widths: Vec::new(),
    }
}

fn subject_row(plus: bool, size: Option<u64>) -> Vec<u8> {
    let ds = denseg(plus);
    let mut buffers = MapBuffers::default();
    let map = AlnMap::new_in(&ds, &mut buffers).unwrap();
    let held = Held {
        query: b"ACGTACGTA",
        holder: b"AACCGG",
        size,
    };
    map.whole_aln_seq_string(1, 0, &held, &mut WideRows::default())
        .unwrap()
        .buffer
}

#[test]
fn a_minus_row_of_a_held_subject_reads_nothing_of_a_segment_past_the_holders_end() {
    // The holder's 6 letters: the first segment (4..=7) ends past them, so `GetSeqData(size -
    // to - 1, size - from)` wraps and reads nothing; the last (0..=3) reads AACC, reverse
    // complemented.
    assert_eq!(subject_row(false, Some(6)), b"-----GGTT");
    // A subject's own letters (no size) would read the holder's 4..=5 of the first segment.
    assert_eq!(subject_row(false, None), b"CC---GGTT");
}

#[test]
fn a_plus_row_of_a_held_subject_reads_up_to_the_holders_end() {
    assert_eq!(subject_row(true, Some(6)), b"AACC-GG--");
    assert_eq!(subject_row(true, None), b"AACC-GG--");
}

/// One segment of length 0 at position 0 of both rows (a BLASTX HSP of length 0,
/// `serial::seqalign::empty_row_segments`), the subject on the strand `plus`: the subject row's
/// letters where its vector has `size` letters.
fn empty_subject_row(plus: bool, size: Option<u64>) -> Vec<u8> {
    let ds = Denseg {
        ids: vec![SeqKey::Query, SeqKey::Subject(0)],
        lens: vec![0],
        starts: vec![0, 0],
        wide: WidePositions::default(),
        plus: vec![true, plus],
        widths: Vec::new(),
    };
    let mut buffers = MapBuffers::default();
    let map = AlnMap::new_in(&ds, &mut buffers).unwrap();
    let held = Held {
        query: b"ACGTACGTA",
        holder: b"AACCGG",
        size,
    };
    let mut out = Vec::new();
    let mut reads = Vec::new();
    // `GetWholeAlnSeqString`'s `stop = start + len - 1` of the segment: `u64::MAX` at 0 on a
    // subject row (`AlignRow::Subject`).
    map.seq_string_reads(1, |from, to| {
        reads.push((from, to));
        map.seq_string(1, from, to, &held, &mut out)
    })
    .unwrap();
    assert_eq!(reads, [(0, u64::MAX)]);
    out
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:287-313
#[test]
fn a_segment_of_length_0_at_position_0_reads_nothing_with_or_without_a_size() {
    // `GetSeqData(0, 0)` on the plus strand, `GetSeqData(size, size)` on the minus strand.
    for plus in [true, false] {
        for size in [Some(6), Some(0), None] {
            assert_eq!(
                empty_subject_row(plus, size),
                b"",
                "plus {plus} size {size:?}"
            );
        }
    }
}
