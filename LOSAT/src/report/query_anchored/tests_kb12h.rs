//! The frame of the query's row in the query-anchored formats (line RG-KB item 12h-r2,
//! `prepare_rows`): NCBI gives a row a frame only where its width in the merged map is 3
//! (`frame[row]`), whatever the program, so a BLASTX section whose merge sets no widths (its only
//! subject the query's own nucleotide Bioseq) has the frame 0 on the query's row and shows none of
//! the query's masks of a frame (`blast_formatter` case `kb12h_bxd_r2_1`). A query row of width 3
//! has `s_GetFrame`'s frame of its positions (review rv_f55 LOW-1): on the plus strand that of its
//! first position, also where it is not the group's (a BLASTP section's nucleotide query row, a
//! BLASTX HSP of length 0 in the first group); on the minus strand that of its last position
//! counted from the end of the query's record, also where it is not the group's (an HSP whose
//! query row starts with a gap, in the group of the record's length; review rv_g56 LOW-1, line
//! RG-KB item 12h-mfr).

use super::aln_vec::{AlnMap, MapBuffers};
use super::{prepare_rows, Denseg, Mask, SeqKey, Sequences};
use crate::algorithm::tblastx::report::DisplayCode;
use crate::core::subject_pos::WidePositions;

/// A nucleotide query of 12 letters with a mask of frame +2 on its first 6, and a subject (the
/// query's own Bioseq, or a protein of 4 residues).
struct Rows {
    subject: &'static [u8],
    subject_protein: bool,
}

const QUERY: &[u8] = b"ATGGCCAAGTTT";

impl Sequences for Rows {
    fn letters(&self, seq: SeqKey, from: u64, to: u64, out: &mut Vec<u8>) {
        let letters = match seq {
            SeqKey::Query => QUERY,
            SeqKey::Subject(_) => self.subject,
            SeqKey::Row(_) => unreachable!("no query row of another sequence"),
        };
        out.extend_from_slice(&letters[from as usize..=to as usize]);
    }

    fn is_protein(&self, seq: SeqKey) -> bool {
        seq != SeqKey::Query && self.subject_protein
    }

    fn genetic_code(&self, _master: bool) -> Option<DisplayCode> {
        Some(DisplayCode::new(
            &crate::utils::genetic_code::GeneticCode::try_from_id(1).expect("genetic code 1"),
        ))
    }

    fn label(&self, _seq: SeqKey, _out: &mut Vec<u8>) {}

    fn masks(&self, seq: SeqKey, out: &mut Vec<Mask>) {
        if seq == SeqKey::Query {
            out.push((0, 5, 2));
        }
    }

    fn rows_match(&self, a: SeqKey, b: SeqKey) -> bool {
        a == b
    }
}

/// The frame that `prepare_rows` gives each row of a one-segment map of the query and subject 0
/// with the widths `widths` (none: every row 1) and `len` columns, the query's row from
/// `query_start` on its plus strand or not (`query_plus`), of a query record of `query_length`
/// letters.
fn row_frames(
    rows: &Rows,
    widths: Vec<u32>,
    len: u32,
    (query_start, query_plus): (u32, bool),
    query_length: usize,
) -> Vec<Option<i8>> {
    let ds = Denseg {
        ids: vec![SeqKey::Query, SeqKey::Subject(0)],
        lens: vec![len],
        starts: vec![query_start, 0],
        wide: WidePositions::default(),
        plus: vec![query_plus, true],
        widths,
    };
    let mut buffers = MapBuffers::default();
    let map = AlnMap::new_in(&ds, &mut buffers).unwrap();
    let data = prepare_rows(
        &map,
        60,
        query_length,
        rows,
        &crate::report::pairwise::PlainRows,
    )
    .expect("the rows");
    data.masked
        .iter()
        .map(|masked| masked.map(|(_, frame)| frame))
        .collect()
}

#[test]
fn a_query_row_of_width_1_has_the_frame_0_in_a_translated_group() {
    // The BLASTX section of a subject that is the query's own Bioseq: no protein in the merge, so
    // no widths; its query row has the frame 0 in any group, not +2 (the mask of frame +2 does
    // not show).
    let rows = Rows {
        subject: QUERY,
        subject_protein: false,
    };
    assert_eq!(
        row_frames(&rows, Vec::new(), 12, (0, true), 12),
        [Some(0), Some(0)]
    );
}

#[test]
fn a_plus_query_row_of_width_3_has_the_frame_of_its_first_position() {
    // BLASTX with a protein subject: the merge gives the query's row the width 3 and the
    // subject's 1 (lengths in residues). In a group of a plus frame its first position is in
    // that frame; NCBI's `s_GetFrame` reads the position, not the group nor the record's length.
    let rows = Rows {
        subject: b"MAKF",
        subject_protein: true,
    };
    let frame = |len, start, length| row_frames(&rows, vec![3, 1], len, (start, true), length);
    assert_eq!(frame(4, 0, 12), [Some(1), Some(0)]);
    assert_eq!(frame(3, 2, 12), [Some(3), Some(0)]);
    // A first position at 1 mod 3 (a BLASTP section's nucleotide query row, a BLASTX HSP of
    // length 0 of frame +2 in the first group, an HSP whose query row starts with a gap in the
    // group of a minus frame): +2.
    assert_eq!(frame(3, 1, 12), [Some(2), Some(0)]);
    assert_eq!(frame(3, 1, 13), [Some(2), Some(0)]);
}

#[test]
fn a_minus_query_row_of_width_3_has_the_frame_of_its_last_position() {
    // BLASTX's minus frames (`fForceTranslation`): the row on the minus strand has the frame of
    // its last position counted from the record's end, `-((length - stop - 1) % 3 + 1)`.
    let rows = Rows {
        subject: b"MAKF",
        subject_protein: true,
    };
    let frame = |len, start, length| row_frames(&rows, vec![3, 1], len, (start, false), length);
    // A record of 12 letters: positions 0..=11 end at 11 (-1), 1..=9 at 9 (-3).
    assert_eq!(frame(4, 0, 12), [Some(-1), Some(0)]);
    assert_eq!(frame(3, 1, 12), [Some(-3), Some(0)]);
    // A record of 13 letters, whose HSPs with a query row that starts with a gap are in the group
    // -(13 % 3 + 1) = -2 (`HspStrands::master_frame`): a row that ends at 9 has its HSP's frame
    // -1, not the group's; one that ends at 11 has -2.
    assert_eq!(frame(3, 1, 13), [Some(-1), Some(0)]);
    assert_eq!(frame(4, 0, 13), [Some(-2), Some(0)]);
}

#[test]
fn a_subject_row_of_width_3_has_no_frame_of_a_mask() {
    // TBLASTN's widths (the query a protein): the query's row has the frame 0 in any group, the
    // subject's row of width 3 none that a subject's mask has.
    let rows = Rows {
        subject: QUERY,
        subject_protein: false,
    };
    assert_eq!(
        row_frames(&rows, vec![1, 3], 4, (0, true), 12),
        [Some(0), None]
    );
}
