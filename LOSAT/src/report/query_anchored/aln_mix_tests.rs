use super::super::tests_t3c_self::random_self_sections;
use super::{AddFlags, Hsps, Ix, Mix, MixError, MixMatch, MixSeq};
use crate::core::subject_pos::WidePositions;
use std::collections::BTreeMap;
use std::mem::size_of;

/// The merge's state per match and per sequence stays at or below its size before the exact
/// merge of located queries (usize indices: `MixMatch` 48 bytes, a place of a `match_list` 8,
/// `MixSeq` 136 on a 64-bit target), so that the query-anchored reports (`-outfmt 1` to 4) use
/// no more memory per match than before: `Ix` keeps the indices in 32 bits.
#[test]
fn the_merge_keeps_its_indices_in_32_bits() {
    assert_eq!(size_of::<Option<Ix>>(), 4);
    assert!(size_of::<MixMatch>() <= 40, "{}", size_of::<MixMatch>());
    assert!(size_of::<MixSeq>() <= 120, "{}", size_of::<MixSeq>());
}

/// `Ix` gives back the index it was made of, at both ends of its range.
#[test]
fn ix_keeps_its_index() {
    for index in [0, 1, 4_096, u32::MAX as usize - 1] {
        assert_eq!(Ix::new(index).get(), index);
    }
}

/// An index that does not fit 32 bits stops the merge loudly (the bound at `Ix`).
#[test]
#[should_panic(expected = "fits 32 bits")]
fn ix_refuses_an_index_beyond_32_bits() {
    let _ = Ix::new(u32::MAX as usize);
}

/// The rows of the merge of the HSPs `group` of a TBLASTX section where `x_Merge` ends, and its
/// end.
fn merged_rows(hsps: &Hsps, group: &[usize]) -> (Vec<MixSeq>, Result<(), MixError>) {
    let mut mix = Mix {
        seqs: Vec::new(),
        order: Vec::new(),
        by_key: BTreeMap::new(),
        matches: Vec::new(),
        wide_match_starts: WidePositions::default(),
        segs: Vec::new(),
        ds_cnt: 0,
        extra_rows: Vec::new(),
        rows: Vec::new(),
        segments: Vec::new(),
        query_width: hsps.query_width,
        subject_width: hsps.subject_width,
        translate_nuc_to_nuc: hsps.translate_nuc_to_nuc,
        contains_aa: false,
        contains_na: false,
        add_flags: AddFlags::PreserveRows,
        query_bioseq: hsps.query_bioseq,
        copies: Vec::new(),
        single_refseq: true,
        independent_dss: false,
        merge_seg: None,
    };
    for &index in group {
        let hsp = hsps.hsp(index);
        mix.add(hsp, hsps.add_flags(hsp.strands))
            .expect("an HSP of the section");
    }
    let end = mix.merge();
    (mix.seqs, end)
}

/// A search's TBLASTX section with the query's own Bioseq (line WQA item D63-sh1, #2271): each row
/// of the merge holds the starts of one frame, whatever the frames of its own HSPs, so where a
/// match's walk finds the next start behind its own position (`MixError::NcbiWrapsLength`) it lies
/// whole codons behind, and NCBI never ends (there).
#[test]
fn a_tblastx_row_holds_the_starts_of_one_frame() {
    let mut wraps = 0;
    random_self_sections(60_000, |hsps, rows| {
        for group in hsps.groups().iter().filter(|group| !group.is_empty()) {
            let (seqs, end) = merged_rows(hsps, group);
            wraps += usize::from(matches!(end, Err(MixError::NcbiWrapsLength)));
            // (The start that `Start iterator already exists` leaves behind is not one of the
            // merge: NCBI's run ends at it.)
            if matches!(end, Err(MixError::NcbiThrows(_))) {
                continue;
            }
            for seq in &seqs {
                let mut frames = seq.starts.keys().map(|start| start % 3);
                let first = frames.next();
                assert!(frames.all(|frame| Some(frame) == first), "{rows:?}");
            }
        }
    });
    assert!(wraps > 0);
}
