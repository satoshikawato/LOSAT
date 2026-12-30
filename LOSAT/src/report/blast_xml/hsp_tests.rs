use super::*;

fn mask(from: i32, to: i32) -> QueryMask {
    QueryMask { from, to, frame: 0 }
}

/// The segments over the columns `ranges` of `row`: a gap of the query where they show `-`.
fn segments_of(row: &[u8], ranges: &[(usize, usize)]) -> Vec<Segment> {
    let segment = |&(start, stop): &(usize, usize)| Segment {
        start,
        stop,
        query: row[start] != b'-',
    };
    ranges.iter().map(segment).collect()
}

fn masked(row: &[u8], segments: &[(usize, usize)], first: i32, masks: &[QueryMask]) -> String {
    let (mut out, mut columns) = (Vec::new(), Vec::new());
    mask_query_row(
        row,
        &segments_of(row, segments),
        first,
        1,
        masks,
        0,
        MaskLetter::Fixed(b'X'),
        &mut out,
        &mut columns,
    );
    String::from_utf8(out).expect("ASCII")
}

#[test]
fn round6_rounds_to_six_digits_and_ties_to_even() {
    assert_eq!(round6(255.7579999), 255.758);
    assert_eq!(round6(5.303258e-94), 5.30326e-94);
    assert_eq!(round6(448.0104), 448.01);
    // exact ties go to the even digit, as glibc's printf does
    assert_eq!(round6(1234565.0), 1234560.0);
    assert_eq!(round6(1234575.0), 1234580.0);
    assert_eq!(round6(0.0), 0.0);
    assert_eq!(round6(1e-5), 1e-5);
    assert_eq!(round6(10.0), 10.0);
    assert_eq!(round6(123456789.0), 123457000.0);
}

#[test]
fn recount_counts_letters_and_positives() {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let mut midline = Vec::new();
    // identity, I/V positive, A/W not, J/V positive (XML only), gap columns, identity
    let (identity, positive) = recount(b"MIAJ-UK", b"MVWVK-K", Some(&matrix), false, &mut midline);
    assert_eq!(String::from_utf8(midline).unwrap(), "M+ +  K");
    assert_eq!((identity, positive), (2, 4));
}

#[test]
fn blastn_recount_has_equal_identity_and_positive() {
    let mut midline = Vec::new();
    let (identity, positive) = recount(b"ACGT-AC", b"ACCTTAC", None, true, &mut midline);
    assert_eq!(String::from_utf8(midline).unwrap(), "|| | ||");
    assert_eq!((identity, positive), (5, 5));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:314-328
// An HSP of a BLASTN archive whose subject Bioseq is no nucleotide (probe `c_n_eaa` of agent
// 5A4): NCBI's null matrix, and `kIsBlastn` false, keep each identity's letter.
#[test]
fn an_hsp_that_is_no_blastn_pair_keeps_its_identities_letters_with_no_matrix() {
    let mut midline = Vec::new();
    let (identity, positive) = recount(b"ACGT-AC", b"ACCTTAC", None, false, &mut midline);
    assert_eq!(String::from_utf8(midline).unwrap(), "AC T AC");
    assert_eq!((identity, positive), (5, 5));
}

#[test]
fn a_mask_inside_the_hsp_replaces_the_letters() {
    // HSP of query positions 10..=17 (first = 10) with a gap column: columns 0-2, gap, 4-8.
    let row = b"ACD-EFGHI";
    let segments = [(0, 2), (3, 3), (4, 8)];
    // mask positions 11..=12 -> columns 1, 2
    assert_eq!(masked(row, &segments, 10, &[mask(11, 12)]), "AXX-EFGHI");
    // mask positions 12..=13 spans the gap column (kept as '-')
    assert_eq!(masked(row, &segments, 10, &[mask(12, 13)]), "ACX-XFGHI");
}

#[test]
fn a_mask_starting_before_the_hsp_is_dropped_whole() {
    let row = b"ACDEFGHI";
    let segments = [(0, 7)];
    // the mask 8..=12 covers the HSP's first positions 10-12 but starts before it
    assert_eq!(masked(row, &segments, 10, &[mask(8, 12)]), "ACDEFGHI");
    // a mask starting inside and running past the end is cut at the last column
    assert_eq!(masked(row, &segments, 10, &[mask(15, 40)]), "ACDEFXXX");
    // a mask wholly outside is ignored
    assert_eq!(masked(row, &segments, 10, &[mask(30, 40)]), "ACDEFGHI");
}

#[test]
fn the_lower_case_mask_letter_keeps_a_star() {
    // XML2: `tolower`, which leaves `*` and the gap as they are (tblastx_db_gc HSP 14)
    let (mut out, mut columns) = (Vec::new(), Vec::new());
    mask_query_row(
        b"AC*-EF",
        &segments_of(b"AC*-EF", &[(0, 2), (3, 3), (4, 5)]),
        0,
        1,
        &[mask(0, 3)],
        0,
        MaskLetter::Lower,
        &mut out,
        &mut columns,
    );
    assert_eq!(out, b"ac*-eF");
}

#[test]
fn masks_of_another_frame_are_ignored() {
    let (mut out, mut columns) = (Vec::new(), Vec::new());
    let masks = [QueryMask {
        from: 11,
        to: 12,
        frame: 1,
    }];
    mask_query_row(
        b"ACDEF",
        &segments_of(b"ACDEF", &[(0, 4)]),
        10,
        1,
        &masks,
        0,
        MaskLetter::Fixed(b'X'),
        &mut out,
        &mut columns,
    );
    assert_eq!(out, b"ACDEF");
    mask_query_row(
        b"ACDEF",
        &segments_of(b"ACDEF", &[(0, 4)]),
        10,
        1,
        &masks,
        1,
        MaskLetter::Fixed(b'N'),
        &mut out,
        &mut columns,
    );
    assert_eq!(out, b"ANNEF");
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:410-412
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:433-435
#[test]
fn a_row_of_an_empty_range_shows_no_mask() {
    // The BLASTX query row of a hand-made archive whose plus-frame segments run from its high
    // end (nucleotides 11-91, a gap, 2-10; blast_formatter case bfsh_bxm_5): its `GetSeqStart`
    // (11) is past its `GetSeqStop` (10), so NCBI 2.17.0 maps every mask position to -1 and
    // shows the row unmasked (`query_step` 0); the walk of a plus frame from 2 would mask it.
    let row = b"**A*VYALFVIA*HRTWYTHPIRAQYV--RTQ";
    let segments = [(0, 26), (27, 28), (29, 31)];
    let masks = [QueryMask {
        from: 20,
        to: 40,
        frame: 3,
    }];
    let (mut out, mut columns) = (Vec::new(), Vec::new());
    for (step, shown) in [(0, &row[..]), (3, &b"**A*VYXXXXXXXHRTWYTHPIRAQYV--RTQ"[..])] {
        mask_query_row(
            row,
            &segments_of(row, &segments),
            2,
            step,
            &masks,
            3,
            MaskLetter::Fixed(b'X'),
            &mut out,
            &mut columns,
        );
        assert_eq!(out, shown, "step {step}");
    }
}

#[test]
fn the_segment_loop_is_ncbis_literally() {
    // A mask that ends on a segment's second-last column does not advance (mask_pos ==
    // seg_stop), so the next segment starts the same mask again from its own first column:
    // max(seg_start, from) is then past mask_stop and nothing more is masked.
    let row = b"ABCDEFGH";
    let segments = [(0, 3), (4, 7)];
    assert_eq!(masked(row, &segments, 0, &[mask(1, 2)]), "AXXDEFGH");
    // Two masks in one segment: the first ends before the segment's last column.
    assert_eq!(
        masked(row, &segments, 0, &[mask(0, 0), mask(2, 3)]),
        "XBXXEFGH"
    );
    // A one-column segment: mask_pos = seg_stop + 1 after the masking, so `break`.
    let segments = [(0, 3), (4, 4), (5, 7)];
    assert_eq!(masked(row, &segments, 0, &[mask(4, 6)]), "ABCDXXXH");
    // Masks that are given out of order are sorted by their start (`SRangeStartSort`; the
    // order of equal starts is unspecified in NCBI and not tested here).
    assert_eq!(
        masked(row, &[(0, 7)], 0, &[mask(5, 6), mask(1, 2)]),
        "AXXDEXXH"
    );
}

/// A translated query row: nucleotide masks reach the columns of the residues that hold
/// them (`GetAlnPosFromSeqPos`: `(seq_pos - start) / width`), the minus frame's row runs
/// from the highest nucleotide, and a mask whose first column in alignment order lies
/// before the HSP is dropped.
#[test]
fn nucleotide_masks_of_a_translated_row_reach_the_columns_of_their_codons() {
    let frame = |frame: i32, from: i32, to: i32| QueryMask { from, to, frame };
    let run = |row: &[u8], first: i32, step: i32, query_frame: i32, masks: &[QueryMask]| {
        let (mut out, mut columns) = (Vec::new(), Vec::new());
        // The row's runs of letters and of gaps.
        let mut start = 0;
        let runs = row.chunk_by(|a, b| (*a == b'-') == (*b == b'-'));
        let segments: Vec<(usize, usize)> = runs
            .map(|run| {
                start += run.len();
                (start - run.len(), start - 1)
            })
            .collect();
        mask_query_row(
            row,
            &segments_of(row, &segments),
            first,
            step,
            masks,
            query_frame,
            MaskLetter::Fixed(b'X'),
            &mut out,
            &mut columns,
        );
        String::from_utf8(out).unwrap()
    };
    // Plus frame: residue j holds the nucleotides 30 + 3j ..= 32 + 3j.
    assert_eq!(run(b"ABCDE", 30, 3, 1, &[frame(1, 36, 41)]), "ABXXE");
    // a mask inside a codon masks that codon's residue
    assert_eq!(run(b"ABCDE", 30, 3, 1, &[frame(1, 37, 37)]), "ABXDE");
    // starting before the HSP: dropped whole; running past its end: cut at the last column
    assert_eq!(run(b"ABCDE", 30, 3, 1, &[frame(1, 28, 36)]), "ABCDE");
    assert_eq!(run(b"ABCDE", 30, 3, 1, &[frame(1, 40, 90)]), "ABCXX");
    // another frame's mask is not applied
    assert_eq!(run(b"ABCDE", 30, 3, 1, &[frame(2, 36, 41)]), "ABCDE");
    // Minus frame: the row runs from the highest nucleotide 47 down; residue j holds
    // 45 - 3j ..= 47 - 3j.
    assert_eq!(run(b"ABCDE", 47, -3, -1, &[frame(-1, 36, 41)]), "ABXXE");
    assert_eq!(run(b"ABCDE", 47, -3, -1, &[frame(-1, 30, 41)]), "ABXXX");
    // reaching past the row's high end is the dropped leading mask of the alignment order
    assert_eq!(run(b"ABCDE", 47, -3, -1, &[frame(-1, 40, 50)]), "ABCDE");
    // a gap column in the row keeps its '-'
    assert_eq!(run(b"AB-DE", 30, 3, 1, &[frame(1, 33, 41)]), "AX-XX");
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:593-595
// `GetAlnPosFromSeqPos` counts the positions of the segments where the row has letters: a `-` that
// the query itself holds (a library caller's record, a PSSM query's gap residue) is one of them.
#[test]
fn a_gap_character_of_the_query_counts_as_its_residue() {
    let row = b"ACGT-ACG";
    let letters = |query| Segment {
        start: 0,
        stop: 7,
        query,
    };
    let run = |segments: &[Segment]| {
        let (mut out, mut columns) = (Vec::new(), Vec::new());
        mask_query_row(
            row,
            segments,
            0,
            1,
            &[mask(4, 6)],
            0,
            MaskLetter::Lower,
            &mut out,
            &mut columns,
        );
        String::from_utf8(out).unwrap()
    };
    assert_eq!(run(&[letters(true)]), "ACGT-acG");
    // Where the `-` is a gap of the alignment, position 4 is the letter after it.
    assert_eq!(
        run(&segments_of(row, &[(0, 3), (4, 4), (5, 7)])),
        "ACGT-acg"
    );
    assert_eq!(run(&[letters(false)]), "ACGT-ACG");
}
