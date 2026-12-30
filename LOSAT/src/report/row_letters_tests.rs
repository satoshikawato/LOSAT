use super::*;

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2131-2155 and c++/src/objtools/align_format/align_format_util.cpp:3563-3581 (cited above and at
// `protein_display_score`): a masked capital compares as its capital; a PSSM query's
// lower-case letter is identical to no subject letter and scores -1000.
#[test]
fn a_masked_letter_compares_as_its_capital_and_a_bioseq_letter_as_it_is() {
    let matrix = ScoringMatrix::Blosum62;
    assert_eq!(
        display_positives(b"aKv", b"AKI", matrix, QueryCase::Masked),
        3
    );
    assert_eq!(
        display_positives(b"aKv", b"AKI", matrix, QueryCase::Bioseq),
        1
    );
    assert_eq!(
        display_positives(b"-A", b"-a", matrix, QueryCase::Bioseq),
        2
    );
    let pssm = QueryLetters::new(b"AKV", Some(b"aKv"));
    assert_eq!(
        (pssm.get(0), pssm.get(1), pssm.get(3)),
        (Some(b'a'), Some(b'K'), None)
    );
    assert_eq!(pssm.case(), QueryCase::Bioseq);
    let record = QueryLetters::new(b"aKv", None);
    assert_eq!((record.get(0), record.get(2)), (Some(b'A'), Some(b'V')));
    assert_eq!(record.case(), QueryCase::Masked);
    assert_eq!(
        QueryCase::Masked.compared_letters()[usize::from(b'k')],
        b'K'
    );
    assert_eq!(
        QueryCase::Bioseq.compared_letters()[usize::from(b'k')],
        b'k'
    );
    assert_eq!(
        QueryCase::Masked.compared_letters()[usize::from(b'-')],
        b'-'
    );
    assert!(pssm.shows_other_letters());
    assert!(QueryLetters::new(b"A-K", None).shows_other_letters());
    assert!(!record.shows_other_letters());
}

// A gap character is a residue of its own side's sequence: the query reads one at a
// substitution and an insertion, the subject at a substitution and a deletion.
#[test]
fn the_gap_residues_lie_at_their_sides_columns() {
    let ops = [
        GapEditOp::Sub(2),
        GapEditOp::Ins(1),
        GapEditOp::Del(1),
        GapEditOp::Sub(1),
    ];
    // Query `XA--K` read from 1: its `-` at positions 2 and 3 lie at columns 1 and 2 (the
    // insertion).
    assert_eq!(
        stored_gap_columns(b"XA--K", b'-', 1, &ops, RowSide::Query)
            .columns()
            .collect::<Vec<_>>(),
        [1, 2]
    );
    // Subject residues 0, 9, 0, 5 at columns 0, 1, 3, 4: code 0 at 0 and 3.
    assert_eq!(
        stored_gap_columns(&[0, 9, 0, 5], 0, 0, &ops, RowSide::Subject)
            .columns()
            .collect::<Vec<_>>(),
        [0, 3]
    );
    assert!(stored_gap_columns(b"MKVLA", b'-', 0, &ops, RowSide::Query).is_empty());
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:280-313 (cited at
// `shown_subject_row`): probes P5.P and P5.M of line DBID holdrec (`R/hr/logs/ncbi_model.md` 3):
// on the plus strand a short holder's letters end in gaps; on the minus strand a segment that
// reaches past its end is all gaps, one inside it reads its letters.
#[test]
fn a_short_holder_clamps_on_plus_and_empties_reaching_segments_on_minus() {
    let ops = [GapEditOp::Sub(2), GapEditOp::Ins(1), GapEditOp::Sub(2)];
    // Positions 2 to 5 of a holder of 4 letters: two letters, then gaps.
    assert_eq!(shown_subject_row(b"ACGT", 2, &ops, false, b'-'), b"GT--");
    // Minus: the first segment (positions 2 and 3) lies inside the holder, the second (4 and 5,
    // after the insertion) reaches past its end.
    assert_eq!(shown_subject_row(b"ACGT", 2, &ops, true, b'-'), b"GT--");
    // One segment of positions 2 to 5 on the minus strand: all gaps.
    assert_eq!(
        shown_subject_row(b"ACGT", 2, &[GapEditOp::Sub(4)], true, b'-'),
        b"----"
    );
    // A holder as long as the range: its letters on either strand.
    assert_eq!(
        shown_subject_row(b"ACGTAC", 2, &[GapEditOp::Sub(4)], true, b'-'),
        b"GTAC"
    );
    // Runs of one operation are one segment; a deletion reads the subject too.
    assert_eq!(
        shown_subject_row(
            b"ACGT",
            1,
            &[GapEditOp::Sub(1), GapEditOp::Sub(1), GapEditOp::Del(2)],
            true,
            b'-'
        ),
        b"CG--"
    );
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:287-313
// A segment of length 0 reads `from` to `from - 1` (`GetWholeAlnSeqString`'s `start + len - 1`):
// `GetSeqData(from, to + 1)` and `GetSeqData(size - to - 1, size - from)` are empty in the unsigned
// `TSeqPos`, also at position 0, where `to` is `u32::MAX` (review 4 of hr2dl: a saturating
// `to + 1` read the whole sequence there).
#[test]
fn a_segment_of_length_0_reads_nothing_on_either_strand() {
    for minus in [false, true] {
        assert_eq!(seq_string_range(6, minus, 0, u64::MAX), None);
        assert_eq!(seq_string_range(6, minus, 3, 2), None);
        assert_eq!(seq_string_range(6, minus, 6, 5), None);
        assert_eq!(seq_string_range(6, minus, 0, 0), Some((0, 1)));
    }
    // Past the end: plus reads up to the size, minus reads none.
    assert_eq!(seq_string_range(6, false, 4, 7), Some((4, 6)));
    assert_eq!(seq_string_range(6, true, 4, 7), None);
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
// Trailing subject end gaps (e.g. a `-subject` PHI-BLAST HSP truncated by `s_RemapToSubjectLoc`)
// show as spaces (`b' '`), so a `-` past the query's end facing a trailing subject end gap is
// neither an identity nor a positive.
#[test]
fn display_positives_with_ops_treats_end_gaps_as_spaces() {
    let matrix = ScoringMatrix::Blosum62;
    let ops = [GapEditOp::Sub(4), GapEditOp::Ins(2)];
    assert_eq!(
        display_positives_with_ops(b"MKV---", b"MKVQ--", &ops, matrix, QueryCase::Masked),
        3
    );
    assert_eq!(
        display_positives_with_ops(
            b"MKV---",
            b"MKVQ--",
            &[GapEditOp::Sub(6)],
            matrix,
            QueryCase::Masked
        ),
        5
    );
}

// Columns pushed in order make runs (a column next to the last run extends it); `contains`
// finds a column in its run, and none in the gaps between the runs or past them.
#[test]
fn column_runs_merge_adjacent_columns_and_find_them() {
    let mut runs = ColumnRuns::new();
    assert!(runs.is_empty() && !runs.contains(0));
    assert_eq!(runs, std::iter::empty().collect::<ColumnRuns>());
    runs.push(2);
    runs.push(3);
    runs.push_run(4, 600);
    runs.push(700);
    runs.push_run(701, 0);
    assert_eq!(runs, ColumnRuns(Some(Box::new(vec![(2, 602), (700, 1)]))));
    assert_eq!(runs.columns().count(), 603);
    for (column, held) in [(0, false), (1, false), (2, true), (603, true), (604, false)] {
        assert_eq!(runs.contains(column), held, "{column}");
    }
    assert!(runs.contains(700) && !runs.contains(699) && !runs.contains(701));
    assert_eq!(
        [2, 3, 4, 9].into_iter().collect::<ColumnRuns>(),
        ColumnRuns(Some(Box::new(vec![(2, 3), (9, 1)])))
    );
}

// A row's text keeps the row's buffer where its letters are UTF-8, and is the lossy text of a
// row with a byte that is not (the bytes of a Bioseq's data that no letter maps, as 0xff).
#[test]
fn row_texts_are_the_lossy_text_of_the_rows() {
    for row in [&b"ARNDxyz*-"[..], b"", &[b'A', 0xff, b'C', 0xc3]] {
        assert_eq!(
            row_text(row.to_vec()),
            String::from_utf8_lossy(row).into_owned()
        );
    }
    let row = b"MKV".to_vec();
    let pointer = row.as_ptr();
    let text = row_text(row);
    assert_eq!(text.as_ptr(), pointer);
}
