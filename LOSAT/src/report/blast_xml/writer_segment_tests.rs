use super::*;

#[test]
fn an_empty_edit_script_is_one_segment_like_no_script() {
    let segment = |start, stop, query| Segment { start, stop, query };
    let mut segments = Vec::new();
    for ops in [None, Some(&[][..])] {
        fill_segments(&mut segments, ops, 7);
        assert_eq!(segments, [segment(0, 6, true)]);
    }
    fill_segments(&mut segments, Some(&[][..]), 0);
    assert!(segments.is_empty());
    // The query row has no letters where the subject has some that it lacks (`Del`).
    use GapEditOp::{Del, Ins, Sub};
    fill_segments(&mut segments, Some(&[Sub(3), Ins(2), Del(1), Sub(4)]), 10);
    let of_ops = [(0, 2, true), (3, 4, true), (5, 5, false), (6, 9, true)];
    assert_eq!(
        segments,
        of_ops.map(|(start, stop, query)| segment(start, stop, query))
    );
}

/// The XML and JSON rows show a row's end gaps as spaces (`end_gaps_as_spaces`, NCBI's
/// `GetWholeAlnSeqString`): the gap columns of the row before its first letter and after its
/// last; the inner gaps and the other row stay.
#[test]
fn a_rows_end_gaps_are_written_as_spaces() {
    use GapEditOp::{Del, Ins, Sub};
    let ops = [Del(2), Sub(3), Ins(1), Sub(2), Del(1)];
    let mut query = b"--ABCQDE-".to_vec();
    end_gaps_as_spaces(&mut query, &ops, AlignRow::Query);
    assert_eq!(query, b"  ABCQDE ");
    let mut subject = b"XYABC-DEZ".to_vec();
    end_gaps_as_spaces(&mut subject, &ops, AlignRow::Subject);
    assert_eq!(subject, b"XYABC-DEZ");
    // A gap start in the subject's row.
    let mut subject = b"---ABC".to_vec();
    end_gaps_as_spaces(&mut subject, &[Ins(3), Sub(3)], AlignRow::Subject);
    assert_eq!(subject, b"   ABC");
    // An X-drop script keeps every `-`.
    let mut query = b"AB-CD".to_vec();
    end_gaps_as_spaces(&mut query, &[Sub(2), Del(1), Sub(2)], AlignRow::Query);
    assert_eq!(query, b"AB-CD");
}
