use super::*;

const P31: u64 = 1 << 31;
const P32: u64 = 1 << 32;

// The origins at and past NCBI's `Int4` (2^31, 2^32 - 1, 2^32, 2^33 + 5) and the round trips
// of the chunk-local positions the engines hold (both ends of a chunk, an offset before it).
#[test]
fn chunk_origin_round_trips_at_and_past_int4() {
    let origins = [0, 4_999_900, P31 - 4, P31, P32 - 1, P32, (1 << 33) + 5];
    let locals = [
        0,
        1,
        -1,
        -100,
        4_999_999,
        crate::core::subject_split::MAX_DBSEQ_LEN as i32,
        i32::MIN + 1,
        i32::MAX,
    ];
    for &origin in &origins {
        let chunk = ChunkOrigin::new(origin);
        assert_eq!(chunk.pos(), origin as SubjectPos);
        assert_eq!(chunk, ChunkOrigin::from_index(origin as usize));
        for &local in &locals {
            let full = chunk.to_full(local);
            assert_eq!(i128::from(full), i128::from(origin) + i128::from(local));
            assert_eq!(chunk.to_local(full), local, "origin {origin} local {local}");
        }
    }
}

#[test]
fn chunk_origin_values_past_int4_are_exact() {
    assert_eq!(ChunkOrigin::new(P31).to_full(0), 2_147_483_648);
    assert_eq!(ChunkOrigin::new(P32 - 1).to_full(1), 4_294_967_296);
    assert_eq!(ChunkOrigin::new(P32).to_full(-1), 4_294_967_295);
    assert_eq!(ChunkOrigin::new((1 << 33) + 5).to_full(10), 8_589_934_607);
    assert_eq!(ChunkOrigin::default().to_full(-5), -5);
    assert_eq!(ChunkOrigin::default(), ChunkOrigin::new(0));
    assert!(ChunkOrigin::new(P31) < ChunkOrigin::new(P32));
}

#[test]
fn merged_bound_keeps_i32_values() {
    for value in [i32::MIN, -1, 0, 1, i32::MAX] {
        assert_eq!(merged_bound_i32(SubjectPos::from(value)), value);
    }
}

// The rows' positions (Owner 2026-11-30 Q-LS-OUT=A): row 0 holds NCBI's `TSeqPos` and
// `TSignedSeqPos` (`int`) and prints its `TSeqPos` plus 1 in an `int` (N5 2147484199 ->
// -2147483096, N6 2147483647 -> -2147483648); every other row keeps its value at and past 2^31
// and 2^32.
#[test]
fn align_rows_hold_the_query_in_ncbis_int_and_the_subject_at_its_value() {
    assert_eq!(AlignRow::of(0), AlignRow::Query);
    assert_eq!(AlignRow::of(1), AlignRow::Subject);
    assert_eq!(AlignRow::of(2), AlignRow::Subject);
    let (query, subject) = (AlignRow::Query, AlignRow::Subject);
    for pos in [
        0,
        1,
        599,
        P31 - 1,
        P31,
        P32 - 1,
        P32,
        P32 + 5,
        (1 << 33) + 5,
    ] {
        assert_eq!(query.seq_pos(pos), pos % P32, "{pos}");
        assert_eq!(subject.seq_pos(pos), pos, "{pos}");
        assert_eq!(subject.one_based(pos), pos as i64 + 1, "{pos}");
        assert_eq!(
            query.signed_pos(pos as i64),
            i64::from(pos as u32 as i32),
            "{pos}"
        );
        assert_eq!(subject.signed_pos(pos as i64), pos as i64, "{pos}");
    }
    // The stop of 0 less 1 (an HSP of length 0 at position 0): TSeqPos 2^32 - 1 and int -1.
    assert_eq!(query.seq_pos(u64::MAX), P32 - 1);
    assert_eq!(query.signed_pos(-1), -1);
    assert_eq!(subject.signed_pos(-1), -1);
    assert_eq!(subject.seq_pos(u64::MAX), u64::MAX);
    // A stop where an interval runs backwards (from 100 to 98: a length of 2^32 - 1): its `to` in
    // either row; else the row's own.
    for row in [query, subject] {
        assert_eq!(row.seq_stop(100 + (P32 - 1) - 1, true), 98);
    }
    assert_eq!(subject.seq_stop(P32 + 98, false), P32 + 98);
    assert_eq!(query.seq_stop(P32 + 98, false), 98);
    // Printed: 0 for both -1 sentinels.
    assert_eq!(query.one_based(P32 - 1), 0);
    assert_eq!(query.one_based(u64::MAX), 0);
    assert_eq!(subject.one_based(u64::MAX), 0);
    // The query's NCBI ints: to 2^31 - 1 its values, from 2^31 - 1 (printed 2^31) negative.
    let cases = [
        (0, 1),
        (2_147_483_600, 2_147_483_601),
        (P31 - 2, i32::MAX),
        (P31 - 1, i32::MIN),
        (2_147_484_199, -2_147_483_096),
        (2_147_484_239, -2_147_483_056),
        (P32 - 2, -1),
        (P32, 1),
    ];
    for (pos, printed) in cases {
        assert_eq!(query_one_based(pos), printed, "{pos}");
        assert_eq!(query.one_based(pos), i64::from(printed), "{pos}");
    }
    // NCBI's int of the screen arithmetic (N5's first right edge 2147483600 - 1 + 60).
    assert_eq!(query.signed_pos(2_147_483_600 - 1 + 60), -2_147_483_637);
    assert_eq!(query.seq_pos(-2_147_483_637i64 as u64), 2_147_483_659);
    assert_eq!(query.one_based(2_147_483_659), -2_147_483_636);
}

// The sizes of the types that hold a `SubjectPos` or another 64-bit position of a long subject,
// the first check of their memory (DESIGN_LS 4.5): each against dev b61b9b11c2 (2026-12-04,
// measured by `size_of` in a test build of it). HspRecord 96 and SubjectRecord 48 equal dev
// (dev 9db9c19a3e too) with their 64-bit subject positions: HspRecord's `StdSegNullb` holds its
// query `to` decrement (0 or 1) as a `bool` (12 bytes, not 16) and SubjectRecord's
// `use_this_seqid` is a thin `&Vec` (8 bytes, not a slice's 16). XmlHsp 112 -> 120 (its position
// fields from `i32`); SamSequence 88 equals dev (its `record`, a SamId that holds a
// SubjectRecord, keeps dev's 48, its `length` from `u32` fills a padding, and its `key`, a SamKey,
// keeps dev's 24 bytes: its new variant `Empty`, a subject's empty Bioseq handle (a reference and
// an OID, line DBID item pdbblank), fits beside the niche of `Found`'s `Option`); XmlHit 96
// unchanged (its length fills a padding); Segments 72 -> 96 (the side list `wide` of its starts,
// once per scratch; the starts keep dev's 4 bytes each in its `Vec`, seqalign_segments_tests.rs);
// SequenceBlock 136 equals dev, and so does the
// `anyhow::Result` of its pooled read (`XPooledBlock`, the blastp redo's read of each subject):
// the error takes a niche of the block, so that read returns it with no copy through a
// temporary; XChecked 24 -> 32 (once per search). The sizes are Linux's (x86-64 and aarch64), and
// every type keeps them on each 64-bit platform but SequenceBlock and its pooled read, which hold
// the volume's path (`PathBuf`): its `Vec<u8>` of 24 bytes on Unix, 32 bytes on Windows, where
// std's `OsString` is a WTF-8 buffer with a flag beside it (`Wtf8Buf { bytes, is_known_utf8 }`),
// so 112 bytes and the path on every platform (136 on Unix, 144 on Windows).
// The query-anchored reports (outfmt 1-4) keep dev's 32-bit tables: a subject position is stored
// as its own `u32` value, or, at 2^32 - 2 or more, as `NARROW_ESCAPE` with its value in a side
// list that every ordinary input leaves empty (`narrow` and `WidePositions`). Segment stays
// 20 (its subject start; escaped starts in `Hsps::wide_subjects`), the per-HSP header `HspMeta`
// stays 16 and a row's `RowString` 120 (per-line `scrn_lefts` / `scrn_rights` 4 and inserts 12
// bytes; escaped ones in one `WideRows` per section), `Denseg::starts` 4 bytes per cell (escaped
// cells in `Denseg::wide`), Mask stays 12 (`(u32, u32, i8)` as in dev; query and database masks
// are 32-bit positions), and the merge's `aln_mix::MixMatch` stays dev's 40 and `MixSeq` 120
// (starts stored by `narrow`, escaped ones in `Mix::wide_match_starts`;
// query_anchored/aln_mix_tests.rs).
#[cfg(target_pointer_width = "64")]
#[test]
fn widened_types_have_the_measured_sizes() {
    use std::mem::size_of;
    assert_eq!(size_of::<ChunkOrigin>(), 8);
    assert_eq!(size_of::<crate::report::record::HspRecord<'_>>(), 96);
    assert_eq!(size_of::<crate::report::record::SubjectRecord<'_>>(), 48);
    assert_eq!(size_of::<crate::report::sam::SamKey<'_>>(), 24);
    assert_eq!(size_of::<crate::report::sam::SamSequence<'_>>(), 88);
    assert_eq!(
        size_of::<crate::report::blast_xml::records::XmlHit<'_>>(),
        96
    );
    assert_eq!(
        size_of::<crate::report::blast_xml::records::XmlHsp<'_>>(),
        120
    );
    assert_eq!(size_of::<crate::report::serial::seqalign::Segments>(), 96);
    assert_eq!(size_of::<crate::report::query_anchored::Segment>(), 20);
    assert_eq!(size_of::<crate::report::query_anchored::Mask>(), 12);
    let path = if cfg!(windows) { 32 } else { 24 };
    assert_eq!(size_of::<std::path::PathBuf>(), path);
    assert_eq!(size_of::<crate::seqdb::volume::SequenceBlock>(), 112 + path);
    assert_eq!(
        size_of::<anyhow::Result<crate::seqdb::XPooledBlock>>(),
        112 + path
    );
    assert_eq!(
        size_of::<crate::algorithm::common::database::XChecked>(),
        32
    );
}

// `narrow` stores every position below 2^32 - 2 as its value and NCBI's -1 as `NARROW_NONE`, and
// escapes the others (2^32 - 2, 2^32 - 1, 2^32 and on); `WidePositions` gives each cell's
// position back through the escape, also after its cells move (a Dense-seg reversed or compacted).
#[test]
fn narrow_positions_and_their_side_list_round_trip() {
    for pos in [0, 1, P31, P32 - 3] {
        assert_eq!(narrow(pos), Some(pos as u32), "{pos}");
        assert_eq!(widen(pos as u32), Some(pos), "{pos}");
    }
    assert_eq!(narrow(u64::MAX), Some(NARROW_NONE));
    assert_eq!(widen(NARROW_NONE), Some(u64::MAX));
    for pos in [P32 - 2, P32 - 1, P32, (1 << 33) + 5, u64::MAX - 1] {
        assert_eq!(narrow(pos), None, "{pos}");
    }
    assert_eq!(widen(NARROW_ESCAPE), None);

    let positions = [7, P32 - 2, P32 - 3, u64::MAX, P32 - 1, (1 << 33) + 5];
    let mut wide = WidePositions::default();
    let stored: Vec<u32> = positions
        .iter()
        .enumerate()
        .map(|(cell, &pos)| wide.encode(cell, pos))
        .collect();
    assert_eq!(
        stored,
        [
            7,
            NARROW_ESCAPE,
            (P32 - 3) as u32,
            NARROW_NONE,
            NARROW_ESCAPE,
            NARROW_ESCAPE
        ]
    );
    for (cell, (&pos, &stored)) in positions.iter().zip(&stored).enumerate() {
        assert_eq!(wide.decode(cell, stored), pos, "cell {cell}");
    }
    // The cells reversed: cell c moves to 5 - c.
    wide.move_cells(|cell| positions.len() - 1 - cell);
    for (cell, (&pos, &stored)) in positions.iter().zip(&stored).enumerate() {
        assert_eq!(
            wide.decode(positions.len() - 1 - cell, stored),
            pos,
            "cell {cell}"
        );
    }
    // A cell stored again keeps only its last position.
    assert_eq!(wide.encode(0, P32 + 9), NARROW_ESCAPE);
    assert_eq!(wide.decode(0, NARROW_ESCAPE), P32 + 9);
    assert!(!wide.is_empty());
    wide.clear();
    assert!(wide.is_empty());
    let mut empty = WidePositions::default();
    empty.move_cells(|_| unreachable!("no held position to move"));
    assert_eq!(empty.encode(3, P32 - 3), (P32 - 3) as u32);
    assert!(empty.is_empty());
}

// A report's subject lengths (`SubjectLengths`: the XML, XML2 and JSON reports of an archive, its
// SAM report, TBLASTN's XML) keep dev's 4 bytes per subject and give every length back: 0, NCBI's
// -1 of a subject that no Bioseq holds, 2^31, and through the side list 2^32 - 2, 2^32 - 1 (a
// Bioseq declaring 4294967295 letters, not NCBI's -1) and 2^32 + 15; pushed, or set by index in
// any order, an escaped length set again to an ordinary one too.
#[test]
fn subject_lengths_round_trip_at_and_past_int4() {
    let lengths: [SubjectPos; 9] = [
        0,
        -1,
        1,
        (P31 - 1) as SubjectPos,
        P31 as SubjectPos,
        (P32 - 3) as SubjectPos,
        (P32 - 2) as SubjectPos,
        (P32 - 1) as SubjectPos,
        (P32 + 15) as SubjectPos,
    ];
    let mut pushed = SubjectLengths::with_capacity(lengths.len());
    for &length in &lengths {
        pushed.push(length);
    }
    let mut set = SubjectLengths::zeroed(lengths.len());
    for (index, &length) in lengths.iter().enumerate().rev() {
        assert_eq!(set.get(index), 0, "index {index}");
        set.set(index, length);
    }
    for (index, &length) in lengths.iter().enumerate() {
        assert_eq!(pushed.get(index), length, "index {index}");
        assert_eq!(set.get(index), length, "index {index}");
    }
    assert_eq!(pushed, set);
    assert_eq!(pushed.stored[1], NARROW_NONE);
    assert_eq!(pushed.stored[4], P31 as u32);
    assert_eq!(&pushed.stored[6..], [NARROW_ESCAPE; 3]);

    // Every ordinary length is its own `u32` value: the side list stays empty.
    let mut ordinary = SubjectLengths::default();
    for &length in &lengths[..6] {
        ordinary.push(length);
    }
    assert!(ordinary.wide.is_empty());
    assert_eq!(
        ordinary.stored,
        [
            0,
            NARROW_NONE,
            1,
            (P31 - 1) as u32,
            P31 as u32,
            (P32 - 3) as u32
        ]
    );

    set.set(8, 7);
    assert_eq!(set.get(8), 7);
    set.set(8, (P32 + 16) as SubjectPos);
    assert_eq!(set.get(8), (P32 + 16) as SubjectPos);
    assert_eq!(set.get(7), (P32 - 1) as SubjectPos);
}

// An `Int4` start of -1 to 2^31 - 1 is stored by `narrow` as its own 32 bits (`int4_cells` copies
// them after the cells already there); a start below -1 adds nothing and is reported, for the
// caller to refuse.
#[test]
fn int4_starts_are_their_own_cells_and_below_minus_one_is_refused() {
    let starts = [-1, 0, 1, i32::MAX - 1, i32::MAX];
    let mut cells = vec![7];
    assert!(int4_cells(&starts, &mut cells));
    let narrowed: Vec<u32> = starts
        .iter()
        .map(|&start| narrow(i64::from(start) as u64).unwrap())
        .collect();
    assert_eq!(cells[1..], narrowed[..]);
    assert_eq!(
        cells,
        [7, NARROW_NONE, 0, 1, (P31 - 2) as u32, (P31 - 1) as u32]
    );
    assert!(int4_cells(&[], &mut cells));
    assert_eq!(cells.len(), 6);
    for refused in [[0, -2], [i32::MIN, 5]] {
        let mut cells = vec![7];
        assert!(!int4_cells(&refused, &mut cells), "{refused:?}");
        assert_eq!(cells, [7], "{refused:?}");
    }
}

// The starts of a table stored by `narrow` (`StoredStarts`) give each start back, compare cell by
// cell with their side lists, and copy into another table's cells and side list (whose old
// content goes, a stale escaped cell too), escaped starts (2^32 - 2, 5e9) included.
#[test]
fn stored_starts_copy_and_compare_with_their_side_list() {
    const FIVE_E9: u64 = 5_000_000_000;
    let positions = [0, u64::MAX, P31, P32 - 2, 3, FIVE_E9];
    let (mut cells, mut wide) = (Vec::new(), WidePositions::default());
    wide.push_cells(&mut cells, positions);
    assert_eq!(
        cells,
        [0, NARROW_NONE, P31 as u32, NARROW_ESCAPE, 3, NARROW_ESCAPE]
    );
    // Pushed after cells already there: each held at the cell it takes.
    let mut longer = vec![9, 9];
    let mut longer_wide = WidePositions::default();
    longer_wide.push_cells(&mut longer, positions);
    assert_eq!(longer_wide.decode(5, NARROW_ESCAPE), P32 - 2);
    assert_eq!(longer_wide.decode(7, NARROW_ESCAPE), FIVE_E9);

    let view = StoredStarts {
        cells: &cells,
        wide: &wide,
    };
    for (cell, &pos) in positions.iter().enumerate() {
        assert_eq!(view.get(cell), pos as SubjectPos, "cell {cell}");
    }

    // Into a table holding other starts, one escaped at a cell the copy stores as its value.
    let (mut to_cells, mut to_wide) = (
        vec![1, 2, 3, NARROW_ESCAPE, 5, 6, 7],
        WidePositions::default(),
    );
    to_wide.encode(4, P32 + 1);
    view.copy_into(&mut to_cells, &mut to_wide);
    let copy = StoredStarts {
        cells: &to_cells,
        wide: &to_wide,
    };
    assert_eq!(copy, view);
    for (cell, &pos) in positions.iter().enumerate() {
        assert_eq!(copy.get(cell), pos as SubjectPos, "cell {cell}");
    }
    // And back from a table without escaped starts: the side list empties.
    let short = [4, NARROW_NONE];
    let empty = WidePositions::default();
    StoredStarts {
        cells: &short,
        wide: &empty,
    }
    .copy_into(&mut to_cells, &mut to_wide);
    assert_eq!((&to_cells[..], to_wide.is_empty()), (&short[..], true));

    // Different cells, or the same cells with other escaped starts, differ.
    let mut other_wide = WidePositions::default();
    let mut other_cells = Vec::new();
    other_wide.push_cells(&mut other_cells, [0, u64::MAX, P31, P32 - 1, 3, FIVE_E9]);
    assert_eq!(other_cells, cells);
    let other = StoredStarts {
        cells: &other_cells,
        wide: &other_wide,
    };
    assert_ne!(other, view);
    assert_ne!(
        StoredStarts {
            cells: &cells[..5],
            wide: &wide,
        },
        view
    );
}

// A table whose gaps are every negative start (the report's Dense-seg) stores a held start below -1
// as NCBI's -1 and drops it from its side list; every other held start stays at its cell, and a
// table without one is unchanged.
#[test]
fn held_negative_starts_become_gaps_and_leave_the_side_list() {
    const FIVE_E9: u64 = 5_000_000_000;
    let minus_two = -2i64 as u64;
    let (mut cells, mut wide) = (Vec::new(), WidePositions::default());
    wide.push_cells(
        &mut cells,
        [0, minus_two, P32 - 2, u64::MAX, i64::MIN as u64, FIVE_E9],
    );
    assert_eq!(cells[1], NARROW_ESCAPE, "-2 is held");
    wide.negatives_to_none(&mut cells);
    assert_eq!(
        cells,
        [
            0,
            NARROW_NONE,
            NARROW_ESCAPE,
            NARROW_NONE,
            NARROW_NONE,
            NARROW_ESCAPE
        ]
    );
    let mut expected = WidePositions::default();
    expected.encode(2, P32 - 2);
    expected.encode(5, FIVE_E9);
    assert_eq!(
        wide, expected,
        "only the starts at and past 2^32 - 2 stay held"
    );

    let unchanged = (cells.clone(), wide.clone());
    wide.negatives_to_none(&mut cells);
    assert_eq!((cells, wide), unchanged);
}
