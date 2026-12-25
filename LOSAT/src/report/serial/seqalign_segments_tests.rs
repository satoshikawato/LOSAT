//! `Segments` (`seqalign.rs`): its starts held in 4 bytes each, as dev's `i32` starts, and read
//! back whole (`stored_starts().pairs()`, `start`, `is_gap`) by every reader.

use super::*;
use crate::core::subject_pos::NARROW_ESCAPE;

/// Starts at each edge of the 4-byte cells: 0, NCBI's -1 (a gap, the cell `NARROW_NONE`), a
/// start below -1, 2^31, the greatest start a cell holds (2^32 - 3), 2^32 - 2 and 2^32 - 1 (the
/// cell values `NARROW_ESCAPE` and `NARROW_NONE`, held in the side list), 2^32 + 15 and 2^33. Two
/// a segment, query then subject.
const EDGES: [SubjectPos; 10] = [
    0,
    -1,
    -2,
    1 << 31,
    (1 << 32) - 3,
    (1 << 32) - 2,
    (1 << 32) - 1,
    (1 << 32) + 15,
    1 << 33,
    0,
];

/// The starts that the cells do not hold, which `wide` keeps: -2, 2^32 - 2, 2^32 - 1, 2^32 + 15
/// and 2^33.
const ESCAPED: usize = 5;

fn pair(starts: &[SubjectPos]) -> PairDenseg {
    let lens = (1..=starts.len() as u32 / 2).map(|len| 10 * len);
    PairDenseg::new(starts, lens, [Strand::Plus, Strand::Minus], [1, 1])
}

/// Every reader's view of `segments`: `stored_starts().pairs()`, `start(cell)` and
/// `is_gap(cell)` agree with `expected`.
fn assert_reads(segments: &Segments, expected: &[SubjectPos]) {
    assert_eq!(segments.stored_starts().pairs().len(), expected.len() / 2);
    let pairs = segments.stored_starts().pairs().flatten();
    assert_eq!(pairs.collect::<Vec<_>>(), expected);
    for (cell, &start) in expected.iter().enumerate() {
        assert_eq!(segments.start(cell), start, "cell {cell}");
        assert_eq!(segments.is_gap(cell), start == -1, "cell {cell}");
    }
}

// Both builders that fill the starts (`set_dense_seg`, and `push_starts`, which every other
// builder calls) keep each start whole, 4 bytes a start in the cells.
#[test]
fn starts_round_trip_in_four_bytes_a_start() {
    let mut read = Segments::default();
    read.set_dense_seg(&pair(&EDGES));
    assert_reads(&read, &EDGES);
    assert_eq!(read.lens(), [10, 20, 30, 40, 50]);
    assert_eq!(read.strands().len(), EDGES.len());

    let mut pushed = Segments::default();
    for pair in EDGES.chunks_exact(2) {
        pushed.push_starts([pair[0], pair[1]]);
    }
    assert_reads(&pushed, &EDGES);
    // `set_dense_seg` copies the Dense-seg's cells and side list: those of `push_starts` of each
    // start, escaped starts and the start below -1 included.
    assert_eq!(read.stored_starts(), pair(&EDGES).stored_starts());
    assert_eq!(read.stored_starts(), pushed.stored_starts());

    for segments in [&read, &pushed] {
        assert_eq!(
            std::mem::size_of_val(&*segments.starts),
            4 * EDGES.len(),
            "4 bytes a start"
        );
        let escaped = segments
            .starts
            .iter()
            .filter(|&&stored| stored == NARROW_ESCAPE);
        assert_eq!(escaped.count(), ESCAPED);
        assert_eq!(segments.starts[1], NARROW_NONE, "NCBI's -1 in its cell");
    }
}

// A reused `Segments` clears its side list with its cells: an alignment after one with wide
// starts reads its own starts (none stale), and one after a short alignment keeps its wide
// starts.
#[test]
fn reused_segments_keep_no_stale_wide_start() {
    let wide_at_1 = [0, 1 << 33, 10, 20];
    let wide_at_3 = [0, 5, 10, (1 << 32) + 15];
    let short = [0, 7, 10, 20];
    let mut segments = Segments::default();

    segments.set_dense_seg(&pair(&wide_at_1));
    assert_reads(&segments, &wide_at_1);
    segments.set_dense_seg(&pair(&short));
    assert_reads(&segments, &short);
    assert!(
        segments.wide.is_empty(),
        "a short alignment holds no wide start"
    );

    segments.set_dense_seg(&pair(&wide_at_1));
    segments.set_dense_seg(&pair(&wide_at_3));
    assert_reads(&segments, &wide_at_3);
    let mut held = WidePositions::default();
    held.encode(3, (1 << 32) + 15);
    assert_eq!(segments.wide, held, "only the alignment's own wide start");

    segments.set_dense_seg(&pair(&short));
    segments.set_dense_seg(&pair(&EDGES));
    assert_reads(&segments, &EDGES);
    assert_eq!(segments.stored_starts(), pair(&EDGES).stored_starts());

    // `push_starts` after `clear`, as the builders do.
    segments.clear();
    assert!(segments.wide.is_empty() && segments.stored_starts().cells.is_empty());
    segments.push_starts([0, 7]);
    assert_reads(&segments, &[0, 7]);
}

// The HSP check of blast_formatter's pairwise reports (`HspCore::check_edit_script`, which
// `validate_object_hits` runs) compares the starts of the segments that the writers make
// (`push_starts`) with the archive's Dense-seg's as stored starts, cells and side lists: equal
// exactly where every start is equal (as the starts read back compare), across NCBI's -1, the
// greatest start a cell holds, the escaped starts 2^32 - 2, 2^32 - 1 and 5e9 at either cell, and
// lists of another length.
#[test]
fn stored_starts_compare_as_their_starts() {
    const ONE: [SubjectPos; 8] = [
        -1,
        0,
        1 << 31,
        (1 << 32) - 3,
        (1 << 32) - 2,
        (1 << 32) - 1,
        5_000_000_000,
        5_000_000_001,
    ];
    const TWO: [SubjectPos; 4] = [-1, 0, (1 << 32) - 2, 5_000_000_000];
    let mut lists: Vec<Vec<SubjectPos>> = Vec::new();
    for a in ONE {
        for b in ONE {
            lists.push(vec![a, b]);
        }
    }
    for a in TWO {
        for b in TWO {
            for c in TWO {
                for d in TWO {
                    lists.push(vec![a, b, c, d]);
                }
            }
        }
    }
    let pushed: Vec<Segments> = lists
        .iter()
        .map(|starts| {
            let mut segments = Segments::default();
            for pair in starts.chunks_exact(2) {
                segments.push_starts([pair[0], pair[1]]);
            }
            segments
        })
        .collect();
    let read: Vec<PairDenseg> = lists.iter().map(|starts| pair(starts)).collect();
    let mut equal = 0;
    for (segments, starts) in pushed.iter().zip(&lists) {
        for (ds, other) in read.iter().zip(&lists) {
            let same = segments.stored_starts() == ds.stored_starts();
            assert_eq!(same, starts == other, "{starts:?} {other:?}");
            assert_eq!(
                same,
                segments.stored_starts().pairs().flatten().eq(ds.starts()),
                "{starts:?} {other:?}"
            );
            equal += usize::from(same);
        }
    }
    assert_eq!(equal, lists.len(), "each list equals itself only");
}

/// The Dense-seg writer (`write_dense_seg`) reads the starts by segment
/// (`StoredStarts::pairs`): each start is written as its value moved by its row's remap, a
/// query start in NCBI's 32 bits, a gap's -1 (and a held start below it) as itself, a subject
/// start that the cells or the side list hold (`EDGES`) at its true value, past 2^32 after a
/// remap too.
#[test]
fn the_dense_seg_writer_writes_each_start_moved_by_its_rows_remap() {
    use crate::report::seqid::SeqId;
    use crate::report::serial::asn_text::AsnTextEncoder;

    let queries: [SubjectPos; 5] = [0, -1, 7, i64::from(i32::MAX) - 10, 3];
    let mut segments = Segments::default();
    let mut starts = Vec::new();
    for (query, subject) in queries.iter().cycle().zip(EDGES) {
        segments.push_starts([*query, subject]);
        starts.extend([*query, subject]);
    }
    for offsets in [[0, 0], [3, (1 << 32) + 5]] {
        let mut out = Vec::new();
        let mut enc = AsnTextEncoder::new(&mut out);
        let (query, subject) = (SeqId::Local("q"), SeqId::Local("s"));
        write_dense_seg(&mut enc, &query, &subject, &segments, offsets);
        assert_eq!(enc.error(), None);
        let text = String::from_utf8(out).expect("text");
        let list = &text[text.find("starts {").expect("the starts") + "starts {".len()..];
        let list = &list[..list.find('}').expect("the list's end")];
        let written: Vec<SubjectPos> = list
            .split(',')
            .map(|number| number.trim().parse().expect("a number"))
            .collect();
        let expected: Vec<SubjectPos> = starts
            .chunks_exact(2)
            .flat_map(|pair| {
                let (query, subject) = (pair[0], pair[1]);
                [
                    i64::from(if query >= 0 {
                        (query + offsets[0]) as i32
                    } else {
                        query as i32
                    }),
                    if subject >= 0 {
                        subject + offsets[1]
                    } else {
                        subject
                    },
                ]
            })
            .collect();
        assert_eq!(written, expected, "{offsets:?}");
    }
}
