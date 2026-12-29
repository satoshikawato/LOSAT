//! Unit tests of the reads of the display (`display_reads`) and of the insertions that the
//! anchored map records without reading their letters (`AlnMap::row_inserts`), on the Dense-seg
//! of the NCBI delta probe d10 (line WQA, D64-insreads round 1, agent I-D64ins1b, 2026-12-23;
//! web-qa-20261119/fix-d64xn/insreads/next1.md): q2 0..99 = q1 0..99, q1 100..1999 against a
//! query gap, q2 100..199 = q1 2000..2099 (tests/blast_formatter/in/bp_ins1900_c3050.asn). NCBI
//! BLAST+ 2.17.0 ends the anchored views' group at the block whose insertion's read throws: the
//! heading and the blocks before it (Block(k), next1.md).

use super::*;

/// Letters `A` at every position of either row.
struct Flat;

impl Sequences for Flat {
    fn letters(&self, _seq: SeqKey, from: u64, to: u64, out: &mut Vec<u8>) {
        out.resize(out.len() + (to - from + 1) as usize, b'A');
    }

    fn label(&self, _seq: SeqKey, out: &mut Vec<u8>) {
        out.extend_from_slice(b"x");
    }

    fn masks(&self, _seq: SeqKey, _out: &mut Vec<Mask>) {}

    fn rows_match(&self, a: SeqKey, b: SeqKey) -> bool {
        a == b
    }
}

fn d10() -> Denseg {
    Denseg {
        ids: vec![SeqKey::Query, SeqKey::Subject(0)],
        lens: vec![100, 1900, 100],
        starts: vec![0, 0, DENSEG_GAP, 100, 100, 2000],
        wide: WidePositions::default(),
        plus: vec![true; 2],
        widths: Vec::new(),
    }
}

/// The reads of the display of the d10 group's map (`anchored`, with the line length `line`),
/// each answered by `throws` (a throw: `None`), and where the display ends.
fn reads(
    anchored: bool,
    line: Option<usize>,
    throws: impl Fn(&DisplayRead) -> bool,
) -> (Vec<DisplayRead>, Option<GroupEnd>) {
    let ds = d10();
    let mut buffers = aln_vec::MapBuffers::default();
    let map = group_map(&ds, &mut buffers, anchored).expect("a map");
    let mut asked = Vec::new();
    let end = display_reads(&map, line, |read| -> io::Result<Option<usize>> {
        asked.push(read);
        let (DisplayRead::Prepare { from, to, .. } | DisplayRead::Insert { from, to, .. }) = read;
        Ok((!throws(&read)).then_some((to - from + 1) as usize))
    })
    .expect("no refusal");
    (asked, end)
}

const PREPARE_ANCHORED: [DisplayRead; 4] = [
    DisplayRead::Prepare {
        row: 0,
        from: 0,
        to: 99,
    },
    DisplayRead::Prepare {
        row: 0,
        from: 100,
        to: 199,
    },
    DisplayRead::Prepare {
        row: 1,
        from: 0,
        to: 99,
    },
    DisplayRead::Prepare {
        row: 1,
        from: 2000,
        to: 2099,
    },
];

const INSERT: DisplayRead = DisplayRead::Insert {
    row: 1,
    from: 100,
    to: 1999,
};

// The insertions that `row_inserts` records are those of `whole_aln_seq_string`, without a
// letter read: the anchored map's row 1 holds q1 100..1999 after the anchor's column 100.
#[test]
fn row_inserts_are_whole_aln_seq_string_s() {
    let ds = d10();
    let mut buffers = aln_vec::MapBuffers::default();
    let map = group_map(&ds, &mut buffers, true).expect("a map");
    for row in 0..2 {
        let mut wide = aln_vec::WideRows::default();
        let whole = map
            .whole_aln_seq_string(row, 60, &Flat, &mut wide)
            .expect("a row");
        let mut wide = aln_vec::WideRows::default();
        let inserts = map.row_inserts(row, &mut wide).expect("a row");
        assert_eq!(inserts.inserts, whole.inserts);
        assert!(inserts.buffer.is_empty());
    }
    let mut wide = aln_vec::WideRows::default();
    assert_eq!(
        map.row_inserts(1, &mut wide).expect("a row").inserts.len(),
        1
    );
}

// The anchored views read each row's segments (`x_PrepareRowData`), then the insertion on its
// block: with 60 columns a line, block 1 (columns 60..119; the insertion follows column 99), so
// that its throw ends the group after block 0 (`Block(1)`); 50 columns, block 2; 101 columns,
// block 0 (the heading alone). Where every read reads, the display ends nowhere.
#[test]
fn the_anchored_display_ends_at_the_block_of_the_insertion_that_throws() {
    let is_insert = |read: &DisplayRead| matches!(read, DisplayRead::Insert { .. });
    let (asked, end) = reads(true, Some(60), is_insert);
    let mut expected = PREPARE_ANCHORED.to_vec();
    expected.push(INSERT);
    assert_eq!(asked, expected);
    assert_eq!(end, Some(GroupEnd::Block(1)));
    assert_eq!(reads(true, Some(50), is_insert).1, Some(GroupEnd::Block(2)));
    assert_eq!(
        reads(true, Some(101), is_insert).1,
        Some(GroupEnd::Block(0))
    );
    let (asked, end) = reads(true, Some(60), |_| false);
    assert_eq!(asked, expected);
    assert_eq!(end, None);
}

// A throw of a read of `x_PrepareRowData` ends the group before any of its lines (`Prepare`):
// no read after it.
#[test]
fn a_prepare_read_that_throws_ends_the_display_before_its_lines() {
    let (asked, end) = reads(true, Some(60), |read| {
        matches!(read, DisplayRead::Prepare { row: 1, .. })
    });
    assert_eq!(asked, PREPARE_ANCHORED[..3].to_vec());
    assert_eq!(end, Some(GroupEnd::Prepare(1)));
}

// The flat views' map reads every segment of each row in `x_PrepareRowData`, the insertion's
// letters too, and records no insertion: no read follows. Without a line length (the views other
// than the anchored ones) the reads end after `x_PrepareRowData`.
#[test]
fn the_flat_display_reads_the_insertion_s_letters_in_prepare() {
    let (asked, end) = reads(false, Some(60), |_| false);
    let mut expected = PREPARE_ANCHORED[..3].to_vec();
    expected.push(DisplayRead::Prepare {
        row: 1,
        from: 100,
        to: 1999,
    });
    expected.push(PREPARE_ANCHORED[3]);
    assert_eq!(asked, expected);
    assert_eq!(end, None);
    let (asked, end) = reads(true, None, |_| false);
    assert_eq!(asked, PREPARE_ANCHORED.to_vec());
    assert_eq!(end, None);
}
