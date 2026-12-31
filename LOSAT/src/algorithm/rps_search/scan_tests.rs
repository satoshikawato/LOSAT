use super::*;
use crate::seqdb::rps::RPS_BACKBONE_SIZE;

fn word(letters: [u8; 3]) -> usize {
    (usize::from(letters[0]) << 10) | (usize::from(letters[1]) << 5) | usize::from(letters[2])
}

struct Table {
    cells: Vec<[i32; 4]>,
    overflow: Vec<i32>,
    pv: Vec<u64>,
}

impl Table {
    fn new() -> Self {
        Self {
            cells: vec![[0; 4]; RPS_BACKBONE_SIZE + 1],
            overflow: Vec::new(),
            pv: vec![0; RPS_BACKBONE_SIZE / 64],
        }
    }

    fn set(&mut self, w: usize, hits: &[i32]) {
        let mut cell = [hits.len() as i32, 0, 0, 0];
        if hits.len() <= 3 {
            cell[1..=hits.len()].copy_from_slice(hits);
        } else {
            cell[1] = hits[0];
            cell[2] = (self.overflow.len() * 4) as i32;
            self.overflow.extend_from_slice(&hits[1..]);
        }
        self.cells[w] = cell;
        self.pv[w / 64] |= 1 << (w % 64);
    }

    fn view(&self) -> RpsTable<'_> {
        RpsTable {
            cells: &self.cells,
            overflow: &self.overflow,
            pv: &self.pv,
        }
    }
}

/// Every hit of `buckets`, filled from the diagonal `first` on, as (row, query offset), in the
/// order they are read.
fn drained(buckets: &mut RpsBuckets, first: i32) -> Vec<(u32, u32)> {
    let mut hits = Vec::new();
    buckets.drain(|block| {
        for &entry in block.entries {
            let s = block.s_base + s_place(entry);
            hits.push((block.query_offset(entry, s, first), s));
        }
    });
    hits
}

/// All hits of the words `words` of `subject`, on a volume of `rows` rows.
fn all_hits(
    table: &Table,
    subject: &[u8],
    words: std::ops::Range<usize>,
    rows: usize,
) -> RpsWordList {
    let mut list = RpsWordList::default();
    let all = RpsDiagonals {
        first: 1 - words.end as i32,
        width: 0,
        every: None,
    };
    list.make(&table.view(), subject, words, rows, all, &mut {
        usize::MAX
    });
    list
}

// NCBI's buckets: hits go to the bucket of their row in the order of the scan; a cell's overflow run
// keeps its order.
#[test]
fn hits_fill_the_buckets_of_rows_in_scan_order() {
    let mut table = Table::new();
    table.set(word([1, 2, 3]), &[4100, 10]);
    table.set(word([2, 3, 1]), &[20, 2060, 30, 2050, 5000]);
    let subject = [1u8, 2, 3, 1, 2, 3];
    let mut list = all_hits(&table, &subject, 0..4, 5_100);
    let mut buckets = RpsBuckets::default();
    buckets.open(0..5_100);
    let end = buckets.fill(&table.overflow, &mut list, 0, (0, u32::MAX), usize::MAX);
    assert_eq!(end, list.len());
    assert_eq!(
        drained(&mut buckets, 0),
        [
            (8, 0),
            (18, 1),
            (28, 1),
            (8, 3),
            (2058, 1),
            (2048, 1),
            (4098, 0),
            (4998, 1),
            (4098, 3),
        ]
    );
    assert!(drained(&mut buckets, 0).is_empty());
}

// A scan stops before the word whose hits do not fit, and the next one starts there.
#[test]
fn a_full_scan_restarts_at_the_word_that_did_not_fit() {
    let mut table = Table::new();
    table.set(word([1, 1, 1]), &[2, 3, 4]);
    let ends = |letters: usize, max_hits: usize| {
        let (subject, words) = (vec![1u8; letters], word_count(letters));
        let all = RpsDiagonals {
            first: 1 - words as i32,
            width: 0,
            every: None,
        };
        let (mut list, mut ends) = (RpsWordList::default(), vec![0]);
        while ends.last() != Some(&words) {
            let words = ends[ends.len() - 1]..words;
            let scan = list.make(&table.view(), &subject, words, 5, all, &mut { max_hits });
            assert_eq!(list.len(), 3 * (scan - ends[ends.len() - 1]));
            ends.push(scan);
        }
        ends.split_off(1)
    };
    // Room for seven hits: two words (six hits), then the third does not fit.
    assert_eq!(ends(6, 7), [2, 4]);
    assert_eq!(ends(6, 12), [4]);
    assert_eq!(ends(7, 6), [2, 4, 5]);
}

/// A deterministic sequence of pseudo-random numbers (no NCBI counterpart: test data).
fn lcg(state: &mut u64) -> u32 {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    (*state >> 33) as u32
}

/// The words `[1, 1, 1]`, `[1, 1, 2]`, `[2, 1, 1]` and `[1, 2, 1]` with ascending lists of 900, 3, 4
/// and 1 rows below 9,000, and a query that has them across a segment of 2^16 offsets, with its hits
/// as (diagonal, query offset) in ascending order.
fn across_a_segment() -> (Table, Vec<u8>, Vec<(i32, u32)>) {
    let mut state = 12_345u64;
    let mut table = Table::new();
    let mut lists = Vec::new();
    for (letters, hits) in [
        ([1u8, 1, 1], 900),
        ([1, 1, 2], 3),
        ([2, 1, 1], 4),
        ([1, 2, 1], 1),
    ] {
        let mut list: Vec<i32> = (0..hits)
            .map(|_| 2 + (lcg(&mut state) % 8_997) as i32)
            .collect();
        list.sort_unstable();
        list.dedup();
        table.set(word(letters), &list);
        lists.push((letters, list));
    }
    let start = (1usize << SEGMENT_SHIFT) - 60;
    let mut subject = vec![20u8; start + 120];
    subject[start..].fill_with(|| 1 + u8::from(lcg(&mut state).is_multiple_of(5)));
    let mut hits = Vec::new();
    for s in start - 2..word_count(subject.len()) {
        for (letters, list) in &lists {
            if subject[s..s + 3] == letters[..] {
                hits.extend(list.iter().map(|&entry| (entry - 2 - s as i32, s as u32)));
            }
        }
    }
    hits.sort_unstable();
    (table, subject, hits)
}

// The ranges of diagonals of a query have every hit once, each diagonal's in the order of the
// query, whole across a segment of 2^16 query offsets, whether a scan stops early, the list goes on
// from the range before or is made for each.
#[test]
fn the_ranges_of_diagonals_have_every_hit_once() {
    let (table, subject, expected) = across_a_segment();
    let words = word_count(subject.len());
    let start = (1usize << SEGMENT_SHIFT) - 62;
    let (width, lowest) = (4_096i32, 1 - words as i32);
    for (goes_on, most_hits) in [
        (false, usize::MAX),
        (true, usize::MAX),
        (true, 700),
        (false, 1),
    ] {
        let (mut buckets, mut list) = (RpsBuckets::default(), RpsWordList::default());
        let mut found = Vec::new();
        for first in (lowest..9_000).step_by(width as usize) {
            if !goes_on || first == lowest {
                let of = RpsDiagonals {
                    first,
                    width,
                    every: None,
                };
                list.make(&table.view(), &subject, start..words, 9_000, of, &mut {
                    usize::MAX
                });
            }
            buckets.open(first.max(0) as usize..9_000);
            let mut read = 0;
            while read < list.len() {
                let at = (first, width as u32 - 1);
                let next = buckets.fill(&table.overflow, &mut list, read, at, most_hits);
                assert!(next > read);
                read = next;
                let mut last = None;
                for (row, s) in drained(&mut buckets, first) {
                    let hit = Some((row / 2_048, s));
                    assert!(last <= hit, "{last:?} {hit:?}");
                    last = hit;
                    let diagonal = row as i32 - s as i32;
                    assert!((first..first + width).contains(&diagonal));
                    found.push((diagonal, s));
                }
            }
        }
        // (Stable: a diagonal's hits stay in the order they were read.)
        found.sort_by_key(|&(diagonal, _)| diagonal);
        assert_eq!(found, expected, "{goes_on} {most_hits}");
    }
}

// The hits of the diagonals of a range and of those a table's length apart: each once, and in one
// bucket in the order of the query.
#[test]
fn a_range_has_the_hits_of_the_diagonals_a_table_length_apart() {
    let (table, subject, expected) = across_a_segment();
    let words = word_count(subject.len());
    let start = (1usize << SEGMENT_SHIFT) - 62;
    let (width, length) = (2_048i32, 4_096i32);
    // The first diagonal of the words from `start` on.
    let lowest = 1 - words as i32;
    let mut found = Vec::new();
    for first in [lowest, lowest + width] {
        let mut list = RpsWordList::default();
        let of = RpsDiagonals {
            first,
            width,
            every: Some(length),
        };
        list.make(&table.view(), &subject, start..words, 9_000, of, &mut {
            usize::MAX
        });
        let mut buckets = RpsBuckets::default();
        buckets.open(0..9_000);
        buckets.fill(&table.overflow, &mut list, 0, (first, u32::MAX), usize::MAX);
        let mut last = None;
        for (row, s) in drained(&mut buckets, first) {
            assert!(last <= Some((row / 2_048, s)));
            last = Some((row / 2_048, s));
            let diagonal = row as i32 - s as i32;
            assert!((diagonal - first).rem_euclid(length) < width);
            found.push((diagonal, s));
        }
    }
    found.sort_unstable();
    assert_eq!(found, expected);
}

// NCBI's buckets of rows across a segment of 2^16 query offsets: each one's hits in the order of the
// scan, a word's in the order of its cell (lists in any order).
#[test]
fn the_buckets_of_rows_are_ncbis_across_a_segment() {
    let lists: [([u8; 3], &[i32]); 3] = [
        ([1, 2, 3], &[12_000, 10, 4_100]),
        ([2, 3, 1], &[5_000, 30, 2_060, 20, 2_050]),
        ([3, 1, 2], &[18_100, 18_000]),
    ];
    let mut table = Table::new();
    for (letters, list) in lists {
        table.set(word(letters), list);
    }
    let start = (1usize << SEGMENT_SHIFT) - 7;
    let mut subject = vec![20u8; start];
    subject.extend([1u8, 2, 3].iter().cycle().take(20));
    let words = word_count(subject.len());
    let rows = 20_000usize;
    let mut expected = vec![Vec::new(); rows / 2_048 + 1];
    for s in start..words {
        let listed = lists.iter().find(|(of, _)| subject[s..s + 3] == of[..]);
        for &entry in listed.unwrap().1 {
            let position = (entry - 2) as u32;
            expected[position as usize / 2_048].push((position, s as u32));
        }
    }
    let mut list = all_hits(&table, &subject, 0..words, rows);
    let mut buckets = RpsBuckets::default();
    buckets.open(0..rows);
    buckets.fill(&table.overflow, &mut list, 0, (0, u32::MAX), usize::MAX);
    assert_eq!(drained(&mut buckets, 0), expected.concat());
}

// The blocks of a bucket come back once they are read, and the next scan takes them again.
#[test]
fn the_blocks_are_used_again() {
    let mut table = Table::new();
    let list: Vec<i32> = (2..2_002).collect();
    table.set(word([1, 1, 1]), &list);
    let subject = [1u8; 12];
    let mut buckets = RpsBuckets::default();
    let blocks = |buckets: &RpsBuckets| {
        let chained = buckets.chains.iter().map(Vec::len).sum::<usize>();
        buckets.heads.len() + buckets.free.len() + chained
    };
    for _ in 0..3 {
        let mut list = all_hits(&table, &subject, 0..10, 2_000);
        buckets.open(0..2_000);
        buckets.fill(&table.overflow, &mut list, 0, (0, u32::MAX), usize::MAX);
        assert_eq!(drained(&mut buckets, 0).len(), 20_000);
        assert_eq!(blocks(&buckets), 20_000usize.div_ceil(BLOCK_ENTRIES));
    }
}
