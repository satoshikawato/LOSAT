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

/// Every hit of `buckets` as (bucket, place, query offset), in the order they are read.
fn drained(buckets: &mut RpsBuckets) -> Vec<(usize, u32, u32)> {
    let mut hits = Vec::new();
    buckets.drain(|block| {
        for &entry in block.entries {
            hits.push((block.bucket, place(entry), block.s_base + s_place(entry)));
        }
    });
    hits
}

fn window(from: usize, end: usize, first: i32) -> RpsWindow {
    RpsWindow {
        from,
        end,
        first,
        most_hits: usize::MAX,
        known: false,
    }
}

// NCBI's buckets: hits go to the bucket of their row in the order of the scan; a cell's overflow run
// keeps its order.
#[test]
fn hits_fill_the_buckets_of_rows_in_scan_order() {
    let mut table = Table::new();
    table.set(word([1, 2, 3]), &[4100, 10]);
    table.set(word([2, 3, 1]), &[20, 2060, 30, 2050, 5000]);
    let subject = [1u8, 2, 3, 1, 2, 3];
    let mut buckets = RpsBuckets::default();
    buckets.open(3);
    let mut cursors = RpsCursors::default();
    let end = buckets.fill::<true>(&table.view(), &subject, &window(0, 4, 0), &mut cursors);
    assert_eq!(end, 4);
    assert_eq!(
        drained(&mut buckets),
        [
            (0, 8, 0),
            (0, 18, 1),
            (0, 28, 1),
            (0, 8, 3),
            (1, 10, 1),
            (1, 0, 1),
            (2, 2, 0),
            (2, 902, 1),
            (2, 2, 3),
        ]
    );
    assert!(drained(&mut buckets).is_empty());
}

// A scan stops before the word whose hits do not fit, and the next one starts there.
#[test]
fn a_full_scan_restarts_at_the_word_that_did_not_fit() {
    let mut table = Table::new();
    table.set(word([1, 1, 1]), &[2, 3, 4]);
    // Room for seven hits: two words (six hits), then the third does not fit.
    assert_eq!(ncbi_scans(&table.view(), &[1; 6], 7), [2, 4]);
    assert_eq!(ncbi_scans(&table.view(), &[1; 6], 12), [4]);
    assert_eq!(ncbi_scans(&table.view(), &[1; 7], 6), [2, 4, 5]);
    assert_eq!(ncbi_scans(&table.view(), &[1; 2], 6), [0]);
}

/// A deterministic sequence of pseudo-random numbers (no NCBI counterpart: test data).
fn lcg(state: &mut u64) -> u32 {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    (*state >> 33) as u32
}

// The windows of diagonals of a query have every hit once, in the bucket of its diagonal, each
// diagonal's in the order of the query, whole across a segment of 2^21 query offsets, whether a pass
// stops early, the cursors know the lists or they are searched.
#[test]
fn the_windows_of_diagonals_have_every_hit_once() {
    let mut state = 12_345u64;
    let rows = 9_000i32;
    let mut table = Table::new();
    let mut lists = Vec::new();
    for (letters, hits) in [
        ([1u8, 1, 1], 900),
        ([1, 1, 2], 3),
        ([2, 1, 1], 4),
        ([1, 2, 1], 1),
    ] {
        let mut list: Vec<i32> = (0..hits)
            .map(|_| 2 + (lcg(&mut state) % (rows as u32 - 3)) as i32)
            .collect();
        list.sort_unstable();
        list.dedup();
        table.set(word(letters), &list);
        lists.push((letters, list));
    }
    let start = (1usize << SEGMENT_SHIFT) - 60;
    let mut subject = vec![20u8; start + 120];
    for letter in &mut subject[start..] {
        *letter = if lcg(&mut state).is_multiple_of(5) {
            2
        } else {
            1
        };
    }
    let words = word_count(subject.len());
    let mut expected = Vec::new();
    for s in start - 2..words {
        for (letters, list) in &lists {
            if subject[s..s + 3] == letters[..] {
                expected.extend(list.iter().map(|&entry| (entry - 2 - s as i32, s as u32)));
            }
        }
    }
    expected.sort_unstable();
    let lowest = -(words as i32 - 1);
    let count = 3usize;
    for (known, most_hits) in [
        (false, usize::MAX),
        (true, usize::MAX),
        (true, 700),
        (false, 1),
    ] {
        let mut buckets = RpsBuckets::default();
        buckets.open(count);
        let mut cursors = RpsCursors::default();
        cursors.prepare(words);
        let mut found = Vec::new();
        // The windows from the first that can have a hit of the words after `start`.
        let width = (count * 2048) as i32;
        let mut first = lowest;
        while first < rows {
            let mut from = start - 2;
            while from < words {
                let window = RpsWindow {
                    from,
                    end: words,
                    first,
                    most_hits,
                    known: known && first > lowest,
                };
                let next = buckets.fill::<false>(&table.view(), &subject, &window, &mut cursors);
                assert!(next > from);
                from = next;
                let mut last = None;
                for (bucket, place, s) in drained(&mut buckets) {
                    assert!(last.is_none_or(|last| last <= bucket));
                    last = Some(bucket);
                    found.push((first + (bucket * 2048) as i32 + place as i32, s));
                }
            }
            first += width;
        }
        let by_diagonal = |hits: &[(i32, u32)]| {
            let mut hits = hits.to_vec();
            hits.sort_by_key(|&(diagonal, _)| diagonal);
            hits
        };
        assert_eq!(by_diagonal(&found), expected, "{known} {most_hits}");
    }
}

// The windows of rows give NCBI's buckets: each one's hits in the order of the scan, a word's in the
// order of its cell (lists in any order), whole across a segment of 2^21 query offsets.
#[test]
fn the_windows_of_rows_give_ncbis_buckets_across_a_segment() {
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
    for count in [1usize, 3, 64] {
        let mut buckets = RpsBuckets::default();
        buckets.open(count);
        let mut found = Vec::new();
        for first in (0..rows).step_by(count * 2_048) {
            let all = window(0, words, first as i32);
            buckets.fill::<true>(&table.view(), &subject, &all, &mut RpsCursors::default());
            for (bucket, place, s) in drained(&mut buckets) {
                found.push(((first + bucket * 2_048) as u32 + place, s));
            }
        }
        assert_eq!(found, expected.concat(), "{count}");
    }
}

// The blocks of a bucket come back once they are read, and the next scan takes them again.
#[test]
fn the_blocks_are_used_again() {
    let mut table = Table::new();
    let list: Vec<i32> = (2..2_002).collect();
    table.set(word([1, 1, 1]), &list);
    let subject = [1u8; 12];
    let mut buckets = RpsBuckets::default();
    buckets.open(1);
    let blocks = |buckets: &RpsBuckets| {
        let heads = buckets.heads.iter().filter(|head| !head.block.is_empty());
        heads.count() + buckets.free.len() + buckets.chains.iter().map(Vec::len).sum::<usize>()
    };
    assert_eq!(blocks(&buckets), 0);
    for _ in 0..3 {
        let all = window(0, 10, 0);
        buckets.fill::<true>(&table.view(), &subject, &all, &mut RpsCursors::default());
        assert_eq!(drained(&mut buckets).len(), 20_000);
        assert_eq!(blocks(&buckets), 20_000usize.div_ceil(BLOCK_ENTRIES));
    }
}
