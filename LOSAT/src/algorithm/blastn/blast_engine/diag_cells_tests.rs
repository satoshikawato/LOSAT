//! Tests of the cells of the diagonal hash: against NCBI's linked chains (`Linked`).
use super::super::{diag_hash_insert_window, diag_spec, DiagHashTable};
use super::*;
use crate::utils::random_tests::Random;

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:361-449
/// NCBI's table: the cells of all buckets in one array, linked, 0 for no cell. With `tail` a new cell
/// goes to the chain's tail (`diag_spec.rs`), else to its head.
struct Linked {
    backbone: Vec<usize>,
    chain: Vec<(DiagHashCell, usize)>,
    tail: bool,
}

impl Linked {
    fn new(tail: bool) -> Self {
        Self {
            backbone: vec![0; DIAGHASH_NUM_BUCKETS],
            chain: vec![(DiagHashCell::default(), 0)],
            tail,
        }
    }

    fn clear(&mut self) {
        *self = Self::new(self.tail);
    }

    /// The cells of a bucket's chain, by their numbers.
    fn walk(&self, bucket: usize) -> Vec<usize> {
        let first = Some(self.backbone[bucket]).filter(|&index| index != 0);
        std::iter::successors(first, |&index| {
            Some(self.chain[index].1).filter(|&next| next != 0)
        })
        .collect()
    }

    fn cells(&self, bucket: usize) -> Vec<DiagHashCell> {
        let walk = self.walk(bucket);
        walk.iter().map(|&index| self.chain[index].0).collect()
    }

    fn retrieve(&self, diag: i32) -> Option<(i32, i32, bool)> {
        let mut cells = self.cells(diag_spec::bucket_of(diag)).into_iter();
        let cell = cells.find(|cell| cell.diag == diag)?;
        Some((cell.level, cell.hit_len, cell.hit_saved))
    }

    /// The insert, and whether it took a cell of the chain (else it made one).
    fn insert(&mut self, new: DiagHashCell, s_off: i32, window: i32) -> bool {
        let bucket = diag_spec::bucket_of(new.diag);
        let walk = self.walk(bucket);
        let writable = walk.iter().find(|&&index| {
            let cell = self.chain[index].0;
            cell.diag == new.diag || s_off - cell.level > window
        });
        if let Some(&index) = writable {
            self.chain[index].0 = new;
            return true;
        }
        let made = self.chain.len();
        match walk.last() {
            Some(&last) if self.tail => {
                self.chain[last].1 = made;
                self.chain.push((new, 0));
            }
            _ => {
                self.chain.push((new, self.backbone[bucket]));
                self.backbone[bucket] = made;
            }
        }
        false
    }
}

fn same(table: &DiagHashTable, linked: &Linked, at: &str) {
    for bucket in 0..DIAGHASH_NUM_BUCKETS {
        let cells: Vec<_> = table.chain(bucket).collect();
        assert_eq!(cells, linked.cells(bucket), "{at}: bucket {bucket}");
        assert_eq!(table.cells.len(bucket), cells.len());
    }
}

/// A table without the bounds of LOSAT_X_DIAGLV, so that every retrieve walks.
fn table(window: i32) -> DiagHashTable {
    let mut table = DiagHashTable::new(window);
    table.max_level = Vec::new();
    table
}

// Every form of the table (the one-thread history with one hit and with two, and the search without
// the history) against the linked chains: each retrieve, and after the inserts of a chunk every chain
// cell for cell, in its order. Few buckets with hundreds of cells and many with a few; levels before
// and after the hits, so that inserts find their diagonal, a stale cell or none; several chunks on one
// table, which is emptied between them or not.
#[test]
fn the_cells_are_those_of_the_linked_chains() {
    let mut rng = Random::xorshift(0x5EED_CE11);
    let (mut found, mut longest, mut taken, mut made) = (0, 0, 0, 0);
    for case in 0..48 {
        let (window, word) = [(0, 7), (0, 11), (0, 28), (40, 11)][case % 4];
        let spec = window == 0 && case % 8 >= 4;
        let insert_window = diag_hash_insert_window(window, 0, word);
        let (mut table, mut linked) = (table(16), Linked::new(spec));
        if spec {
            table.begin_spec();
        }
        // (diagonals of 1, 7 or all buckets)
        let buckets = [1, 7, DIAGHASH_NUM_BUCKETS][case % 3];
        let per_bucket = [3, 40, 700][case / 3 % 3];
        let reach = [4, 60, 5000][case / 9 % 3];
        for chunk in 0..3 {
            let at = format!("case {case} chunk {chunk}");
            for step in 0..6000 {
                let bucket = rng.below(buckets) as i32;
                let diag = bucket + 512 * (rng.below(per_bucket) - per_bucket / 2);
                let s_off = table.offset + step / 4;
                let read = table.retrieve(diag);
                assert_eq!(read, linked.retrieve(diag), "{at} step {step}");
                found += usize::from(read.is_some());
                if s_off < read.map_or(0, |cell| cell.0) {
                    continue;
                }
                let new = DiagHashCell {
                    diag,
                    level: s_off + rng.below(reach),
                    hit_len: rng.below(90),
                    hit_saved: rng.below(2) == 0,
                };
                let (level, len, saved) = (new.level, new.hit_len, new.hit_saved);
                table.insert_plain(diag, level, len, saved, s_off, insert_window);
                if linked.insert(new, s_off, insert_window) {
                    taken += 1;
                } else {
                    made += 1;
                }
            }
            same(&table, &linked, &at);
            longest = longest.max((0..buckets).map(|b| table.cells.len(b)).max().unwrap_or(0));
            if spec || chunk == 1 {
                table.spec_chunk_end(1500);
                table.cells.clear();
                linked.clear();
                same(&table, &linked, &at);
            }
            table.offset += 1500 + 16;
        }
    }
    assert!(longest > 300, "{longest}");
    assert!(
        found > 10_000 && taken > 10_000 && made > 10_000,
        "{found} {taken} {made}"
    );
}

// The first cell of a chain that has the diagonal, and the first and the last that an insert may
// write, for chains of 0 to 40 cells from a few diagonals and levels, made at the head or at the tail,
// with cells of an earlier use in the room around them.
#[test]
fn a_walk_finds_the_first_cell_of_the_chain() {
    let mut rng = Random::xorshift(0x0F1B_5EED);
    let mut cells = DiagCells::new();
    for round in 0..4000 {
        let n = rng.below(41);
        let head = rng.below(2) == 0;
        cells.clear();
        let mut chain = Vec::new();
        for at in 0..n {
            let cell = DiagHashCell {
                diag: rng.below(24) - 12,
                level: rng.below(24),
                hit_len: at - 3,
                hit_saved: at % 3 == 0,
            };
            push(&mut cells, 5, cell, head);
            chain.push(cell);
        }
        if head {
            chain.reverse();
        }
        assert_eq!(cells.test_cells()[5], chain);
        let (diag, below) = (rng.below(24) - 12, rng.below(6));
        let may = |cell: &DiagHashCell| cell.diag == diag || cell.level < below;
        let at = format!("round {round}: {diag} {below} {chain:?}");
        let of_diag = chain.iter().find(|cell| cell.diag == diag).copied();
        assert_eq!(cells.find(5, diag), of_diag, "{at}");
        let (first, last) = (chain.iter().position(may), chain.iter().rposition(may));
        assert_eq!(cells.last_writable(5, diag, below), last, "{at}");
        let new = DiagHashCell {
            diag,
            level: 99,
            hit_len: 7,
            hit_saved: true,
        };
        assert_eq!(cells.overwrite(5, new, below), first, "{at}");
        if let Some(first) = first {
            chain[first] = new;
        }
        assert_eq!(cells.test_cells()[5], chain, "{at}");
    }
}

fn push(cells: &mut DiagCells, bucket: usize, cell: DiagHashCell, head: bool) {
    if head {
        cells.push_head(bucket, cell.diag, cell.level, cell.hit_len, cell.hit_saved);
    } else {
        cells.push_tail(bucket, cell);
    }
}

// The buckets of the partitions of a table, taken out and put back: each partition has the cells of
// its own buckets and no other, and a bucket that grew at the head or the tail, shrank or was emptied
// there comes back so.
#[test]
fn the_partitions_take_their_buckets_out_and_back() {
    let mut rng = Random::xorshift(0x9A27_0015);
    let cell = |rng: &mut Random| DiagHashCell {
        diag: rng.below(1 << 20),
        level: rng.below(1 << 20),
        hit_len: rng.below(1000),
        hit_saved: rng.below(2) == 0,
    };
    for (parts, head) in [1, 2, 7, 128, DIAGHASH_NUM_BUCKETS]
        .into_iter()
        .flat_map(|parts| [(parts, true), (parts, false)])
    {
        let mut parts_cells = vec![DiagCells::default(); parts];
        let mut table = DiagCells::new();
        for round in 0..4 {
            let mut want = table.test_cells();
            for (part, cells) in parts_cells.iter_mut().enumerate() {
                cells.copy_part(&table, part, parts, head);
                for (bucket, held) in cells.test_cells().iter().enumerate() {
                    let owned = bucket % parts == part;
                    let theirs = if owned { &want[bucket][..] } else { &[] };
                    assert_eq!(held, theirs, "{parts} parts, round {round}: {bucket}");
                }
                for bucket in (part..DIAGHASH_NUM_BUCKETS).step_by(parts) {
                    let mut new: Vec<_> = (0..rng.below(20)).map(|_| cell(&mut rng)).collect();
                    match rng.below(4) {
                        0 => {}
                        1 => {
                            cells.fill(bucket, new.len(), DiagHashCell::default());
                            want[bucket] = vec![DiagHashCell::default(); new.len()];
                        }
                        _ => {
                            new.iter().for_each(|&cell| push(cells, bucket, cell, head));
                            if head {
                                new.reverse();
                                want[bucket].splice(0..0, new);
                            } else {
                                want[bucket].extend(&new);
                            }
                        }
                    }
                }
            }
            for (part, cells) in parts_cells.iter().enumerate() {
                table.copy_part(cells, part, parts, head);
            }
            assert_eq!(table.test_cells(), want, "{parts} parts, round {round}");
        }
        table.clear();
        assert!(table.is_empty());
    }
}

// A table without cells has no block of words, and no partition's copy of it gets one (the text at
// `DiagCells::words`); the first cell makes it.
#[test]
fn a_table_without_cells_has_no_words() {
    let table = DiagCells::new();
    for head in [false, true] {
        let mut part = DiagCells::default();
        part.copy_part(&table, 1, 4, head);
        assert_eq!((table.words.capacity(), part.words.capacity()), (0, 0));
        assert_eq!(part.find(5, 0), None);
        let cell = DiagHashCell {
            diag: 3,
            level: 4,
            hit_len: 5,
            hit_saved: true,
        };
        push(&mut part, 5, cell, head);
        assert!(part.words.len() >= LEAST_WORDS + LANES);
        assert_eq!(part.find(5, 3), Some(cell));
    }
}

// The masks of the 128-bit compares (`lanes_bits` on x86_64, little-endian aarch64 and wasm32 with simd128) are
// the lane by lane masks: lanes and values drawn from a few values around each other and the ends of
// `i32`, then every lane equal.
#[test]
fn the_lane_masks_are_the_lane_by_lane_masks() {
    let mut rng = Random::xorshift(0x3A5C_0FF1);
    let values = [
        i32::MIN,
        i32::MIN + 1,
        -2,
        -1,
        0,
        1,
        2,
        3,
        i32::MAX - 1,
        i32::MAX,
    ];
    let pick = |rng: &mut Random| rng.pick(&values);
    let (mut some_eq, mut some_lt, mut both) = (0, 0, 0);
    for _ in 0..200_000 {
        let diags: [i32; 8] = std::array::from_fn(|_| pick(&mut rng));
        let levels: [i32; 8] = std::array::from_fn(|_| pick(&mut rng));
        let (diag, below) = (pick(&mut rng), pick(&mut rng));
        let at = format!("{diags:?} == {diag}, {levels:?} < {below}");
        let (eq, lt) = (eq_mask(&diags, diag), lt_mask(&levels, below));
        let want_eq = scalar_mask::<true, false>(&diags, diag, &levels, below);
        let want_lt = scalar_mask::<false, true>(&diags, diag, &levels, below);
        assert_eq!((eq, lt), (want_eq, want_lt), "{at}");
        let of_both = lanes_bits::<true, true>(&diags, diag, &levels, below);
        assert_eq!(of_both & 0xff, eq | lt, "{at}");
        assert_eq!(of_both >> 8 & !(eq | lt), 0, "{at}");
        some_eq += usize::from(eq != 0 && eq != 0xff);
        some_lt += usize::from(lt != 0 && lt != 0xff);
        both += usize::from(eq & !lt != 0 && lt & !eq != 0);
    }
    assert!(some_eq > 1000 && some_lt > 1000 && both > 1000);
    for v in values {
        assert_eq!(eq_mask(&[v; 8], v), 0xff);
        assert_eq!(lt_mask(&[v; 8], v), 0);
    }
}
