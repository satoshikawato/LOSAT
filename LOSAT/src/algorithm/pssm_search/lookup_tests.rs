use super::*;
use crate::algorithm::pssm_search::rows::QueryPssm;

fn pssm(rows: Vec<[i32; BLASTAA_SIZE]>) -> QueryPssm {
    QueryPssm::new(rows)
}

/// The hits of a word (NCBIstdaa letters) in a finalized table, through its presence bit.
fn hits(table: &BlastAaLookupTable<BackboneCell>, word: &[u8]) -> Vec<i32> {
    let mut index = 0usize;
    for &letter in word {
        index = (index << 5) | letter as usize;
    }
    if table.pv[index >> PV_ARRAY_BTS] & (1 << (index & PV_ARRAY_MASK)) == 0 {
        return Vec::new();
    }
    table.get_hits(index).to_vec()
}

// A PSSM of rows that score one letter per position high: each position's word of three
// letters reaches the threshold only with those letters, so the table holds exactly the
// query's words (the offsets in position order), and a word whose sum misses the threshold
// is not added (no exact-word rule).
#[test]
fn words_reaching_the_threshold_are_added_in_position_order() {
    let mut rows = vec![[-4i32; BLASTAA_SIZE]; 6];
    // A C D A C D (NCBIstdaa 1, 3, 4)
    for (pos, letter) in [1usize, 3, 4, 1, 3, 4].into_iter().enumerate() {
        rows[pos][letter] = 5;
    }
    let rows = pssm(rows);
    let table = build_pssm_lookup(&rows, 3, 11);
    assert_eq!(hits(&table, &[1, 3, 4]), vec![0, 3]);
    assert_eq!(hits(&table, &[3, 4, 1]), vec![1]);
    assert_eq!(hits(&table, &[4, 1, 3]), vec![2]);
    assert_eq!(table.longest_chain, 2);
    // 15 >= 11, but one other letter gives 5 + 5 - 4 = 6 < 11.
    assert!(hits(&table, &[1, 3, 3]).is_empty());
    // Threshold 16: no word reaches it (the best is 15), not even the query's own.
    let table = build_pssm_lookup(&rows, 3, 16);
    assert!(table.backbone.iter().all(|cell| cell.num_used == 0));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:623-658: the words of each lookup segment, none across a masked
// position; a segment shorter than a word and an inverted one add nothing.
#[test]
fn words_come_from_the_lookup_segments_only() {
    let mut rows = vec![[-4i32; BLASTAA_SIZE]; 6];
    for (pos, letter) in [1usize, 3, 4, 1, 3, 4].into_iter().enumerate() {
        rows[pos][letter] = 5;
    }
    let rows = pssm(rows);
    // Position 3 masked: the segments [0, 2] and [4, 5]; only the word at 0 fits.
    let table = build_pssm_lookup_in(&rows, 3, 11, &[(0, 2), (4, 5)]);
    assert_eq!(hits(&table, &[1, 3, 4]), vec![0]);
    assert!(hits(&table, &[3, 4, 1]).is_empty());
    assert!(hits(&table, &[4, 1, 3]).is_empty());
    // The whole query as one segment is `build_pssm_lookup`'s table.
    let whole = build_pssm_lookup_in(&rows, 3, 11, &[(0, 5)]);
    let all = build_pssm_lookup(&rows, 3, 11);
    assert_eq!(whole.pv, all.pv);
    for word in [[1, 3, 4], [3, 4, 1], [4, 1, 3]] {
        assert_eq!(hits(&whole, &word), hits(&all, &word));
    }
    let none = build_pssm_lookup_in(&rows, 3, 11, &[(6, 5)]);
    assert!(none.backbone.iter().all(|cell| cell.num_used == 0));
}

// Chains of more than three offsets go to the overflow array in index order, with the cell's
// cursor in its first entry.
#[test]
fn long_chains_go_to_the_overflow_array() {
    let mut rows = vec![[-4i32; BLASTAA_SIZE]; 7];
    for row in rows.iter_mut() {
        row[1] = 5;
    }
    let rows = pssm(rows);
    let table = build_pssm_lookup(&rows, 3, 15);
    assert_eq!(hits(&table, &[1, 1, 1]), vec![0, 1, 2, 3, 4]);
    assert_eq!(table.overflow[..], [0, 1, 2, 3, 4]);
    assert_eq!(table.longest_chain, 5);
    assert_eq!(table.query_length, 7);
}

/// The de Bruijn sequence of order 3 over the 28 letters, unwrapped (`debruijn` of the unit
/// test below): every word of 3 letters appears once.
fn debruijn3() -> Vec<u8> {
    fn db(t: usize, p: usize, a: &mut [usize; 7], out: &mut Vec<u8>) {
        if t > 3 {
            if 3 % p == 0 {
                out.extend(a[1..=p].iter().map(|&letter| letter as u8));
            }
            return;
        }
        a[t] = a[t - p];
        db(t + 1, p, a, out);
        for letter in a[t - p] + 1..BLASTAA_SIZE {
            a[t] = letter;
            db(t + 1, t, a, out);
        }
    }
    let mut out = Vec::new();
    db(1, 1, &mut [0; 7], &mut out);
    let wrap: Vec<u8> = out[..2].to_vec();
    out.extend(wrap);
    out
}

// NCBI unit test (598d8ae6): c++/src/algo/blast/unit_tests/api/aalookup_unit_test.cpp:310-421 testDebruijnPSSM
// NCBI compiles the case out (`#if 0`, "Needs to be fixed to actually use a PSSM"); this port runs
// it on the PSSM table: the query is the de Bruijn sequence of order 3 (every word once), the PSSM
// row of each position BLOSUM62's column of its letter (row `i` of `posMatrix`, column `j`, is the
// entry of `matrix` at row `j` and at the column of the letter of `sequence` at position one past
// `i`), threshold 11, word size 3. Every word's cell holds exactly the query words whose score with
// it reaches 11 (the brute-force count of the test): the PSSM table has no exact-word rule.
#[test]
fn debruijn_pssm_cells_hold_the_brute_force_neighbours() {
    let sequence = debruijn3();
    assert_eq!(sequence.len(), BLASTAA_SIZE.pow(3) + 2);
    let matrix = |q: usize, s: usize| crate::utils::matrix::blosum62_score(q as u8, s as u8);
    let rows = pssm(
        sequence
            .iter()
            .map(|&letter| {
                let mut row = [0i32; BLASTAA_SIZE];
                for (j, cell) in row.iter_mut().enumerate() {
                    *cell = matrix(j, letter as usize);
                }
                row
            })
            .collect(),
    );
    let table = build_pssm_lookup(&rows, 3, 11);
    // count(i, j, k) = #{(x, y, z): m[i][x] + m[j][y] + m[k][z] >= 11}, by the number of z of
    // each row k reaching each threshold.
    let sorted: Vec<Vec<i32>> = (0..BLASTAA_SIZE)
        .map(|k| {
            let mut row: Vec<i32> = (0..BLASTAA_SIZE).map(|z| matrix(k, z)).collect();
            row.sort_unstable();
            row
        })
        .collect();
    let reaching = |k: usize, t: i32| BLASTAA_SIZE - sorted[k].partition_point(|&v| v < t);
    for i in 0..BLASTAA_SIZE {
        for j in 0..BLASTAA_SIZE {
            let mut pairs = Vec::with_capacity(BLASTAA_SIZE * BLASTAA_SIZE);
            for x in 0..BLASTAA_SIZE {
                for y in 0..BLASTAA_SIZE {
                    pairs.push(matrix(i, x).saturating_add(matrix(j, y)));
                }
            }
            for k in 0..BLASTAA_SIZE {
                let count: usize = pairs
                    .iter()
                    .map(|&pair| reaching(k, 11i32.saturating_sub(pair)))
                    .sum();
                let index = (i << 10) | (j << 5) | k;
                assert_eq!(
                    table.backbone[index].num_used as usize, count,
                    "word ({i}, {j}, {k})"
                );
            }
        }
    }
}

/// `BlastLookupAddWordHit`: the offset appended to the hits of the word's index, computed from all
/// of its letters (`ComputeTableIndex`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_lookup.c:33-77
fn blast_lookup_add_word_hit<H: AddWordHit>(
    thin: &mut H,
    wordsize: usize,
    charsize: usize,
    seq: &[u8],
    query_offset: i32,
) {
    let mut index = 0usize;
    for &residue in &seq[..wordsize] {
        index = (index << charsize) | residue as usize;
    }
    thin.add_word_hit(index, query_offset);
}

/// The hits of `thin`'s cells (`LOSAT_X_PSSMCELL`).
fn cells_of(thin: &mut ThinBackbone) -> &mut XCellHits {
    match &mut thin.hits {
        WordHits::Cells(cells) => cells,
        WordHits::Chains(_) => panic!("a backbone of chains"),
    }
}

/// The hits of `thin`'s chains (`LOSAT_X_PSSMCELL=0`).
fn chains_of(thin: &mut ThinBackbone) -> &mut Vec<Vec<i32>> {
    match &mut thin.hits {
        WordHits::Chains(chains) => chains,
        WordHits::Cells(_) => panic!("a backbone of cells"),
    }
}

/// Every value of two finalized tables equal: each cell's count and entries (unused slots and
/// cursors included), the overflow array, the presence vector and the table's values.
fn assert_same_table(a: &BlastAaLookupTable<BackboneCell>, b: &BlastAaLookupTable<BackboneCell>) {
    assert_eq!(a.backbone.len(), b.backbone.len());
    for (i, (x, y)) in a.backbone.iter().zip(b.backbone.iter()).enumerate() {
        assert_eq!((x.num_used, x.entries), (y.num_used, y.entries), "cell {i}");
    }
    assert_eq!(a.overflow[..], b.overflow[..]);
    assert_eq!(a.pv, b.pv);
    assert_eq!(a.frame_bases, b.frame_bases);
    assert_eq!(a.num_contexts, b.num_contexts);
    assert_eq!(
        (
            a.query_length,
            a.word_length,
            a.alphabet_size,
            a.charsize,
            a.mask
        ),
        (
            b.query_length,
            b.word_length,
            b.alphabet_size,
            b.charsize,
            b.mask
        )
    );
    assert_eq!(
        (a.longest_chain, a.threshold, &a.row_max),
        (b.longest_chain, b.threshold, &b.row_max)
    );
}

/// A pseudo-random generator for the tests below (an LCG; its high bits).
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> u32 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) as u32
    }

    /// A value in `lo..=hi`.
    fn range(&mut self, lo: i32, hi: i32) -> i32 {
        lo + (self.next() % (hi - lo + 1) as u32) as i32
    }
}

/// A PSSM of `len` rows of scores in `lo..=hi`, some letters scoring `hi` at every row (words of
/// them reach any threshold, so their cells take long chains).
fn random_pssm(rng: &mut Lcg, len: usize, lo: i32, hi: i32) -> QueryPssm {
    let rows = (0..len)
        .map(|_| {
            let mut row = [0i32; BLASTAA_SIZE];
            for (letter, score) in row.iter_mut().enumerate() {
                *score = if letter == 1 || letter == 11 {
                    hi
                } else {
                    rng.range(lo, hi)
                };
            }
            row
        })
        .collect();
    pssm(rows)
}

/// The table of the profiles `profiles`, each added at its offset in their concatenation (as
/// makeprofiledb adds a volume's profiles), built in cells (`in_cells`) or in chains.
fn build_profiles(
    profiles: &[&QueryPssm],
    word_length: usize,
    threshold: i64,
    in_cells: bool,
) -> BlastAaLookupTable<BackboneCell> {
    let mut thin = ThinBackbone::new_in(word_length, in_cells);
    let mut bias = 0usize;
    for rows in profiles {
        thin.add_pssm_words(*rows, bias as i32, threshold, &[(0, rows.len() as i64 - 1)]);
        bias += rows.len() + 1;
    }
    thin.finalize(bias, threshold as i32)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:282-366
// The cells (`LOSAT_X_PSSMCELL`) against a vector per word, in every cell: the count, the hits,
// the unused slots, the cursor, the presence bits, the overflow order and the longest chain; the
// chains (`=0`) give the same table. The first chains arise in reverse index order, later hits
// go to cells in place and to chains, and the hits per word range from 1 to hundreds.
#[test]
fn pssm_cell_build_preserves_every_cell_and_cursor() {
    for (seed, moduli, n) in [
        (771u64, [12u32, 16, 24], 16_384usize),
        (1, [28, 28, 28], 4_096),
        (0xdead_beef, [3, 5, 7], 8_192),
        (42, [28, 2, 28], 60_000),
        (7, [1, 1, 28], 1_000),
    ] {
        let mut cells = ThinBackbone::new_in(3, true);
        let mut chains = ThinBackbone::new_in(3, false);
        let mut expected = vec![Vec::new(); cells_of(&mut cells).cells.len()];
        assert_eq!(expected.len(), 28_540);
        let mut append = |word: [u8; 3], offset: i32| {
            let key = word.iter().fold(0usize, |k, &c| (k << 5) | usize::from(c));
            expected[key].push(offset);
            blast_lookup_add_word_hit(cells_of(&mut cells), 3, 5, &word, offset);
            blast_lookup_add_word_hit(chains_of(&mut chains), 3, 5, &word, offset);
        };
        for i in 0..9 {
            append([27; 3], i);
            append([0; 3], i + 1);
        }
        let mut rng = Lcg(seed);
        for _ in 0..n {
            let state = rng.next();
            let [a, b, c, _] = state.to_le_bytes();
            let word = [
                (u32::from(a) % moduli[0]) as u8,
                (u32::from(b) % moduli[1]) as u8,
                (u32::from(c) % moduli[2]) as u8,
            ];
            append(word, state as i32);
        }
        let result = cells.finalize(24_000, 11);
        assert_same_table(&result, &chains.finalize(24_000, 11));
        let mask = (1usize << 15) - 1;
        let mut pv = vec![0u32; x_pv_words(expected.len(), mask)];
        let mut overflow = Vec::new();
        let mut longest = 0;
        for (key, chain) in expected.iter().enumerate() {
            let cell = &result.backbone[key];
            assert_eq!(cell.num_used as usize, chain.len());
            assert_eq!(result.get_hits(key), chain.as_slice());
            longest = longest.max(chain.len());
            if !chain.is_empty() {
                pv[key >> PV_ARRAY_BTS] |= 1u32 << (key & PV_ARRAY_MASK);
            }
            let mut reference = BackboneCell::default();
            if chain.len() > AA_HITS_PER_CELL {
                reference.set_cursor(overflow.len());
                overflow.extend_from_slice(chain);
            } else {
                reference.entries[..chain.len()].copy_from_slice(chain);
            }
            assert_eq!(cell.entries, reference.entries, "seed {seed} cell {key}");
        }
        assert!(longest > AA_HITS_PER_CELL, "seed {seed}");
        assert_eq!(result.pv, pv);
        assert_eq!(result.overflow[..], overflow[..]);
        assert_eq!(result.longest_chain as usize, longest);
        assert_eq!((result.query_length, result.threshold), (24_000, 11));
    }
}

// The chains of `XCellHits::blocks` (`LOSAT_X_PSSMCELL`) at every length from 0 to 20 hits and at
// each length that fills a chain's first 1 to 11 blocks exactly (past the last doubling of
// `x_spill_size`), the one before it and the one after it, the words' hits added in turns (so
// their blocks interleave) and a run of one word at the end; the cells, cursors and overflow array
// equal those of the `=0` chains and of a chain-per-word model.
#[test]
fn pssm_cell_chains_of_every_length_cross_blocks() {
    let mut lengths: Vec<usize> = (0..=20).collect();
    let mut full = 0usize;
    for block in 0..11 {
        full += x_spill_size(block) - x_spill_head(block);
        lengths.extend([full - 1, full, full + 1]);
    }
    assert_eq!(full, 844);
    let run = full + 300;
    let mut cells = ThinBackbone::new_in(3, true);
    let mut chains = ThinBackbone::new_in(3, false);
    let mut expected = vec![Vec::new(); cells_of(&mut cells).cells.len()];
    let word_of = |n: usize| [(n % 28) as u8, (n / 28 % 28) as u8, 5];
    let key_of = |word: [u8; 3]| word.iter().fold(0usize, |k, &c| (k << 5) | usize::from(c));
    let mut offset = 0i32;
    let mut add = |word: [u8; 3], expected: &mut Vec<Vec<i32>>| {
        offset += 1;
        expected[key_of(word)].push(offset);
        blast_lookup_add_word_hit(cells_of(&mut cells), 3, 5, &word, offset);
        blast_lookup_add_word_hit(chains_of(&mut chains), 3, 5, &word, offset);
    };
    for turn in 0..full + 1 {
        for (n, &length) in lengths.iter().enumerate() {
            if turn < length {
                add(word_of(n), &mut expected);
            }
        }
    }
    for _ in 0..run {
        add(word_of(lengths.len()), &mut expected);
    }
    let result = cells.finalize(1_000, 11);
    assert_same_table(&result, &chains.finalize(1_000, 11));
    let mut overflow = Vec::new();
    for (key, chain) in expected.iter().enumerate() {
        let cell = &result.backbone[key];
        assert_eq!(cell.num_used as usize, chain.len(), "cell {key}");
        assert_eq!(result.get_hits(key), chain.as_slice(), "cell {key}");
        let mut reference = BackboneCell::default();
        if chain.len() > AA_HITS_PER_CELL {
            reference.set_cursor(overflow.len());
            overflow.extend_from_slice(chain);
        } else {
            reference.entries[..chain.len()].copy_from_slice(chain);
        }
        assert_eq!(cell.entries, reference.entries, "cell {key}");
    }
    assert_eq!(result.overflow[..], overflow[..]);
    assert_eq!(result.longest_chain as usize, run);
}

// A block's link (`LOSAT_X_PSSMCELL`) holds every start: one whose low half is negative as an
// `i32` (2^31 and up) and, on a 64-bit target, one that needs the high half (2^32 and up), which
// no table of a test reaches (an 8 GiB `blocks`).
#[test]
fn pssm_cell_links_hold_both_halves() {
    let mut blocks = vec![0i32; 4];
    for link in [
        0u64,
        16,
        0x8000_0000,
        0xffff_fff0,
        0x1_2345_6780,
        0x7fff_ffff_ffff_fff0,
    ] {
        let Ok(link) = usize::try_from(link) else {
            continue;
        };
        x_spill_set_link(&mut blocks, 2, link);
        assert_eq!(x_spill_link(&blocks, 2), link);
        assert_eq!(blocks[..2], [0, 0]);
    }
}

// The cells (`LOSAT_X_PSSMCELL`) and the chains (`=0`) give equal tables of random PSSMs: word
// sizes 2 to 4, thresholds from every word to none, lookup segments (masked ranges, an empty
// one), PSSMs of 0 to 300 rows; and the empty table of PHI-BLAST (`phi_hooks`).
#[test]
fn pssm_cells_and_chains_give_equal_tables() {
    let mut rng = Lcg(2026_1225);
    for word_length in [2usize, 3, 4] {
        for len in [0usize, 1, 2, 3, 4, 17, 120, 300] {
            if word_length == 4 && len > 120 {
                continue;
            }
            let rows = random_pssm(&mut rng, len, -5, 9);
            let last = len as i64 - 1;
            for threshold in [-200i32, 0, 9, 11, 13, 17, 27, 1_000] {
                // Keep the debug build's count of words small: every word of a long PSSM at a low
                // threshold, or of four letters, is millions.
                if (threshold < 9 && len > 17)
                    || (word_length == 4 && threshold < 27)
                    || (len == 300 && threshold < 13)
                {
                    continue;
                }
                for locations in [
                    vec![(0, last)],
                    vec![(0, last / 3), (last / 2, last)],
                    vec![(5, 2)],
                    Vec::new(),
                ] {
                    let build = |in_cells: bool| {
                        let mut thin = ThinBackbone::new_in(word_length, in_cells);
                        thin.add_pssm_words(&rows, 0, i64::from(threshold), &locations);
                        thin.finalize(rows.len(), threshold)
                    };
                    assert_same_table(&build(true), &build(false));
                }
            }
        }
    }
    let empty = |in_cells: bool| {
        let mut thin = ThinBackbone::new_in(3, in_cells);
        thin.add_pssm_words(&QueryPssm::new(Vec::new()), 0, 0, &[]);
        thin.finalize(0, 0)
    };
    let table = empty(true);
    assert_same_table(&table, &empty(false));
    assert_eq!((table.overflow.len(), table.longest_chain), (0, 0));
    assert!(table.pv.iter().all(|&bits| bits == 0));
}

// A makeprofiledb volume (`makeprofiledb::rps_files`): many profiles in one backbone, each at its
// offset in their concatenation, with a high threshold (chains of a few hits) and with one every
// word reaches (-1000: every cell a chain of every position); the cells and the chains give equal
// tables.
#[test]
fn pssm_cells_and_chains_give_equal_makeprofiledb_tables() {
    let mut rng = Lcg(5);
    let profiles: Vec<QueryPssm> = (0..30)
        .map(|i| {
            let len = 40 + rng.range(0, 80) as usize;
            random_pssm(&mut rng, len, -4 - (i % 3), 6 + (i % 5))
        })
        .collect();
    let refs: Vec<&QueryPssm> = profiles.iter().collect();
    for threshold in [13i64, 9] {
        let table = build_profiles(&refs, 3, threshold, true);
        assert_same_table(&table, &build_profiles(&refs, 3, threshold, false));
        assert!(table.longest_chain > 100, "threshold {threshold}");
        assert!(!table.overflow.is_empty());
    }
    let few: Vec<&QueryPssm> = refs[..3].to_vec();
    let positions: usize = few.iter().map(|rows| rows.len() - 2).sum();
    let table = build_profiles(&few, 3, -1_000, true);
    assert_same_table(&table, &build_profiles(&few, 3, -1_000, false));
    assert_eq!(table.longest_chain as usize, positions);
}

// makeprofiledb's volumes one after another in the memory of the chains of the volume before
// (`ThinBackbone::with_space`): a volume of long chains, then one of fewer and shorter ones, then
// the first again; each table equals the one built in memory of its own, and with
// `LOSAT_X_PSSMCELL=0` no memory is handed on.
#[test]
fn pssm_cell_volumes_share_the_memory_of_their_chains() {
    let mut rng = Lcg(11);
    let long = random_pssm(&mut rng, 200, -4, 7);
    let short = random_pssm(&mut rng, 60, -4, 6);
    for in_cells in [true, false] {
        let mut space = ChainSpace::default();
        for (rows, threshold) in [(&long, 5i64), (&short, 9), (&long, 5)] {
            let kept = space.0.capacity();
            let mut thin = ThinBackbone::new_in(3, in_cells).with_space(space);
            thin.add_pssm_words(rows, 0, threshold, &[(0, rows.len() as i64 - 1)]);
            let (table, next) = thin.finalize_keeping_space(rows.len() + 1, threshold as i32);
            assert!(!table.overflow.is_empty());
            assert_same_table(&table, &build_profiles(&[rows], 3, threshold, false));
            assert!(next.0.is_empty() && next.0.capacity() >= kept);
            assert_eq!(next.0.capacity() > 0, in_cells);
            space = next;
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:695-748
// The recursion's word indexes (`prefix` of `add_pssm_word_hits_core`) against a model that shares
// none of it: at each position every word of the alphabet is scored letter by letter, and a word
// that reaches the threshold is added by `blast_lookup_add_word_hit`, which computes the index from
// all its letters. Word sizes 2 to 4, thresholds from a few words to every word, the cells
// (`LOSAT_X_PSSMCELL`) and the chains (`=0`).
#[test]
fn pssm_word_indexes_equal_those_of_every_word_scored() {
    let mut rng = Lcg(2026_1226);
    for (word_length, len, thresholds) in [
        (2usize, 60usize, [16i32, 8, -100]),
        (3, 24, [25, 14, -100]),
        (4, 7, [34, 18, -100]),
    ] {
        let rows = random_pssm(&mut rng, len, -5, 9);
        for threshold in thresholds {
            let mut model = ThinBackbone::new_in(word_length, false);
            let mut hits = 0usize;
            for offset in 0..=len - word_length {
                let mut word = [0u8; 4];
                for n in 0..BLASTAA_SIZE.pow(word_length as u32) {
                    let mut rest = n;
                    let mut score = 0i32;
                    for (pos, letter) in word[..word_length].iter_mut().enumerate() {
                        *letter = (rest % BLASTAA_SIZE) as u8;
                        rest /= BLASTAA_SIZE;
                        score += rows.row(offset + pos)[usize::from(*letter)];
                    }
                    if score >= threshold {
                        let chains = chains_of(&mut model);
                        blast_lookup_add_word_hit(chains, word_length, 5, &word, offset as i32);
                        hits += 1;
                    }
                }
            }
            assert!(hits > 0, "word size {word_length} threshold {threshold}");
            let model = model.finalize(len, threshold);
            for in_cells in [true, false] {
                let mut thin = ThinBackbone::new_in(word_length, in_cells);
                let whole = [(0, len as i64 - 1)];
                thin.add_pssm_words(&rows, 0, i64::from(threshold), &whole);
                assert_same_table(&thin.finalize(len, threshold), &model);
            }
        }
    }
}
