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
    assert_eq!(table.overflow, vec![0, 1, 2, 3, 4]);
    assert_eq!(table.longest_chain, 5);
    assert_eq!(table.query_length, 7);
}

/// Everything a finalized table holds, cell by cell (`BackboneCell` has no `PartialEq`).
type TableBytes = (
    Vec<(i32, [i32; AA_HITS_PER_CELL])>,
    Vec<i32>,
    Vec<u32>,
    [i32; 6],
);

fn table_bytes(table: &BlastAaLookupTable<BackboneCell>) -> TableBytes {
    (
        table
            .backbone
            .iter()
            .map(|cell| (cell.num_used, cell.entries))
            .collect(),
        table.overflow.clone(),
        table.pv.clone(),
        [
            table.query_length,
            table.word_length,
            table.charsize,
            table.mask,
            table.longest_chain,
            table.threshold,
        ],
    )
}

/// The table of NCBI's build of the PSSMs `profiles` (each with the bias of its offsets and its
/// threshold), by brute force and in NCBI's order: for each PSSM in turn and each of its offsets,
/// every word of `word_length` letters in the order of `s_AddPSSMWordHitsCore`'s recursion (its
/// letters ascending from the first) whose score reaches the threshold (the recursion keeps
/// exactly those) is appended to its word's chain (`BlastLookupAddWordHit`'s thin backbone); then
/// `BlastAaLookupFinalize` copies the chains to the cells, up to `AA_HITS_PER_CELL` in a cell and
/// longer ones to the overflow array in index order.
fn ncbi_table(
    profiles: &[(&QueryPssm, i32, i64)],
    word_length: usize,
    query_length: usize,
    threshold: i32,
) -> BlastAaLookupTable<BackboneCell> {
    fn words(
        rows: &QueryPssm,
        offset: usize,
        (pos, index, score): (usize, usize, i64),
        word_length: usize,
        found: &mut dyn FnMut(usize, i64),
    ) {
        if pos == word_length {
            return found(index, score);
        }
        for (letter, &cell) in rows.row(offset + pos).iter().enumerate() {
            let next = (
                pos + 1,
                (index << CHARSIZE) | letter,
                score + i64::from(cell),
            );
            words(rows, offset, next, word_length, found);
        }
    }
    let size = backbone_size(word_length);
    let mut chains: Vec<Vec<i32>> = vec![Vec::new(); size];
    for &(rows, bias, threshold) in profiles {
        for offset in 0..(rows.len() + 1).saturating_sub(word_length) {
            words(rows, offset, (0, 0, 0), word_length, &mut |index, score| {
                if score >= threshold {
                    chains[index].push(offset as i32 + bias);
                }
            });
        }
    }
    let (mut backbone, mut pv, mut overflow) = (new_backbone(size), new_pv(size), Vec::new());
    let mut longest_chain = 0;
    for (index, chain) in chains.iter().enumerate() {
        if chain.is_empty() {
            continue;
        }
        pv[index >> PV_ARRAY_BTS] |= 1 << (index & PV_ARRAY_MASK);
        backbone[index].num_used = chain.len() as i32;
        longest_chain = longest_chain.max(chain.len());
        if chain.len() <= AA_HITS_PER_CELL {
            backbone[index].entries[..chain.len()].copy_from_slice(chain);
        } else {
            backbone[index].set_cursor(overflow.len());
            overflow.extend_from_slice(chain);
        }
    }
    table_of(
        (backbone, overflow, pv),
        query_length,
        word_length,
        longest_chain,
        threshold,
    )
}

/// [`ncbi_table`] of one query's PSSM `rows` indexed whole (offset 0).
fn thin_table(
    rows: &QueryPssm,
    word_length: usize,
    threshold: i32,
) -> BlastAaLookupTable<BackboneCell> {
    ncbi_table(
        &[(rows, 0, i64::from(threshold))],
        word_length,
        rows.len(),
        threshold,
    )
}

/// A PSSM of `len` rows of BLOSUM62's columns of a fixed pseudo-random letter sequence (one of
/// `seed`), whose tables hold cells of every length (none, one to three hits, overflow).
fn blosum_pssm(len: usize, seed: u64) -> QueryPssm {
    let mut state = seed;
    pssm(
        (0..len)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                // The 20 standard letters of NCBIstdaa (1 A .. 22 Y without B, J, O, U, X, Z, *).
                const LETTERS: [usize; 20] = [
                    1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22,
                ];
                let letter = LETTERS[(state >> 33) as usize % LETTERS.len()];
                let mut row = [0i32; BLASTAA_SIZE];
                for (j, cell) in row.iter_mut().enumerate() {
                    *cell = crate::utils::matrix::blosum62_score(j as u8, letter as u8);
                }
                row
            })
            .collect(),
    )
}

// The table built in place (a search's, `build_pssm_lookup_in`) is the table of NCBI's build
// (`ncbi_table`): the same cells, presence bits, overflow array (index order, each chain in
// insertion order) and values, for tables with inline cells, overflowing cells and no hit.
#[test]
fn the_table_built_in_place_is_the_thin_backbones() {
    for (len, seed, threshold) in [(400, 1, 11), (250, 7, 9), (60, 3, 13), (5, 2, 30)] {
        let rows = blosum_pssm(len, seed);
        let in_place = build_pssm_lookup(&rows, 3, threshold);
        let thin = thin_table(&rows, 3, threshold);
        assert!(
            table_bytes(&in_place) == table_bytes(&thin),
            "len {len} seed {seed}"
        );
        assert!(len < 100 || !in_place.overflow.is_empty());
    }
    // Words of two letters, most of whose cells overflow at threshold 1.
    let rows = blosum_pssm(300, 5);
    assert!(table_bytes(&build_pssm_lookup(&rows, 2, 1)) == table_bytes(&thin_table(&rows, 2, 1)));
}

// makeprofiledb's table (`makeprofiledb::rps_files`): every profile of a volume added in turn,
// each at its offset in the concatenated profiles and with its own threshold, into one table
// built in place, finalized with threshold 0: NCBI's table of the same profiles.
#[test]
fn a_volumes_table_of_several_profiles_is_ncbis() {
    let profiles = [
        (blosum_pssm(300, 21), 9i64),
        (blosum_pssm(2, 22), 0),
        (blosum_pssm(150, 23), 11),
        (blosum_pssm(220, 24), 7),
    ];
    let mut table = InPlaceTable::new(3);
    let mut bias = 0i32;
    let mut added = Vec::new();
    for (rows, threshold) in &profiles {
        table.add_pssm_words(rows, bias, *threshold, &[(0, rows.len() as i64 - 1)]);
        added.push((rows, bias, *threshold));
        bias += rows.len() as i32 + 1;
    }
    let table = table.finalize(bias as usize, 0);
    assert!(!table.overflow.is_empty());
    assert!(table_bytes(&table) == table_bytes(&ncbi_table(&added, 3, bias as usize, 0)));
}

// A table built on an earlier table's vectors (a later round's, `build_pssm_lookup_on`) keeps
// them: the same cells and presence bits, and holds exactly what a table built on new vectors
// holds: the cells and presence bits of the earlier table are cleared. Its overflow array is its
// own, of the size its hits need (review 1 of the PSSM round tables, S3: none larger kept from an
// earlier round).
#[test]
fn a_table_built_on_earlier_vectors_reuses_them_and_is_the_new_table() {
    let first = build_pssm_lookup(&blosum_pssm(400, 11), 3, 11);
    let (backbone, pv) = (first.backbone.as_ptr(), first.pv.as_ptr());
    let mut vectors = PssmTableVectors::of_table(first);
    for (len, seed, threshold) in [(380, 12, 11), (120, 13, 12), (400, 11, 11)] {
        let rows = blosum_pssm(len, seed);
        let reused = build_pssm_lookup_on(vectors, &rows, 3, threshold, &[(0, len as i64 - 1)]);
        assert_eq!(reused.backbone.as_ptr(), backbone);
        assert_eq!(reused.pv.as_ptr(), pv);
        assert_eq!(reused.overflow.capacity(), reused.overflow.len());
        assert!(table_bytes(&reused) == table_bytes(&thin_table(&rows, 3, threshold)));
        vectors = PssmTableVectors::of_table(reused);
    }
    // Vectors of another word length are replaced.
    let rows = blosum_pssm(50, 1);
    let two = build_pssm_lookup_on(vectors, &rows, 2, 11, &[(0, 49)]);
    assert!(table_bytes(&two) == table_bytes(&thin_table(&rows, 2, 11)));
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
