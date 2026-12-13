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

// A subject containing every word tests absent words as well as hits, including
// non-standard residue codes. Compare pairs in order before the diagonal test.
#[test]
fn packed_triplets_match_every_word_of_a_masked_pssm() {
    use crate::algorithm::pssm_search::prelim::PackedTriplets;

    let mut state = 19u32;
    let rows = pssm(
        (0..240)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                let letter = (1 + (state >> 16) % 20) as u8;
                let mut row = [0; BLASTAA_SIZE];
                for (j, cell) in row.iter_mut().enumerate() {
                    *cell = crate::utils::matrix::blosum62_score(j as u8, letter);
                }
                row
            })
            .collect(),
    );
    let table = build_pssm_lookup_in(&rows, 3, 11, &[(0, 81), (95, 239)]);
    let index = PackedTriplets::new(&table, 40).unwrap();
    let subject = debruijn3();
    let mut expected = Vec::new();
    for (s, word) in subject.windows(3).enumerate() {
        for q in hits(&table, word) {
            expected.push((q, s as i32));
        }
    }
    let mut actual = Vec::new();
    index.scan(&subject, |q, s| actual.push((q, s)));
    assert!(!expected.is_empty());
    assert_eq!(actual, expected);
}

// Fill an entire block with four-hit words, replay longer chains, and exercise
// tails on both sides of the 64-word boundary. All hits score exactly 15.
#[test]
fn packed_triplets_keep_each_chain_in_order_across_blocks() {
    use crate::algorithm::pssm_search::prelim::PackedTriplets;

    for count in [1, 2, 3, 4, 5, 31] {
        let mut row = [-4; BLASTAA_SIZE];
        row[1] = 5;
        let rows = pssm(vec![row; count + 2]);
        let table = build_pssm_lookup(&rows, 3, 15);
        let index = PackedTriplets::new(&table, 40).unwrap();
        for words in [1, 63, 64, 65, 128, 129] {
            let subject = vec![1; words + 2];
            let mut n = 0;
            index.scan(&subject, |q, s| {
                assert_eq!((q as usize, s as usize), (n % count, n / count));
                n += 1;
            });
            assert_eq!(n, count * words);
        }
    }
}

#[test]
fn packed_triplets_keep_last_offset_and_fall_back_out_of_range() {
    use crate::algorithm::pssm_search::prelim::PackedTriplets;

    let mut rows = vec![[-4; BLASTAA_SIZE]; 1025];
    for row in &mut rows[1022..] {
        row[1] = 5;
    }
    let rows = pssm(rows);
    let table = build_pssm_lookup(&rows, 3, 15);
    let index = PackedTriplets::new(&table, 40).unwrap();
    let mut pairs = Vec::new();
    index.scan(&[1, 1, 1], |q, s| pairs.push((q, s)));
    assert_eq!(pairs, [(1022, 0)]);
    assert!(PackedTriplets::new(&table, 0).is_none());
    assert!(PackedTriplets::new(&build_pssm_lookup(&rows, 2, 10), 40).is_none());
    let long = pssm(vec![[-4; BLASTAA_SIZE]; 1026]);
    assert!(PackedTriplets::new(&build_pssm_lookup(&long, 3, 15), 40).is_none());
}

// Exercise diagonal collisions, overlaps, and flag updates on successive subjects.
// A deterministic mock extension makes any reordering observable in later calls.
#[test]
fn packed_triplets_match_generic_candidates_and_diagonal_state() {
    use crate::algorithm::blastp::x_seed_fused::x_scan_two_hit;
    use crate::algorithm::pssm_search::prelim::PackedTriplets;
    use crate::algorithm::tblastx::blast_extend::DiagStruct;

    let rows = pssm(
        (0..96)
            .map(|i| {
                let mut row = [-4; BLASTAA_SIZE];
                row[1 + (i % 13) % 3] = 5;
                row[4] = 5;
                row
            })
            .collect(),
    );
    let table = build_pssm_lookup(&rows, 3, 15);
    let window = 40;
    let index = PackedTriplets::new(&table, window).unwrap();
    let run = |packed: bool| {
        let mut candidates = Vec::new();
        let mut diag = vec![DiagStruct::clear(window); 256];
        let mut offset = window;
        for length in [131, 64, 257, 3, 132] {
            let subject: Vec<u8> = (0..length)
                .map(|i| if i % 11 == 0 { 4 } else { 1 + (i % 3) as u8 })
                .collect();
            let candidate = |q: i32, s: i32, last: i32, diff: i32, entry: &mut DiagStruct| {
                candidates.push((offset, q, s, last, diff));
                let extend = (q + s) % 2 == 0;
                entry.set_flag(u32::from(extend));
                entry.set_last_hit(offset + s + if extend { 7 } else { 0 });
            };
            if packed {
                index.scan_two_hit(&subject, &mut diag, 255, offset, window, candidate);
            } else {
                x_scan_two_hit(
                    &table, &subject, length, &mut diag, 255, offset, window, 3, candidate,
                );
            }
            offset += length as i32 + window;
        }
        (candidates, diag)
    };
    let expected = run(false);
    assert!(!expected.0.is_empty());
    assert_eq!(run(true), expected);
}

// Use the scalar diagonal operation as an independent oracle even when the
// generic BLASTP scan itself has branch-free diagonal updates enabled.
#[test]
fn packed_triplets_match_scalar_at_branch_free_range_limits() {
    use crate::algorithm::blastp::x_seed_fused::{x_test_hit, XHitBf};
    use crate::algorithm::pssm_search::prelim::PackedTriplets;
    use crate::algorithm::tblastx::blast_extend::DiagStruct;

    let subject = [1u8; 133];
    let mut row = [-4; BLASTAA_SIZE];
    row[1] = 5;
    // Four or five hits per word exercise both inline entries and overflow.
    for length in [6, 7] {
        let rows = pssm(vec![row; length]);
        let table = build_pssm_lookup(&rows, 3, 15);
        let limit = (1i32 << 30) - subject.len() as i32 - 2 * 40;
        for (offset, window, fits) in [
            (40, 40, true),
            (limit - 1, 40, true),
            (limit, 40, false),
            ((1 << 30) - 5, 40, false),
            (-1, 40, false),
            (3, 3, false),
            (4, 4, true),
        ] {
            assert_eq!(XHitBf::fits(offset, subject.len(), window, 3), fits);
            let index = PackedTriplets::new(&table, window).unwrap();
            let run = |packed: bool| {
                let mut diag = vec![DiagStruct::clear(window); 256];
                let mut calls = Vec::new();
                let mut extend = |q: i32, s: i32, last: i32, diff: i32, entry: &mut DiagStruct| {
                    calls.push((q, s, last, diff));
                    let right = (q + s) % 2 == 0;
                    entry.set_flag(u32::from(right));
                    entry.set_last_hit(offset + s + if right { 5 } else { 0 });
                };
                if packed {
                    index.scan_two_hit(&subject, &mut diag, 255, offset, window, extend);
                } else {
                    for s in 0..subject.len() as i32 - 2 {
                        for q in 0..length as i32 - 2 {
                            let entry = &mut diag[((q - s) & 255) as usize];
                            if let Some((last, diff)) = x_test_hit(entry, s, offset, window, 3) {
                                extend(q, s, last, diff, entry);
                            }
                        }
                    }
                }
                (calls, diag)
            };
            let expected = run(false);
            if fits {
                assert!(!expected.0.is_empty());
            }
            assert_eq!(run(true), expected, "offset {offset}, window {window}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:282-366
// Compare to a vector per word, including all presence bits, the unused
// cell slots and the final overflow order. The first spills arise in reverse
// key order, and later hits revisit both inline and spilled chains.
#[test]
fn pssm_inline_build_preserves_every_cell_and_cursor() {
    let mut table = ThinBackbone::new(3);
    let mut expected = vec![Vec::new(); table.cells.len()];
    let mut append = |word: [u8; 3], offset| {
        let key = word.iter().fold(0usize, |k, &c| (k << 5) | usize::from(c));
        expected[key].push(offset);
        blast_lookup_add_word_hit(&mut table, 3, 5, &word, offset);
    };
    for i in 0..9 {
        append([27; 3], i);
        append([0; 3], i + 1);
    }
    let mut state = 771u32;
    for _ in 0..16_384 {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        let [a, b, c, _] = state.to_le_bytes();
        append([a % 12, b % 16, c % 24], state as i32);
    }
    let result = table.finalize(24_000, 11);
    let mut pv = vec![0u32; (expected.len() >> PV_ARRAY_BTS) + 1];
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
        assert_eq!(cell.entries, reference.entries);
    }
    assert_eq!(result.pv, pv);
    assert_eq!(result.overflow[..], overflow[..]);
    assert_eq!(result.longest_chain as usize, longest);
}
