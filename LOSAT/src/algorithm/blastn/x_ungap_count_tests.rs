use super::super::extension::extend_hit_ungapped_exact_ported;
use super::*;

fn next(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

fn key(u: UngappedData) -> (usize, usize, usize, i32) {
    (u.q_start, u.s_start, u.length, u.score)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:197 and
// blast_stat.c:1124-1127
/// `-xdrop_ungap 1e10` (X-drop `INT_MIN`, which negates to itself): the left walk from the hit
/// at 3 passes the two sentinels (half of `INT4_MIN` each: `INT_MIN`) and the mismatch A/C (-3),
/// where the `Int4` sum wraps to 2^31 - 3, above 0, as in NCBI's x86-64 build; the right walk
/// adds the two matches: `i32::MAX`. A build with overflow checks gives the same.
#[test]
fn a_walk_past_two_sentinels_wraps_as_ncbis_int4() {
    let matrix = crate::algorithm::blastn::alignment::build_blastna_matrix(1, -3);
    let query = [0u8, 15, 15, 0, 0];
    // C A A A A, packed (ncbi2na: A 0, C 1).
    let packed = [0b0100_0000u8, 0];
    let expected = (0, 0, 5, i32::MAX);
    let counted = extend_hit_ungapped_exact_counted(&query, &packed, 3, 3, 5, i32::MIN, &matrix);
    assert_eq!(key(counted), expected);
    let ported = extend_hit_ungapped_exact_ported(&query, &packed, 3, 3, 5, i32::MIN, &matrix);
    assert_eq!(key(ported), expected);
}

/// Every hit offset of random query blocks (contexts of 1 to 40 letters between sentinels,
/// a few ambiguity codes) against random and periodic subjects of 1 to 140 bases packed into
/// exactly `len.div_ceil(4)` bytes, at three X-drops: the counted loops give the ported
/// loops' four results.
#[test]
fn every_offset_matches_the_ported_loops() {
    let matrix = crate::algorithm::blastn::alignment::build_blastna_matrix(1, -3);
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut calls = 0u64;
    for round in 0..400 {
        let mut query = Vec::new();
        for _ in 0..1 + next(&mut state) % 4 {
            for _ in 0..1 + next(&mut state) % 40 {
                let r = next(&mut state);
                query.push(if r.is_multiple_of(50) {
                    (4 + r % 11) as u8
                } else {
                    (r % 4) as u8
                });
            }
            query.push(15);
        }
        query.pop();
        let subject_len = 1 + (next(&mut state) % 140) as usize;
        let period = 1 + (next(&mut state) % 6) as usize;
        let motif: Vec<u8> = (0..period).map(|_| (next(&mut state) % 4) as u8).collect();
        let bases: Vec<u8> = (0..subject_len)
            .map(|i| {
                if round % 2 == 0 {
                    motif[i % period]
                } else {
                    (next(&mut state) % 4) as u8
                }
            })
            .collect();
        let mut packed = vec![0u8; subject_len.div_ceil(4)];
        for (i, b) in bases.iter().enumerate() {
            packed[i / 4] |= b << (2 * (3 - i % 4));
        }
        for q_off in 0..query.len() {
            for s_off in 0..subject_len {
                for x_dropoff in [5, 16, 40, i32::MIN] {
                    let args = (q_off, s_off, subject_len, x_dropoff);
                    assert_eq!(
                        key(extend_hit_ungapped_exact_counted(
                            &query,
                            &packed,
                            q_off,
                            s_off,
                            subject_len,
                            x_dropoff,
                            &matrix
                        )),
                        key(extend_hit_ungapped_exact_ported(
                            &query,
                            &packed,
                            q_off,
                            s_off,
                            subject_len,
                            x_dropoff,
                            &matrix
                        )),
                        "round {round} {args:?}"
                    );
                    calls += 1;
                }
            }
        }
    }
    assert!(calls > 100_000, "{calls}");
}

/// A seed of a MegaBLAST database index can start in its sequence's last 3 letters (the seed runs
/// on into the next sequence of the index's local id): for a sequence of 22 letters in 6 bytes
/// and a seed at 21, the approximate extension's blocks start at 24, past the last letter, and
/// NCBI's `Int4` length gives no block to the right (a `usize` one wrapped and read past the 6
/// bytes); its exact pass gives the exact extension's result.
#[test]
fn a_seed_in_the_last_three_letters_takes_no_block_to_the_right() {
    use super::super::extension::{build_nucl_score_table, extend_hit_ungapped_approx_ncbi};
    let matrix = crate::algorithm::blastn::alignment::build_blastna_matrix(1, -2);
    let score_table = build_nucl_score_table(1, -2);
    let mut state = 0x5eed_d5b2_u64;
    let letters: Vec<u8> = (0..22).map(|_| (next(&mut state) & 3) as u8).collect();
    let mut packed = vec![0u8; 6];
    for (p, &letter) in letters.iter().enumerate() {
        packed[p / 4] |= letter << (2 * (3 - p % 4));
    }
    // The query: the sequence's letters, then other letters (the next sequence's).
    let mut query = letters.clone();
    query.extend([1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3]);
    for s_off in 17..22 {
        let exact =
            extend_hit_ungapped_exact_counted(&query, &packed, s_off, s_off, 22, 20, &matrix);
        let approx = |reduced_cutoff| {
            extend_hit_ungapped_approx_ncbi(
                &query,
                &packed,
                s_off,
                s_off,
                s_off + 12,
                22,
                20,
                &score_table,
                reduced_cutoff,
                &matrix,
            )
        };
        assert_eq!(key(approx(0)), key(exact));
        let blocks = approx(i32::MAX);
        assert!(blocks.score > 0 && blocks.q_start + blocks.length <= s_off + 12);
    }
}

#[test]
fn direct_word_matches_ported_ungapped_walk() {
    let mut matrix = crate::algorithm::blastn::alignment::build_blastna_matrix(2, -3);
    let mut rng = 0xdefa_1712_362a_437e;
    for k in 4..=8 {
        let word = DirectWord::new(k, &matrix);
        assert_eq!(word.len, k);
        for _ in 0..500 {
            let q = next(&mut rng) as usize % 32;
            let s = next(&mut rng) as usize % 32;
            let n = s + k + next(&mut rng) as usize % 32;
            let mut query = vec![0u8; q + k + next(&mut rng) as usize % 32];
            let mut packed = vec![0u8; n.div_ceil(4)];
            for b in &mut query {
                *b = (next(&mut rng) & 15) as u8;
            }
            for b in &mut packed {
                *b = next(&mut rng) as u8;
            }
            for j in 0..k {
                let p = s + j;
                query[q + j] = (packed[p / 4] >> (2 * (3 - p % 4))) & 3;
            }
            for drop in [1, 5, 40, i32::MIN] {
                let got = extend_counted_from_word(&query, &packed, q, s, n, drop, &matrix, word);
                let expected =
                    extend_hit_ungapped_exact_ported(&query, &packed, q, s, n, drop, &matrix);
                assert_eq!(key(got), key(expected));
            }
        }
    }
    assert_eq!(DirectWord::new(9, &matrix).len, 0);
    matrix[17] = 7;
    assert_eq!(DirectWord::new(7, &matrix).len, 0);
}

#[test]
fn eight_base_bound_rejects_only_subthreshold_exact_words() {
    let mut matrix = crate::algorithm::blastn::alignment::build_blastna_matrix(1, -3);
    let mut rng = 0xc8f0_db2a_04a2_4199;
    let mut rejected = 0;
    for k in 4..=8 {
        let word = DirectWord::new(k, &matrix);
        assert!(word.bounded);
        for round in 0..3000 {
            let q = next(&mut rng) as usize % 31;
            let s = next(&mut rng) as usize % 31;
            let n = s + k + next(&mut rng) as usize % 31;
            let mut query = vec![0u8; q + k + next(&mut rng) as usize % 31];
            let mut packed = vec![0u8; n.div_ceil(4)];
            for letter in &mut query {
                let v = next(&mut rng);
                *letter = (v & if round % 3 == 0 { 15 } else { 3 }) as u8;
            }
            for byte in &mut packed {
                *byte = next(&mut rng) as u8;
            }
            for j in 0..k {
                let p = s + j;
                query[q + j] = (packed[p / 4] >> (2 * (3 - p % 4))) & 3;
            }
            for x in [0, 3, 7, 11, 23, 24, i32::MIN] {
                let walked = extend_hit_ungapped_exact_ported(&query, &packed, q, s, n, x, &matrix);
                // Equality at the cutoff is accepted.
                assert!(!word.below_cutoff(&query, &packed, q, s, n, x, walked.score));
                let cutoff = 10;
                if word.below_cutoff(&query, &packed, q, s, n, x, cutoff) {
                    assert!(walked.score < cutoff && (0..24).contains(&x));
                    rejected += 1;
                }
            }
        }
    }
    assert!(rejected > 100);
    matrix[1] = -2;
    assert!(!DirectWord::new(7, &matrix).bounded);
}

#[test]
fn full_width_words_match_all_ungapped_results_at_every_alignment() {
    use super::super::extension::{
        build_nucl_score_table, extend_approx_from_word, extend_hit_ungapped_approx_ncbi,
    };
    let mut rng = 0xc6fb_ab66_6de0_7a6d;
    for (reward, penalty) in [(1, -3), (2, -3), (1, -2)] {
        let matrix = crate::algorithm::blastn::alignment::build_blastna_matrix(reward, penalty);
        let table = build_nucl_score_table(reward, penalty);
        for width in 8..=12 {
            let word = DirectWord::contiguous(width, &matrix);
            assert_eq!(word.width(), width);
            for n in 0..384 {
                let q = next(&mut rng) as usize % 40;
                let s = n % 32;
                let size = s + width + next(&mut rng) as usize % 40;
                let mut query = vec![0; q + width + next(&mut rng) as usize % 40];
                let mut packed = vec![0; size.div_ceil(4)];
                for b in &mut packed {
                    *b = next(&mut rng) as u8;
                }
                for b in &mut query {
                    *b = (next(&mut rng) & 15) as u8;
                }
                for j in 0..width {
                    let p = s + j;
                    query[q + j] = packed[p / 4] >> (2 * (3 - p % 4)) & 3;
                }
                for drop in [0, 12, 28, -1, i32::MIN] {
                    assert_eq!(
                        key(extend_counted_from_word(
                            &query, &packed, q, s, size, drop, &matrix, word
                        )),
                        key(extend_hit_ungapped_exact_ported(
                            &query, &packed, q, s, size, drop, &matrix
                        )),
                    );
                    for cutoff in [0, 23, i32::MAX] {
                        let ordinary = extend_hit_ungapped_approx_ncbi(
                            &query,
                            &packed,
                            q,
                            s,
                            s + width,
                            size,
                            drop,
                            &table,
                            cutoff,
                            &matrix,
                        );
                        let skipped = extend_approx_from_word(
                            &query,
                            &packed,
                            q,
                            s,
                            s + width,
                            size,
                            drop,
                            &table,
                            cutoff,
                            &matrix,
                            word,
                        );
                        assert_eq!(key(ordinary), key(skipped), "width={width} n={n} X={drop}");
                    }
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
#[test]
fn shared_flanks_match_the_walk_for_all_eight_base_masks() {
    let matrix = crate::algorithm::blastn::alignment::build_blastna_matrix(1, -3);
    let word = DirectWord::new(7, &matrix);
    let packed = [0x1b; 8];
    for s in 8..12 {
        let q = 9;
        let flanks = word.flanks(&packed, s, 32, 9, 10).unwrap();
        for mask in 0..=255u8 {
            let mut query = [0u8; 25];
            for (i, letter) in query.iter_mut().enumerate() {
                *letter = ((s + i + 4 - q) % 4) as u8;
            }
            for i in 0..8 {
                query[q - 1 - i] ^= (mask >> i) & 1;
                query[q + 7 + i] ^= (mask >> i) & 1;
            }
            assert_eq!(mismatches::<true>(&query, q - 8, flanks.left), mask);
            assert_eq!(mismatches::<false>(&query, q + 7, flanks.right), mask);
            for x in 0..24 {
                let exact = extend_hit_ungapped_exact_ported(&query, &packed, q, s, 32, x, &matrix);
                assert!(!flanks.rejects(&query, q, x, exact.score));
                if flanks.rejects(&query, q, x, 10) {
                    assert!(exact.score < 10);
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1093-1144
#[test]
fn four_base_breaks_require_mismatches_on_both_sides() {
    let mut rng = 0x5fbe_e4c2_f43a_297a;
    let mut packed = [0u8; 20];
    for byte in &mut packed {
        *byte = next(&mut rng) as u8;
    }
    let base = |pos: usize| (packed[pos / 4] >> (6 - 2 * (pos % 4))) & 3;
    for width in 8..=12 {
        for s in 4..12 {
            for q in 4..12 {
                for mask in 0..=255u8 {
                    let mut query = [15u8; 32];
                    for i in 0..4 {
                        if mask & (1 << i) == 0 {
                            query[q - i - 1] = base(s - i - 1);
                        }
                        if mask & (16 << i) == 0 {
                            query[q + width + i] = base(s + width + i);
                        }
                    }
                    let both = mask & 15 != 0 && mask & 240 != 0;
                    assert_eq!(both_flanks_break(&query, &packed, q, s, width, 80), both);
                    let edge = s + width + 4;
                    assert!(!both_flanks_break(&query, &packed, q, s, width, edge));
                }
            }
        }
    }
}
