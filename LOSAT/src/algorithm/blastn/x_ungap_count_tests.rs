use super::super::extension::{
    build_nucl_score_table, extend_hit_ungapped_approx_ncbi, extend_hit_ungapped_exact_ported,
};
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
    // 70,000 matches of 32,766: the letters' own score is in `Int4`, so the hit is not past the limit
    // and keeps the walk's score.
    let matrix = crate::algorithm::blastn::alignment::build_blastna_matrix(32_766, -32_766);
    let mut query = vec![0u8, 15, 15];
    query.resize(70_003, 0);
    let mut packed = vec![0u8; 70_003usize.div_ceil(4)];
    packed[0] = 0b0100_0000;
    let args = (query.len(), i32::MIN);
    let ported = extend_hit_ungapped_exact_ported(&query, &packed, 3, 3, args.0, args.1, &matrix);
    let score = 69_999 * 32_766 + i64::from(i32::MIN);
    assert_eq!(key(ported), (0, 0, 70_003, score as i32));
    let table = build_nucl_score_table(32_766, -32_766);
    let kept = extend_hit_ungapped_approx_ncbi(
        &query, &packed, 3, 3, 7, args.0, args.1, &table, 0, &matrix,
    );
    assert_eq!(key(kept), key(ported));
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

/// The scoring pairs of the seed bound's tests (LOSAT_X_BNSEEDBOUND): NCBI's usual pairs, a pair
/// whose bound never rejects (X-drops at or above 8 times the penalty) and one whose mismatch
/// loses nothing (`x_limit` 0).
const PAIRS: [(i32, i32); 8] = [
    (1, -3),
    (1, -2),
    (2, -3),
    (1, -1),
    (4, -5),
    (1, -4),
    (3, -2),
    (2, 0),
];

/// Random subject bases packed into exactly `n.div_ceil(4)` bytes (the last byte's unused bases
/// random too), and a query of `q_len` BLASTNA letters (canonical, or any of the 16 codes in a
/// third of the rounds) with the subject's word at `s..s + k` copied to `q..q + k`.
fn seed_case(
    rng: &mut u64,
    round: usize,
    q: usize,
    s: usize,
    k: usize,
    n: usize,
    q_len: usize,
) -> (Vec<u8>, Vec<u8>) {
    let mut packed = vec![0u8; n.div_ceil(4)];
    for byte in &mut packed {
        *byte = next(rng) as u8;
    }
    let mut query = vec![0u8; q_len];
    for letter in &mut query {
        let v = next(rng);
        *letter = (v & if round.is_multiple_of(3) { 15 } else { 3 }) as u8;
    }
    for j in 0..k {
        let p = s + j;
        query[q + j] = (packed[p / 4] >> (2 * (3 - p % 4))) & 3;
    }
    (query, packed)
}

/// `walk` with the word of a hit (each pair, words of 1 to 12 letters, hits
/// near both ends of the query and the subject, X-drops 0 to past every walk, below 0 and
/// `INT_MIN`) gives the ported loops' four results; no word where a match of two canonical letters
/// is not the same score above 0.
#[test]
fn direct_word_matches_ported_ungapped_walk() {
    let mut rng = 0xdefa_1712_362a_437e;
    for (reward, penalty) in PAIRS {
        let mut matrix =
            *crate::algorithm::blastn::alignment::build_blastna_matrix(reward, penalty);
        for k in 1..=12 {
            let word = DirectWord::new(k, &matrix);
            assert_eq!((word.len, word.score), (k, reward * k as i32));
            for round in 0..300 {
                let q = next(&mut rng) as usize % 32;
                let s = next(&mut rng) as usize % 32;
                let n = s + k + next(&mut rng) as usize % 32;
                let q_len = q + k + next(&mut rng) as usize % 32;
                let (query, packed) = seed_case(&mut rng, round, q, s, k, n, q_len);
                for drop in [0, 1, 5, 12, 28, 40, 1 << 30, -1, i32::MIN] {
                    let got = walk(&query, &packed, q, s, n, drop, &matrix, word);
                    let expected =
                        extend_hit_ungapped_exact_ported(&query, &packed, q, s, n, drop, &matrix);
                    assert_eq!(key(got), key(expected), "{reward}/{penalty} k {k} X {drop}");
                }
            }
        }
        assert_eq!(DirectWord::new(0, &matrix).len, 0);
        matrix[2 * 17] = reward + 1;
        assert_eq!(DirectWord::new(7, &matrix).len, 0);
        assert!(SeedBound::new(7, &matrix).is_none());
    }
    let mut matrix = *crate::algorithm::blastn::alignment::build_blastna_matrix(1, -3);
    matrix[0] = 0;
    assert_eq!(DirectWord::new(7, &matrix).len, 0);
}

/// The bound of each pair, for words of 1 to 12 letters at random places (also within 8 letters of
/// either end of the query or the subject, every phase of the packed subject, ambiguity codes and
/// sentinels in the flanks), X-drops from 0 to past 8 times the largest cell, `x_limit`'s edges,
/// below 0 and `INT_MIN`, and cutoffs at and around each walk's score and `INT_MAX`: it never
/// rejects a seed whose ported walk reaches the cutoff (equality reaches it), and it rejects some
/// seeds of the pairs whose X-drops can fall below `x_limit`; `SeedBound::rejects` answers as
/// `below_cutoff`, and `extend_counted_seed` gives every seed, with the bound or without one, the
/// ported walk's four results.
#[test]
fn seed_bound_rejects_only_seeds_below_the_cutoff() {
    let mut rng = 0xc8f0_db2a_04a2_4199;
    for (reward, penalty) in PAIRS {
        let matrix = crate::algorithm::blastn::alignment::build_blastna_matrix(reward, penalty);
        let mut rejected = 0u64;
        let mut x_limit = 0;
        for k in 1..=12 {
            let bound = SeedBound::new(k, &matrix).unwrap();
            assert_eq!(bound.word().len, k);
            x_limit = bound.x_limit;
            // The largest loss of eight cells is 8 times the penalty (a mismatch is the largest
            // cell of its class), never past `c_min - i32::MIN + 1`.
            assert_eq!(x_limit, i64::from(8 * (-penalty).max(0)));
            let limit = x_limit as i32;
            let drops = [
                0,
                1,
                2,
                3,
                5,
                7,
                8,
                10,
                16,
                20,
                22,
                limit - 1,
                limit,
                limit + 1,
                8 * 4 * reward + 1,
                1 << 30,
                (1 << 30) + 1,
                i32::MAX,
                -1,
                i32::MIN,
            ];
            for round in 0..400 {
                let q = next(&mut rng) as usize % 24;
                let s = next(&mut rng) as usize % 24;
                let n = s + k + next(&mut rng) as usize % 24;
                let q_len = q + k + next(&mut rng) as usize % 24;
                let (query, packed) = seed_case(&mut rng, round, q, s, k, n, q_len);
                for drop in drops {
                    let walked =
                        extend_hit_ungapped_exact_ported(&query, &packed, q, s, n, drop, &matrix);
                    let score = walked.score;
                    let at = format!("{reward}/{penalty} k {k} q {q} s {s} n {n} X {drop}");
                    // The callers' extension, with the bound's word or without a bound: the walk.
                    for seed in [None, Some(&bound)] {
                        let got =
                            extend_counted_seed(&query, &packed, q, s, n, drop, &matrix, seed);
                        assert_eq!(key(got), key(walked), "{at} bound {}", seed.is_some());
                    }
                    for cutoff in [
                        score,
                        score.saturating_sub(1),
                        score.saturating_add(1),
                        score.saturating_add(5),
                        16,
                        23,
                        40,
                        i32::MAX,
                    ] {
                        let below = bound.below_cutoff(&query, &packed, q, s, n, drop, cutoff);
                        if below {
                            assert!(score < cutoff, "{at} cutoff {cutoff} score {score}");
                            assert!((0..limit).contains(&drop), "{at}");
                            rejected += 1;
                        }
                        // The callers' question.
                        assert_eq!(
                            bound.rejects(&query, &packed, q, s, n, drop, cutoff),
                            below,
                            "{at} cutoff {cutoff}"
                        );
                    }
                }
            }
        }
        if x_limit > 0 {
            assert!(rejected > 1000, "{reward}/{penalty}: {rejected}");
        } else {
            assert_eq!(rejected, 0, "{reward}/{penalty}");
        }
    }
}

/// The flank reads at every phase of the packed subject, up to its last base (the packed subject
/// exactly `n.div_ceil(4)` bytes): `bases_at` gives the eight bases, and `mismatches` the class
/// of each cell (set: a canonical letter against another base, or a sentinel) in the walk's order
/// on each side.
#[test]
fn flank_classes_match_the_letters_at_every_phase() {
    let mut rng = 0x5eed_f1a4_c0de_0001;
    for n in 8..40usize {
        let mut packed = vec![0u8; n.div_ceil(4)];
        for byte in &mut packed {
            *byte = next(&mut rng) as u8;
        }
        let base = |p: usize| (packed[p / 4] >> (2 * (3 - p % 4))) & 3;
        for s in 0..=n - 8 {
            let bases = bases_at(&packed, s);
            for j in 0..8 {
                assert_eq!((bases >> (8 * j)) as u8, base(s + j), "n {n} s {s} j {j}");
            }
            for _ in 0..8 {
                let letters: Vec<u8> = (0..8).map(|_| (next(&mut rng) & 15) as u8).collect();
                let class = |j: usize| {
                    let l = letters[j];
                    (l < 4 && l != base(s + j)) || l == 15
                };
                let left = mismatches::<true>(&letters, 0, bases);
                let right = mismatches::<false>(&letters, 0, bases);
                for j in 0..8 {
                    assert_eq!(left >> j & 1 == 1, class(7 - j));
                    assert_eq!(right >> j & 1 == 1, class(j));
                }
            }
        }
    }
}

/// Each entry of the bound's table is the walk of its eight cells at their classes' largest
/// scores: the largest prefix sum from 0 and the largest loss from a peak.
#[test]
fn prefix_table_is_the_walk_of_the_largest_cells() {
    let matrix = crate::algorithm::blastn::alignment::build_blastna_matrix(2, -3);
    let bound = SeedBound::new(8, &matrix).unwrap();
    // 2/-3: the largest clear cell is the match (2), the largest set one the mismatch (-3).
    for mask in 0..256usize {
        let mut walk = Vec::new();
        let (mut sum, mut peak) = (0, 0);
        for j in 0..8 {
            sum += if mask >> j & 1 == 0 { 2 } else { -3 };
            peak = i32::max(peak, sum);
            walk.push(peak - sum);
        }
        assert_eq!(bound.prefix[mask], (peak, walk.into_iter().max().unwrap()));
    }
}

/// The experiment's test of full-width words at every alignment (the exact extension's half):
/// words of 8 to 12 letters at every subject phase and offset below 32, at X-drops 0, 12, 28,
/// -1 and `INT_MIN`, give the ported loops' results.
#[test]
fn full_width_words_match_all_ungapped_results_at_every_alignment() {
    let mut rng = 0xc6fb_ab66_6de0_7a6d;
    for (reward, penalty) in [(1, -3), (2, -3), (1, -2)] {
        let matrix = crate::algorithm::blastn::alignment::build_blastna_matrix(reward, penalty);
        for width in 8..=12 {
            let word = DirectWord::new(width, &matrix);
            for n in 0..384 {
                let q = next(&mut rng) as usize % 40;
                let s = n % 32;
                let size = s + width + next(&mut rng) as usize % 40;
                let q_len = q + width + next(&mut rng) as usize % 40;
                let (query, packed) = seed_case(&mut rng, 0, q, s, width, size, q_len);
                for drop in [0, 12, 28, -1, i32::MIN] {
                    assert_eq!(
                        key(walk(&query, &packed, q, s, size, drop, &matrix, word)),
                        key(extend_hit_ungapped_exact_ported(
                            &query, &packed, q, s, size, drop, &matrix
                        )),
                        "width={width} n={n} X={drop}"
                    );
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:148-349
// An ungapped extension up to 2^31 - 2 and past it: every seed in the exact pass (reduced cutoff 0,
// `SeedExtension::ExactPass`), and the seeds whose blocks reach a reduced cutoff.
#[test]
fn an_ungapped_score_past_int4_is_the_mark() {
    use crate::algorithm::blastn::alignment::build_blastna_matrix;
    use crate::core::score_limit::past_limit;
    let reward = 32_766;
    let matrix = build_blastna_matrix(reward, -reward);
    let table = build_nucl_score_table(reward, -reward);
    // 2^32 / 32766 is 131080.0: at 131,100 letters the wrapped score is small and above 0.
    for (letters, right) in [
        (65_540, Some(2_147_483_640)),
        (65_541, None),
        (131_100, None),
    ] {
        // All A: the packed subject's bytes are 0.
        let (query, packed) = (vec![0u8; letters], vec![0u8; letters.div_ceil(4)]);
        for start in [0, letters / 8 * 4, letters - 12] {
            for reduced_cutoff in [0, i32::MAX - 40 * reward] {
                let hit = extend_hit_ungapped_approx_ncbi(
                    &query,
                    &packed,
                    start,
                    start,
                    start + 12,
                    letters,
                    20 * reward,
                    &table,
                    reduced_cutoff,
                    &matrix,
                );
                assert_eq!((hit.q_start, hit.length), (0, letters));
                match right {
                    Some(right) => assert_eq!(hit.score, right),
                    None => assert!(past_limit(hit.score), "{letters} {start} {}", hit.score),
                }
            }
        }
    }
}

/// The exact extension in the word finders up to a reward of 429, whose sum over a chunk's letters
/// `Int4` holds; above, every seed in the exact pass.
#[test]
fn a_reward_past_429_takes_the_exact_pass() {
    use SeedExtension::{Approximate, Exact, ExactPass};
    for (matrix_only, word_length, reward, expected) in [
        (false, 7, 1, Exact),
        (false, 10, 429, Exact),
        (false, 10, 430, ExactPass),
        (false, 11, 430, Approximate),
        (false, 28, 1, Approximate),
        (true, 28, 1, Exact),
    ] {
        let form = SeedExtension::of(matrix_only, word_length, reward);
        assert_eq!(form, expected, "{matrix_only} {word_length} {reward}");
    }
}

/// A walk past the query's sentinels can wrap to the mark's value: a long hit keeps the mark only where
/// its letters' own score is past `Int4`.
#[test]
fn a_wrapped_score_of_a_long_hit_is_not_the_mark() {
    use crate::algorithm::blastn::alignment::build_blastna_matrix;
    use crate::core::score_limit::past_limit;
    let length = 2 * INT4_LETTERS;
    let packed = vec![0u8; length.div_ceil(4)];
    // All A, or a half of C, against A.
    let (same, mut half) = (vec![0u8; length], vec![0u8; length]);
    half[..length / 2].fill(1);
    for (reward, query, marked) in [
        (1, &same, false),
        (32_766, &half, false),
        (32_766, &same, true),
    ] {
        let matrix = build_blastna_matrix(reward, -reward);
        let hit = UngappedData {
            q_start: 0,
            s_start: 0,
            length,
            score: i32::MAX,
        };
        let scored = with_exact_score(hit, || (&query[..], &packed[..], &matrix));
        assert_eq!(past_limit(scored.score), marked, "{reward}");
    }
}

/// `SeedBound::below_cutoff` as one statement of its conditions and its sums, apart from the
/// steps the scan takes them in (`thresholds`, `flanks`, `reach`, `reject`).
#[allow(clippy::too_many_arguments)]
fn below_cutoff_in_one(
    bound: &SeedBound,
    query: &[u8],
    packed: &[u8],
    q: usize,
    s: usize,
    n: usize,
    drop: i32,
    cutoff: i32,
) -> bool {
    let k = bound.word.len;
    let x = i64::from(drop);
    if !(0..bound.x_limit).contains(&x)
        || i64::from(cutoff) <= bound.word_score
        || q < 8
        || s < 8
        || query.len() < q + k + 8
        || n < s + k + 8
    {
        return false;
    }
    let base = |p: usize| packed[p / 4] >> (2 * (3 - p % 4)) & 3;
    // Bit `j`: the cell `j` steps from the word.
    let mask = |cell: &dyn Fn(usize) -> (u8, u8)| {
        (0..8).fold(0usize, |mask, j| {
            let (letter, base) = cell(j);
            let set = letter == 15 || (letter < 4 && letter != base);
            mask | usize::from(set) << j
        })
    };
    let (a, da) = bound.prefix[mask(&|j| (query[q - 1 - j], base(s - 1 - j)))];
    let (b, db) = bound.prefix[mask(&|j| (query[q + k + j], base(s + k + j)))];
    i64::from(da) > x
        && i64::from(db) > x
        && bound.word_score + i64::from(a) + i64::from(b) < i64::from(cutoff)
}

/// LOSAT_X_BNFLANKS: over seeds at and around the last place with eight cells on each side, one
/// subject word's flanks tried with several query offsets and the thresholds of random contexts
/// (all equal, mixed, an invalid context with X-drop 0 and cutoff `INT_MAX`, an X-drop below 0) give
/// the answers of the bound as one statement, and a seed that the batch's thresholds reject is
/// rejected in every context; with equal thresholds the batch's answer is each context's.
#[test]
fn batch_thresholds_reject_only_what_every_context_rejects() {
    let mut rng = 0x51a3_77c0_9be1_0d43;
    for (reward, penalty) in PAIRS {
        let matrix = crate::algorithm::blastn::alignment::build_blastna_matrix(reward, penalty);
        let (mut by_batch, mut by_context) = (0u64, 0u64);
        for k in 1..=12 {
            let bound = SeedBound::new(k, &matrix).unwrap();
            let limit = bound.x_limit as i32;
            for round in 0..1500 {
                let s = 6 + next(&mut rng) as usize % 8;
                let n = s + k + 6 + next(&mut rng) as usize % 8;
                let q = 6 + next(&mut rng) as usize % 8;
                let q_len = q + k + 6 + next(&mut rng) as usize % 8;
                let (query, packed) = seed_case(&mut rng, round, q, s, k, n, q_len);
                let word_score = reward * k as i32;
                let mut context = |mixed: bool| {
                    let v = next(&mut rng);
                    match v % 16 {
                        0 if mixed => (0, i32::MAX),
                        1 if mixed && round % 7 == 0 => (-1 - (v >> 32) as i32 % 9, 30),
                        _ => (
                            ((v >> 8) as i32 & 0xffff) % (limit + 3),
                            word_score - 1 + ((v >> 32) as i32 & 0xffff) % (12 * reward + 2),
                        ),
                    }
                };
                let mixed = round % 2 == 0;
                let first = context(mixed);
                let contexts: Vec<(i32, i32)> = (0..4)
                    .map(|_| if mixed { context(true) } else { first })
                    .collect();
                let (drops, cutoffs): (Vec<i32>, Vec<i32>) = contexts.iter().copied().unzip();
                let batch = bound.batch_thresholds(&drops, &cutoffs);
                assert_eq!(
                    batch.is_none(),
                    contexts.iter().all(|&(drop, cutoff)| {
                        drop < 0 || drop >= limit || cutoff <= word_score
                    })
                );
                let flanks = bound.flanks(&packed, s, n);
                assert_eq!(flanks.is_some(), s >= 8 && n >= s + k + 8);
                // Every offset of the query buffer: the bound reads classes, not the word.
                for q in 0..=q_len - k {
                    let reach =
                        flanks.map_or(SeedReach::UNKNOWN, |flanks| bound.reach(&query, q, flanks));
                    let rejected = batch.is_some_and(|batch| batch.reject(reach));
                    by_batch += u64::from(rejected);
                    for &(drop, cutoff) in &contexts {
                        let at = format!(
                            "{reward}/{penalty} k {k} q {q}/{q_len} s {s}/{n} X {drop} cutoff {cutoff}"
                        );
                        let below =
                            below_cutoff_in_one(&bound, &query, &packed, q, s, n, drop, cutoff);
                        assert_eq!(
                            bound.below_cutoff(&query, &packed, q, s, n, drop, cutoff),
                            below,
                            "{at}"
                        );
                        assert_eq!(
                            bound
                                .thresholds(drop, cutoff)
                                .is_some_and(|thresholds| thresholds.reject(reach)),
                            below,
                            "{at}"
                        );
                        assert!(!rejected || below, "{at}: {contexts:?}");
                        assert!(mixed || rejected == below, "{at}");
                        by_context += u64::from(below);
                    }
                }
            }
            assert!(bound.batch_thresholds(&[], &[]).is_none());
        }
        let some = penalty < 0;
        assert_eq!((by_batch > 0, by_context > by_batch), (some, some));
    }
}
