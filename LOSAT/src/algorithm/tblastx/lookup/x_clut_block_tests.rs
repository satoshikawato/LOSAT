use super::*;

struct XorShift(u64);

impl XorShift {
    fn below(&mut self, n: usize) -> usize {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        (x % n as u64) as usize
    }
}

const LETTERS: [u8; 20] = [
    1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20,
];

fn make_query_and_batches(seed: u64, batch_lens: &[usize]) -> (Vec<u8>, Vec<(i32, i32)>, Vec<i32>) {
    let mut rng = XorShift(seed);
    let mut query = vec![0u8];
    let mut locs = Vec::new();
    let mut batch_ends = Vec::with_capacity(batch_lens.len());
    for &len in batch_lens {
        if len > 0 {
            let start = query.len() as i32;
            for _ in 0..len {
                query.push(LETTERS[rng.below(LETTERS.len())]);
            }
            let end = (query.len() - 1) as i32;
            locs.push((start, end));
            query.push(0u8);
        }
        batch_ends.push(query.len() as i32);
    }
    (query, locs, batch_ends)
}

fn flat_table_eq(a: &XFlatCompressedLookup, b: &XFlatCompressedLookup, what: &str) {
    assert_eq!(a.word_length, b.word_length, "{what}: word_length");
    assert_eq!(
        a.compressed_alphabet_size, b.compressed_alphabet_size,
        "{what}: compressed_alphabet_size"
    );
    assert_eq!(a.longest_chain, b.longest_chain, "{what}: longest_chain");
    assert_eq!(a.pv_array_bts, b.pv_array_bts, "{what}: pv_array_bts");
    assert_eq!(a.pv, b.pv, "{what}: pv");
    assert_eq!(a.starts, b.starts, "{what}: starts");
    assert_eq!(a.hits, b.hits, "{what}: hits");
}

fn unwrap_bucket_flat(built: XBucketBuild<i32>, what: &str) -> XFlatCompressedLookup {
    match built {
        XBucketBuild::Built(Some(XFlatBuild::Table(t))) => t,
        _ => panic!("{what}: expected XBucketBuild::Built(Some(Table))"),
    }
}

// The words of each batch, all waves' (what the in-build cut compares with dev's bound).
fn batch_words<S: CompressedScores>(
    scores: S,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
) -> Vec<usize> {
    let header = XHeader::new(word_size).expect("header");
    let matrix = scores.score_matrix(header.alphabet).expect("matrix");
    let info = CompressedNeighborInfo::new(&matrix, header.alphabet);
    let words = XWords::new(&header, scaled_threshold, &matrix, &info);
    batch_locs
        .iter()
        .map(|locs| {
            let mut count = 0usize;
            let mut buf = Vec::new();
            let _ = x_for_each_offset(word_size, query, locs, |_, word| {
                buf.clear();
                words.for_each_word(word, &mut buf);
                count += buf.len();
                true
            });
            count
        })
        .collect()
}

fn expected_block_ranges(batch_counts: &[usize], k_most: usize) -> Vec<std::ops::Range<usize>> {
    let mut blocks = Vec::new();
    let mut start = 0usize;
    let mut max_batch = 0usize;
    while start < batch_counts.len() {
        let mut end = start + 1;
        let mut sum = batch_counts[start];
        max_batch = max_batch.max(batch_counts[start]);
        while end < batch_counts.len() {
            let next_max = max_batch.max(batch_counts[end]);
            if sum + batch_counts[end] <= k_most + next_max {
                sum += batch_counts[end];
                max_batch = next_max;
                end += 1;
            } else {
                break;
            }
        }
        blocks.push(start..end);
        start = end;
    }
    blocks
}

// No NCBI counterpart: unit test for `XRecord::split_at_len` across empty, single-block,
// multi-block, and block-boundary cuts.
#[test]
fn record_split_at_len_preserves_every_prefix_and_suffix() {
    for len in [0usize, 1, 15, 16, 17, 32, 33, 55, 64] {
        for split in 0..=len {
            let mut rec = XRecord::<16>::new(16);
            for v in 0..len {
                rec.one(v as u32);
            }
            let suffix = rec.split_at_len(split);
            let left: Vec<u32> = rec.blocks().flat_map(|b| b.iter().copied()).collect();
            let right: Vec<u32> = suffix.blocks().flat_map(|b| b.iter().copied()).collect();
            assert_eq!(rec.len(), split, "len {len} split {split}: left len");
            assert_eq!(
                suffix.len(),
                len - split,
                "len {len} split {split}: right len"
            );
            assert_eq!(
                left,
                (0..split as u32).collect::<Vec<_>>(),
                "len {len} split {split}: left values"
            );
            assert_eq!(
                right,
                (split as u32..len as u32).collect::<Vec<_>>(),
                "len {len} split {split}: right values"
            );
        }
    }
}

// No NCBI counterpart: tests `x_buckets_block_with` across word sizes 5 (single wave) and 6
// (multi-wave), BLOSUM62 and BLOSUM45, with empty batches interspersed, checking:
// 1. Exact block boundaries match the `K + max_batch` rule (`expected_block_ranges`).
// 2. Carried appends (`XBlockCarry`) start the next block without re-enumeration and produce a
//    table field-for-field identical to a fresh `x_buckets_with` build of those accepted batches.
// 3. 1 thread and 3 threads produce identical block boundaries, `max_batch_words`, and tables.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn in_build_block_closes_at_batch_boundary_and_carry_matches_fresh_build() {
    let cases = [
        (
            "word5-b62",
            5usize,
            ScoringMatrix::Blosum62,
            1500i32,
            &[0usize, 120, 140, 0, 160, 110, 150, 90, 130][..],
            0x1234_5678_9abc_def0u64,
        ),
        (
            "word5-b45",
            5usize,
            ScoringMatrix::Blosum45,
            1400i32,
            &[110usize, 130, 100, 120, 0, 140, 115][..],
            0x2345_6789_abcd_ef01u64,
        ),
        (
            "word6-b62",
            6usize,
            ScoringMatrix::Blosum62,
            1600i32,
            &[130usize, 0, 150, 140, 120, 160, 110][..],
            0x3456_789a_bcde_f012u64,
        ),
        (
            "word6-b45",
            6usize,
            ScoringMatrix::Blosum45,
            1500i32,
            &[100usize, 140, 120, 130, 110, 150][..],
            0x4567_89ab_cdef_0123u64,
        ),
    ];

    for (name, word_size, matrix, threshold, batch_lens, seed) in cases {
        let (query, locs, batch_ends) = make_query_and_batches(seed, batch_lens);
        let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
        let batch_counts = batch_words(matrix, word_size, threshold, &query, &batch_locs);
        let total: usize = batch_counts.iter().sum();
        assert!(total > 0, "{name}: non-empty batch words");
        // Choose a synthetic k_most that forces multiple cuts (including Case A -> Case B fits ->
        // Case B overflow).
        let k_most = (total / 4).max(1);
        let want_blocks = expected_block_ranges(&batch_counts, k_most);
        assert!(
            want_blocks.len() >= 2,
            "{name}: expected >=2 blocks with k_most={k_most}, counts={batch_counts:?}, got {want_blocks:?}"
        );

        let mut tables_by_threads: Vec<(Vec<std::ops::Range<usize>>, Vec<XFlatCompressedLookup>)> =
            Vec::new();
        for threads in [1usize, 3] {
            let mut got_blocks = Vec::new();
            let mut got_tables = Vec::new();
            let mut next_batch = 0usize;
            let mut max_batch = 0usize;
            let mut carry: Option<XBlockCarry<16>> = None;
            let mut saw_carry = false;

            crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
                while next_batch < batch_locs.len() {
                    let fill = XRecordFill {
                        parts: threads,
                        ..XRecordFill::default()
                    };
                    let (built, accepted, next_max, next_carry) = pool
                        .install(|| {
                            x_buckets_block_with::<_, 16, 8>(
                                matrix,
                                word_size,
                                threshold,
                                &query,
                                &batch_locs[next_batch..],
                                max_batch,
                                carry.take(),
                                fill,
                                Some(k_most),
                                true,
                                None,
                            )
                        })
                        .expect("block build");
                    let table = match built {
                        XFlatBuild::Table(t) => t,
                        XFlatBuild::TooLarge => panic!("{name}: unexpected TooLarge"),
                    };
                    if let Some(ref c) = next_carry {
                        if c.recorded_appends() > 0 {
                            saw_carry = true;
                        }
                    }
                    let range = next_batch..next_batch + accepted;
                    let slice_locs: Vec<(i32, i32)> = batch_locs[range.clone()]
                        .iter()
                        .flat_map(|v| v.iter().copied())
                        .collect();
                    let fresh = unwrap_bucket_flat(
                        x_buckets_with::<_, 16, 8>(
                            matrix,
                            word_size,
                            threshold,
                            &query,
                            &slice_locs,
                            XRecordFill::default(),
                            None,
                        ),
                        name,
                    );
                    flat_table_eq(
                        &table,
                        &fresh,
                        &format!("{name} t={threads} block={range:?}"),
                    );
                    got_blocks.push(range);
                    got_tables.push(table);
                    next_batch += accepted;
                    max_batch = next_max;
                    carry = next_carry;
                }
                Ok(())
            })
            .expect("pool");

            assert!(carry.is_none(), "{name} t={threads}: leftover carry at end");
            assert!(
                saw_carry,
                "{name} t={threads}: expected at least one non-empty carry across block cuts"
            );
            assert_eq!(
                got_blocks, want_blocks,
                "{name} t={threads}: block boundaries differ from K + max_batch rule"
            );
            tables_by_threads.push((got_blocks, got_tables));
        }

        assert_eq!(tables_by_threads[0].0, tables_by_threads[1].0);
        for (idx, (t1, t3)) in tables_by_threads[0]
            .1
            .iter()
            .zip(&tables_by_threads[1].1)
            .enumerate()
        {
            flat_table_eq(t1, t3, &format!("{name}: 1t vs 3t block {idx}"));
        }
    }
}

// No NCBI counterpart: a query of batches, each a list of segment lengths (letters between
// sentinels), with the batch ends `x_split_locations_by_batch` takes.
fn make_query_of_segments(seed: u64, batches: &[&[usize]]) -> (Vec<u8>, Vec<(i32, i32)>, Vec<i32>) {
    let mut rng = XorShift(seed);
    let mut query = vec![0u8];
    let mut locs = Vec::new();
    let mut batch_ends = Vec::with_capacity(batches.len());
    for segments in batches {
        for &len in *segments {
            let start = query.len() as i32;
            for _ in 0..len {
                query.push(LETTERS[rng.below(LETTERS.len())]);
            }
            locs.push((start, (query.len() - 1) as i32));
            query.push(0u8);
        }
        batch_ends.push(query.len() as i32);
    }
    (query, locs, batch_ends)
}

// No NCBI counterpart: a Case B batch (appends already past `k_most`) whose segments are all
// shorter than a word records no word, and at more than one thread `x_offset_parts` gives it one
// empty part. That part must still record its (zero-length) run, so that the partition counts each
// run once: each block equals a fresh `x_buckets_with` build of its batches, at 1 and 3 threads.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn a_case_b_batch_of_segments_shorter_than_a_word_fills_its_run_slot() {
    let short: &[usize] = &[1, 2, 3, 4];
    for (name, word_size, threshold, seed) in [
        ("word5", 5usize, 1500i32, 0x5a5a_1234_0f0f_7777u64),
        ("word6", 6usize, 1600i32, 0x6b6b_2345_1e1e_8888u64),
    ] {
        let matrix = ScoringMatrix::Blosum62;
        let batches: [&[usize]; 5] = [&[160], short, &[140], short, &[150]];
        let (query, locs, batch_ends) = make_query_of_segments(seed, &batches);
        let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
        assert!(batch_locs.iter().all(|locs| !locs.is_empty()), "{name}");
        let counts = batch_words(matrix, word_size, threshold, &query, &batch_locs);
        assert!(
            counts[0] > 0 && counts[1] == 0 && counts[3] == 0,
            "{name}: {counts:?}"
        );
        // Below batch 0's appends: batch 1 is a Case B batch.
        let k_most = counts[0] / 2;
        let want_blocks = expected_block_ranges(&counts, k_most);
        assert!(
            want_blocks[0].contains(&1),
            "{name}: {want_blocks:?} {counts:?}"
        );

        let mut by_threads = Vec::new();
        for threads in [1usize, 3] {
            let mut blocks = Vec::new();
            let mut tables = Vec::new();
            let (mut next_batch, mut max_batch) = (0usize, 0usize);
            let mut carry: Option<XBlockCarry<16>> = None;
            crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
                while next_batch < batch_locs.len() {
                    let fill = XRecordFill {
                        parts: threads,
                        ..XRecordFill::default()
                    };
                    let (built, accepted, next_max, next_carry) = pool
                        .install(|| {
                            x_buckets_block_with::<_, 16, 8>(
                                matrix,
                                word_size,
                                threshold,
                                &query,
                                &batch_locs[next_batch..],
                                max_batch,
                                carry.take(),
                                fill,
                                Some(k_most),
                                true,
                                None,
                            )
                        })
                        .expect("block build");
                    let XFlatBuild::Table(table) = built else {
                        panic!("{name}: unexpected TooLarge");
                    };
                    let range = next_batch..next_batch + accepted;
                    let slice_locs: Vec<(i32, i32)> = batch_locs[range.clone()]
                        .iter()
                        .flatten()
                        .copied()
                        .collect();
                    let fresh = unwrap_bucket_flat(
                        x_buckets_with::<_, 16, 8>(
                            matrix,
                            word_size,
                            threshold,
                            &query,
                            &slice_locs,
                            XRecordFill::default(),
                            None,
                        ),
                        name,
                    );
                    flat_table_eq(&table, &fresh, &format!("{name} t={threads} {range:?}"));
                    blocks.push(range);
                    tables.push(table);
                    next_batch += accepted;
                    max_batch = next_max;
                    carry = next_carry;
                }
                Ok(())
            })
            .expect("pool");
            assert!(carry.is_none(), "{name} t={threads}: leftover carry");
            assert_eq!(blocks, want_blocks, "{name} t={threads}");
            by_threads.push(tables);
        }
        for (idx, (t1, t3)) in by_threads[0].iter().zip(&by_threads[1]).enumerate() {
            flat_table_eq(t1, t3, &format!("{name}: 1t vs 3t block {idx}"));
        }
    }
}

// No NCBI counterpart: tests `x_bp_build_compressed_block` with `XFlatSpare` and `XSegmentPool`
// across 1 and 3 threads on a rebasing multi-block window (simulating `blast_engine.rs`'s live
// window loop).
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn bp_build_compressed_block_rebases_carry_and_reuses_spare_and_pool() {
    let (query, locs, batch_ends) = make_query_and_batches(
        0x55aa_1122_3344_5566,
        &[900, 900, 900, 900, 900, 900, 900, 900],
    );
    let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
    // Low threshold (11.0 -> 1100) on 8 x 900 letters passes K = 4 * 15^5 = 3,037,500 so it splits
    // naturally with the default k_most!
    let word_size = 5usize;
    let threshold = 1100i32;

    let mut per_thread_blocks: Vec<Vec<(std::ops::Range<usize>, XFlatCompressedLookup)>> =
        Vec::new();
    for threads in [1usize, 3] {
        let spare = XFlatSpare::default();
        let segments = XSegmentPool::default();
        let mut results = Vec::new();
        crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
            let mut next_batch = 0usize;
            let mut max_batch_words = 0usize;
            let mut carry: Option<XBlockCarry> = None;
            while next_batch < batch_ends.len() {
                let slice_start = if next_batch == 0 {
                    0i32
                } else {
                    batch_ends[next_batch - 1]
                };
                let rebased_query = &query[slice_start as usize..];
                let rebased_locs: Vec<(i32, i32)> = locs
                    .iter()
                    .filter(|&&(l, _)| l >= slice_start)
                    .map(|&(l, r)| (l - slice_start, r - slice_start))
                    .collect();
                let rebased_ends: Vec<i32> = batch_ends[next_batch..]
                    .iter()
                    .map(|&e| e - slice_start)
                    .collect();
                let flat_args = XFlatArgs {
                    mode: XLkpFlat::On,
                    spare: Some(&spare),
                    segments: Some(&segments),
                    ..XFlatArgs::default()
                };
                let built = x_bp_build_compressed_block(
                    ScoringMatrix::Blosum62,
                    word_size,
                    threshold,
                    rebased_query,
                    &rebased_locs,
                    &rebased_ends,
                    max_batch_words,
                    carry.take(),
                    pool,
                    flat_args,
                )
                .expect("block build");
                let range = next_batch..next_batch + built.accepted_batches;
                let flat = match built.table {
                    XCompressedLookup::Flat(t) => t,
                    XCompressedLookup::Reference(_) => panic!("expected flat table"),
                };
                let next_start = batch_ends[range.end - 1];
                carry = built.carry;
                if let Some(ref mut c) = carry {
                    c.rebase(next_start - slice_start);
                }
                // Check against fresh single-block build on the same rebased slice.
                let slice_locs: Vec<(i32, i32)> = batch_locs[range.clone()]
                    .iter()
                    .flat_map(|v| v.iter().copied())
                    .map(|(l, r)| (l - slice_start, r - slice_start))
                    .collect();
                let fresh = unwrap_bucket_flat(
                    x_buckets_with::<_, X_RECORD_BLOCK, X_COUNT_CHUNK>(
                        Blosum62Compressed,
                        word_size,
                        threshold,
                        rebased_query,
                        &slice_locs,
                        XRecordFill::default(),
                        None,
                    ),
                    "rebased fresh",
                );
                flat_table_eq(&flat, &fresh, &format!("rebased t={threads} {range:?}"));
                let clone_starts = flat.starts.clone();
                let clone_hits = flat.hits.clone();
                let clone_pv = flat.pv.clone();
                let snapshot = XFlatCompressedLookup {
                    word_length: flat.word_length,
                    compressed_alphabet_size: flat.compressed_alphabet_size,
                    reciprocal_alphabet_size: flat.reciprocal_alphabet_size,
                    longest_chain: flat.longest_chain,
                    pv: clone_pv,
                    pv_array_bts: flat.pv_array_bts,
                    scaled_compress_table_u8: flat.scaled_compress_table_u8,
                    starts: clone_starts,
                    hits: clone_hits,
                };
                spare.give(flat);
                results.push((range, snapshot));
                next_batch += built.accepted_batches;
                max_batch_words = built.max_batch_words;
            }
            Ok(())
        })
        .expect("pool");
        assert!(
            results.len() >= 2,
            "t={threads}: expected natural split with default k_most, got {} block(s)",
            results.len()
        );
        per_thread_blocks.push(results);
    }

    assert_eq!(per_thread_blocks[0].len(), per_thread_blocks[1].len());
    for ((r1, t1), (r3, t3)) in per_thread_blocks[0].iter().zip(&per_thread_blocks[1]) {
        assert_eq!(r1, r3);
        flat_table_eq(t1, t3, &format!("rebased 1t vs 3t {r1:?}"));
    }
}

// No NCBI counterpart: Wave 0's records of each batch (the words of the last letters of wave 0),
// what the in-build cut counted before it counted all waves.
fn wave0_words<S: CompressedScores>(
    scores: S,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
) -> Vec<usize> {
    let header = XHeader::new(word_size).expect("header");
    let matrix = scores.score_matrix(header.alphabet).expect("matrix");
    let info = CompressedNeighborInfo::new(&matrix, header.alphabet);
    let words = XWords::new(&header, scaled_threshold, &matrix, &info);
    let wave0 = x_bucket_wave(0, x_wave_letters(&header, X_WAVE_CELLS), &header);
    batch_locs
        .iter()
        .map(|locs| {
            let mut buf = Vec::new();
            let _ = x_for_each_offset(word_size, query, locs, |_, word| {
                words.for_each_word_in(word, &wave0.letters, &mut buf);
                true
            });
            buf.len()
        })
        .collect()
}

// No NCBI counterpart: builds the blocks of `batch_locs` one after another as the search does
// (`x_buckets_block_with`), checking each against a fresh build of its batches. Returns each
// block's batch range, the running largest batch after it, and its table.
#[allow(clippy::too_many_arguments)]
fn build_blocks(
    name: &str,
    matrix: ScoringMatrix,
    word_size: usize,
    threshold: i32,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
    k_most: Option<usize>,
    gate: bool,
    threads: usize,
) -> Vec<(std::ops::Range<usize>, usize, XFlatCompressedLookup)> {
    let mut out = Vec::new();
    let mut next_batch = 0usize;
    let mut max_batch = 0usize;
    let mut carry: Option<XBlockCarry<16>> = None;
    crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
        while next_batch < batch_locs.len() {
            let fill = XRecordFill {
                parts: threads,
                ..XRecordFill::default()
            };
            let (built, accepted, next_max, next_carry) = pool
                .install(|| {
                    x_buckets_block_with::<_, 16, 8>(
                        matrix,
                        word_size,
                        threshold,
                        query,
                        &batch_locs[next_batch..],
                        max_batch,
                        carry.take(),
                        fill,
                        k_most,
                        gate,
                        None,
                    )
                })
                .expect("block build");
            let XFlatBuild::Table(table) = built else {
                panic!("{name}: unexpected TooLarge");
            };
            let range = next_batch..next_batch + accepted;
            let slice_locs: Vec<(i32, i32)> = batch_locs[range.clone()]
                .iter()
                .flat_map(|v| v.iter().copied())
                .collect();
            let fresh = unwrap_bucket_flat(
                x_buckets_with::<_, 16, 8>(
                    matrix,
                    word_size,
                    threshold,
                    query,
                    &slice_locs,
                    XRecordFill::default(),
                    None,
                ),
                name,
            );
            flat_table_eq(
                &table,
                &fresh,
                &format!("{name} t={threads} block={range:?}"),
            );
            next_batch += accepted;
            max_batch = next_max;
            carry = next_carry;
            out.push((range, max_batch, table));
        }
        Ok(())
    })
    .expect("pool");
    assert!(carry.is_none(), "{name} t={threads}: leftover carry at end");
    out
}

// No NCBI counterpart: the running largest batch after each block of `want`: all waves' words.
fn running_max_batch(counts: &[usize], want: &[std::ops::Range<usize>]) -> Vec<usize> {
    let mut most = 0usize;
    want.iter()
        .map(|range| {
            most = most.max(counts[range.clone()].iter().copied().max().unwrap_or(0));
            most
        })
        .collect()
}

// No NCBI counterpart: review R2 finding 1. At word size 6 wave 0 is the last letters {S, T}
// alone; a query without S or T has few Wave 0 records. With `k_most` at all of them the old
// Wave-0 count never closes a block (one block), while the batches' words of all waves pass
// dev's bound (`k_most` plus the largest batch): the cut must close the blocks where all waves'
// words pass it, with the gate on and off, at 1 and 3 threads, and record the largest batch of
// all waves.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn waved_cut_counts_all_waves_where_wave0_records_fit() {
    // NCBIstdaa without S (17) and T (18).
    const NO_S_T: [u8; 18] = [
        1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 19, 20, 22,
    ];
    let (name, word_size, matrix, threshold) =
        ("word6-noST", 6usize, ScoringMatrix::Blosum62, 1600);
    let mut rng = XorShift(0x7c7c_3456_2f2f_9999);
    let mut query = vec![0u8];
    let mut locs = Vec::new();
    let mut batch_ends = Vec::new();
    for len in [130usize, 120, 150, 140, 110, 160, 125] {
        let start = query.len() as i32;
        for _ in 0..len {
            query.push(NO_S_T[rng.below(NO_S_T.len())]);
        }
        locs.push((start, (query.len() - 1) as i32));
        query.push(0u8);
        batch_ends.push(query.len() as i32);
    }
    let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
    let wave0 = wave0_words(matrix, word_size, threshold, &query, &batch_locs);
    let all = batch_words(matrix, word_size, threshold, &query, &batch_locs);
    let k_most: usize = wave0.iter().sum::<usize>().max(1);
    assert_eq!(
        expected_block_ranges(&wave0, k_most).len(),
        1,
        "{name}: the Wave-0 count closes no block (wave0={wave0:?}, all={all:?})"
    );
    let want = expected_block_ranges(&all, k_most);
    assert!(
        want.len() >= 2,
        "{name}: all waves' words close blocks (k_most={k_most}, all={all:?})"
    );
    let want_max = running_max_batch(&all, &want);
    for threads in [1usize, 3] {
        for gate in [true, false] {
            let got = build_blocks(
                name,
                matrix,
                word_size,
                threshold,
                &query,
                &batch_locs,
                Some(k_most),
                gate,
                threads,
            );
            let blocks: Vec<_> = got.iter().map(|(range, _, _)| range.clone()).collect();
            let most: Vec<_> = got.iter().map(|&(_, most, _)| most).collect();
            assert_eq!(blocks, want, "{name} t={threads} gate={gate}: blocks");
            assert_eq!(
                most, want_max,
                "{name} t={threads} gate={gate}: largest batch"
            );
        }
    }
}

// No NCBI counterpart: `x_words_upper_bound` is at least the words of all waves (own cells
// included) of its batches, at word sizes 6 and 7, two matrices, the threshold 0 (own cells only)
// and lowered to default thresholds, with letters outside the compressed alphabet.
#[test]
fn words_upper_bound_holds() {
    let letters: Vec<u8> = (1u8..=27).collect();
    for word_size in [6usize, 7] {
        for matrix in [ScoringMatrix::Blosum62, ScoringMatrix::Blosum45] {
            for threshold in [0i32, 1100, 1300, 1600, 2025, 2100] {
                let mut rng = XorShift(0x1357_9bdf_2468_ace0 ^ (word_size as u64) << 40);
                let mut query = vec![0u8];
                let mut locs = Vec::new();
                let mut batch_ends = Vec::new();
                for len in [90usize, 5, 120, 70] {
                    let start = query.len() as i32;
                    for _ in 0..len {
                        query.push(letters[rng.below(letters.len())]);
                    }
                    locs.push((start, (query.len() - 1) as i32));
                    query.push(0u8);
                    batch_ends.push(query.len() as i32);
                }
                let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
                let exact: usize = batch_words(matrix, word_size, threshold, &query, &batch_locs)
                    .iter()
                    .sum();
                let header = XHeader::new(word_size).expect("header");
                let scores = matrix.score_matrix(header.alphabet).expect("matrix");
                let info = CompressedNeighborInfo::new(&scores, header.alphabet);
                let words = XWords::new(&header, threshold, &scores, &info);
                let bound = x_words_upper_bound(&words, word_size, &query, &batch_locs);
                assert!(
                    bound >= exact as f64,
                    "ws {word_size} {matrix:?} T {threshold}: bound {bound} < words {exact}"
                );
            }
        }
    }
}

// No NCBI counterpart: the gate of `x_waved_cut` changes the work, never the blocks. With `k_most`
// at the window's upper bound the gate skips the count (`usize::MAX`), and the count, run with the
// gate off, closes no block either; with dev's bound (no override) neither closes a block of this
// small window. Both give the same blocks, tables and largest batch (all waves' words, from the
// finished waves).
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn waved_cut_gate_keeps_the_blocks() {
    for (word_size, threshold) in [(6usize, 1300i32), (6, 2100), (7, 1300), (7, 2025)] {
        let name = format!("ws{word_size}-T{threshold}");
        let matrix = ScoringMatrix::Blosum62;
        let (query, locs, batch_ends) =
            make_query_and_batches(0x2468_1357_aaaa_5555, &[140, 0, 120, 150, 130]);
        let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
        let all = batch_words(matrix, word_size, threshold, &query, &batch_locs);
        let header = XHeader::new(word_size).expect("header");
        let scores = matrix.score_matrix(header.alphabet).expect("matrix");
        let info = CompressedNeighborInfo::new(&scores, header.alphabet);
        let words = XWords::new(&header, threshold, &scores, &info);
        let wave0 = x_bucket_wave(0, x_wave_letters(&header, X_WAVE_CELLS), &header);
        let bound = x_words_upper_bound(
            &words,
            word_size,
            &query,
            &batch_locs[..batch_locs.len() - 1],
        );
        let at_bound = bound.ceil() as usize;
        for k_most in [None, Some(at_bound)] {
            let cut = |gate| {
                x_waved_cut(
                    &words,
                    &header,
                    word_size,
                    &query,
                    &batch_locs,
                    &wave0,
                    true,
                    k_most,
                    gate,
                )
            };
            if k_most.is_some() {
                assert_eq!(
                    cut(true),
                    (usize::MAX, None),
                    "{name} {k_most:?}: gate skips"
                );
            }
            assert!(cut(false).1.is_some(), "{name} {k_most:?}: no gate counts");
            let want = vec![0..batch_locs.len()];
            let want_max = running_max_batch(&all, &want);
            for threads in [1usize, 3] {
                let on = build_blocks(
                    &name,
                    matrix,
                    word_size,
                    threshold,
                    &query,
                    &batch_locs,
                    k_most,
                    true,
                    threads,
                );
                let off = build_blocks(
                    &name,
                    matrix,
                    word_size,
                    threshold,
                    &query,
                    &batch_locs,
                    k_most,
                    false,
                    threads,
                );
                for (side, got) in [("on", &on), ("off", &off)] {
                    let blocks: Vec<_> = got.iter().map(|(range, _, _)| range.clone()).collect();
                    let most: Vec<_> = got.iter().map(|&(_, most, _)| most).collect();
                    assert_eq!(blocks, want, "{name} {k_most:?} t={threads} gate {side}");
                    assert_eq!(most, want_max, "{name} {k_most:?} t={threads} gate {side}");
                }
                flat_table_eq(
                    &on[0].2,
                    &off[0].2,
                    &format!("{name} {k_most:?} t={threads}"),
                );
            }
        }
    }
}
