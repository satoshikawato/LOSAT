use super::super::super::{
    build_blastna_matrix, build_nucl_score_table, diag_hash_insert_window,
    scan_subject_kmers_with_ranges, select_mb_scan_kind, DIAGHASH_NUM_BUCKETS,
};
use super::*;
use crate::algorithm::blastn::lookup::{build_pv_direct_lookup, reverse_complement};
use crate::algorithm::blastn::x_ungap_count::SeedBound;
use crate::core::blast_encoding::{encode_iupac_to_blastna, encode_subject_ncbi2na_packed};
use crate::utils::dust::MaskedInterval;

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn random_dna(rng: &mut Lcg, len: usize) -> Vec<u8> {
    (0..len).map(|_| b"ACGT"[rng.below(4) as usize]).collect()
}

type HashState = (Vec<u32>, Vec<(i32, i32, bool, i32, u32)>, u32, u32, i32);

fn hash_state(h: &DiagHashTable) -> HashState {
    (
        h.backbone.clone(),
        h.chain[..h.occupancy as usize]
            .iter()
            .map(|c| (c.diag, c.level, c.hit_saved, c.hit_len, c.next))
            .collect(),
        h.occupancy,
        h.capacity,
        h.offset,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684
// The whole stage on random sequences (the subject made of mutated copies of query pieces
// on both strands, query masks on one context, so `s_TypeOfWord` checks words there) for
// the direct table at word sizes 6, 7 and 8: the pairs of the reference wrapper
// `scan_subject_kmers_with_ranges` folded in one go, against `seed_stage` on 1..6 threads
// with the owner's fold and (2 threads or more) the partitioned fold in both forms of
// LOSAT_X_BNSEEDLISTS's stage, for the strip target
// of `run` and for two small targets whose strips start at offsets that are not a
// multiple of 4 (`plan_strips`: per = max(ceil(grid points / target), 512)). Hit lists and
// diagonal hashes must be the same.
#[test]
fn seed_stage_on_strips_equals_one_scan() {
    let mut rng = Lcg(0x0B13_5EED);
    // each word size on an unmasked and a masked subject
    for (word_length, masked) in [6usize, 7, 8]
        .into_iter()
        .flat_map(|w| [(w, false), (w, true)])
    {
        let q_len = 3000 + rng.below(3000) as usize;
        let mut query = random_dna(&mut rng, q_len);
        // a repeat inside the query (long lookup lists)
        let motif = random_dna(&mut rng, 40);
        for k in 0..20 {
            let at = (k * 97) % (q_len - 40);
            query[at..at + 40].copy_from_slice(&motif);
        }
        let minus = reverse_complement(&query);
        let mut subject = Vec::new();
        while subject.len() < 40_000 {
            if rng.below(3) == 0 {
                let len = 50 + rng.below(400) as usize;
                subject.extend(random_dna(&mut rng, len));
            } else {
                let src = if rng.below(2) == 0 { &query } else { &minus };
                let len = 30 + rng.below(1500) as usize;
                let at = rng.below((q_len - len.min(q_len - 1)) as u64) as usize;
                let end = (at + len).min(q_len);
                for &b in &src[at..end] {
                    let r = rng.below(100);
                    if r < 3 {
                        subject.push(b"ACGT"[rng.below(4) as usize]);
                    } else if r < 4 {
                        // an indel
                    } else {
                        subject.push(b);
                    }
                }
            }
        }
        let s_len = subject.len();
        let packed = encode_subject_ncbi2na_packed(&subject);
        let ctx_seqs = [
            encode_iupac_to_blastna(&query),
            encode_iupac_to_blastna(&minus),
        ];
        let offsets = vec![0i32, q_len as i32 + 1];
        let masks = vec![
            vec![
                MaskedInterval {
                    start: 100,
                    end: 180,
                },
                MaskedInterval {
                    start: 1000,
                    end: 1013,
                },
            ],
            Vec::new(),
        ];
        let ctx_refs: Vec<&[u8]> = ctx_seqs.iter().map(Vec::as_slice).collect();
        // The concatenated query (the contexts at `offsets`, a sentinel between them).
        let concat: Vec<u8> = [ctx_seqs[0].as_slice(), &[15], ctx_seqs[1].as_slice()].concat();
        let lookup = build_pv_direct_lookup(
            &ctx_refs,
            &offsets,
            word_length,
            word_length,
            &masks,
            None,
            0,
            2 * q_len,
            false,
        );
        let contexts: Vec<QueryContext> = (0..2)
            .map(|c| QueryContext {
                query_idx: 0,
                frame: if c == 0 { 1 } else { -1 },
                query_offset: offsets[c],
                len: ctx_seqs[c].len(),
                masks: masks[c].clone(),
            })
            .collect();
        let index = QueryContextIndex::new(&contexts, false);
        let score_matrix = build_blastna_matrix(1, -3);
        let nucl_score_table = build_nucl_score_table(1, -3);
        // a masked subject's scan ranges (NCBI's `seq_ranges`, right end exclusive) cover most
        // of it with gaps of 1 to 120 bases, some shorter than a word (the scan skips them)
        let seq_ranges = if masked {
            let mut ranges = Vec::new();
            let mut at = rng.below(30) as usize;
            while at < s_len {
                let len = if rng.below(10) == 0 {
                    1 + rng.below(20) as usize
                } else {
                    30 + rng.below(2000) as usize
                };
                let end = (at + len).min(s_len);
                ranges.push((at as i32, end as i32));
                at = end + 1 + rng.below(120) as usize;
            }
            assert!(ranges.len() > 10);
            ranges
        } else {
            vec![(0i32, s_len as i32)]
        };
        let diag_offset = 37 + rng.below(1000) as isize;
        let x = NaInputs {
            pv_direct_lookup: Some(&lookup),
            na_lookup: None,
            use_direct_lookup: true,
            word_length,
            search_seq_packed: &packed,
            s_len,
            subject_seq_ranges: &seq_ranges,
            subject_masked: masked,
            scan_step: 1,
            query_context_index: &index,
            query_contexts: &contexts,
            query_batches: TableBatches::one(),
            encoded_query_concat_blastna: &concat,
            cutoff_scores: &[16, 16],
            x_dropoff_scores: &[20, 20],
            reduced_cutoff_scores: &[16, 16],
            score_matrix: &score_matrix,
            nucl_score_table: &nucl_score_table,
            exact_ungapped: word_length < 11,
            seed_bound: None,
            seed_batch: None,
            diag_offset,
            diag_hash_window: diag_hash_insert_window(0, 0, word_length),
            use_array_indexing: false,
            window_size: 0,
            scan_range: 0,
            diagnostics: false,
            helpers: None,
            timing: None,
            from: ScanPoint::START,
        };
        let new_hash = || {
            let mut h = DiagHashTable::new(0);
            h.offset = diag_offset as i32;
            h
        };
        // the reference wrapper visits the pairs in one scan
        let mut seeds = Vec::new();
        scan_subject_kmers_with_ranges(
            &packed,
            s_len,
            word_length,
            word_length,
            1,
            &seq_ranges,
            masked,
            select_mb_scan_kind(word_length, 1, masked),
            (),
            |kmer_start, s_range, kmer| {
                for &q_off_1 in x.hits(kmer) {
                    if q_off_1 == 0 {
                        continue;
                    }
                    let q_off0 = q_off_1 as usize - 1;
                    seeds.push(Seed {
                        context: 0,
                        q: q_off0 as u32,
                        s: kmer_start as u32,
                        s_range: s_range as u32,
                    });
                }
            },
        );
        let mut serial_hash = new_hash();
        let mut serial_hits = Vec::new();
        let mut counts = FoldCounts::default();
        let mut pause = 0u64;
        fold_na::<false, true, false>(
            &x,
            &seeds,
            &mut serial_hash,
            &mut serial_hits,
            None,
            &mut pause,
            &mut counts,
            &mut part::PartOut::default(),
            &[],
        );
        let below_cutoff = seeds.len() as u64 - counts.skipped - serial_hits.len() as u64;
        assert!(
            serial_hits.len() > 5 && counts.skipped > 0 && below_cutoff > 0,
            "word {word_length} masked {masked}: the test sequences give too few cases ({} hits, {} skipped, {} other)",
            serial_hits.len(),
            counts.skipped,
            below_cutoff
        );
        let key = |h: &UngappedHit| (h.context_idx, h.seed_q_off, h.seed_s_off, h.k1, h.k2);
        let serial_keys: Vec<_> = serial_hits.iter().map(key).collect();
        // LOSAT_X_BNSEEDBOUND: the fold with the seed bound gives the fold's hits and diagonal
        // hash without it, for several scoring pairs and contexts with unequal cutoffs and
        // X-drops (an invalid context's cutoff `INT_MAX` and X-drop 0 among them); the bound
        // rejects seeds in each case where the X-drops are below its limit.
        let serial_fold = |x: &NaInputs<'_>| {
            let mut hash = new_hash();
            let mut hits = Vec::new();
            fold_na::<false, true, false>(
                x,
                &seeds,
                &mut hash,
                &mut hits,
                None,
                &mut 0u64,
                &mut FoldCounts::default(),
                &mut part::PartOut::default(),
                &[],
            );
            (hits.iter().map(key).collect::<Vec<_>>(), hash_state(&hash))
        };
        let bound_1_3 = SeedBound::new(word_length, &score_matrix).unwrap();
        for (reward, penalty, cutoffs, drops) in [
            (1, -3, [16, 16], [20, 20]),
            (1, -3, [12, 22], [9, 30]),
            (1, -3, [i32::MAX, 14], [0, 11]),
            (1, -2, [15, 18], [6, 15]),
            (2, -3, [24, 30], [20, 10]),
            (1, -1, [12, 14], [3, 7]),
        ] {
            let matrix = build_blastna_matrix(reward, penalty);
            let bound = SeedBound::new(word_length, &matrix).unwrap();
            let plain = NaInputs {
                score_matrix: &matrix,
                cutoff_scores: &cutoffs,
                x_dropoff_scores: &drops,
                reduced_cutoff_scores: &cutoffs,
                ..x
            };
            let bounded = NaInputs {
                seed_bound: Some(&bound),
                ..plain
            };
            let rejected = seeds
                .iter()
                .filter(|seed| {
                    let c = index.context_for_offset(seed.q as usize);
                    bound.below_cutoff(
                        &concat,
                        &packed,
                        seed.q as usize,
                        seed.s as usize,
                        s_len,
                        drops[c],
                        cutoffs[c],
                    )
                })
                .count();
            assert!(rejected > 0, "{reward}/{penalty} {cutoffs:?} {drops:?}");
            assert_eq!(
                serial_fold(&bounded),
                serial_fold(&plain),
                "word {word_length} masked {masked} {reward}/{penalty} {cutoffs:?} {drops:?}"
            );
            // (LOSAT_X_BNFLANKS: the thresholds of all contexts first)
            let flanked = NaInputs {
                seed_batch: bound.batch_thresholds(&drops, &cutoffs),
                ..bounded
            };
            assert_eq!(
                serial_fold(&flanked),
                serial_fold(&plain),
                "word {word_length} masked {masked} {reward}/{penalty} {cutoffs:?} {drops:?} flanks"
            );
        }
        // (the stage on strips below runs with the bound at even thread counts)
        let x_bound = NaInputs {
            seed_bound: Some(&bound_1_3),
            seed_batch: bound_1_3.batch_thresholds(x.x_dropoff_scores, x.cutoff_scores),
            ..x
        };
        let grid = s_len - word_length + 1;
        // two small targets whose strips (but the first) start off a multiple of 4
        let odd_targets: Vec<usize> = (2..64)
            .filter(|&t| grid.div_ceil(t) > 512 && grid.div_ceil(t) % 4 != 0)
            .take(2)
            .collect();
        assert_eq!(
            odd_targets.len(),
            2,
            "word {word_length} masked {masked}: grid {grid}"
        );
        for threads in 1..=6usize {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            for target in [
                STRIPS_PER_THREAD * threads.max(4),
                odd_targets[0],
                odd_targets[1],
            ] {
                let per = grid.div_ceil(target).max(512);
                // unpartitioned, and partitioned in both forms of LOSAT_X_BNSEEDLISTS's stage
                // on one scratch (its strip buffers passing from one form to the other)
                let mut scratch = PartScratch::default();
                // (and the lists' stage in pieces of 1 seed, a few and hundreds,
                // EXPERIMENT LOSAT_X_SEEDPIECE: the kernels stop inside words' runs)
                for (partitioned, lists, pieces) in [
                    (false, false, 0usize),
                    (true, false, 0),
                    (true, true, 0),
                    (true, true, 1),
                    (true, true, 2 + (threads + target) % 7),
                    (true, true, 300 + 17 * threads),
                    (true, false, 0),
                ] {
                    if partitioned && threads < 2 {
                        continue;
                    }
                    scratch.x_pieces = Some(pieces);
                    let at =
                        format!("word {word_length} masked {masked} threads {threads} target {target} partitioned {partitioned} lists {lists} pieces {pieces}");
                    let (state, keys, stats_seeds, strips) = pool.install(|| {
                        let mut hash = new_hash();
                        let mut hits = Vec::new();
                        let fold_part = partitioned.then(|| part::FoldPart {
                            scratch: &mut scratch,
                            parts: threads.min(DIAGHASH_NUM_BUCKETS),
                            latest: None,
                            helpers: None,
                        });
                        let stats = seed_stage_of(
                            if threads % 2 == 0 { &x_bound } else { &x },
                            threads,
                            target,
                            StageHashes::one(&mut hash),
                            &mut hits,
                            None,
                            false,
                            fold_part,
                            lists,
                        );
                        (
                            hash_state(&hash),
                            hits.iter().map(key).collect::<Vec<_>>(),
                            stats.counts.seeds,
                            stats.strips,
                        )
                    });
                    assert_eq!(stats_seeds, seeds.len() as u64, "{at}");
                    // (a masked subject's plan has a strip or more per scan range)
                    if !masked {
                        assert_eq!(strips, grid.div_ceil(per), "{at}");
                    }
                    assert_eq!(keys, serial_keys, "{at}");
                    assert_eq!(state, hash_state(&serial_hash), "{at}");
                }
            }
        }
    }
}

// EXPERIMENT (LOSAT_X_BNUNITS): the stage from a point where the reference scan stopped
// (`NaInputs::from`), on the table and hits the reference scan left before that point (its pairs
// up to the stop folded serially), leaves the table (every cell), its level bounds and the hits
// (element by element, in order) of the reference scan of the whole chunk, and counts the seeds
// after the point; with and without the one-thread history (`x_pair_seed`'s test of the same
// name, for the direct table of word sizes 6, 7 and 8, whose walk is the kernel's: word length
// and lookup width `word_length`, step 1). Points: the checks of walks in segments of 64 and
// 16,384 grid points (`stop_checks`); unmasked and masked subjects, ranges out of order (their
// walk steps back); with and without level bounds; through `run` on 2 and 4 threads and
// `seed_stage_of` on 1 thread and partitioned (with and without LOSAT_X_BNSEEDLISTS's lists, in
// pieces of LOSAT_X_SEEDPIECE), for the strip target of `run` and a small one. A plan that
// dropped the point's own words, or kept a range before the point, changes the seeds the stage
// counts.
#[test]
fn stage_from_a_stop_point_completes_the_reference_scan() {
    use super::super::super::x_bnunits::SplitAt;
    use super::super::tests::{
        halves_out_of_order, range_layouts, stop_checks, subject_of_seed, walk_ranges,
    };
    let mut rng = Lcg(0x0B14_5EED);
    let mut stops = 0usize;
    let mut buckets = [0usize; 4];
    for (case, word_length) in [6usize, 7, 8].into_iter().enumerate() {
        let q_len = 3000 + rng.below(3000) as usize;
        let query = random_dna(&mut rng, q_len);
        let minus = reverse_complement(&query);
        let subject = subject_of_seed(rng.next(), &query, &minus, 30_000);
        let s_len = subject.len();
        let packed = encode_subject_ncbi2na_packed(&subject);
        let ctx_seqs = [
            encode_iupac_to_blastna(&query),
            encode_iupac_to_blastna(&minus),
        ];
        let offsets = vec![0i32, q_len as i32 + 1];
        let masks: Vec<Vec<MaskedInterval>> = vec![Vec::new(), Vec::new()];
        let ctx_refs: Vec<&[u8]> = ctx_seqs.iter().map(Vec::as_slice).collect();
        let concat: Vec<u8> = [ctx_seqs[0].as_slice(), &[15], ctx_seqs[1].as_slice()].concat();
        let lookup = build_pv_direct_lookup(
            &ctx_refs,
            &offsets,
            word_length,
            word_length,
            &masks,
            None,
            0,
            2 * q_len,
            false,
        );
        let contexts: Vec<QueryContext> = (0..2)
            .map(|c| QueryContext {
                query_idx: 0,
                frame: if c == 0 { 1 } else { -1 },
                query_offset: offsets[c],
                len: ctx_seqs[c].len(),
                masks: Vec::new(),
            })
            .collect();
        let index = QueryContextIndex::new(&contexts, false);
        let score_matrix = build_blastna_matrix(1, -3);
        let nucl_score_table = build_nucl_score_table(1, -3);
        // (the bound that the search passes, LOSAT_X_BNSEEDBOUND)
        let bound = SeedBound::new(word_length, &score_matrix);
        let mut layouts = range_layouts(rng.next(), s_len).to_vec();
        layouts.push(halves_out_of_order(s_len));
        // One scratch for the stages with and without the history, as the batch's free list gives it.
        let mut scratch = PartScratch::default();
        for ((li, (seq_ranges, masked)), history) in layouts
            .iter()
            .enumerate()
            .flat_map(|layout| [(layout, true), (layout, false)])
        {
            let masked = *masked;
            let levels = (case + li) % 2 == 1;
            let diag_offset = 37 + rng.below(1000) as isize;
            let timing = (!history).then(BlastnTiming::new);
            let x = NaInputs {
                pv_direct_lookup: Some(&lookup),
                na_lookup: None,
                use_direct_lookup: true,
                word_length,
                search_seq_packed: &packed,
                s_len,
                subject_seq_ranges: seq_ranges,
                subject_masked: masked,
                scan_step: 1,
                query_context_index: &index,
                query_contexts: &contexts,
                query_batches: TableBatches::one(),
                encoded_query_concat_blastna: &concat,
                cutoff_scores: &[16, 16],
                x_dropoff_scores: &[20, 20],
                reduced_cutoff_scores: &[16, 16],
                score_matrix: &score_matrix,
                nucl_score_table: &nucl_score_table,
                exact_ungapped: word_length < 11,
                diag_offset,
                diag_hash_window: diag_hash_insert_window(0, 0, word_length),
                use_array_indexing: false,
                window_size: 0,
                scan_range: 0,
                seed_bound: bound.as_ref(),
                // (LOSAT_X_BNFLANKS on and off)
                seed_batch: (bound.as_ref().filter(|_| levels))
                    .and_then(|bound| bound.batch_thresholds(&[20, 20], &[16, 16])),
                diagnostics: false,
                helpers: None,
                timing: timing.as_ref(),
                from: ScanPoint::START,
            };
            let new_hash = || {
                let mut h = DiagHashTable::new(0);
                h.offset = diag_offset as i32;
                if levels {
                    h.x_lv_start();
                }
                if !history {
                    h.begin_spec();
                }
                h
            };
            // the table, or without the history what the chunk's end hands over
            let left = |hash: &DiagHashTable| {
                if history {
                    Ok(hash_state(hash))
                } else {
                    Err(super::super::copy_hash(hash).test_end_chunk(s_len))
                }
            };
            let kind = select_mb_scan_kind(word_length, 1, masked);
            // the pairs of the reference scan of the chunk with `hook`, and where it stopped
            let scan = |hook: SplitAt| {
                let mut seeds = Vec::new();
                let stop = scan_subject_kmers_with_ranges(
                    &packed,
                    s_len,
                    word_length,
                    word_length,
                    1,
                    seq_ranges,
                    masked,
                    kind,
                    hook,
                    |kmer_start, s_range, kmer| {
                        for &q_off_1 in x.hits(kmer) {
                            if q_off_1 == 0 {
                                continue;
                            }
                            let q_off0 = q_off_1 as usize - 1;
                            seeds.push(Seed {
                                context: 0,
                                q: q_off0 as u32,
                                s: kmer_start as u32,
                                s_range: s_range as u32,
                            });
                        }
                    },
                );
                (seeds, stop)
            };
            let fold_serial = |seeds: &[Seed], hash: &mut DiagHashTable, hits: &mut Vec<_>| {
                let fold = if history {
                    fold_na::<false, true, false>
                } else {
                    fold_na::<false, false, false>
                };
                fold(
                    &x,
                    seeds,
                    hash,
                    hits,
                    x.timing,
                    &mut 0,
                    &mut FoldCounts::default(),
                    &mut part::PartOut::default(),
                    &[],
                );
            };
            let key = |h: &UngappedHit| {
                (
                    h.context_idx,
                    h.seed_q_off,
                    h.seed_s_off,
                    h.k1,
                    h.k2,
                    h.ordinal,
                )
            };
            // the reference: one scan of the chunk (a hook that never stops: `x_bnunits`'s tests
            // show its words are those of `()`), its pairs folded serially
            let (seeds, end) = scan(SplitAt {
                seg: usize::MAX,
                at: usize::MAX,
                from: ScanPoint::START,
                checks: 0,
            });
            assert_eq!(end, None);
            let mut reference = new_hash();
            let mut reference_hits = Vec::new();
            fold_serial(&seeds, &mut reference, &mut reference_hits);
            assert!(
                reference_hits.len() > 3,
                "word {word_length} layout {li}: {} hits",
                reference_hits.len()
            );
            // (the folds count no scan; a chunk has one, which `run` counts)
            reference.note_scan();
            if !history {
                for (all, of_chunk) in buckets.iter_mut().zip(reference.test_buckets()) {
                    *all += of_chunk;
                }
            }
            let want = (
                reference_hits.iter().map(key).collect::<Vec<_>>(),
                left(&reference),
                reference.max_level.clone(),
            );
            let walk = walk_ranges(seq_ranges, s_len, word_length, word_length, masked);
            for seg in [64usize, 1 << 14] {
                for j in stop_checks(&walk, 1, seg, rng.next()) {
                    let (prefix, stop) = scan(SplitAt {
                        seg,
                        at: j,
                        from: ScanPoint::START,
                        checks: 0,
                    });
                    let p = stop.expect("a check below the walk's count stops it");
                    stops += 1;
                    let mut prefix_hash = new_hash();
                    let mut prefix_hits = Vec::new();
                    fold_serial(&prefix, &mut prefix_hash, &mut prefix_hits);
                    let xp = NaInputs { from: p, ..x };
                    let rest = (seeds.len() - prefix.len()) as u64;
                    let at = format!(
                        "word {word_length} layout {li} history {history} levels {levels} seg {seg} check {j} from {p:?}"
                    );
                    let check = |hash: &DiagHashTable, hits: &[UngappedHit], what: &str| {
                        assert_eq!(
                            hits.iter().map(key).collect::<Vec<_>>(),
                            want.0,
                            "{at} {what}: hits"
                        );
                        assert_eq!(left(hash), want.1, "{at} {what}: table");
                        assert_eq!(hash.max_level, want.2, "{at} {what}: level bounds");
                    };
                    for threads in [2usize, 4] {
                        let pool = rayon::ThreadPoolBuilder::new()
                            .num_threads(threads)
                            .build()
                            .unwrap();
                        let mut hash = super::super::copy_hash(&prefix_hash);
                        let mut hits = prefix_hits.clone();
                        let ran = pool.install(|| {
                            run(
                                &xp,
                                StageHashes::one(&mut hash),
                                &mut hits,
                                FoldScratch {
                                    own: &mut PartScratch::default(),
                                    pool: None,
                                },
                            )
                        });
                        assert_eq!(ran, on(), "{at} threads {threads}");
                        if ran {
                            check(&hash, &hits, &format!("run threads {threads}"));
                        }
                    }
                    for (threads, target, parts, lists, pieces) in [
                        (1usize, STRIPS_PER_THREAD * 4, 0usize, false, 0usize),
                        (2, 3, 2, false, 0),
                        (3, STRIPS_PER_THREAD * 4, 3, true, 0),
                        (3, 3, 3, true, 3),
                    ] {
                        let pool = rayon::ThreadPoolBuilder::new()
                            .num_threads(threads)
                            .build()
                            .unwrap();
                        let mut hash = super::super::copy_hash(&prefix_hash);
                        let mut hits = prefix_hits.clone();
                        scratch.x_pieces = Some(pieces);
                        let stats = pool.install(|| {
                            seed_stage_of(
                                &xp,
                                threads,
                                target,
                                StageHashes::one(&mut hash),
                                &mut hits,
                                x.timing,
                                x.timing.is_some(),
                                (parts > 0).then_some(part::FoldPart {
                                    scratch: &mut scratch,
                                    parts,
                                    latest: None,
                                    helpers: None,
                                }),
                                lists,
                            )
                        });
                        let what = format!(
                            "threads {threads} target {target} parts {parts} lists {lists} pieces {pieces}"
                        );
                        assert_eq!(stats.counts.seeds, rest, "{at} {what}: seeds");
                        hash.note_scan();
                        check(&hash, &hits, &what);
                    }
                }
            }
        }
    }
    assert!(stops > 50, "{stops} stops");
    // (cells that share a bucket, runs that ended, reaches, and a scan that steps back below a run)
    assert!(
        buckets.iter().all(|&n| n > 0),
        "without the history: {buckets:?} buckets"
    );
}
