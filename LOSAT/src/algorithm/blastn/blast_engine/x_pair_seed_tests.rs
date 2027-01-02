#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use super::super::{
    build_blastna_matrix, build_nucl_score_table, build_query_blastna_buffer,
    diag_hash_insert_window, scan_subject_kmers_with_ranges, DIAGHASH_NUM_BUCKETS,
};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use super::*;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use crate::algorithm::blastn::lookup::{build_two_stage_lookup, reverse_complement};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use crate::core::blast_encoding::{encode_iupac_to_blastna, encode_subject_ncbi2na_packed};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use crate::utils::dust::MaskedInterval;

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct Lcg(u64);
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
type HashState = (Vec<u32>, Vec<(i32, i32, bool, i32, u32)>, u32, u32, i32);

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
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

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:396-425
// A random stream of seed outcomes on the diagonal hash: retrieve, the `last_hit` test,
// then an insert as `fold` does (below the cutoff: `hit_len` = s_end_pos - s_off_pos,
// not saved; saved: the ungapped end, `hit_len` 0). Diagonals d + 512 k share a bucket,
// so cells of other diagonals are taken over (the stale rule); some cells start at
// `level = -window` (a table reset with a window, the round-1 sign-extension case) and
// the subject offsets start below zero around them. The stream folded from strips
// scanned on 1..8 threads must give the decisions and the table of the serial fold.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[derive(Clone, Copy, Debug)]
struct Op {
    diag: i32,
    s_off_pos: i32,
    s_end_pos: i32,
    pass: bool,
    ungapped_end: i32,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn apply(hash: &mut DiagHashTable, op: &Op, window: i32, decisions: &mut Vec<u8>) {
    let last_hit = hash.retrieve(op.diag).map_or(0, |(level, _, _)| level);
    if op.s_off_pos < last_hit {
        decisions.push(0);
        return;
    }
    if op.pass {
        decisions.push(2);
        hash.insert_plain(op.diag, op.ungapped_end, 0, true, op.s_off_pos, window);
    } else {
        decisions.push(1);
        hash.insert_plain(
            op.diag,
            op.s_end_pos,
            op.s_end_pos - op.s_off_pos,
            false,
            op.s_off_pos,
            window,
        );
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn diag_hash_fold_from_strips_equals_serial_fold() {
    let mut rng = Lcg(0xD1A6_0001);
    for case in 0..40 {
        let word_length = if case % 2 == 0 { 28 } else { 11 };
        let window = diag_hash_insert_window(0, 0, word_length);
        let table_window = 16;
        let mut start = DiagHashTable::new(table_window);
        let base = rng.below(1000) as i32 - 500;
        let diags: Vec<i32> = (0..12)
            .map(|k| {
                if k < 8 {
                    base + 512 * k
                } else {
                    rng.below(4000) as i32 - 2000
                }
            })
            .collect();
        // cells left at `last_hit = -window` by a reset with a window
        for &d in diags.iter().take(3) {
            start.insert_plain(d, -table_window, 0, false, -table_window, window);
        }
        let n = 200 + rng.below(3000) as usize;
        let mut s = -20i32;
        let ops: Vec<Op> = (0..n)
            .map(|_| {
                s += rng.below(9) as i32 - 2;
                let s_end = s + word_length as i32 + rng.below(4) as i32;
                Op {
                    diag: diags[rng.below(diags.len() as u64) as usize],
                    s_off_pos: s,
                    s_end_pos: s_end,
                    pass: rng.below(3) == 0,
                    ungapped_end: s_end + rng.below(200) as i32,
                }
            })
            .collect();
        let mut serial = copy_hash(&start);
        let mut serial_decisions = Vec::new();
        for op in &ops {
            apply(&mut serial, op, window, &mut serial_decisions);
        }
        for threads in 1..=8usize {
            let mut cuts = vec![0usize];
            while *cuts.last().unwrap() < n {
                let next = cuts.last().unwrap() + 1 + rng.below(64) as usize;
                cuts.push(next.min(n));
            }
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let (state, decisions) = pool.install(|| {
                let mut hash = copy_hash(&start);
                let mut decisions = Vec::new();
                let produce = |i: usize, out: &mut Vec<Op>| {
                    out.extend_from_slice(&ops[cuts[i]..cuts[i + 1]]);
                };
                let (mut a, mut b) = (0u64, 0u64);
                run_strips(
                    cuts.len() - 1,
                    threads - 1,
                    None,
                    (case % 3) * threads,
                    &produce,
                    |_, strip| {
                        for op in strip {
                            apply(&mut hash, op, window, &mut decisions);
                        }
                    },
                    &mut a,
                    &mut b,
                    false,
                );
                (hash_state(&hash), decisions)
            });
            assert_eq!(decisions, serial_decisions, "case {case} threads {threads}");
            assert_eq!(state, hash_state(&serial), "case {case} threads {threads}");
        }
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn random_dna(rng: &mut Lcg, len: usize) -> Vec<u8> {
    (0..len).map(|_| b"ACGT"[rng.below(4) as usize]).collect()
}

/// A subject of at least `len` letters: random stretches of 50-449 letters and copies of 30-1,529
/// letters of the query (`query`, `minus` its reverse complement) with 3 % substitutions and 1 %
/// deletions, so that the scan finds seeds on both strands and some reach the cutoff.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn subject_of_query(rng: &mut Lcg, query: &[u8], minus: &[u8], len: usize) -> Vec<u8> {
    let q_len = query.len();
    let mut subject = Vec::new();
    while subject.len() < len {
        if rng.below(3) == 0 {
            let len = 50 + rng.below(400) as usize;
            subject.extend(random_dna(rng, len));
        } else {
            let src = if rng.below(2) == 0 { query } else { minus };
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
    subject
}

/// `subject_of_query` with a generator seeded with `seed` (for the tests of `na`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) fn subject_of_seed(seed: u64, query: &[u8], minus: &[u8], len: usize) -> Vec<u8> {
    subject_of_query(&mut Lcg(seed), query, minus, len)
}

/// A seed piece's list with room for `room` seeds.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct Room {
    seeds: Vec<Seed>,
    room: usize,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl SeedOut for Room {
    fn push(&mut self, seed: Seed) {
        self.room -= 1;
        self.seeds.push(seed);
    }
    fn room(&self) -> usize {
        self.room
    }
    fn close(&mut self) {
        self.room = 0;
    }
}

/// The scan of `x`'s strips (LOSAT_X_BNEXTFIRST's order) gives `seeds`, the seeds of `seed_of_pair`
/// over the reference scan's pairs, in that order: strip by strip, and in pieces of any room, each
/// from where the one before stopped.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn strips_scan_gives_the_seeds_of_the_pairs(x: &Inputs<'_>, seeds: &[Seed]) {
    let two_stage = x.two_stage;
    let mut both = (Vec::new(), Vec::new());
    for target in [1usize, 5] {
        let jobs = plan_strips(
            x.subject_seq_ranges,
            x.s_len,
            two_stage.word_length(),
            two_stage.lut_word_length(),
            x.scan_step,
            x.subject_masked,
            target,
            ScanPoint::START,
        );
        let mut whole = Vec::new();
        for job in &jobs {
            scan_strip(x, job, &mut whole);
        }
        assert_eq!(whole, seeds, "{target} strips");
        // the scans of a packed head that LOSAT_X_BNSCANTILE=0 takes
        if let Some(head) = two_stage.x_mb_csr().and_then(|csr| csr.x_packed()) {
            let (mut once, mut pv_first) = (Vec::new(), Vec::new());
            for job in &jobs {
                let from = Resume::at(job.start);
                scan_strip_csr::<_, _, false, false>(x, &head, job, from, &mut once);
                scan_strip_csr::<_, _, true, false>(x, &head, job, from, &mut pv_first);
            }
            assert_eq!(once, seeds, "{target} strips, no tiles");
            assert_eq!(pv_first, seeds, "{target} strips, no tiles, presence first");
        }
        for room in [1usize, 2, 7, 19, 300] {
            let mut pieces = Vec::new();
            for job in &jobs {
                let mut from = Some(Resume::at(job.start));
                while let Some(at) = from {
                    let mut out = Room {
                        seeds: Vec::new(),
                        room,
                    };
                    from = scan_strip_from::<Room, true>(x, job, at, &mut out);
                    assert!(out.seeds.len() <= room && (from.is_none() || out.seeds.len() == room));
                    pieces.append(&mut out.seeds);
                }
            }
            assert_eq!(pieces, seeds, "{target} strips, room {room}");
        }
        if target == 1 {
            // both orders of a pair's steps, pair by pair
            for job in &jobs {
                scan_kernel(
                    x.search_seq_packed,
                    x.s_len,
                    two_stage.lut_word_length(),
                    x.scan_step,
                    x.subject_masked,
                    job.start,
                    job.end,
                    &mut |kmer_start, kmer| {
                        two_stage.for_each_hit(kmer, |q_off_1| {
                            let q = q_off_1 as usize - 1;
                            seed_of_pair_in(x, q, kmer_start, job.s_range, false, &mut both.0);
                            seed_of_pair_in(x, q, kmer_start, job.s_range, true, &mut both.1);
                            assert_eq!(both.0.len(), both.1.len());
                        });
                        true
                    },
                );
            }
        }
    }
    assert_eq!(both.0, seeds);
    assert_eq!(both.1, seeds);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684
// The whole stage on random sequences (the subject made of mutated copies of query
// pieces on both strands, query masks on one context) for the scan kernels of every
// lookup width and step: the pairs of the reference wrapper
// `scan_subject_kmers_with_ranges` folded in one go, against `seed_stage` on 1..8
// threads (strips planned for each thread count). Hit lists and diagonal hashes must be
// the same.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn seed_stage_on_strips_equals_one_scan() {
    let mut rng = Lcg(0x5EED_5EED);
    let configs: [(usize, usize); 14] = [
        (28, 12),
        (19, 12),
        (11, 11),
        (16, 11),
        (18, 11),
        (21, 11),
        (9, 9),
        (10, 9),
        (10, 10),
        (11, 10),
        (12, 10),
        (16, 8),
        (15, 8),
        (24, 12),
    ];
    for (case, &(word_length, lut_word_length)) in configs.iter().enumerate() {
        let scan_step = word_length - lut_word_length + 1;
        let q_len = 3000 + rng.below(3000) as usize;
        let mut query = random_dna(&mut rng, q_len);
        // a repeat inside the query (long lookup chains)
        let motif = random_dna(&mut rng, 40);
        for k in 0..20 {
            let at = (k * 97) % (q_len - 40);
            query[at..at + 40].copy_from_slice(&motif);
        }
        let minus = reverse_complement(&query);
        let subject = subject_of_query(&mut rng, &query, &minus, 40_000);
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
        let concat_len = 2 * q_len + 1;
        let concat_sentinels =
            build_query_blastna_buffer(&[query.as_slice()][..], &offsets, concat_len);
        let concat = concat_sentinels[1..concat_len + 1].to_vec();
        let ctx_refs: Vec<&[u8]> = ctx_seqs.iter().map(Vec::as_slice).collect();
        let lookup = build_two_stage_lookup(
            &ctx_refs,
            &offsets,
            word_length,
            lut_word_length,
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
        let score_matrix = build_blastna_matrix(1, -2);
        let nucl_score_table = build_nucl_score_table(1, -2);
        // every other case a masked subject: scan ranges (NCBI's `seq_ranges`, right end
        // exclusive) over most of it with gaps of 1 to 120 bases, some shorter than a word
        // (the scan skips them), the last perhaps at the subject's end
        let masked = case % 2 == 1;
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
        let x = Inputs {
            two_stage: &lookup,
            search_seq_packed: &packed,
            s_len,
            subject_seq_ranges: &seq_ranges,
            subject_masked: masked,
            scan_step,
            query_context_index: &index,
            query_contexts: &contexts,
            query_batches: TableBatches::one(),
            encoded_query_concat_blastna: &concat,
            encoded_query_concat_blastna_with_sentinels: &concat_sentinels,
            cutoff_scores: &[22, 22],
            x_dropoff_scores: &[16, 16],
            reduced_cutoff_scores: &[18, 18],
            score_matrix: &score_matrix,
            nucl_score_table: &nucl_score_table,
            exact_ungapped: word_length < 11,
            diag_offset,
            diag_hash_window: diag_hash_insert_window(0, 0, word_length),
            use_array_indexing: false,
            window_size: 0,
            scan_range: 0,
            small_na_word: false,
            diagnostics: false,
            helpers: None,
            one_subject_owner: true,
            s_id: "",
            ranges_can_step_back: false,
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
        let kind = select_mb_scan_kind(lut_word_length, scan_step, masked);
        scan_subject_kmers_with_ranges(
            &packed,
            s_len,
            word_length,
            lut_word_length,
            scan_step,
            &seq_ranges,
            masked,
            kind,
            (),
            |kmer_start, s_range, kmer| {
                lookup.for_each_hit(kmer, |q_off_1| {
                    seed_of_pair(&x, q_off_1 as usize - 1, kmer_start, s_range, &mut seeds);
                });
            },
        );
        strips_scan_gives_the_seeds_of_the_pairs(&x, &seeds);
        let mut serial_hash = new_hash();
        let mut serial_hits = Vec::new();
        let mut counts = FoldCounts::default();
        let mut pause = 0u64;
        fold::<false, true, false>(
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
        assert!(
            serial_hits.len() > 5 && counts.skipped > 0,
            "case {case}: the test sequences give too few hits ({} hits, {} skipped)",
            serial_hits.len(),
            counts.skipped
        );
        let key = |h: &UngappedHit| (h.context_idx, h.seed_q_off, h.seed_s_off, h.k1, h.k2);
        let serial_keys: Vec<_> = serial_hits.iter().map(key).collect();
        for threads in 1..=8usize {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let (state, keys, stats_seeds) = pool.install(|| {
                let mut hash = new_hash();
                let mut hits = Vec::new();
                let stats = seed_stage(
                    &x,
                    threads,
                    StageHashes::one(&mut hash),
                    &mut hits,
                    None,
                    false,
                    None,
                );
                (
                    hash_state(&hash),
                    hits.iter().map(key).collect::<Vec<_>>(),
                    stats.counts.seeds,
                )
            });
            assert_eq!(
                stats_seeds,
                seeds.len() as u64,
                "case {case} threads {threads}"
            );
            assert_eq!(keys, serial_keys, "case {case} threads {threads}");
            assert_eq!(
                state,
                hash_state(&serial_hash),
                "case {case} threads {threads}"
            );
        }
        // LOSAT_X_DIAGLV (`x_diag_lv.rs`): on a table with level bounds the serial fold and the
        // strips on 1, 2, 3 and 7 threads skip walks and give the hits and the table of
        // the fold without bounds, and the same bounds.
        let new_lv_hash = || {
            let mut h = new_hash();
            h.x_lv_start();
            h
        };
        let mut lv_hash = new_lv_hash();
        let mut lv_hits = Vec::new();
        let before = super::super::x_diag_lv::test_skips();
        fold::<false, true, false>(
            &x,
            &seeds,
            &mut lv_hash,
            &mut lv_hits,
            None,
            &mut pause,
            &mut FoldCounts::default(),
            &mut part::PartOut::default(),
            &[],
        );
        let skipped = super::super::x_diag_lv::test_skips() - before;
        assert!(skipped > 0, "case {case}: no walk skipped");
        assert_eq!(lv_hits.iter().map(key).collect::<Vec<_>>(), serial_keys);
        assert_eq!(
            hash_state(&lv_hash),
            hash_state(&serial_hash),
            "case {case}"
        );
        for threads in [1usize, 2, 3, 7] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            let (state, keys, max_level, skipped) = pool.install(|| {
                let mut hash = new_lv_hash();
                let mut hits = Vec::new();
                let before = super::super::x_diag_lv::test_skips();
                seed_stage(
                    &x,
                    threads,
                    StageHashes::one(&mut hash),
                    &mut hits,
                    None,
                    false,
                    None,
                );
                (
                    hash_state(&hash),
                    hits.iter().map(key).collect::<Vec<_>>(),
                    hash.max_level.clone(),
                    super::super::x_diag_lv::test_skips() - before,
                )
            });
            let at = format!("case {case} threads {threads}");
            assert!(skipped > 0, "{at}: no walk skipped");
            assert_eq!(keys, serial_keys, "{at}");
            assert_eq!(state, hash_state(&serial_hash), "{at}");
            assert_eq!(max_level, lv_hash.max_level, "{at}");
        }
        // LOSAT_X_PAIRPARFOLD (`x_pair_seed_part.rs`): the fold split into 2, 3, 7, 8 and 16
        // partitions on 1..8 threads, on tables with and without level bounds, for two
        // chunks in a row on one scratch (the second with the hash offset moved on), in both
        // forms of LOSAT_X_BNSEEDLISTS's stage (the scratch passing its strip buffers from one
        // form to the other): the hits and the table of the serial fold.
        let x2 = Inputs {
            diag_offset: diag_offset + s_len as isize + 16,
            ..x
        };
        for levels in [false, true] {
            let new_table = || {
                let mut h = new_hash();
                if levels {
                    h.x_lv_start();
                }
                h
            };
            let mut expected_hash = new_table();
            let mut expected = Vec::new();
            for (chunk, xc) in [&x, &x2].into_iter().enumerate() {
                expected_hash.offset = xc.diag_offset as i32;
                let mut hits = Vec::new();
                fold::<false, true, false>(
                    xc,
                    &seeds,
                    &mut expected_hash,
                    &mut hits,
                    None,
                    &mut pause,
                    &mut FoldCounts::default(),
                    &mut part::PartOut::default(),
                    &[],
                );
                expected.push((
                    hits.iter().map(key).collect::<Vec<_>>(),
                    hash_state(&expected_hash),
                    expected_hash.max_level.clone(),
                ));
                assert!(chunk == 0 || !hits.is_empty());
            }
            for (threads, parts) in [
                (1usize, 2usize),
                (2, 2),
                (3, 3),
                (3, 7),
                (4, 4),
                (5, 16),
                (7, 7),
                (8, 8),
                (8, 16),
            ] {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .unwrap();
                pool.install(|| {
                    let mut scratch = part::PartScratch::default();
                    // EXPERIMENT (LOSAT_X_SEEDPIECE): the lists' stage also in pieces of 1
                    // seed, a few and hundreds (the kernels stop inside words' runs and
                    // restart at many offsets), on the same scratch
                    for (lists, pieces) in [
                        (false, 0usize),
                        (true, 0),
                        (true, 1),
                        (true, 2 + (case + threads) % 9),
                        (true, 200 + 31 * parts),
                    ] {
                        scratch.x_pieces = Some(pieces);
                        let mut hash = new_table();
                        for (chunk, xc) in [&x, &x2].into_iter().enumerate() {
                            let at = format!(
                                "case {case} threads {threads} parts {parts} levels {levels} lists {lists} pieces {pieces} chunk {chunk}"
                            );
                            hash.offset = xc.diag_offset as i32;
                            let mut hits = Vec::new();
                            let stats = seed_stage_of(
                                xc,
                                threads,
                                StageHashes::one(&mut hash),
                                &mut hits,
                                None,
                                false,
                                Some(part::FoldPart {
                                    scratch: &mut scratch,
                                    parts,
                                    latest: None,
                                    helpers: None,
                                }),
                                lists,
                            );
                            assert_eq!(stats.counts.seeds, seeds.len() as u64, "{at}");
                            let (keys, state, max_level) = &expected[chunk];
                            assert_eq!(
                                &hits.iter().map(key).collect::<Vec<_>>(),
                                keys,
                                "{at}"
                            );
                            assert_eq!(&hash_state(&hash), state, "{at}");
                            assert_eq!(&hash.max_level, max_level, "{at}");
                        }
                    }
                });
            }
        }
    }
}

/// Random scan ranges (NCBI's `seq_ranges`, right end exclusive) from `at` to the subject's end:
/// most 30-2,029 letters long, one in ten 1-20 letters (shorter than most words: the walk skips
/// them), with gaps of 1-120 letters, the last perhaps at the subject's end.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn random_ranges(rng: &mut Lcg, mut at: usize, s_len: usize, ranges: &mut Vec<(i32, i32)>) {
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
}

/// The scan ranges of a subject of `s_len` letters in three layouts, with whether each is
/// masked: the whole subject; random ranges; ranges stored out of order (600-699 before 100-199,
/// then short ones at 3-17, 250 and 900-919) before random ranges, whose walk steps back. (Also
/// for the stages from a point of `na` and `disc`.)
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) fn range_layouts(seed: u64, s_len: usize) -> [(Vec<(i32, i32)>, bool); 3] {
    let mut rng = Lcg(seed);
    let mut random = Vec::new();
    let at = rng.below(30) as usize;
    random_ranges(&mut rng, at, s_len, &mut random);
    let mut out_of_order = vec![(600, 700), (100, 200), (3, 18), (250, 251), (900, 920)];
    random_ranges(&mut rng, 1000, s_len, &mut out_of_order);
    [
        (vec![(0, s_len as i32)], false),
        (random, true),
        (out_of_order, true),
    ]
}

/// The scan ranges of a subject of `s_len` letters whose second half is stored before the first
/// (masked): the scan steps back below runs of hits that ended (`diag_spec.rs`, item 5).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) fn halves_out_of_order(s_len: usize) -> (Vec<(i32, i32)>, bool) {
    let half = (s_len / 2) as i32;
    (vec![(half, s_len as i32), (0, half - 100)], true)
}

/// The walk's scan ranges by ordinal (`scan_subject_kmers_with_offsets` from
/// `first_scan_range`): each one's first grid point and the last point a word may start at.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) fn walk_ranges(
    seq_ranges: &[(i32, i32)],
    s_len: usize,
    word_length: usize,
    lut_word_length: usize,
    masked: bool,
) -> Vec<(usize, usize)> {
    let first = first_scan_range(seq_ranges, s_len, word_length, lut_word_length, masked);
    let mut ranges = Vec::new();
    scan_subject_kmers_with_offsets(seq_ranges, word_length, lut_word_length, first, |s, e| {
        ranges.push((s, e))
    });
    ranges
}

/// The checks at which the tests stop a walk of the ranges `walk` (by step `step`) in segments of
/// `seg` grid points (`x_bnunits::SplitAt::at`): every one when there are at most 24, else the
/// first two, the last and nine at random (from `seed`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) fn stop_checks(
    walk: &[(usize, usize)],
    step: usize,
    seg: usize,
    seed: u64,
) -> Vec<usize> {
    let checks: usize = walk
        .iter()
        .map(|&(s, e)| ((e - s) / step + 1).div_ceil(seg))
        .sum();
    let mut points: Vec<usize> = if checks <= 24 {
        (0..checks).collect()
    } else {
        let mut rng = Lcg(seed);
        let mut v = vec![0, 1, checks - 1];
        v.extend((0..9).map(|_| rng.below(checks as u64) as usize));
        v
    };
    points.sort_unstable();
    points.dedup();
    points
}

// EXPERIMENT (LOSAT_X_BNUNITS): `plan_strips` from a point cuts the walk from that point
// (`ScanPoint::clip` by the ranges' ordinals) into strips of at most `per` grid points, `per` set
// from the grid points that remain, each range part cut from where it starts; from `START` every
// range is kept from its start (the plan of the whole chunk). Points: `START`, each range's first,
// second, middle and last grid points, a point past a range's end (that range scans nothing) and
// a range past the last one (an empty plan); unmasked and masked subjects, ranges out of order.
// A plan that clipped by offsets instead of ordinals would drop the ranges stored after the
// point's range that start below the point (100-199 after 600-699); one that kept the ranges
// before the point would cover them twice.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn plan_from_a_point_cuts_the_rest_of_the_walk() {
    let mut rng = Lcg(0x91A4_5EED);
    let s_len = 30_000usize;
    let layouts = range_layouts(rng.next(), s_len);
    let mut clipped = 0usize;
    for (word_length, lut_word_length) in [(28usize, 12usize), (11, 11), (16, 8), (11, 8)] {
        let step = word_length - lut_word_length + 1;
        for (li, (seq_ranges, masked)) in layouts.iter().enumerate() {
            let walk = walk_ranges(seq_ranges, s_len, word_length, lut_word_length, *masked);
            assert!(walk.iter().all(|&(s, e)| s <= e));
            let mut points = vec![
                ScanPoint::START,
                ScanPoint {
                    range: walk.len(),
                    s: 0,
                },
            ];
            for (range, &(s, e)) in walk.iter().enumerate() {
                let last = s + (e - s) / step * step;
                let mid = s + (e - s) / step / 2 * step;
                for s in [s, s + step, mid, last, last + step] {
                    points.push(ScanPoint { range, s });
                }
            }
            for target in [1usize, 8, 37, 200] {
                for &p in &points {
                    let at = format!("word {word_length}/{lut_word_length} layout {li} target {target} from {p:?}");
                    let jobs: Vec<_> = plan_strips(
                        seq_ranges,
                        s_len,
                        word_length,
                        lut_word_length,
                        step,
                        *masked,
                        target,
                        p,
                    )
                    .iter()
                    .map(|j| (j.start, j.end, j.s_range))
                    .collect();
                    let parts: Vec<(usize, usize)> = walk
                        .iter()
                        .enumerate()
                        .filter_map(|(r, &(s, e))| p.clip(r, s, e).map(|f| (f, e)))
                        .collect();
                    if p == ScanPoint::START {
                        assert_eq!(parts, walk, "{at}");
                    } else if parts.len() < walk.len() {
                        clipped += 1;
                    }
                    let total: usize = parts.iter().map(|&(f, e)| (e - f) / step + 1).sum();
                    let per = total.div_ceil(target).max(512);
                    let mut want = Vec::new();
                    for &(f, e) in &parts {
                        let n = (e - f) / step + 1;
                        let mut k = 0;
                        while k < n {
                            let k2 = (k + per).min(n);
                            let end = if k2 == n { e } else { f + (k2 - 1) * step };
                            want.push((f + k * step, end, e + lut_word_length));
                            k = k2;
                        }
                    }
                    assert_eq!(jobs, want, "{at}");
                    // Stage D2c: the count `has_helpers` tests, never more strips than a plan
                    // for as many or more has, and one strip exactly where every plan has one.
                    let left = ScanLeft::of(
                        seq_ranges,
                        s_len,
                        word_length,
                        lut_word_length,
                        step,
                        *masked,
                        p,
                    );
                    assert_eq!((left.ranges, left.points), (parts.len(), total), "{at}");
                    assert!(jobs.len() >= left.strips().min(target), "{at}");
                    assert!(left.strips() > 1 || jobs.len() <= 1, "{at}");
                }
            }
        }
    }
    assert!(clipped > 0);
}

// Stage D2c: a stage takes at most as many helpers as its scan has strips less one, and none for a
// scan of one strip or of none, whatever threads are idle (stage D2b took `threads - 1` for any
// scan). Without a count (LOSAT_X_BNUNITS=0) every scan has its helpers, and is not walked.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_stage_takes_no_more_helpers_than_it_has_strips_to_share() {
    use crate::utils::threading::{XHelpers, XIdle};
    let idle = XIdle::new(8);
    let _busy = idle.busy();
    for (ranges, points, taken) in [
        (0, 0, 0),
        (1, 1, 0),
        (1, 512, 0),
        (1, 513, 1),
        (2, 2, 1),
        (1, 512 * 3, 2),
        (1, 512 * 100, 3),
        (100, 100, 3),
    ] {
        let helpers = XHelpers::new(&idle);
        let runs = has_helpers(Some(&helpers), 4, || ScanLeft { ranges, points });
        assert_eq!(runs, taken > 0, "{ranges} ranges, {points} points");
        assert_eq!(idle.idle(), 7 - taken, "{ranges} ranges, {points} points");
        assert_eq!(helpers.wanted(), !runs);
    }
    assert_eq!(idle.idle(), 7);
    assert!(has_helpers(None, 4, || panic!("walked without a count")));
}

// EXPERIMENT (LOSAT_X_BNUNITS): the stage from a point where the reference scan stopped
// (`Inputs::from`), on the table and hits the reference scan left before that point (the scan's
// pairs up to the stop folded serially, as `seed_stage_on_strips_equals_one_scan` shows the
// reference kernel folds them), leaves the table (every cell), its level bounds and the hits
// (element by element, in order) of the reference scan of the whole chunk, and counts the seeds
// after the point. On a table searched without the one-thread history (`begin_spec`), where a stage
// brings no chain back, the chunk's end hands over the words and counts it hands over after the
// reference scan. Points: every check of a walk in segments of 64 grid points (sampled when
// there are many: the first two, the last and nine at random) and of one in segments of 16,384
// (a stop before a range); unmasked and masked subjects, ranges out of order (their walk steps
// back); tables with chains (lookup width 12) and with CSR heads (LOSAT_X_BNCSR, widths 8-11),
// with and without level bounds; through `run` on 2 and 4 threads (its partitions) and
// `seed_stage_of` on 1 thread and partitioned (with and without LOSAT_X_BNSEEDLISTS's lists, in
// pieces of LOSAT_X_SEEDPIECE). A plan that started a stage one grid point after the point would
// lose the point's words (fewer seeds, other hits); one that kept the ranges before the point
// would fold their seeds twice (more seeds, another table).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn stage_from_a_stop_point_completes_the_reference_scan() {
    use super::super::x_bnunits::SplitAt;
    let mut rng = Lcg(0xB4_0715_5EED);
    let mut tables = [0usize; 2];
    let mut stops = 0usize;
    let mut buckets = [0usize; 4];
    let configs: [(usize, usize); 6] = [(28, 12), (11, 11), (16, 11), (12, 10), (16, 8), (24, 12)];
    for (case, &(word_length, lut_word_length)) in configs.iter().enumerate() {
        let scan_step = word_length - lut_word_length + 1;
        let q_len = 3000 + rng.below(3000) as usize;
        let mut query = random_dna(&mut rng, q_len);
        // (copies 512 letters apart: their diagonals on one place of the subject share a bucket)
        let motif = random_dna(&mut rng, 60);
        for at in (100..q_len - 60).step_by(DIAGHASH_NUM_BUCKETS) {
            query[at..at + 60].copy_from_slice(&motif);
        }
        let minus = reverse_complement(&query);
        // (the last packed byte holds two letters past the subject's `s_len`, and the query's
        // letters 500 to 599 end there)
        let mut subject = subject_of_query(&mut rng, &query, &minus, 30_000);
        subject.extend_from_slice(&query[500..600]);
        subject.drain(..subject.len() % COMPRESSION_RATIO);
        let packed_end = subject.len();
        let s_len = packed_end - 2;
        let packed = encode_subject_ncbi2na_packed(&subject);
        let ctx_seqs = [
            encode_iupac_to_blastna(&query),
            encode_iupac_to_blastna(&minus),
        ];
        let offsets = vec![0i32, q_len as i32 + 1];
        let masks = vec![Vec::new(), Vec::new()];
        let concat_len = 2 * q_len + 1;
        let concat_sentinels =
            build_query_blastna_buffer(&[query.as_slice()][..], &offsets, concat_len);
        let concat = concat_sentinels[1..concat_len + 1].to_vec();
        let ctx_refs: Vec<&[u8]> = ctx_seqs.iter().map(Vec::as_slice).collect();
        let lookup = build_two_stage_lookup(
            &ctx_refs,
            &offsets,
            word_length,
            lut_word_length,
            &masks,
            None,
            0,
            2 * q_len,
            false,
        );
        tables[usize::from(lookup.x_mb_csr().is_some())] += 1;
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
        let score_matrix = build_blastna_matrix(1, -2);
        let nucl_score_table = build_nucl_score_table(1, -2);
        let mut layouts = range_layouts(rng.next(), s_len).to_vec();
        // a stored mask's last range may end past the sequence, inside its last packed byte: the
        // random ranges, then one of 41 words whose last ends with the packed letters
        let left = packed_end - word_length - 40 * scan_step;
        let mut past = layouts[1].0.clone();
        past.retain(|&(_, right)| (right as usize) < left);
        past.push((left as i32, packed_end as i32));
        layouts.push((past, true));
        layouts.push(halves_out_of_order(s_len));
        // One scratch for the stages with and without the history, as the batch's free list gives it.
        let mut scratch = part::PartScratch::default();
        for ((li, (seq_ranges, masked)), history) in layouts
            .iter()
            .enumerate()
            .flat_map(|layout| [(layout, true), (layout, false)])
        {
            let masked = *masked;
            let levels = (case + li) % 2 == 1;
            let diag_offset = 37 + rng.below(1000) as isize;
            // (without the history the extensions are counted, which only LOSAT_TIMING does)
            let timing = (!history).then(BlastnTiming::new);
            let x = Inputs {
                two_stage: &lookup,
                search_seq_packed: &packed,
                s_len,
                subject_seq_ranges: seq_ranges,
                subject_masked: masked,
                scan_step,
                query_context_index: &index,
                query_contexts: &contexts,
                query_batches: TableBatches::one(),
                encoded_query_concat_blastna: &concat,
                encoded_query_concat_blastna_with_sentinels: &concat_sentinels,
                cutoff_scores: &[22, 22],
                x_dropoff_scores: &[16, 16],
                reduced_cutoff_scores: &[18, 18],
                score_matrix: &score_matrix,
                nucl_score_table: &nucl_score_table,
                exact_ungapped: word_length < 11,
                diag_offset,
                diag_hash_window: diag_hash_insert_window(0, 0, word_length),
                use_array_indexing: false,
                window_size: 0,
                scan_range: 0,
                small_na_word: false,
                diagnostics: false,
                helpers: None,
                one_subject_owner: true,
                s_id: "",
                ranges_can_step_back: false,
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
                    Err(copy_hash(hash).test_end_chunk(s_len))
                }
            };
            let kind = select_mb_scan_kind(lut_word_length, scan_step, masked);
            let fold_serial = |seeds: &[Seed], hash: &mut DiagHashTable, hits: &mut Vec<_>| {
                let fold = if history {
                    fold::<false, true, false>
                } else {
                    fold::<false, false, false>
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
            // the reference: one scan of the chunk, its pairs folded serially
            let mut seeds = Vec::new();
            scan_subject_kmers_with_ranges(
                &packed,
                s_len,
                word_length,
                lut_word_length,
                scan_step,
                seq_ranges,
                masked,
                kind,
                (),
                |kmer_start, s_range, kmer| {
                    lookup.for_each_hit(kmer, |q_off_1| {
                        seed_of_pair(&x, q_off_1 as usize - 1, kmer_start, s_range, &mut seeds);
                    });
                },
            );
            assert_eq!(
                seeds
                    .iter()
                    .any(|seed| seed.s as usize + word_length > s_len),
                li == 3,
                "case {case} layout {li}: a word that ends past the sequence"
            );
            let mut reference = new_hash();
            let mut reference_hits = Vec::new();
            fold_serial(&seeds, &mut reference, &mut reference_hits);
            assert!(
                reference_hits.len() > 3,
                "case {case} layout {li}: {} hits",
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
            let walk = walk_ranges(seq_ranges, s_len, word_length, lut_word_length, masked);
            for seg in [64usize, 1 << 14] {
                for j in stop_checks(&walk, scan_step, seg, rng.next()) {
                    // the reference scan stopped at check `j`: its pairs before the stop
                    let mut prefix = Vec::new();
                    let stop = scan_subject_kmers_with_ranges(
                        &packed,
                        s_len,
                        word_length,
                        lut_word_length,
                        scan_step,
                        seq_ranges,
                        masked,
                        kind,
                        SplitAt {
                            seg,
                            at: j,
                            from: ScanPoint::START,
                            checks: 0,
                        },
                        |kmer_start, s_range, kmer| {
                            lookup.for_each_hit(kmer, |q_off_1| {
                                seed_of_pair(
                                    &x,
                                    q_off_1 as usize - 1,
                                    kmer_start,
                                    s_range,
                                    &mut prefix,
                                );
                            });
                        },
                    );
                    let p = stop.expect("a check below the walk's count stops it");
                    stops += 1;
                    let mut prefix_hash = new_hash();
                    let mut prefix_hits = Vec::new();
                    fold_serial(&prefix, &mut prefix_hash, &mut prefix_hits);
                    let xp = Inputs { from: p, ..x };
                    let rest = (seeds.len() - prefix.len()) as u64;
                    let at = format!(
                        "case {case} word {word_length}/{lut_word_length} layout {li} history {history} levels {levels} seg {seg} check {j} from {p:?}"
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
                        let mut hash = copy_hash(&prefix_hash);
                        let mut hits = prefix_hits.clone();
                        let (mut arr_levels, mut arr_lens) = (Vec::new(), Vec::new());
                        let ran = pool.install(|| {
                            run(
                                &xp,
                                StageHashes::one(&mut hash),
                                DiagArray {
                                    levels: &mut arr_levels,
                                    lens: &mut arr_lens,
                                    length: 0,
                                    mask: 0,
                                    size: 0,
                                },
                                &mut hits,
                                FoldScratch {
                                    own: &mut part::PartScratch::default(),
                                    pool: None,
                                },
                                &mut DiagLatest::default(),
                            )
                            .is_some()
                        });
                        assert!(ran, "{at} threads {threads}");
                        check(&hash, &hits, &format!("run threads {threads}"));
                    }
                    for (threads, parts, lists, pieces) in [
                        (1usize, 0usize, false, 0usize),
                        (2, 2, false, 0),
                        (3, 7, true, 0),
                        (3, 5, true, 3),
                    ] {
                        let pool = rayon::ThreadPoolBuilder::new()
                            .num_threads(threads)
                            .build()
                            .unwrap();
                        let mut hash = copy_hash(&prefix_hash);
                        let mut hits = prefix_hits.clone();
                        scratch.x_pieces = Some(pieces);
                        let stats = pool.install(|| {
                            seed_stage_of(
                                &xp,
                                threads,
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
                            "threads {threads} parts {parts} lists {lists} pieces {pieces}"
                        );
                        assert_eq!(stats.counts.seeds, rest, "{at} {what}: seeds");
                        hash.note_scan();
                        check(&hash, &hits, &what);
                    }
                }
            }
        }
    }
    assert!(
        tables[0] > 0 && tables[1] > 0,
        "chains / CSR heads {tables:?}"
    );
    assert!(stops > 100, "{stops} stops");
    // (cells that share a bucket, runs that ended, reaches, and a scan that steps back below a run)
    assert!(
        buckets.iter().all(|&n| n > 0),
        "without the history: {buckets:?} buckets"
    );
}
