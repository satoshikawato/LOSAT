#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use super::super::tests::x_refusing;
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

// No NCBI counterpart: a test's view of a record's entries: the address and length of each block.
pub(super) fn x_spans<const BLOCK: usize>(record: &XRecord<BLOCK>) -> Vec<(usize, usize)> {
    record
        .blocks()
        .map(|block| (block.as_ptr() as usize, block.len()))
        .collect()
}

type XCarrySpans = (Vec<Vec<(usize, usize)>>, Vec<Vec<(usize, usize)>>);

thread_local! {
    // No NCBI counterpart: a test's view, on the thread that builds the blocks, of where the
    // records of an overflowing capped batch were written when it carries them
    // (`x_record_capped_batch`, `.0`) and where the next block's batch 0 reads them
    // (`x_pass1_close_block`, `.1`), as `x_spans` of each, so that a test can pin that a carry
    // moves no entry.
    pub(super) static X_CARRY_SPANS: std::cell::RefCell<XCarrySpans> =
        const { std::cell::RefCell::new((Vec::new(), Vec::new())) };

    // No NCBI counterpart: a test's sum of the words `x_offset_words` counted on its thread (one
    // part runs Pass 1 on the calling thread), so that a test can pin which batches Pass 1 counts.
    pub(super) static X_OFFSET_WORDS_COUNTED: std::cell::Cell<usize> =
        const { std::cell::Cell::new(0) };

    // No NCBI counterpart: a test's number of collectors that claim a capped batch's parts in turn
    // on the calling thread (0: the pool claims them), so that a test can give the records of a
    // carry interleaved runs, which one thread claiming every part in order never does.
    static X_CUT_TURNS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

// No NCBI counterpart: claims a capped batch's `parts` in turn with `X_CUT_TURNS` collectors, on
// this thread, and returns the parts left for the pool (`x_record_capped_batch`): none then, all
// of them where no test asked for turns.
pub(super) fn x_claim_in_turns<C>(
    parts: usize,
    init: &impl Fn() -> C,
    claim: &impl Fn(&mut C, usize),
) -> usize {
    let turns = X_CUT_TURNS.with(std::cell::Cell::get);
    if turns <= 1 {
        return parts;
    }
    let mut collectors: Vec<C> = (0..turns).map(|_| init()).collect();
    for part in 0..parts {
        claim(&mut collectors[part % turns], part);
    }
    0
}

impl<const BLOCK: usize> XBlockCarry<BLOCK> {
    fn recorded_appends(&self) -> usize {
        self.records.iter().map(|record| record.targets.len()).sum()
    }

    // No NCBI counterpart: a test's view of where the carried entries lie (the address and
    // length of every block of every carried record), to pin that the next block reads them where
    // they were written.
    fn record_blocks(&self) -> Vec<Vec<(usize, usize)>> {
        self.records
            .iter()
            .map(|record| x_spans(&record.targets))
            .collect()
    }

    // No NCBI counterpart: a test's view of the order of the carried runs: for each carried record,
    // the places of its runs among the carry's items (the order of the next block's slots).
    fn record_run_places(&self) -> Vec<Vec<usize>> {
        let mut places = vec![Vec::new(); self.records.len()];
        for (at, item) in self.items.iter().enumerate() {
            if let XCarryItem::Recorded { record, .. } = item {
                places[*record].push(at);
            }
        }
        places
    }
}

// No NCBI counterpart: counts the cells `XWords` gives, without writing them (the walk that the
// unit tests compare `x_offset_words` with).
struct XCountSink(usize);

impl XSink for XCountSink {
    #[inline(always)]
    fn one(&mut self, _index: u32) {
        self.0 += 1;
    }

    #[inline(always)]
    fn many(&mut self, _partial: u32, last: &[u32]) {
        self.0 += last.len();
    }

    #[inline(always)]
    fn many_coded(&mut self, _partial: u32, _scale: u32, codes: &[u8]) {
        self.0 += codes.len();
    }
}

// No NCBI counterpart: one block of `batch_locs` by the two steps the search runs, Pass 1
// (`x_pass1_close_block`) and its finish (`x_finish_block_one_wave`, `x_finish_block_waves`), with
// the vectors taken and made between them. `x_bp_compressed_block_finish` does the same for a block
// whose hits are not lent; this helper has no lent hits, so the debt is all of them. The search's
// entries fix what a test sets here: small record blocks (`BLOCK`) and counting chunks (`CHUNK`),
// `k_most` and `max_appends` (`None`: the search's). Returns the outcome, the batches in the block,
// the largest batch so far and the carry; `None` for a word size without a compressed alphabet or a
// matrix without compressed scores.
#[allow(clippy::too_many_arguments)]
fn x_buckets_block_with<S: CompressedScores, const BLOCK: usize, const CHUNK: usize>(
    scores: S,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
    prev_max_batch_words: usize,
    carry_in: Option<XBlockCarry<BLOCK>>,
    fill: XRecordFill<'_>,
    k_most: Option<usize>,
    max_appends: Option<usize>,
) -> Option<(XFlatBuild, usize, usize, Option<XBlockCarry<BLOCK>>)> {
    let header = XHeader::new(word_size)?;
    let matrix = scores.score_matrix(header.alphabet)?;
    let info = CompressedNeighborInfo::new(&matrix, header.alphabet);
    let words = XWords::new(&header, scaled_threshold, &matrix, &info);
    let max_appends = max_appends.unwrap_or_else(|| x_max_appends(header.backbone_size));
    let parts = fill.parts.max(1);
    let wave_letters = x_wave_letters(&header, X_WAVE_CELLS);
    let waves = header.alphabet.div_ceil(wave_letters);
    let wave0 = x_bucket_wave(0, wave_letters, &header);
    let pass1 = if waves == 1 {
        x_pass1_close_block::<BLOCK, CHUNK, false>
    } else {
        x_pass1_close_block::<BLOCK, CHUNK, true>
    };
    let res = pass1(
        &words,
        word_size,
        query,
        batch_locs,
        &wave0.letters,
        wave0.buckets,
        k_most.unwrap_or_else(|| x_waved_cut(&header)),
        prev_max_batch_words,
        carry_in,
        max_appends,
        parts,
        fill.extra,
        fill.segments,
    );

    let (starts, hits, pv) = fill.spare.map_or_else(Default::default, |spare| {
        spare.take(fill.segments.map(|pool| &pool.dead))
    });
    let starts = x_sized_on::<S, _>(starts, header.backbone_size + 1, false);
    let one_wave_table = waves == 1 && res.stop.is_none();
    let (hits, pv) = if one_wave_table {
        (
            x_room_on(hits, res.total_appends, fill.pooled || fill.spare.is_some()),
            x_zeroed_on(pv, (header.backbone_size >> PV_ARRAY_BTS) + 1),
        )
    } else {
        (Ok(hits), Ok(pv))
    };
    let (Ok(starts), Ok(hits), Ok(pv)) = (starts, hits, pv) else {
        return Some((XFlatBuild::OutOfMemory, 0, prev_max_batch_words, None));
    };
    let hits_debt = XHitsDebt::new(res.total_appends * std::mem::size_of::<i32>());
    let fill = XRecordFill {
        extra: None,
        hits_debt: (waves == 1).then_some(&hits_debt),
        ..fill
    };
    let (built, accepted, max_batch, carry) = if waves == 1 {
        x_finish_block_one_wave::<S, BLOCK>(&header, res, fill, parts, starts, hits, pv)
    } else {
        x_finish_block_waves::<BLOCK, CHUNK>(
            &header,
            &words,
            word_size,
            query,
            res,
            fill,
            parts,
            max_appends,
            wave_letters,
            waves,
            starts,
            hits,
            pv,
        )
    };
    Some((built?, accepted, max_batch, carry))
}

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
            "{name}: expected >=2 blocks with k_most={k_most}, counts={batch_counts:?}, \
             got {want_blocks:?}"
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
                                None,
                            )
                        })
                        .expect("block build");
                    let table = match built {
                        XFlatBuild::Table(t) => t,
                        XFlatBuild::TooLarge => panic!("{name}: unexpected TooLarge"),
                        XFlatBuild::OutOfMemory => panic!("{name}: unexpected OutOfMemory"),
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

// No NCBI counterpart: builds `batch_locs` block by block (`x_buckets_block_with` under `k_most`)
// on a pool of `threads` with `parts` parts, every block on one pool thread (`X_CARRY_SPANS` is
// per thread), and checks that each block's table equals a fresh `x_buckets_with` build of its
// batches and that a carry moves no entry: the carry holds the overflowing batch's records in the
// blocks they were written to, and the next block's batch 0 reads them there. Returns the places
// of the runs of each carried record of each carry (`XBlockCarry::record_run_places`). `parts > 1`
// needs `threads > 1`: with one thread `with_search_pool` makes no pool, and the gang's scope of
// `parts` would build the blocks on the global pool, where this thread's `X_CARRY_SPANS` and
// `X_CUT_TURNS` are not seen.
#[allow(clippy::too_many_arguments)]
fn blocks_reading_carried_records_in_place(
    name: &str,
    matrix: ScoringMatrix,
    word_size: usize,
    threshold: i32,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
    k_most: usize,
    threads: usize,
    parts: usize,
    turns: usize,
) -> Vec<Vec<Vec<usize>>> {
    assert!(
        parts == 1 || threads > 1,
        "{name}: {parts} parts need a pool (threads > 1)"
    );
    let mut carried_runs = Vec::new();
    crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
        pool.install(|| {
            X_CUT_TURNS.with(|t| t.set(turns));
            let mut next_batch = 0usize;
            let mut max_batch = 0usize;
            let mut carry: Option<XBlockCarry<16>> = None;
            let mut written: Vec<Vec<(usize, usize)>> = Vec::new();
            while next_batch < batch_locs.len() {
                X_CARRY_SPANS.with(|spans| *spans.borrow_mut() = Default::default());
                let fill = XRecordFill {
                    parts,
                    ..XRecordFill::default()
                };
                let (built, accepted, next_max, next_carry) = x_buckets_block_with::<_, 16, 8>(
                    matrix,
                    word_size,
                    threshold,
                    query,
                    &batch_locs[next_batch..],
                    max_batch,
                    carry.take(),
                    fill,
                    Some(k_most),
                    None,
                )
                .expect("block build");
                let what = format!("{name} t={threads} parts={parts} batch {next_batch}");
                let (out, read) =
                    X_CARRY_SPANS.with(|spans| std::mem::take(&mut *spans.borrow_mut()));
                assert_eq!(
                    read, written,
                    "{what}: carried records read where they were written"
                );
                if let Some(c) = &next_carry {
                    assert_eq!(c.record_blocks(), out, "{what}: carried records as written");
                    carried_runs.push(c.record_run_places());
                } else {
                    assert!(out.is_empty(), "{what}: records carried without a carry");
                }
                written = out;
                let table = match built {
                    XFlatBuild::Table(t) => t,
                    XFlatBuild::TooLarge => panic!("{what}: unexpected TooLarge"),
                    XFlatBuild::OutOfMemory => panic!("{what}: unexpected OutOfMemory"),
                };
                let range = next_batch..next_batch + accepted;
                let slice_locs: Vec<(i32, i32)> = batch_locs[range]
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
                flat_table_eq(&table, &fresh, &what);
                next_batch += accepted;
                max_batch = next_max;
                carry = next_carry;
            }
            X_CUT_TURNS.with(|t| t.set(0));
            assert!(carry.is_none(), "{name}: leftover carry at end");
        });
        Ok(())
    })
    .expect("pool");
    carried_runs
}

// No NCBI counterpart: memory only (RG-X 3a R5, F1 T1). A block cut inside a capped batch carries
// that batch's worker records whole: the next block reads every carried entry in the block it was
// written to (no copy, split or move), at one part and at four, with one wave (word size 5) and
// with waves (6), and each block's table equals a fresh build of its batches.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn a_block_cut_carries_its_records_without_moving_an_entry() {
    for (name, word_size, matrix, threshold, batch_lens, seed) in [
        (
            "word5-b62",
            5usize,
            ScoringMatrix::Blosum62,
            1500i32,
            &[0usize, 120, 140, 0, 160, 110, 150, 90, 130][..],
            0x1234_5678_9abc_def0u64,
        ),
        (
            "word6-b45",
            6usize,
            ScoringMatrix::Blosum45,
            1500i32,
            &[100usize, 140, 120, 130, 110, 150][..],
            0x4567_89ab_cdef_0123u64,
        ),
    ] {
        let (query, locs, batch_ends) = make_query_and_batches(seed, batch_lens);
        let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
        let total: usize = batch_words(matrix, word_size, threshold, &query, &batch_locs)
            .iter()
            .sum();
        for threads in [1usize, 4] {
            let carried = blocks_reading_carried_records_in_place(
                name,
                matrix,
                word_size,
                threshold,
                &query,
                &batch_locs,
                (total / 4).max(1),
                threads,
                threads,
                0,
            );
            assert!(
                carried.iter().any(|records| !records.is_empty()),
                "{name} t={threads}: no carried record ({carried:?})"
            );
        }
    }
}

// No NCBI counterpart: memory only (RG-X 3a R5, F1 T2). Two collectors claim the parts of a capped
// batch in turn (`X_CUT_TURNS`, on the building thread of a pool of two), so the records a cut
// carries hold interleaved runs (one parts {0, 2, ..}, the other {1, 3, ..}); the next block gives
// each run its own slot in the items' order, so each block's table equals a fresh build of its
// batches (runs read in another order, or one slot per record, put hits in other places).
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn a_carried_record_of_several_runs_keeps_their_slots() {
    let (query, locs, batch_ends) = make_query_and_batches(
        0x5678_9abc_def0_1234,
        &[160usize, 150, 170, 140, 160, 150, 170],
    );
    let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
    let (matrix, word_size, threshold) = (ScoringMatrix::Blosum62, 5usize, 1500i32);
    let total: usize = batch_words(matrix, word_size, threshold, &query, &batch_locs)
        .iter()
        .sum();
    // A carry where another record's run lies between two runs of one record.
    let interleaved = |places: &Vec<Vec<usize>>| {
        places.iter().any(|own| {
            own.len() >= 2
                && places
                    .iter()
                    .flatten()
                    .any(|&at| at > own[0] && at < own[own.len() - 1] && !own.contains(&at))
        })
    };
    let mut seen = 0usize;
    for divisor in [3usize, 4, 5, 7] {
        let carried = blocks_reading_carried_records_in_place(
            "several-runs",
            matrix,
            word_size,
            threshold,
            &query,
            &batch_locs,
            (total / divisor).max(1),
            2,
            6,
            2,
        );
        seen += carried.iter().filter(|places| interleaved(places)).count();
    }
    assert!(seen > 0, "no carry of interleaved runs");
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
                .expect("block build")
                .expect("no refusal");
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
                spare.give(flat, None);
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

// No NCBI counterpart: line RG item X 3a-nits (N3). A block's Pass 1 pays for each fresh record page
// it writes with one page of the hits lent (`XDeadHits`) at every place it records: the carried
// batch, batch 0, Case A, Case B, and the close (`x_pass1_close_block`). Two blocks on 2 threads at
// word size 5: batches of about 0.8, 0.25, 0.25 and 1.0 times `k_most` words, so that the first block
// takes batch 0, batch 1 in Case A, batch 2 in Case B and carries batch 3, whose rest the second
// block records first; each of them makes more than two payments' worth of entries
// (`X_PAY_ENTRIES`). Each Pass 1 runs with a lend of its own and no kept record (every entry it
// writes is fresh): the lent pages paid by both are those of the entries of the two tables
// (`ceil(4 H / page)`; the carried ones written by the first Pass 1), and at most one more per
// payment. A place that records with no lender pays none of its payments.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu"))]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn block_pass1_pays_a_lent_page_per_fresh_record_page_wherever_it_records() {
    let (word_size, threshold) = (5usize, 1100i32);
    let header = XHeader::new(word_size).expect("header");
    let k_most = COMPRESSED_HITS_PER_BACKBONE_CELL * (header.backbone_size - 1);
    // Letters per batch for shares 0.8, 0.25, 0.25 and 1.0 of `k_most` (about 4,732 words a letter
    // with this seed); the asserts below check the shape they give.
    let lens = [513usize, 160, 160, 641];
    let (query, locs, batch_ends) = make_query_and_batches(0x3a0b_1787_5eed_0003, &lens);
    let words = batch_words(
        Blosum62Compressed,
        word_size,
        threshold,
        &query,
        &x_split_locations_by_batch(&locs, &batch_ends),
    );
    let room = |accepted: &[usize]| {
        let block: usize = accepted.iter().sum();
        (k_most + accepted.iter().copied().max().unwrap_or(0)).saturating_sub(block)
    };
    assert!(
        words[0] <= k_most && words[0] + words[1] > k_most,
        "{words:?}: batch 1 in Case A"
    );
    assert!(
        words[2] <= room(&words[..2]),
        "{words:?}: batch 2 fits in Case B"
    );
    assert!(
        words[3] > room(&words[..3]),
        "{words:?}: batch 3 is carried"
    );
    assert!(
        words.iter().all(|&batch| batch > 2 * X_PAY_ENTRIES),
        "{words:?}: each batch makes a payment on one of the 2 threads at least"
    );
    let page = rustix::param::page_size();
    let lent = vec![1i32; (40 << 20) / std::mem::size_of::<i32>()];
    let segments = XSegmentPool::default();
    let args = || XFlatArgs {
        mode: XLkpFlat::On,
        segments: Some(&segments),
        ..XFlatArgs::default()
    };
    let (mut paid, mut entries, mut payers) = (0usize, 0usize, 0usize);
    let mut shapes = Vec::new();
    crate::utils::threading::with_search_pool(2, "blastp", |pool| {
        let (mut next_batch, mut max_batch_words) = (0usize, 0usize);
        let mut carry: Option<XBlockCarry> = None;
        while next_batch < batch_ends.len() {
            let slice_start = if next_batch == 0 {
                0i32
            } else {
                batch_ends[next_batch - 1]
            };
            let rebased_locs: Vec<(i32, i32)> = locs
                .iter()
                .filter(|&&(l, _)| l >= slice_start)
                .map(|&(l, r)| (l - slice_start, r - slice_start))
                .collect();
            let rebased_ends: Vec<i32> = batch_ends[next_batch..]
                .iter()
                .map(|&e| e - slice_start)
                .collect();
            let rebased_query = &query[slice_start as usize..];
            // No kept record: every entry this Pass 1 writes is fresh.
            drop(segments.take_all());
            segments.dead.lend(&lent);
            let before = segments.dead.pages.load(Ordering::Relaxed);
            let pass1 = x_bp_compressed_block_pass1(
                ScoringMatrix::Blosum62,
                word_size,
                threshold,
                rebased_query,
                &rebased_locs,
                &rebased_ends,
                max_batch_words,
                carry.take(),
                pool,
                args(),
            )
            .expect("pass 1");
            let after = segments.dead.pages.load(Ordering::Relaxed);
            let _ = segments.dead.close(lent.as_ptr() as usize);
            assert!(after > 0, "block {}: lent pages left", shapes.len());
            paid += before - after;
            payers += pass1.res.workers.len();
            shapes.push((
                pass1.res.accepted_batches,
                pass1.res.carry.is_some(),
                pass1.res.total_appends,
                before - after,
            ));
            let built = x_bp_compressed_block_finish(pass1, rebased_query, pool, args())
                .expect("block build")
                .expect("no refusal");
            let XCompressedLookup::Flat(flat) = built.table else {
                panic!("expected a flat table");
            };
            entries += flat.hits.len();
            next_batch += built.accepted_batches;
            max_batch_words = built.max_batch_words;
            carry = built.carry;
            if let Some(carry) = carry.as_mut() {
                carry.rebase(batch_ends[next_batch - 1] - slice_start);
            }
        }
        Ok(())
    })
    .expect("pool");
    let least = (entries * std::mem::size_of::<i32>()).div_ceil(page);
    let most = least + entries / X_PAY_ENTRIES + payers;
    assert_eq!(
        shapes
            .iter()
            .map(|shape| (shape.0, shape.1))
            .collect::<Vec<_>>(),
        [(3, true), (1, false)],
        "the blocks: batches taken, carry"
    );
    assert!(
        (least..=most).contains(&paid),
        "{paid} lent pages paid for {entries} entries written ({least}..={most}); \
         blocks (batches, carry, appends, paid): {shapes:?}"
    );
}

// No NCBI counterpart: memory only (RG-X 3a R5, F3 T5). `x_room_on` writes no hit: a vector with
// room is kept (the same buffer, emptied), one short of room is replaced by one of `n` entries or,
// with slack, `n + n / 4`; in the tests its room holds -1, so a slot that the one-wave partition
// skips fails the table equality of the block tests (a reused buffer's old values or zeros could
// match the fresh build's).
#[test]
fn hits_room_is_kept_or_made_without_writing_a_hit() {
    let poisoned = |room: &mut Vec<i32>| {
        room.is_empty()
            && room
                .spare_capacity_mut()
                .iter()
                // SAFETY: `x_room_on` wrote -1 over the whole room in the tests.
                .all(|slot| unsafe { slot.assume_init() } == -1)
    };
    let mut kept = Vec::with_capacity(1000);
    kept.extend_from_slice(&[5; 600]);
    let at = kept.as_ptr();
    let mut room = x_room_on(kept, 900, true).expect("room");
    assert_eq!(room.as_ptr(), at, "a vector with room is kept");
    assert!(room.capacity() >= 1000 && poisoned(&mut room));
    let mut grown = x_room_on(vec![5; 10], 1000, true).expect("room");
    assert!(grown.capacity() >= 1250 && poisoned(&mut grown));
    let mut exact = x_room_on(Vec::new(), 1000, false).expect("room");
    assert!(exact.capacity() >= 1000 && poisoned(&mut exact));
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

// No NCBI counterpart: seven batches of one segment each over NCBIstdaa without S (17) and T (18),
// whose word-size-6 Wave-0 words (BLOSUM62, threshold 1600) are few beside all waves' words
// (`waved_cut_counts_all_waves_where_wave0_records_fit`).
fn no_s_t_batches() -> (Vec<u8>, Vec<Vec<(i32, i32)>>) {
    const NO_S_T: [u8; 18] = [
        1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 19, 20, 22,
    ];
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
    (query, batch_locs)
}

// No NCBI counterpart: line RG-X 85 (a block's Pass 1 in one gang, batch 0's pass with the
// contexts' Karlin blocks; Phase 2 in one-latch passes). Block builds in 2, 3 and 4 parts on a pool
// of 4 threads give the blocks, the running largest batch and the tables that one part gives (each
// table also that of a fresh build of its batches, `build_blocks_in_parts`), Pass 1's batch 0 and
// batch loop and Phase 2 alike, at word size 5 (Phase 2 in one wave) and 6 (in waves); each
// block's extra tasks run once where no record is carried in (batch 0's pass takes them), at most
// once where one is, and never in one part (the build's caller runs them).
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn block_builds_in_parts_give_the_one_part_tables_and_run_each_extra_once() {
    let mut inputs = Vec::new();
    for (name, matrix, threshold, batch_lens, seed) in [
        (
            "word5-b62",
            ScoringMatrix::Blosum62,
            1500i32,
            &[0usize, 120, 140, 0, 160, 110, 150, 90, 130][..],
            0x1234_5678_9abc_def0u64,
        ),
        (
            "word5-b45",
            ScoringMatrix::Blosum45,
            1400i32,
            &[110usize, 130, 100, 120, 0, 140, 115][..],
            0x2345_6789_abcd_ef01u64,
        ),
    ] {
        let (query, locs, batch_ends) = make_query_and_batches(seed, batch_lens);
        let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
        let total: usize = batch_words(matrix, 5, threshold, &query, &batch_locs)
            .iter()
            .sum();
        inputs.push((
            name,
            5usize,
            matrix,
            threshold,
            query,
            batch_locs,
            (total / 4).max(1),
        ));
    }
    let (query, batch_locs) = no_s_t_batches();
    let wave0: usize = wave0_words(ScoringMatrix::Blosum62, 6, 1600, &query, &batch_locs)
        .iter()
        .sum();
    inputs.push((
        "word6-noST",
        6,
        ScoringMatrix::Blosum62,
        1600,
        query,
        batch_locs,
        wave0.max(1),
    ));
    for (name, word_size, matrix, threshold, query, batch_locs, k_most) in &inputs {
        let build = |parts: usize| {
            build_blocks_in_parts(
                name,
                *matrix,
                *word_size,
                *threshold,
                query,
                batch_locs,
                Some(*k_most),
                4,
                parts,
                5,
            )
        };
        let one = build(1);
        assert!(one.len() >= 2, "{name}: {} blocks", one.len());
        for parts in [2, 3, 4] {
            let got = build(parts);
            assert_eq!(got.len(), one.len(), "{name}, {parts} parts: blocks");
            for (block, (got, one)) in got.iter().zip(&one).enumerate() {
                let what = format!("{name}, {parts} parts vs 1, block {block}");
                assert_eq!((&got.0, got.1), (&one.0, one.1), "{what}: batches, largest");
                flat_table_eq(&got.2, &one.2, &what);
            }
        }
    }
}

// No NCBI counterpart: extra tasks that count how often each one ran (a block's Karlin blocks,
// `XRecordFill::extra`).
struct XCountedTasks(Vec<AtomicUsize>);

impl XExtraTasks for XCountedTasks {
    fn count(&self) -> usize {
        self.0.len()
    }

    fn run(&self, index: usize) {
        self.0[index].fetch_add(1, Ordering::Relaxed);
    }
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
    threads: usize,
) -> Vec<(std::ops::Range<usize>, usize, XFlatCompressedLookup)> {
    build_blocks_in_parts(
        name, matrix, word_size, threshold, query, batch_locs, k_most, threads, threads, 0,
    )
}

// No NCBI counterpart: `build_blocks` on a pool of `threads` in `parts` parts, each block with
// `extras` extra tasks (`XRecordFill::extra`), checking that each block's extra tasks ran once
// where no record was carried in (at more than one part), at most once where one was, never at one
// part.
#[allow(clippy::too_many_arguments)]
fn build_blocks_in_parts(
    name: &str,
    matrix: ScoringMatrix,
    word_size: usize,
    threshold: i32,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
    k_most: Option<usize>,
    threads: usize,
    parts: usize,
    extras: usize,
) -> Vec<(std::ops::Range<usize>, usize, XFlatCompressedLookup)> {
    let mut out = Vec::new();
    let mut next_batch = 0usize;
    let mut max_batch = 0usize;
    let mut carry: Option<XBlockCarry<16>> = None;
    crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
        while next_batch < batch_locs.len() {
            let tasks = XCountedTasks((0..extras).map(|_| AtomicUsize::new(0)).collect());
            let fill = XRecordFill {
                parts,
                extra: (extras > 0).then_some(&tasks as &dyn XExtraTasks),
                ..XRecordFill::default()
            };
            let carried_in = carry.is_some();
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
                        None,
                    )
                })
                .expect("block build");
            let XFlatBuild::Table(table) = built else {
                panic!("{name}: unexpected TooLarge");
            };
            for (index, runs) in tasks.0.iter().enumerate() {
                let runs = runs.load(Ordering::Relaxed);
                let want = if parts <= 1 {
                    0..=0
                } else if carried_in {
                    0..=1
                } else {
                    1..=1
                };
                assert!(
                    want.contains(&runs),
                    "{name} parts={parts} batch {next_batch}: extra task {index} ran {runs} times"
                );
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
                &format!("{name} t={threads} parts={parts} block={range:?}"),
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
// words pass it, at 1 and 3 threads, and record the largest batch of all waves.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn waved_cut_counts_all_waves_where_wave0_records_fit() {
    let (name, word_size, matrix, threshold) =
        ("word6-noST", 6usize, ScoringMatrix::Blosum62, 1600);
    let (query, batch_locs) = no_s_t_batches();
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
        let got = build_blocks(
            name,
            matrix,
            word_size,
            threshold,
            &query,
            &batch_locs,
            Some(k_most),
            threads,
        );
        let blocks: Vec<_> = got.iter().map(|(range, _, _)| range.clone()).collect();
        let most: Vec<_> = got.iter().map(|&(_, most, _)| most).collect();
        assert_eq!(blocks, want, "{name} t={threads}: blocks");
        assert_eq!(most, want_max, "{name} t={threads}: largest batch");
    }
}

// No NCBI counterpart: review R3 finding 1. A batch's words decide only whether a later batch fits
// (batch 0 and a Case A batch are taken whatever their words, an empty batch with none), and
// `x_finish_block_waves` takes the largest batch from the finished waves, so Pass 1 counts the
// words of all waves (`x_offset_words`) only in the batches before the window's last non-empty
// one. Under a `k_most` that holds every batch (one block, Case A throughout) the build gives the
// blocks and the largest batch that a count of every batch gives (`expected_block_ranges`,
// `running_max_batch` on all waves' words), at 1 and 3 threads, and its count on this thread (one
// part) is the words of all waves of the batches before the last non-empty one: four batches, the
// same with an empty batch after them, and batch 0 with an empty batch after it (no count). It
// fails where Pass 1 counts the last non-empty batch too (the sum grows by its words; batch 0 in
// the third window), where Case A counts no batch (the sum loses batches 1 and 2), and where the
// largest batch is Pass 1's alone (the last batch, the largest of all waves, then counts only its
// records).
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn pass1_counts_later_waves_only_before_the_windows_last_batch() {
    let (word_size, matrix, threshold) = (6usize, ScoringMatrix::Blosum62, 1600);
    let windows: [(&str, &[usize]); 3] = [
        ("four", &[110, 120, 130, 220]),
        ("four-then-empty", &[110, 120, 130, 220, 0]),
        ("one-then-empty", &[220, 0]),
    ];
    for (name, lens) in windows {
        let (query, locs, batch_ends) = make_query_and_batches(0x5a5a_1234_9876_0f0f, lens);
        let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
        let all = batch_words(matrix, word_size, threshold, &query, &batch_locs);
        let wave0 = wave0_words(matrix, word_size, threshold, &query, &batch_locs);
        let last = batch_locs
            .iter()
            .rposition(|locs| !locs.is_empty())
            .expect("a non-empty batch");
        let later = |batch: usize| all[batch] - wave0[batch];
        assert!(
            later(last) > 0 && all[..last].iter().all(|&words| words < all[last]),
            "{name}: the last non-empty batch has later words and the most words (all={all:?}, \
             wave0={wave0:?})"
        );
        if last > 1 {
            assert!(
                later(1) + later(2) > 0,
                "{name}: Case A batches have later words"
            );
        }
        let k_most: usize = all.iter().sum();
        let want = expected_block_ranges(&all, k_most);
        assert_eq!(want, vec![0..lens.len()], "{name}: one block");
        let want_most = running_max_batch(&all, &want);
        let want_counted: usize = all[..last].iter().sum();

        X_OFFSET_WORDS_COUNTED.with(|counted| counted.set(0));
        let fill = XRecordFill {
            parts: 1,
            ..XRecordFill::default()
        };
        let (built, accepted, most, carry) = x_buckets_block_with::<_, 16, 8>(
            matrix,
            word_size,
            threshold,
            &query,
            &batch_locs,
            0,
            None,
            fill,
            Some(k_most),
            None,
        )
        .expect("block build");
        let counted = X_OFFSET_WORDS_COUNTED.with(std::cell::Cell::get);
        assert!(
            matches!(built, XFlatBuild::Table(_)) && carry.is_none(),
            "{name}: one table, no carry"
        );
        assert_eq!(accepted, lens.len(), "{name}: every batch in the block");
        assert_eq!(vec![most], want_most, "{name}: largest batch of all waves");
        assert_eq!(counted, want_counted, "{name}: words of all waves counted");

        for threads in [1usize, 3] {
            let got = build_blocks(
                name,
                matrix,
                word_size,
                threshold,
                &query,
                &batch_locs,
                Some(k_most),
                threads,
            );
            let blocks: Vec<_> = got.iter().map(|(range, _, _)| range.clone()).collect();
            let most: Vec<_> = got.iter().map(|&(_, most, _)| most).collect();
            assert_eq!(blocks, want, "{name} t={threads}: blocks");
            assert_eq!(most, want_most, "{name} t={threads}: largest batch");
        }
    }
}

// No NCBI counterpart: the count of an offset's words of all waves by halves (`x_offset_words`,
// `XWords::words_from`) is the number of cells that the walk over every last letter gives
// (`for_each_word_from` over all waves' letters, `XCountSink`), for every offset of random and
// low-complexity queries at word sizes 5 to 7 and thresholds that make no neighbour (0: the word
// alone), many and few, and nearly every word (1 at word size 5: a left half that needs less than
// the right half's least sum), and words with both their own cell and neighbours: a letter whose
// row has a score above its own compressed letter's (`row_max` above the diagonal) keeps a word
// below a threshold that its neighbours reach (every matrix and word size, the letters that have
// such a row, at thresholds just above the word's own score and at its rows' maxima). It fails
// where the count drops the word's own cell, takes `low` one off, sums the right halves' counts
// the wrong way, gets the sign of a left half's need wrong or indexes a need below `low` without
// clamping it.
#[test]
fn offset_words_are_the_walks_cells_over_every_letter() {
    // NCBIstdaa A, L, Q, P, S, W, C: the low-complexity queries' runs.
    const FEW: [u8; 7] = [1, 11, 15, 14, 17, 20, 3];
    let cases: [(usize, ScoringMatrix, &[i32], usize); 5] = [
        (5, ScoringMatrix::Blosum62, &[0, 1, 1100, 1600, 2100], 30),
        (6, ScoringMatrix::Blosum62, &[0, 1100, 1600, 2100], 60),
        (6, ScoringMatrix::Blosum45, &[1300, 1600], 40),
        (7, ScoringMatrix::Blosum62, &[1100, 1600, 2100], 40),
        (7, ScoringMatrix::Pam30, &[1200, 2025], 40),
    ];
    let mut rng = XorShift(0x3c6e_f372_fe94_f82b);
    let mut scratch = XWordsScratch::default();
    // Offsets with the word's own cell (below the threshold), without it (the word reaches the
    // threshold), with more than 100 cells, and with their own cell and neighbours.
    let mut seen = [0usize; 4];
    for (word_size, matrix, thresholds, length) in cases {
        let header = XHeader::new(word_size).expect("header");
        let scores = matrix.score_matrix(header.alphabet).expect("matrix");
        let info = CompressedNeighborInfo::new(&scores, header.alphabet);
        let letters = 0..header.alphabet as u32;
        let random: Vec<u8> = (0..length)
            .map(|_| LETTERS[rng.below(LETTERS.len())])
            .collect();
        let mut low = Vec::with_capacity(length + 6);
        while low.len() < length {
            let letter = FEW[rng.below(FEW.len())];
            low.extend(std::iter::repeat_n(letter, 1 + rng.below(6)));
        }
        for &threshold in thresholds {
            let words = XWords::new(&header, threshold, &scores, &info);
            for query in [&random, &low] {
                for offset in 0..=query.len() - word_size {
                    let word = &query[offset..offset + word_size];
                    let start = words
                        .word_start(word, offset as i32)
                        .expect("letters inside the alphabet");
                    let mut walk = XCountSink(0);
                    words.for_each_word_from(&start, word, &letters, &mut walk);
                    let got = x_offset_words(&words, &start, word, &mut scratch);
                    assert_eq!(
                        got, walk.0,
                        "{matrix:?} word {word_size} threshold {threshold} word {word:?}"
                    );
                    seen[usize::from(start.own == XWordStart::NO_CELL)] += 1;
                    seen[2] += usize::from(walk.0 > 100);
                }
            }
        }
    }
    let mut above = Vec::new();
    for matrix in ScoringMatrix::ALL {
        for word_size in 5..=7 {
            let header = XHeader::new(word_size).expect("header");
            // IDENTITY has no compressed matrix.
            let Some(scores) = matrix.score_matrix(header.alphabet) else {
                continue;
            };
            let info = CompressedNeighborInfo::new(&scores, header.alphabet);
            let own_score =
                |r: u8| scores[usize::from(r)][usize::from(header.compress_table[usize::from(r)])];
            let letters: Vec<u8> = (0..header.compress_table.len() as u8)
                .filter(|&r| {
                    usize::from(header.compress_table[usize::from(r)]) < header.alphabet
                        && info.row_max[usize::from(r)] > own_score(r)
                })
                .collect();
            if letters.is_empty() {
                continue;
            }
            above.push((matrix, word_size, letters.clone()));
            // Every other letter one whose row exceeds its own score.
            let query: Vec<u8> = (0..24)
                .map(|i| match i % 2 {
                    0 => letters[rng.below(letters.len())],
                    _ => LETTERS[rng.below(LETTERS.len())],
                })
                .collect();
            for word in query.windows(word_size) {
                let own: i32 = word.iter().map(|&r| own_score(r)).sum();
                let most: i32 = word.iter().map(|&r| info.row_max[usize::from(r)]).sum();
                for threshold in [own + 1, most] {
                    if threshold <= 0 {
                        continue;
                    }
                    let words = XWords::new(&header, threshold, &scores, &info);
                    let start = words
                        .word_start(word, 0)
                        .expect("letters inside the alphabet");
                    let mut walk = XCountSink(0);
                    words.for_each_word_from(&start, word, &(0..header.alphabet as u32), &mut walk);
                    let got = x_offset_words(&words, &start, word, &mut scratch);
                    assert_eq!(
                        got, walk.0,
                        "{matrix:?} word {word_size} threshold {threshold} word {word:?}"
                    );
                    seen[3] += usize::from(start.own != XWordStart::NO_CELL && walk.0 > 1);
                }
            }
        }
    }
    assert!(
        seen.iter().all(|&n| n > 20),
        "cases seen {seen:?}; letters above their own score {above:?}"
    );
}

// No NCBI counterpart: review R3 finding 1, the `TooLarge` path. With `max_appends` at the
// window's Wave 0 records, Pass 1 takes every batch (one block, Case A throughout) and the second
// wave passes it in `x_finish_block_waves` (`TooLarge`). The largest batch is still that of all
// waves (the last non-empty batch, the largest), at 1 and 3 threads, for the windows of the test
// above. It fails where the `TooLarge` return takes Pass 1's largest batch, which lacks the last
// non-empty batch's later waves (Pass 1 counts them only before it), or where finish drops the
// word starts before the stop (no count).
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn later_waves_too_large_keeps_the_largest_batch_of_all_waves() {
    let (word_size, matrix, threshold) = (6usize, ScoringMatrix::Blosum62, 1600);
    let windows: [(&str, &[usize]); 3] = [
        ("four", &[110, 120, 130, 220]),
        ("four-then-empty", &[110, 120, 130, 220, 0]),
        ("one-then-empty", &[220, 0]),
    ];
    for (name, lens) in windows {
        let (query, locs, batch_ends) = make_query_and_batches(0x5a5a_1234_9876_0f0f, lens);
        let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
        let all = batch_words(matrix, word_size, threshold, &query, &batch_locs);
        let wave0 = wave0_words(matrix, word_size, threshold, &query, &batch_locs);
        let last = batch_locs
            .iter()
            .rposition(|locs| !locs.is_empty())
            .expect("a non-empty batch");
        assert!(
            wave0[last] < all[last] && all[..last].iter().all(|&words| words < all[last]),
            "{name}: the last non-empty batch has later words and the most words (all={all:?}, \
             wave0={wave0:?})"
        );
        let k_most: usize = all.iter().sum();
        let max_appends: usize = wave0.iter().sum();
        for threads in [1usize, 3] {
            let (built, accepted, most, carry) =
                crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
                    Ok(pool.install(|| {
                        x_buckets_block_with::<_, 16, 8>(
                            matrix,
                            word_size,
                            threshold,
                            &query,
                            &batch_locs,
                            0,
                            None,
                            XRecordFill {
                                parts: threads,
                                ..XRecordFill::default()
                            },
                            Some(k_most),
                            Some(max_appends),
                        )
                    }))
                })
                .expect("pool")
                .expect("block build");
            assert!(
                matches!(built, XFlatBuild::TooLarge) && carry.is_none(),
                "{name} t={threads}: TooLarge in the later waves, no carry"
            );
            assert_eq!(
                accepted,
                lens.len(),
                "{name} t={threads}: every batch in the block"
            );
            assert_eq!(
                most, all[last],
                "{name} t={threads}: largest batch of all waves"
            );
        }
    }
}

// No NCBI counterpart: each offset's words of all waves and its Wave 0 records, in the order of
// `x_for_each_offset` over `locs` (the order of one part's run).
fn offset_words_and_wave0(
    matrix: ScoringMatrix,
    word_size: usize,
    threshold: i32,
    query: &[u8],
    locs: &[(i32, i32)],
) -> Vec<(usize, usize)> {
    let header = XHeader::new(word_size).expect("header");
    let scores = matrix.score_matrix(header.alphabet).expect("matrix");
    let info = CompressedNeighborInfo::new(&scores, header.alphabet);
    let words = XWords::new(&header, threshold, &scores, &info);
    let wave0 = x_bucket_wave(0, x_wave_letters(&header, X_WAVE_CELLS), &header);
    let mut out = Vec::new();
    let _ = x_for_each_offset(word_size, query, locs, |_, word| {
        let mut all = XCountSink(0);
        words.for_each_word(word, &mut all);
        let mut first = XCountSink(0);
        words.for_each_word_in(word, &wave0.letters, &mut first);
        out.push((all.0, first.0));
        true
    });
    out
}

// No NCBI counterpart: the prefix sums of the offsets' words of all waves of `locs`, in the order
// of one part's run (`offset_words_and_wave0`).
fn offset_word_sums(
    matrix: ScoringMatrix,
    word_size: usize,
    threshold: i32,
    query: &[u8],
    locs: &[(i32, i32)],
) -> Vec<usize> {
    let mut sum = 0usize;
    offset_words_and_wave0(matrix, word_size, threshold, query, locs)
        .into_iter()
        .map(|(words, _)| {
            sum += words;
            sum
        })
        .collect()
}

// No NCBI counterpart: the blocks of `batch_locs` built one after another as the search does
// (`build_blocks` without its fresh builds): each block's batch range and the running largest
// batch after it.
fn cut_blocks(
    matrix: ScoringMatrix,
    word_size: usize,
    threshold: i32,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
    k_most: usize,
    threads: usize,
) -> Vec<(std::ops::Range<usize>, usize)> {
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
                        Some(k_most),
                        None,
                    )
                })
                .expect("block build");
            assert!(matches!(built, XFlatBuild::Table(_)), "unexpected TooLarge");
            out.push((next_batch..next_batch + accepted, next_max));
            next_batch += accepted;
            max_batch = next_max;
            carry = next_carry;
        }
        Ok(())
    })
    .expect("pool");
    assert!(carry.is_none(), "leftover carry at end");
    out
}

// No NCBI counterpart: R5 (C2), batch 0 and Case A count their words only until the cut is
// settled (`x_record_uncapped_runs`' `settle`), and the cut is the full count's: for windows of 7
// and 8 batches at word sizes 6 (T 1600) and 7 (T 1100), `k_most` at 8 values over its range and at
// batch 0's prefix sums of words P_j (the first five with P_j - 1 and P_j + 1, then every twelfth;
// not every P_j, for the test's time), at 1 and 3 threads, the blocks are `expected_block_ranges`'
// of all waves' words and the largest batch after each block is `running_max_batch`'s. It fails
// where the count stops at `k_most` rather than past it (at k_most = P_j the next batch is then
// Case A) and where batch 0's settle leaves out the largest batch before it (a later block's batch
// 0 above `k_most` and below that batch: the sweep holds such cases).
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn lazy_count_cut_is_the_full_count_cut() {
    let matrix = ScoringMatrix::Blosum62;
    let windows: [(&str, u64, usize, i32, &[usize]); 2] = [
        (
            "w6",
            0x2b7e_1516_28ae_d2a6,
            6,
            1600,
            &[90, 40, 70, 25, 60, 35, 50],
        ),
        (
            "w7",
            0x9e37_79b9_7f4a_7c15,
            7,
            1100,
            &[80, 30, 60, 45, 20, 70, 35, 55],
        ),
    ];
    let mut below_largest = 0usize;
    for (name, seed, word_size, threshold, lens) in windows {
        let (query, locs, batch_ends) = make_query_and_batches(seed, lens);
        let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
        let all = batch_words(matrix, word_size, threshold, &query, &batch_locs);
        let total: usize = all.iter().sum();
        let prefix = offset_word_sums(matrix, word_size, threshold, &query, &batch_locs[0]);
        assert_eq!(prefix.last(), Some(&all[0]), "{name}: batch 0's words");
        let mut sweep: Vec<usize> = (1..=8).map(|i| total * i / 8).collect();
        for (j, &sum) in prefix.iter().enumerate() {
            if j < 5 {
                sweep.extend([sum.saturating_sub(1), sum, sum + 1]);
            } else if j % 12 == 0 {
                sweep.push(sum);
            }
        }
        sweep.retain(|&k_most| k_most >= 1);
        sweep.sort_unstable();
        sweep.dedup();
        for k_most in sweep {
            let want = expected_block_ranges(&all, k_most);
            let want_most = running_max_batch(&all, &want);
            for (i, block) in want.iter().enumerate().skip(1) {
                let first = all[block.start];
                below_largest += usize::from(
                    first > k_most + 1 && first < want_most[i - 1] && block.start + 1 < all.len(),
                );
            }
            let want: Vec<_> = want.into_iter().zip(want_most).collect();
            for threads in [1usize, 3] {
                let got = cut_blocks(
                    matrix,
                    word_size,
                    threshold,
                    &query,
                    &batch_locs,
                    k_most,
                    threads,
                );
                assert_eq!(
                    got, want,
                    "{name} k_most={k_most} t={threads}: blocks and largest batches (all={all:?})"
                );
            }
        }
    }
    assert!(
        below_largest > 0,
        "a later block's batch 0 above k_most and below the largest batch before it"
    );
}

// No NCBI counterpart: R5 (C2), where the count stops. A window of two batches [big, small], one
// part, `k_most` = P_5 - 1 (P_j: batch 0's prefix sums of its offsets' words, in their order):
// batch 0 counts its first five offsets (the count reaches its settle `k_most + 1` = P_5 there) and
// batch 1, Case B, counts until its words pass its room `k_most` (Q_i, the first prefix sum that
// passes it, or all of its words). The count on this thread (`X_OFFSET_WORDS_COUNTED`; the finish
// counts none) is P_5 + Q_i, and the block and its largest batch are the full count's. It fails
// where the count never stops (the sum takes all of batch 0) and where it stops one offset late
// (`>` for `>=`).
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn lazy_count_stops_once_the_cut_is_settled() {
    let (word_size, matrix, threshold) = (6usize, ScoringMatrix::Blosum62, 1600);
    let (query, locs, batch_ends) = make_query_and_batches(0x6a09_e667_f3bc_c908, &[120, 40]);
    let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
    let all = batch_words(matrix, word_size, threshold, &query, &batch_locs);
    let p = offset_word_sums(matrix, word_size, threshold, &query, &batch_locs[0]);
    let q = offset_word_sums(matrix, word_size, threshold, &query, &batch_locs[1]);
    let k_most = p[4] - 1;
    assert!(p[5] < all[0], "batch 0 has words past its sixth offset");
    let q_i = q
        .iter()
        .copied()
        .find(|&sum| sum > k_most)
        .unwrap_or(all[1]);
    let want = expected_block_ranges(&all, k_most);
    let want_most = running_max_batch(&all, &want);

    X_OFFSET_WORDS_COUNTED.with(|counted| counted.set(0));
    let fill = XRecordFill {
        parts: 1,
        ..XRecordFill::default()
    };
    let (built, accepted, most, _carry) = x_buckets_block_with::<_, 16, 8>(
        matrix,
        word_size,
        threshold,
        &query,
        &batch_locs,
        0,
        None,
        fill,
        Some(k_most),
        None,
    )
    .expect("block build");
    let counted = X_OFFSET_WORDS_COUNTED.with(std::cell::Cell::get);
    assert!(matches!(built, XFlatBuild::Table(_)), "a table");
    assert_eq!(0..accepted, want[0], "the block");
    assert_eq!(most, want_most[0], "largest batch of all waves");
    assert_eq!(
        counted,
        p[4] + q_i,
        "words counted: batch 0's first five offsets and batch 1's up to its room"
    );
}

// No NCBI counterpart: R5 (C2), the largest batch where the build gives the reference builder's
// table (`TooLarge`) after a count that stopped once the cut was settled. (a) Batch 0's Wave 0
// records pass `max_appends` in Pass 1 (one part, `k_most` 1, `max_appends` half of them): the
// largest batch is the words of all waves of the offsets recorded up to the stop (the first
// offset whose records pass it included). (b) The later waves pass it in `x_finish_block_waves`:
// batch 0 the larger, its count stopped past `k_most` = batch 1's words; batch 1 (Case B) fits,
// with `max_appends` batch 0's Wave 0 records plus batch 1's words (Case B's budget is the smaller
// of its room and what `max_appends` leaves); the largest batch is batch 0's words of all waves, at
// 1 and 3 threads. It fails where either path keeps only the words counted before the stop.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn lazy_count_too_large_keeps_the_full_batch_words() {
    let (word_size, matrix, threshold) = (6usize, ScoringMatrix::Blosum62, 1600);
    // (a) Pass 1.
    let (query, locs, batch_ends) = make_query_and_batches(0xbb67_ae85_84ca_a73b, &[120, 40]);
    let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
    let all = batch_words(matrix, word_size, threshold, &query, &batch_locs);
    let wave0 = wave0_words(matrix, word_size, threshold, &query, &batch_locs);
    let max_appends = wave0[0] / 2;
    let (mut want, mut appends) = (0usize, 0usize);
    for (words, records) in
        offset_words_and_wave0(matrix, word_size, threshold, &query, &batch_locs[0])
    {
        want += words;
        appends += records;
        if appends > max_appends {
            break;
        }
    }
    // The count stops at its settle 2, by the second offset.
    let prefix = offset_word_sums(matrix, word_size, threshold, &query, &batch_locs[0]);
    assert!(
        prefix[1] >= 2 && prefix[1] < want && want < all[0],
        "(a) the stop is past the second offset and before the batch's end"
    );
    let fill = XRecordFill {
        parts: 1,
        ..XRecordFill::default()
    };
    let (built, accepted, most, carry) = x_buckets_block_with::<_, 16, 8>(
        matrix,
        word_size,
        threshold,
        &query,
        &batch_locs,
        0,
        None,
        fill,
        Some(1),
        Some(max_appends),
    )
    .expect("block build");
    assert!(
        matches!(built, XFlatBuild::TooLarge) && carry.is_none(),
        "(a) TooLarge in Pass 1, no carry"
    );
    assert_eq!(accepted, 1, "(a) batch 0");
    assert_eq!(most, want, "(a) words of all waves of the offsets recorded");

    // (b) The later waves.
    let (query, locs, batch_ends) = make_query_and_batches(0x3c6e_f372_a54f_f53a, &[150, 8]);
    let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
    let all = batch_words(matrix, word_size, threshold, &query, &batch_locs);
    let wave0 = wave0_words(matrix, word_size, threshold, &query, &batch_locs);
    let prefix = offset_word_sums(matrix, word_size, threshold, &query, &batch_locs[0]);
    let k_most = all[1];
    assert!(
        all[1] > 0 && wave0[0] < all[0] && prefix.iter().any(|&sum| sum > k_most && sum < all[0]),
        "(b) batch 1 has words, batch 0 later words and a count that stops before its end \
         (all={all:?}, wave0={wave0:?})"
    );
    let max_appends = wave0[0] + all[1];
    for threads in [1usize, 3] {
        let (built, accepted, most, carry) =
            crate::utils::threading::with_search_pool(threads, "blastp", |pool| {
                Ok(pool.install(|| {
                    x_buckets_block_with::<_, 16, 8>(
                        matrix,
                        word_size,
                        threshold,
                        &query,
                        &batch_locs,
                        0,
                        None,
                        XRecordFill {
                            parts: threads,
                            ..XRecordFill::default()
                        },
                        Some(k_most),
                        Some(max_appends),
                    )
                }))
            })
            .expect("pool")
            .expect("block build");
        assert!(
            matches!(built, XFlatBuild::TooLarge) && carry.is_none(),
            "(b) t={threads}: TooLarge in the later waves, no carry"
        );
        assert_eq!(accepted, 2, "(b) t={threads}: both batches in the block");
        assert_eq!(
            most, all[0],
            "(b) t={threads}: batch 0's words of all waves"
        );
    }
}

// No NCBI counterpart: pins the take of a Pass 1 worker record (3a R5, take path). A record made
// on a kept first block asks for no advice (`x_no_huge_pages`: a `madvise` that takes the
// process's `mmap_lock` for writing, so it waits out the page return of the give that Pass 1
// starts beside); a record made on a new block asks for it once, with `seg_pool` unlocked, so that
// no other worker's take waits with it.
#[test]
fn a_worker_record_takes_a_kept_block_with_no_advice_and_maps_a_new_one_unlocked() {
    use std::cell::Cell;
    use std::rc::Rc;
    const B: usize = 64;
    let seg_pool: Rc<Mutex<Vec<XFirst>>> =
        Rc::new(Mutex::new(vec![XRecord::<B>::new(B).into_first()]));
    let asked = Rc::new(Cell::new(0usize));
    let asked_locked = Rc::new(Cell::new(0usize));
    X_ADVICE_HOOK.set(Some(Box::new({
        let (seg_pool, asked, asked_locked) =
            (seg_pool.clone(), asked.clone(), asked_locked.clone());
        move || {
            asked.set(asked.get() + 1);
            if seg_pool.try_lock().is_err() {
                asked_locked.set(asked_locked.get() + 1);
            }
        }
    })));
    let on_kept = x_new_worker_record::<B>(&seg_pool, B);
    let after_kept = asked.get();
    let pool_empty = seg_pool.lock().unwrap().is_empty();
    let on_new = x_new_worker_record::<B>(&seg_pool, B);
    X_ADVICE_HOOK.set(None);
    assert!(pool_empty, "the kept block was taken");
    assert_eq!(after_kept, 0, "a kept first block is taken with no advice");
    assert_eq!(
        (asked.get(), asked_locked.get()),
        (1, 0),
        "a new first block is advised once, with seg_pool unlocked"
    );
    drop((on_kept, on_new));
}

// No NCBI counterpart: item X-wasmcell of line RG-X (3a merge). Builds the blocks of `batch_locs`
// under `k_most` as the search does, on a pool of `parts` threads, with the starts' room from a
// spare made on this thread and each block's table given back to it (the search gives a searched
// block's vectors back, `x_bp_lookup_spare`). From block `refused_from` on, the allocator refuses
// the flat builders' allocations of at least `limit` bytes (`X_TEST_REFUSED_BYTES`; one part when
// `refused_from > 0`: the pool's one thread is this closure's). Each block's table is checked
// against `want` (its batches and table); returns the blocks built, the block that ended out of
// memory, and whether a block handed a carry on. A block never ends `TooLarge`.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[allow(clippy::too_many_arguments)]
fn x_block_chain_refused(
    what: &str,
    matrix: ScoringMatrix,
    word_size: usize,
    threshold: i32,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
    k_most: usize,
    parts: usize,
    refused_from: usize,
    limit: usize,
    want: &[(std::ops::Range<usize>, usize, XFlatCompressedLookup)],
) -> (usize, Option<usize>, bool) {
    assert!(
        parts == 1 || refused_from == 0,
        "{what}: per-block limits need one part"
    );
    let header = XHeader::new(word_size).expect("word size");
    let spare = XFlatSpare(Mutex::new((
        Vec::with_capacity(header.backbone_size + 1),
        Vec::new(),
        Vec::new(),
    )));
    let from_start = if refused_from == 0 { limit } else { usize::MAX };
    x_refusing(from_start, false, parts, || {
        let (mut next_batch, mut max_batch, mut built) = (0usize, 0usize, 0usize);
        let (mut carry, mut carried): (Option<XBlockCarry<16>>, bool) = (None, false);
        while next_batch < batch_locs.len() {
            if built == refused_from {
                X_TEST_REFUSED_BYTES.set(limit);
            }
            let fill = XRecordFill {
                parts,
                spare: Some(&spare),
                ..XRecordFill::default()
            };
            let (outcome, accepted, next_max, next_carry) = x_buckets_block_with::<_, 16, 8>(
                matrix,
                word_size,
                threshold,
                query,
                &batch_locs[next_batch..],
                max_batch,
                carry.take(),
                fill,
                Some(k_most),
                None,
            )
            .expect("word size");
            let mut table = match outcome {
                XFlatBuild::Table(table) => table,
                XFlatBuild::OutOfMemory => return (built, Some(built), carried),
                XFlatBuild::TooLarge => panic!("{what}: block {built} too large"),
            };
            let (range, _, fresh) = &want[built];
            assert_eq!(
                next_batch..next_batch + accepted,
                *range,
                "{what}: block {built}"
            );
            flat_table_eq(&table, fresh, &format!("{what}: block {built}"));
            *spare.0.lock().unwrap_or_else(PoisonError::into_inner) = (
                std::mem::take(&mut table.starts),
                std::mem::take(&mut table.hits),
                std::mem::take(&mut table.pv),
            );
            carried |= next_carry.is_some();
            (next_batch, max_batch, carry) = (next_batch + accepted, next_max, next_carry);
            built += 1;
        }
        (built, None, carried)
    })
}

// No NCBI counterpart: item X-wasmcell of line RG-X (3a merge). Where the allocator refuses an
// allocation of the in-build block chain (`x_buckets_block_with`: Pass 1's records and word
// starts, batch 0 and Case A, Case B that fits and that overflows, the carry into the next block,
// its finish in one wave at word size 5 and in waves at 6; its hits and PV), the block ends
// `OutOfMemory`: no panic, never `TooLarge`, and the blocks before it are the blocks and tables of
// the chain without a refusal. At each limit from 4 bytes to 64 MiB, from block 0 (at 1 and 3
// parts) and from blocks 1 and 2 (one part: their refusals meet a carry in and the recycled spare),
// the chain ends out of memory or is the whole chain; at 4 bytes from block 0, out of memory there;
// with no limit the whole chain, with a carry. Some refusal ends a later block.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_allocation_ends_the_block_chain_out_of_memory() {
    let cases = [
        (
            "word5-b62",
            5usize,
            1500i32,
            &[0usize, 120, 140, 0, 160, 110, 150, 90, 130][..],
            0x1234_5678_9abc_def0u64,
        ),
        (
            "word6-b62",
            6usize,
            1600i32,
            &[130usize, 0, 150, 140, 120, 160, 110][..],
            0x3456_789a_bcde_f012u64,
        ),
    ];
    let matrix = ScoringMatrix::Blosum62;
    let mut later_refused = 0usize;
    for (name, word_size, threshold, batch_lens, seed) in cases {
        let (query, locs, batch_ends) = make_query_and_batches(seed, batch_lens);
        let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
        let total: usize = batch_words(matrix, word_size, threshold, &query, &batch_locs)
            .iter()
            .sum();
        let k_most = (total / 4).max(1);
        let want = build_blocks(
            name,
            matrix,
            word_size,
            threshold,
            &query,
            &batch_locs,
            Some(k_most),
            1,
        );
        assert!(want.len() >= 2, "{name}: blocks {}", want.len());
        for (parts, refused_from) in [(1, 0), (3, 0), (1, 1), (1, 2)] {
            for limit in (1..=13).map(|k| 1usize << (2 * k)).chain([usize::MAX]) {
                let what = format!(
                    "{name}, {parts} parts, refused from block {refused_from} at {limit} bytes"
                );
                let (built, refused_at, carried) = x_block_chain_refused(
                    &what,
                    matrix,
                    word_size,
                    threshold,
                    &query,
                    &batch_locs,
                    k_most,
                    parts,
                    refused_from,
                    limit,
                    &want,
                );
                match refused_at {
                    None => assert_eq!(built, want.len(), "{what}"),
                    Some(at) => {
                        assert_ne!(limit, usize::MAX, "{what}: out of memory");
                        assert!(at >= refused_from, "{what}: out of memory at block {at}");
                        later_refused += usize::from(at > 0);
                    }
                }
                if limit == 4 && refused_from == 0 {
                    assert_eq!(refused_at, Some(0), "{what}");
                }
                if limit == usize::MAX {
                    assert!(carried, "{what}: no carry");
                }
            }
        }
    }
    assert!(later_refused > 0, "no refusal ended a later block");
}

// No NCBI counterpart: item X-wasmcell of line RG-X (3a merge). The block builder's (one part)
// outcome where the allocator refuses its allocations of at least `limit` bytes and builds as
// with an allocator other than 64-bit glibc's (`X_TEST_UNMAPPED`): out of memory, and one byte
// above it `want`, so that the refused allocation is of exactly `limit` bytes and every other one
// of the build is smaller (made infallible, that allocation leaves the table).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_block_refused_at(
    what: &str,
    limit: usize,
    want: &XFlatCompressedLookup,
    build: &(dyn Fn() -> XFlatBuild + Sync),
) {
    for (limit, refused) in [(limit, true), (limit + 1, false)] {
        let what = format!("{what}, limit {limit}");
        match (x_refusing(limit, true, 1, build), refused) {
            (XFlatBuild::OutOfMemory, true) => {}
            (XFlatBuild::Table(built), false) => flat_table_eq(&built, want, &what),
            (XFlatBuild::Table(_), true) => panic!("{what}: a table"),
            (XFlatBuild::OutOfMemory, false) => panic!("{what}: out of memory"),
            (XFlatBuild::TooLarge, _) => panic!("{what}: too large"),
        }
    }
}

// No NCBI counterpart: the query of the growth tests: one batch of `len` letters, or two of `len`
// (`two`), and the fresh table of all its letters (`x_buckets_with`, blocks of 64 entries).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_growth_block(
    word_size: usize,
    threshold: i32,
    len: usize,
    two: bool,
) -> (Vec<u8>, Vec<Vec<(i32, i32)>>, XFlatCompressedLookup) {
    let lens = if two { vec![len, len] } else { vec![len] };
    let (query, locs, batch_ends) = make_query_and_batches(0x5bd1_e995_7f4a_7c15, &lens);
    let batch_locs = x_split_locations_by_batch(&locs, &batch_ends);
    let want = unwrap_bucket_flat(
        x_buckets_with::<_, 64, 8>(
            ScoringMatrix::Blosum62,
            word_size,
            threshold,
            &query,
            &locs,
            XRecordFill::default(),
            None,
        ),
        "fresh",
    );
    (query, batch_locs, want)
}

// No NCBI counterpart: one block of all of `batch_locs` (under `k_most`, or no limit to its
// words), one part, its vectors from `spare`.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_one_block(
    word_size: usize,
    threshold: i32,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
    spare: &XFlatSpare,
    k_most: Option<usize>,
) -> XFlatBuild {
    let fill = XRecordFill {
        parts: 1,
        spare: Some(spare),
        ..XRecordFill::default()
    };
    let (built, accepted, _, carry) = x_buckets_block_with::<_, 64, 8>(
        ScoringMatrix::Blosum62,
        word_size,
        threshold,
        query,
        batch_locs,
        0,
        None,
        fill,
        k_most,
        None,
    )
    .expect("word size");
    assert!(carry.is_none(), "one block: a carry");
    if let XFlatBuild::Table(_) = built {
        assert_eq!(accepted, batch_locs.len(), "one block of every batch");
    }
    built
}

// No NCBI counterpart: item X-wasmcell of line RG-X (3a merge). A block in one wave (word size 5)
// takes its hits' room (`x_room_on`, with a spare `n + n / 4` entries) after Pass 1; where the
// allocator refuses it, the block ends out of memory. The limit is that room's size: its starts
// come from a spare, and its PV and records (blocks of 64 entries, offsets' appends of 8 bytes)
// are smaller (the asserts).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_hits_room_of_a_block_in_one_wave_ends_it_out_of_memory() {
    let (query, batch_locs, want) = x_growth_block(5, 1500, 300, true);
    let header = XHeader::new(5).expect("word size 5");
    let total = want.hits.len();
    let room = std::mem::size_of::<i32>() * (total + total / 4);
    let pv = std::mem::size_of::<u32>() * ((header.backbone_size >> PV_ARRAY_BTS) + 1);
    assert!(pv < room, "PV {pv} bytes, the room {room}");
    assert!(16 * query.len() < room, "offsets' appends: the room {room}");
    x_block_refused_at("a block's hits room in one wave", room, &want, &|| {
        let spare = XFlatSpare(Mutex::new((
            Vec::with_capacity(header.backbone_size + 1),
            Vec::new(),
            Vec::new(),
        )));
        x_one_block(5, 1500, &query, &batch_locs, &spare, None)
    });
}

// No NCBI counterpart: item X-wasmcell of line RG-X (3a merge). A block in waves (word size 6)
// with no hits to reuse takes wave 0's hits and grows them by each later wave's
// (`x_finish_block_waves`, exact); where the allocator refuses the last growth, to every hit, the
// block ends out of memory. Wave 0's hits and the PV are smaller (the asserts).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_growth_of_a_blocks_later_wave_hits_ends_it_out_of_memory() {
    let (query, batch_locs, want) = x_growth_block(6, 1600, 300, true);
    let header = XHeader::new(6).expect("word size 6");
    let wave0 = x_bucket_wave(0, x_wave_letters(&header, X_WAVE_CELLS), &header);
    assert!(
        (want.starts[wave0.cells.end] as usize) < want.hits.len(),
        "hits past wave 0"
    );
    let hits = std::mem::size_of_val(want.hits.as_slice());
    assert!(
        std::mem::size_of_val(want.pv.as_slice()) < hits,
        "PV {} bytes, the hits {hits}",
        std::mem::size_of_val(want.pv.as_slice())
    );
    x_block_refused_at("a block's later waves", hits, &want, &|| {
        let spare = XFlatSpare(Mutex::new((
            Vec::with_capacity(header.backbone_size + 1),
            Vec::new(),
            Vec::new(),
        )));
        x_one_block(6, 1600, &query, &batch_locs, &spare, None)
    });
}

// No NCBI counterpart: item X-wasmcell of line RG-X (3a merge). Batch 0 of a block in waves records
// each offset's word start (`x_record_uncapped_runs`, 16 bytes each, grown as `Vec::push` grows);
// where the allocator refuses the last growth, the run stops and the block ends out of memory.
// The batch is `x_capped_fits_block`'s batch 1 alone: 700 segments of one word of few words each,
// so that the limit is the starts' last growth (16 x 1024 bytes) and the block's other allocations
// are smaller (the assert): its segments' list and offsets' appends (8 bytes an offset), its
// records' lists (24 bytes a block of 64 entries) and the fill's scratch (4 bytes an entry of a
// bucket); the starts, hits and PV come from a spare (`x_full_spare`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_growth_of_batch_0s_word_starts_ends_the_block_out_of_memory() {
    let (threshold, query, batch_locs, words) =
        x_capped_fits_block(6, &X_FEW_WORDS_THRESHOLDS, (200, 700, 60));
    let batch = &batch_locs[1..];
    let header = XHeader::new(6).expect("word size 6");
    let want = x_fresh_table(6, threshold, &query, &batch[0]);
    let starts = x_word_starts(6, threshold, &query, &batch[0]);
    let growth = std::mem::size_of::<XWordStart>() * starts.next_power_of_two();
    assert!(
        8 * batch[0].len().next_power_of_two() < growth
            && 24 * words[1].div_ceil(64).next_power_of_two() < growth
            && 4 * words[1] < growth,
        "{starts} word starts, {words:?} words at {threshold}"
    );
    x_largest_refused_at("batch 0's word starts", growth, &want, &|| {
        let spare = x_full_spare(&header, want.hits.len());
        x_one_block(6, threshold, &query, batch, &spare, None)
    });
}

// No NCBI counterpart: item X-wasmcell of line RG-X (3a merge). `x_block_refused_at` where the
// build's (one part, as with an allocator other than 64-bit glibc's) refused allocation of exactly
// `limit` bytes is a site that no other allocation of the build reaches by size; where it fails,
// the message gives the build's largest allocation (one byte below the least limit with a table).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_largest_refused_at(
    what: &str,
    limit: usize,
    want: &XFlatCompressedLookup,
    build: &(dyn Fn() -> XFlatBuild + Sync),
) {
    let built = |limit: usize| x_refusing(limit, true, 1, build);
    let at = built(limit);
    let above = built(limit + 1);
    if let (XFlatBuild::OutOfMemory, XFlatBuild::Table(table)) = (&at, &above) {
        flat_table_eq(table, want, what);
        return;
    }
    let (mut lo, mut hi) = (1usize, 1usize << 30);
    assert!(
        matches!(built(hi), XFlatBuild::Table(_)),
        "{what}: no table at {hi} bytes"
    );
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        match built(mid) {
            XFlatBuild::Table(_) => hi = mid,
            XFlatBuild::OutOfMemory => lo = mid + 1,
            XFlatBuild::TooLarge => panic!("{what}: too large at {mid} bytes"),
        }
    }
    panic!(
        "{what}: the largest allocation is {} bytes, not the site's {limit}",
        hi - 1
    );
}

// No NCBI counterpart: the neighbour words of BLOSUM62 at `word_size` and `threshold` of each of
// `query_words`: its words of all waves and those of wave 0.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_word_counts(word_size: usize, threshold: i32, query_words: &[Vec<u8>]) -> Vec<(usize, usize)> {
    let header = XHeader::new(word_size).expect("word size");
    let scores = ScoringMatrix::Blosum62
        .score_matrix(header.alphabet)
        .expect("matrix");
    let info = CompressedNeighborInfo::new(&scores, header.alphabet);
    let words = XWords::new(&header, threshold, &scores, &info);
    let wave0 = x_bucket_wave(0, x_wave_letters(&header, X_WAVE_CELLS), &header).letters;
    let (mut all, mut first) = (Vec::new(), Vec::new());
    query_words
        .iter()
        .map(|word| {
            all.clear();
            first.clear();
            words.for_each_word(word.as_slice(), &mut all);
            words.for_each_word_in(word.as_slice(), &wave0, &mut first);
            (all.len(), first.len())
        })
        .collect()
}

// No NCBI counterpart: a query whose segments are the words of `batches` (one offset each,
// sentinels between), with each batch's segments.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_word_query(batches: &[Vec<Vec<u8>>]) -> (Vec<u8>, Vec<Vec<(i32, i32)>>) {
    let mut query = vec![0u8];
    let mut batch_locs = Vec::new();
    for words in batches {
        let mut locs = Vec::new();
        for word in words {
            let start = query.len() as i32;
            query.extend_from_slice(word);
            query.push(0);
            locs.push((start, start + word.len() as i32 - 1));
        }
        batch_locs.push(locs);
    }
    (query, batch_locs)
}

// No NCBI counterpart: the thresholds of word size 6 that `x_capped_fits_block` tries: at 16 the
// words of fewest words have about 200 each (and few words have at most 60); from about 25 on most
// words have a few.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
const X_FEW_WORDS_THRESHOLDS: [i32; 5] = [2200, 2500, 2800, 3100, 3400];

// No NCBI counterpart: item X-wasmcell of line RG-X (3a merge). Two batches of `word_size`-letter
// segments: batch 0 `n0` random words of many words (all waves', at most `most` each), batch 1 `n1`
// of the fewest (at least one). Of `thresholds`, the one where batch 1 has the fewest words and
// batch 0 more than it. Batch 0 has more words and batch 1 more offsets, so under `k_most` = batch
// 1's words batch 1 is Case B and fits: its own vectors (word starts, offsets' appends) are the
// block's longest. Returns the threshold, the query, the batches and their words.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_capped_fits_block(
    word_size: usize,
    thresholds: &[i32],
    (n0, n1, most): (usize, usize, usize),
) -> (i32, Vec<u8>, Vec<Vec<(i32, i32)>>, [usize; 2]) {
    let mut rng = XorShift(0x9e37_79b9_7f4a_7c15);
    let random: Vec<Vec<u8>> = (0..20_000)
        .map(|_| {
            (0..word_size)
                .map(|_| LETTERS[rng.below(LETTERS.len())])
                .collect()
        })
        .collect();
    let mut tried = Vec::new();
    let mut best: Option<(i32, [Vec<Vec<u8>>; 2], [usize; 2])> = None;
    for &threshold in thresholds {
        let mut pool: Vec<(usize, &Vec<u8>)> = x_word_counts(word_size, threshold, &random)
            .into_iter()
            .zip(&random)
            .filter(|&((n, _), _)| n >= 1)
            .map(|((n, _), word)| (n, word))
            .collect();
        pool.sort_by_key(|&(n, _)| n);
        let high: Vec<_> = pool
            .iter()
            .filter(|&&(n, _)| n <= most)
            .rev()
            .take(n0)
            .collect();
        let low = &pool[..n1.min(pool.len())];
        let words = [
            high.iter().map(|&&(n, _)| n).sum::<usize>(),
            low.iter().map(|&(n, _)| n).sum::<usize>(),
        ];
        tried.push((threshold, pool.len(), words));
        if high.len() < n0 || low.len() < n1 || words[0] <= words[1] {
            continue;
        }
        if !matches!(&best, Some(kept) if kept.2[1] <= words[1]) {
            let batches: [Vec<Vec<u8>>; 2] = [
                high.iter().map(|&&(_, word)| word.clone()).collect(),
                low.iter().map(|&(_, word)| word.clone()).collect(),
            ];
            best = Some((threshold, batches, words));
        }
    }
    let Some((threshold, batches, words)) = best else {
        panic!("batch 0's words not over batch 1's: (threshold, pool, words) {tried:?}");
    };
    let (query, batch_locs) = x_word_query(&batches);
    (threshold, query, batch_locs, words)
}

// No NCBI counterpart: the fresh table of `locs` (`x_buckets_with`, blocks of 64 entries).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_fresh_table(
    word_size: usize,
    threshold: i32,
    query: &[u8],
    locs: &[(i32, i32)],
) -> XFlatCompressedLookup {
    unwrap_bucket_flat(
        x_buckets_with::<_, 64, 8>(
            ScoringMatrix::Blosum62,
            word_size,
            threshold,
            query,
            locs,
            XRecordFill::default(),
            None,
        ),
        "fresh",
    )
}

// No NCBI counterpart: a spare (one part) with room for a table of `hits` hits: its starts, its
// hits and its PV before the fold (`x_set_pv_from_starts` makes one word per 32 cells, then folds
// a sparse table's), so that a block takes none of them from the allocator but hits past `hits`.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_full_spare(header: &XHeader, hits: usize) -> XFlatSpare {
    XFlatSpare(Mutex::new((
        Vec::with_capacity(header.backbone_size + 1),
        Vec::with_capacity(hits),
        Vec::with_capacity((header.backbone_size >> PV_ARRAY_BTS) + 1),
    )))
}

// No NCBI counterpart: the offsets of `locs` with a word start (`XWords::word_start`), each of
// which a block in waves records (16 bytes).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_word_starts(word_size: usize, threshold: i32, query: &[u8], locs: &[(i32, i32)]) -> usize {
    let header = XHeader::new(word_size).expect("word size");
    let scores = ScoringMatrix::Blosum62
        .score_matrix(header.alphabet)
        .expect("matrix");
    let info = CompressedNeighborInfo::new(&scores, header.alphabet);
    let words = XWords::new(&header, threshold, &scores, &info);
    let mut starts = 0usize;
    x_for_each_offset(word_size, query, locs, |offset, word| {
        starts += usize::from(words.word_start(word, offset).is_some());
        true
    });
    starts
}

// No NCBI counterpart: item X-wasmcell of line RG-X (3a merge). A Case B batch that fits records
// each offset's word start (`x_record_capped_batch`, 16 bytes each, grown as `Vec::push` grows);
// where the allocator refuses the last growth, the batch is `Refused` and the block ends out of
// memory. The limit is that growth: the next power of two of batch 1's word starts (700). Batch
// 0's starts (200), the offsets' appends (8 bytes, at most every offset of both batches), the
// records' lists (24 bytes a block of 64 entries, batch 0's at most 60 words an offset, batch 1's
// fewer) and the fill scratch are smaller; the starts, hits and PV come from a spare.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_growth_of_a_capped_batchs_word_starts_ends_the_block_out_of_memory() {
    let (threshold, query, batch_locs, words) =
        x_capped_fits_block(6, &X_FEW_WORDS_THRESHOLDS, (200, 700, 60));
    let header = XHeader::new(6).expect("word size 6");
    let want = x_fresh_table(6, threshold, &query, &batch_locs.concat());
    let starts = x_word_starts(6, threshold, &query, &batch_locs[1]);
    let growth = std::mem::size_of::<XWordStart>() * starts.next_power_of_two();
    assert!(
        8 * (batch_locs[0].len() + batch_locs[1].len()).next_power_of_two() < growth
            && 24 * (words[0] + words[1]).div_ceil(64).next_power_of_two() < growth,
        "{starts} word starts, {words:?} words at {threshold}"
    );
    x_largest_refused_at("a capped batch's word starts", growth, &want, &|| {
        let spare = x_full_spare(&header, want.hits.len());
        x_one_block(6, threshold, &query, &batch_locs, &spare, Some(words[1]))
    });
}

// No NCBI counterpart: item X-wasmcell of line RG-X (3a merge). In one wave (word size 5) a Case B
// batch that fits records each offset's appends (`x_record_capped_batch`, 8 bytes each, grown as
// `Vec::push` grows); where the allocator refuses the last growth, the batch is `Refused` and the
// block ends out of memory. The limit is that growth: the next power of two of batch 1's offsets.
// Batch 0's (a quarter of them), the records' lists (24 bytes a block of 64 entries, batch 0's at
// most 60 words an offset) and the fill scratch are smaller; the starts, hits and PV come from a
// spare.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_growth_of_a_capped_batchs_offsets_ends_the_block_out_of_memory() {
    let (threshold, query, batch_locs, words) = x_capped_fits_block(5, &[1500], (200, 700, 60));
    let header = XHeader::new(5).expect("word size 5");
    let want = x_fresh_table(5, threshold, &query, &batch_locs.concat());
    let growth = std::mem::size_of::<(i32, u32)>() * batch_locs[1].len().next_power_of_two();
    x_largest_refused_at("a capped batch's offsets", growth, &want, &|| {
        let spare = x_full_spare(&header, want.hits.len());
        x_one_block(5, threshold, &query, &batch_locs, &spare, Some(words[1]))
    });
}

// No NCBI counterpart: item X-wasmcell of line RG-X (3a merge). A block whose later waves have no
// word (each segment one word whose neighbours all end in wave 0's letters) takes wave 0's hits
// (`x_finish_block_waves`, exact, no hits to reuse) and grows them by nothing; where the allocator
// refuses them, the block ends out of memory. The words are those of random words ending in S or T
// with the most wave-0 words and none in a later wave, at the threshold that leaves them the most
// hits over their starts' growth (16 bytes an offset), so that the hits are the largest allocation;
// the starts and PV (before its fold, 4 bytes a 32 cells) come from a spare.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_wave_0_hits_of_a_block_without_later_words_ends_it_out_of_memory() {
    let header = XHeader::new(6).expect("word size 6");
    let mut best: Option<(i64, i32, Vec<Vec<u8>>, usize)> = None;
    for threshold in (900..=2100).step_by(300) {
        let mut rng = XorShift(0x6c62_272e_07bb_0142);
        let random: Vec<Vec<u8>> = (0..20_000)
            .map(|_| {
                let mut word: Vec<u8> = (0..6).map(|_| LETTERS[rng.below(LETTERS.len())]).collect();
                // S or T: wave 0's letter.
                word[5] = [17u8, 18][rng.below(2)];
                word
            })
            .collect();
        let mut found: Vec<(usize, Vec<u8>)> = x_word_counts(6, threshold, &random)
            .into_iter()
            .zip(random)
            .filter(|&((all, first), _)| first >= 1 && all == first)
            .map(|((_, first), word)| (first, word))
            .collect();
        found.sort_by_key(|&(first, _)| std::cmp::Reverse(first));
        found.truncate(1000);
        let hits: usize = found.iter().map(|&(first, _)| first).sum();
        let margin = 4 * hits as i64 - 16 * found.len().next_power_of_two() as i64;
        if !matches!(&best, Some(kept) if kept.0 >= margin) {
            let words = found.into_iter().map(|(_, word)| word).collect();
            best = Some((margin, threshold, words, hits));
        }
    }
    let (margin, threshold, words, hits) = best.expect("thresholds");
    assert!(
        margin > 0,
        "wave 0's hits {hits} at {threshold}: below the starts' growth"
    );
    let (query, batch_locs) = x_word_query(&[words]);
    let want = x_fresh_table(6, threshold, &query, &batch_locs[0]);
    assert_eq!(want.hits.len(), hits, "every hit in wave 0");
    let room = std::mem::size_of::<i32>() * hits;
    x_largest_refused_at("wave 0's hits", room, &want, &|| {
        let spare = x_full_spare(&header, 0);
        x_one_block(6, threshold, &query, &batch_locs, &spare, None)
    });
}

// No NCBI counterpart: item X-wasmcell of line RG-X (3a merge). A block cut inside batch 1 (Case
// B, stopped at its last offset with a word: `k_most` one below its words) carries its record; the
// next block copies the carried run's word starts (`x_pass1_close_block`, 16 bytes each, exact);
// where the allocator refuses that copy (refusals from the next block on, one part), the block
// ends out of memory. The batches are `x_capped_fits_block`'s (batch 1: 700 segments of one word of
// few words each). The limit is the copy: the next block reuses the first's starts, hits (batch 0
// the more) and PV, and its segments' list and offsets' appends (8 bytes, at most every offset,
// grown to a power of two), records' lists (24 bytes a block of 64 entries) and fill scratch are
// smaller (the assert).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_copy_of_carried_word_starts_ends_the_next_block_out_of_memory() {
    let (threshold, query, batch_locs, words) =
        x_capped_fits_block(6, &X_FEW_WORDS_THRESHOLDS, (200, 700, 60));
    let k_most = words[1] - 1;
    let header = XHeader::new(6).expect("word size 6");
    let want0 = x_fresh_table(6, threshold, &query, &batch_locs[0]);
    let want1 = x_fresh_table(6, threshold, &query, &batch_locs[1]);
    assert!(want1.hits.len() <= want0.hits.len(), "block 1's hits");
    // Block 0 (batch 0, its table checked, its vectors given back to `spare`): its largest batch
    // and its carry.
    let block0 = |spare: &XFlatSpare| {
        let (built, accepted, max_batch, carry) = x_buckets_block_with::<_, 64, 8>(
            ScoringMatrix::Blosum62,
            6,
            threshold,
            &query,
            &batch_locs,
            0,
            None,
            XRecordFill {
                parts: 1,
                spare: Some(spare),
                ..XRecordFill::default()
            },
            Some(k_most),
            None,
        )
        .expect("word size");
        let XFlatBuild::Table(mut table) = built else {
            panic!("block 0: no table");
        };
        let carry = carry
            .filter(|_| accepted == 1)
            .expect("block 0 is batch 0, with a carry");
        flat_table_eq(&table, &want0, "block 0");
        *spare.0.lock().unwrap_or_else(PoisonError::into_inner) = (
            std::mem::take(&mut table.starts),
            std::mem::take(&mut table.hits),
            std::mem::take(&mut table.pv),
        );
        (max_batch, carry)
    };
    let carried = x_refusing(usize::MAX, true, 1, || {
        let (_, carry) = block0(&x_full_spare(&header, 0));
        carry
            .records
            .iter()
            .flat_map(|record| &record.runs)
            .map(|run| run.starts.len())
            .max()
            .unwrap_or(0)
    });
    let copy = std::mem::size_of::<XWordStart>() * carried;
    assert!(
        8 * batch_locs[1].len().next_power_of_two() < copy
            && 24 * words[1].div_ceil(64).next_power_of_two() < copy,
        "a carried run of {carried} word starts, {words:?} words at {threshold}"
    );
    x_largest_refused_at("the carried word starts' copy", copy, &want1, &|| {
        let limit = X_TEST_REFUSED_BYTES.replace(usize::MAX);
        let spare = x_full_spare(&header, 0);
        let (max_batch, carry) = block0(&spare);
        X_TEST_REFUSED_BYTES.set(limit);
        let (built, accepted, _, carry) = x_buckets_block_with::<_, 64, 8>(
            ScoringMatrix::Blosum62,
            6,
            threshold,
            &query,
            &batch_locs[1..],
            max_batch,
            Some(carry),
            XRecordFill {
                parts: 1,
                spare: Some(&spare),
                ..XRecordFill::default()
            },
            Some(k_most),
            None,
        )
        .expect("word size");
        if let XFlatBuild::Table(_) = built {
            assert!(accepted == 1 && carry.is_none(), "block 1 is batch 1");
        }
        built
    });
}

// No NCBI counterpart: RG-X 3a hs16 (T-f). Kept record buffers that Pass 1 left untaken are returned
// before the partition and their resident extents credited to its hits debt (`x_return_untaken`):
// each page returned there is one the partition need not return from what it reads.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn untaken_kept_buffers_are_returned_and_credited_to_the_hits_debt() {
    let page = rustix::param::page_size();
    let mut unused: Vec<XFirst> = [100usize, 37]
        .iter()
        .map(|&pages| {
            let mut block = x_record_block(1 << 18).expect("room");
            let extent = pages * page / 4;
            block.extend(0..extent as u32);
            (block, extent)
        })
        .collect();
    let debt = XHitsDebt::new(1000 * page);
    x_return_untaken(&mut unused, Some(&debt));
    assert_eq!(
        debt.left(),
        (1000 - 137) * page,
        "the extents are credited to the debt"
    );
    for (block, extent) in &unused {
        assert_eq!(*extent, 0, "a returned buffer keeps no extent");
        // The whole pages inside the buffer only: glibc may serve it from a heap (its mmap
        // threshold rises as other tests free large blocks), where the pages at its two ends
        // also hold the allocator's neighbors.
        let base = block.as_ptr() as usize;
        let start = base.next_multiple_of(page);
        let end = (base + block.capacity() * 4) / page * page;
        assert_eq!(
            super::super::tests::x_resident_pages(start as *const u32, end - start),
            0,
            "an untaken buffer's pages are returned"
        );
    }
}
