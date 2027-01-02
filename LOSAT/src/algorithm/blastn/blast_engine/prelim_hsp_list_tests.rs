use super::super::prelim_subject::ErrorCell;
use super::super::query_batches::{BatchExtensions, TableBatches};
use super::super::{
    build_blastna_matrix, x_bnunits, x_few_subj, BlastnTiming, PrelimReap, QueryContextIndex,
    SeqRanges, UngappedData,
};
use super::x_ask::cut_at::CutAt;
use super::*;
use crate::utils::threading::{with_search_pool, SearchPool};
use std::sync::atomic::Ordering;

/// Where the chunk of these tests starts in its subject.
const CHUNK_OFFSET: usize = 64;

/// Random numbers (xorshift).
struct Rng(u64);

impl Rng {
    fn below(&mut self, bound: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % bound as u64) as usize
    }

    /// `n` bases in blastna.
    fn bases(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| self.below(4) as u8).collect()
    }
}

/// The queries of a batch (two contexts each), one subject chunk and its initial hits.
struct Lists {
    contexts: Vec<QueryContext>,
    queries: Vec<FastaRecord>,
    /// The contexts' letters, a sentinel between two.
    concat: Vec<u8>,
    /// The chunk's letters.
    subject: Vec<u8>,
    hits: Vec<UngappedHit>,
}

impl Lists {
    fn new(contexts: &[Vec<u8>], subject: Vec<u8>) -> Lists {
        let mut lists = Lists {
            contexts: Vec::new(),
            queries: (0..contexts.len() / 2)
                .map(|index| FastaRecord::new(format!("Query_{index}"), b"q", b"ACGT"))
                .collect(),
            concat: Vec::new(),
            subject,
            hits: Vec::new(),
        };
        for (index, letters) in contexts.iter().enumerate() {
            if index > 0 {
                lists.concat.push(15);
            }
            lists.contexts.push(QueryContext {
                query_idx: index as u32 / 2,
                frame: [1, -1][index % 2],
                query_offset: lists.concat.len() as i32,
                len: letters.len(),
                masks: Vec::new(),
            });
            lists.concat.extend_from_slice(letters);
        }
        lists
    }

    /// Adds the initial hit of context `context` over `length` letters from `(q, s)` with the word
    /// hit at `seed`.
    fn hit(
        &mut self,
        context: usize,
        (q, s): (usize, usize),
        length: usize,
        score: i32,
        seed: (usize, usize),
    ) {
        let ctx = &self.contexts[context];
        let start = ctx.query_offset as usize;
        self.hits.push(UngappedHit::saved(
            context as u32,
            ctx,
            start + seed.0,
            seed.1,
            &UngappedData {
                q_start: start + q,
                s_start: s,
                length,
                score,
            },
        ));
    }

    /// `n` hits of `queries` queries, sorted. The subject holds each context (120 letters) in
    /// exact pieces of 18 to 39 letters with mismatches, an insertion or a deletion between them;
    /// a hit covers a part of a piece, some also letters after it. Alignments from different
    /// pieces of a context so share a start or an end with other scores.
    fn random(seed: u64, queries: usize, n: usize) -> Lists {
        let mut rng = Rng(seed);
        let contexts: Vec<Vec<u8>> = (0..queries * 2).map(|_| rng.bases(120)).collect();
        let mut subject = Vec::new();
        let mut pieces = Vec::new();
        for (context, letters) in contexts.iter().enumerate() {
            let pad = 8 + rng.below(5);
            subject.extend(rng.bases(pad));
            let mut q = 0;
            while q + 18 <= letters.len() {
                let length = (18 + rng.below(22)).min(letters.len() - q);
                pieces.push((context, q, subject.len(), length));
                subject.extend_from_slice(&letters[q..q + length]);
                q += length;
                match rng.below(3) {
                    0 => {
                        let end = (q + 3 + rng.below(4)).min(letters.len());
                        subject.extend(letters[q..end].iter().map(|&base| (base + 1) % 4));
                        q = end;
                    }
                    1 => {
                        let inserted = 4 + rng.below(7);
                        subject.extend(rng.bases(inserted));
                    }
                    _ => q += 4 + rng.below(7),
                }
            }
        }
        subject.extend(rng.bases(16));
        let mut lists = Lists::new(&contexts, subject);
        for _ in 0..n {
            let (context, q, s, length) = pieces[rng.below(pieces.len())];
            let from = rng.below(length - 11);
            let mut covered = 12 + rng.below(length - from - 11);
            if rng.below(4) == 0 {
                covered = (covered + 6).min(120 - q - from);
            }
            let score = [14, 26, 60, 90, 130][rng.below(5)];
            let word = from + rng.below(8);
            lists.hit(
                context,
                (q + from, s + from),
                covered,
                score,
                (q + word, s + word),
            );
        }
        x_sort_chunk_hits(&mut lists.hits);
        lists
    }

    /// Runs `f` on a thread of `pool` with what the gapped loop reads of these lists.
    fn with<T: Send>(
        &self,
        pool: &SearchPool<'_>,
        form: Form,
        f: impl FnOnce(&GappedPrelim<'_>, &mut Scratch) -> T + Send,
    ) -> T {
        self.with_units(pool, form, None, f)
    }

    /// `with`, the batch with its registry `units` (LOSAT_X_BNUNITS): the loop's helpers run on its
    /// board.
    fn with_units<T: Send>(
        &self,
        pool: &SearchPool<'_>,
        form: Form,
        units: Option<&x_bnunits::XUnits>,
        f: impl FnOnce(&GappedPrelim<'_>, &mut Scratch) -> T + Send,
    ) -> T {
        let letters: Vec<&[u8]> = self
            .contexts
            .iter()
            .map(|ctx| &self.concat[ctx.query_offset as usize..][..ctx.len])
            .collect();
        let index = QueryContextIndex::new(&self.contexts, false);
        let cutoffs = vec![15; self.contexts.len()];
        let (reward, penalty, gap_open, gap_extend) = if form.dp {
            (1, -3, 5, 2)
        } else {
            (1, -2, 0, 0)
        };
        let matrix = build_blastna_matrix(reward, penalty);
        let packed: Vec<u8> = [&[0u8; CHUNK_OFFSET][..], &self.subject]
            .concat()
            .chunks(4)
            .map(|bases| {
                (0..4).fold(0, |byte, at| {
                    byte << 2 | bases.get(at).copied().unwrap_or(0)
                })
            })
            .collect();
        let extensions = BatchExtensions::new();
        let query_batches = TableBatches::of_search(&self.contexts, self.concat.len());
        let timing = BlastnTiming::new();
        let error = ErrorCell::new(None);
        let batch = PrelimBatch {
            query_context_index: &index,
            query_batches: &query_batches,
            query_concat_length: self.concat.len(),
            diag_array: self.concat.len() <= 8000,
            encoded_query_concat_blastna: &self.concat,
            encoded_query_concat_blastna_with_sentinels: &[],
            encoded_queries_blastna: &letters,
            query_lengths: &[],
            queries: &self.queries,
            query_contexts: &self.contexts,
            query_eff_searchsp: &[],
            cutoff_scores: &cutoffs,
            hit_saving_cutoff_scores: &cutoffs,
            x_dropoff_scores: &[],
            reduced_cutoff_scores: &[],
            timing_ref: Some(&timing),
            effective_word_size: 11,
            scan_step: 1,
            scan_range: 0,
            window_size: 0,
            neg_window: 0,
            offset_array_size: 0,
            use_direct_lookup: false,
            small_na_compressed_query: &[],
            small_na_aligned_one_byte: false,
            min_ungapped_score: 0,
            diag_array_length: 0,
            diag_mask: 0,
            score_matrix: &matrix,
            nucl_score_table: &[0; 256],
            reward,
            penalty,
            matrix_only: false,
            gap_open,
            gap_extend,
            use_dp: form.dp,
            x_drop_gapped: 40,
            min_diag_separation: form.separation,
            extensions: &extensions,
            requested_parallel: true,
            use_parallel: true,
            num_threads: pool.threads(),
            x_idle: units.map(x_bnunits::XUnits::idle),
            x_units: units,
            parallel_pool: pool,
            x_qgroup_batch: true,
            x_ahead_window: form.ahead.then_some(crate::utils::xahead::WINDOW),
            x_greedy_spec: false,
            x_strips: false,
            x_kind: x_few_subj::Kind::Other,
            subject_besthit: false,
            lcase_masking: false,
            db_mask: None,
            db_oids: None,
            db_mask_error: &error,
            program: "blastn",
            mb_index: None,
            encoded_query_concat_nomask: &self.concat,
            search_karlin_ref: &[],
            round_down_evalue_score: false,
            prelim_reap: PrelimReap::RawScore(0),
            percent_identity: 0.0,
            debug_mode: false,
            blastn_debug: false,
            blastn_trace_enabled: false,
            verbose: false,
            debug_window: None,
        };
        let s_len = self.subject.len();
        let x_prelim_subject = XPrelimSubject::new(!form.dp);
        let s_seq_packed = &packed[CHUNK_OFFSET / COMPRESSION_RATIO..];
        let x_chunk_copy = XPrelimChunkCopy::new(s_seq_packed, None);
        let chunk = SubjectChunk {
            offset: CHUNK_OFFSET,
            length: s_len,
            seq_ranges: SeqRanges::Inline {
                range: (0, s_len as i32),
            },
            masked: false,
            overlap: 0,
        };
        let gapped = GappedPrelim {
            batch: &batch,
            s_idx: 0,
            s_id: "s",
            x_prelim_subject: &x_prelim_subject,
            chunk: &chunk,
            x_chunk_copy: &x_chunk_copy,
            s_seq_packed,
            s_len,
            reuse_prelim_hits: form.ahead,
            total_ungapped: self.hits.len(),
            batch_calls: None,
        };
        pool.install(|| f(&gapped, &mut Scratch::new()))
    }
}

/// How the loop aligns (dynamic programming or greedy), whether it has look-ahead helpers, and the
/// tree's diagonal separation.
#[derive(Clone, Copy, Debug)]
struct Form {
    dp: bool,
    ahead: bool,
    separation: i32,
}

/// The owner's tree, scratches and list.
struct Scratch {
    tree: BlastIntervalTree,
    gap: GapAlignScratch,
    greedy: GreedyAlignScratch,
    list: Vec<PrelimHit>,
}

impl Scratch {
    fn new() -> Scratch {
        Scratch {
            tree: BlastIntervalTree::new(0, 1, 0, 1),
            gap: GapAlignScratch::new(),
            greedy: GreedyAlignScratch::new(),
            list: Vec::new(),
        }
    }

    /// The state of a new chunk: an empty tree with the chunk's ranges and an empty list.
    fn state(&mut self, gapped: &GappedPrelim<'_>) -> GappedListState<'_> {
        self.list.clear();
        self.tree.reset_with_bounds(
            0,
            (gapped.batch.query_concat_length + 1) as i32,
            0,
            (gapped.s_len + 1) as i32,
        );
        GappedListState {
            interval_tree: &mut self.tree,
            gap_scratch: &mut self.gap,
            greedy_align_scratch: &mut self.greedy,
            x_may_have_helpers: true,
            prelim_hits: &mut self.list,
        }
    }
}

/// The HSPs that a loop kept (every field), in order within each query, with the alignments it ran
/// and the hits the tree held.
type Kept = (Vec<String>, usize, usize);

fn kept(list: &[PrelimHit], calls: usize, skipped: usize) -> Kept {
    let mut hits: Vec<&PrelimHit> = list.iter().collect();
    hits.sort_by_key(|hit| hit.query_idx);
    let hits = hits.iter().map(|hit| format!("{hit:?}")).collect();
    (hits, calls, skipped)
}

/// The owner loop over `hits` to its end.
fn owner_loop(gapped: &GappedPrelim<'_>, scratch: &mut Scratch, hits: &[UngappedHit]) -> Kept {
    let state = scratch.state(gapped);
    let (calls, skipped, stopped) = gapped_score_list(gapped, hits, 0, x_ask::Ask::NEVER, state);
    assert_eq!(stopped, None);
    kept(&scratch.list, calls, skipped)
}

/// The loop stopped before hit `at` and the rest per query (`cut_rest`). A list's last hit is
/// never a stop.
fn cut_loop(
    gapped: &GappedPrelim<'_>,
    scratch: &mut Scratch,
    hits: &[UngappedHit],
    cut: &CutAt,
    at: usize,
) -> Kept {
    let mut hits = hits.to_vec();
    let mut state = scratch.state(gapped);
    cut.set(at);
    let (mut calls, mut skipped, stopped) = x_ask::with_ask(true, |ask| {
        gapped_score_list(gapped, &hits, 0, ask, state.reborrow())
    });
    assert_eq!(stopped, (at + 1 < hits.len()).then_some(at));
    if stopped.is_some() {
        let (more_calls, more_skipped) = cut_rest(gapped, &mut hits[at..], at, state);
        calls += more_calls;
        skipped += more_skipped;
    }
    kept(&scratch.list, calls, skipped)
}

/// The loop over the list in pieces of `piece` hits (LOSAT_X_BNUNITS) cut before hit `at` of the
/// whole list, and the hits left per query: those of the piece, then those not yet taken.
fn cut_loop_in_pieces(
    gapped: &GappedPrelim<'_>,
    scratch: &mut Scratch,
    hits: &[UngappedHit],
    cut: &CutAt,
    at: usize,
    piece: usize,
) -> Kept {
    let mut hits = hits.to_vec();
    let last = hits.len() - 1;
    cut.set(at);
    let state = scratch.state(gapped);
    let (calls, skipped, stopped) = gapped_list_in_pieces(gapped, &mut hits, piece, true, state);
    assert_eq!(stopped, at < last, "a list's last hit is never a stop");
    kept(&scratch.list, calls, skipped)
}

/// The chunk's purged and sorted list and the alignments run, from the production call. With no
/// cut it is asked for at an index past the list.
fn chunk_list(
    gapped: &GappedPrelim<'_>,
    scratch: &mut Scratch,
    hits: &[UngappedHit],
    cut: &CutAt,
    at: usize,
) -> (Vec<String>, u64) {
    let timing = gapped.batch.timing_ref.expect("the test's counters");
    let before = timing.gapped_calls.load(Ordering::Relaxed);
    let batch = gapped.batch;
    let ahead = x_ahead_window_for(
        batch.x_ahead_window,
        gapped.reuse_prelim_hits,
        batch.blastn_trace_enabled,
        hits.len(),
    );
    let drive = GappedDrive {
        x_census: &None,
        x_order: &None,
        x_asks: x_enough_queries(hits, batch.query_contexts, ahead.is_some()),
        x_piece: x_gapped_piece(batch),
        gapped_start_time: None,
    };
    cut.set(at);
    let list = gapped_hsp_list(
        gapped,
        &drive,
        &mut hits.to_vec(),
        scratch.state(gapped),
        &mut DiagHashTable::new(gapped.batch.window_size as i32),
    );
    let calls = timing.gapped_calls.load(Ordering::Relaxed) - before;
    (list.iter().map(|hit| format!("{hit:?}")).collect(), calls)
}

/// The owner loop's result for `lists` at every cut, the last hit and the index past it included;
/// returns the owner's result.
fn check_every_cut(lists: &Lists, threads: usize, form: Form) -> Kept {
    let cut = CutAt::hold();
    with_search_pool(threads, "blastn", |pool| {
        let units = x_bnunits::XUnits::new(threads);
        let check = |gapped: &GappedPrelim<'_>, scratch: &mut Scratch| {
            let hits = &lists.hits;
            let owner = owner_loop(gapped, scratch, hits);
            let whole = chunk_list(gapped, scratch, hits, &cut, hits.len());
            assert_eq!(whole.1, owner.1 as u64);
            for at in 0..hits.len() {
                let what = format!("cut at {at} of {}, {threads} threads, {form:?}", hits.len());
                assert!(cut_loop(gapped, scratch, hits, &cut, at) == owner, "{what}");
                for piece in [1, 7, hits.len()] {
                    assert!(
                        cut_loop_in_pieces(gapped, scratch, hits, &cut, at, piece) == owner,
                        "{what}, pieces of {piece}"
                    );
                }
                assert!(
                    chunk_list(gapped, scratch, hits, &cut, at) == whole,
                    "{what}: the chunk's list"
                );
            }
            owner
        };
        let owner = lists.with(pool, form, check);
        // (LOSAT_X_BNUNITS: the list in pieces, the helpers on the batch's board)
        assert!(lists.with_units(pool, form, Some(&units), check) == owner);
        Ok(owner)
    })
    .unwrap()
}

// No NCBI counterpart (EXPERIMENT LOSAT_X_BNQGANY): a query with more than a quarter of a subject's
// hits keeps the owner loop only from the length on at which that loop has look-ahead helpers (two
// windows, 32 hits): 31 hits of two queries run per query, 32 do not, and four queries with a
// quarter each always do. Without a window both lengths run per query.
#[test]
fn a_dominant_query_keeps_the_owner_loop_from_two_windows_of_hits() {
    let window = crate::utils::xahead::WINDOW;
    let grouped = |queries: usize, n: usize, window: Option<usize>| {
        let mut lists = Lists::new(&vec![vec![0; 40]; queries * 2], vec![0; 40]);
        for at in 0..n {
            lists.hit(at % queries * 2, (0, 0), 12, 20, (0, 0));
        }
        let (census, order, _, total) = sort_ungapped_hits_for_gapped(
            &mut lists.hits,
            &lists.contexts,
            PerQuery::FromStart,
            window,
            &lists.queries,
        );
        assert!(census.is_some());
        assert_eq!(total, n);
        order.map(|order| order.len())
    };
    assert_eq!(grouped(2, 2 * window - 1, Some(window)), Some(2));
    assert_eq!(grouped(2, 2 * window, Some(window)), None);
    assert_eq!(grouped(4, 2 * window, Some(window)), Some(4));
    assert_eq!(grouped(2, 2 * window, None), Some(2));
}

// No NCBI counterpart (EXPERIMENT LOSAT_X_BNQGANY): where the loop stops for an idle thread
// changes nothing: for every index of random lists of 1 to 40 queries (both strands), with dynamic
// programming and greedy alignments, with and without look-ahead helpers, on 2 and 8 threads, the
// loop cut there keeps the owner loop's HSPs, each query's in order, with as many alignments and
// contained hits, and the chunk's list is the same. A task that did not replay the kept HSPs into
// its tree, replayed another query's, lost the order of a query's hits or gave the new HSPs before
// the kept ones fails here.
#[test]
fn a_loop_cut_at_any_hit_keeps_the_owner_loops_hsps() {
    let mut contained = 0;
    for dp in [true, false] {
        for (index, (queries, n)) in [(1, 12), (2, 2), (2, 3), (5, 40), (17, 70), (40, 70)]
            .into_iter()
            .enumerate()
        {
            let lists = Lists::random(0x5DEE_CE66 + index as u64, queries, n);
            for (threads, separation) in [(2, 0), (8, [50, 6][usize::from(!dp)])] {
                let form = Form {
                    dp,
                    ahead: false,
                    separation,
                };
                let (_, calls, skipped) = check_every_cut(&lists, threads, form);
                assert_eq!(calls + skipped, n);
                contained += skipped;
            }
            if n >= 2 * crate::utils::xahead::WINDOW {
                let form = Form {
                    dp,
                    ahead: true,
                    separation: 0,
                };
                check_every_cut(&lists, 4, form);
            }
        }
    }
    assert!(contained > 50, "{contained} hits contained");
}

// No NCBI counterpart (EXPERIMENT LOSAT_X_BNQGANY): the same at every index of a list of 300 hits
// of 12 queries (dynamic programming, 2 threads), about half of them contained.
#[test]
fn a_long_list_cut_at_any_hit_keeps_the_owner_loops_hsps() {
    let lists = Lists::random(0x2545_F491, 12, 300);
    let form = Form {
        dp: true,
        ahead: false,
        separation: 0,
    };
    let (_, calls, skipped) = check_every_cut(&lists, 2, form);
    assert!(calls >= 24 && skipped >= 50, "{calls} {skipped}");
}

// No NCBI counterpart (EXPERIMENT LOSAT_X_BNUNITS): a chunk's list of more than one piece has given
// its memory back when the gapped stage ends, also where the loop ran per query from its first hit
// (a thread that kept it would hold its pages while the same sequence is searched again), and a
// shorter one stays the thread's; the chunk's HSPs are the same.
#[test]
fn a_long_list_is_freed_after_the_query_tasks() {
    let lists = Lists::random(0x2545_F491, 12, 300);
    let form = Form {
        dp: true,
        ahead: false,
        separation: 0,
    };
    with_search_pool(4, "blastn", |pool| {
        lists.with(pool, form, |gapped, scratch| {
            let mut run = |per_query: PerQuery, piece: usize| {
                let mut hits = lists.hits.clone();
                let (census, order, x_asks, _) = sort_ungapped_hits_for_gapped(
                    &mut hits,
                    &lists.contexts,
                    per_query,
                    None,
                    &lists.queries,
                );
                assert_eq!(order.is_some(), per_query == PerQuery::FromStart);
                let drive = GappedDrive {
                    x_census: &census,
                    x_order: &order,
                    x_asks,
                    x_piece: piece,
                    gapped_start_time: None,
                };
                let list = gapped_hsp_list(
                    gapped,
                    &drive,
                    &mut hits,
                    scratch.state(gapped),
                    &mut DiagHashTable::new(gapped.batch.window_size as i32),
                );
                let list: Vec<String> = list.iter().map(|hit| format!("{hit:?}")).collect();
                (list, hits.capacity())
            };
            let n = lists.hits.len();
            for per_query in [PerQuery::No, PerQuery::FromStart] {
                let (whole, kept) = run(per_query, n);
                assert!(!whole.is_empty() && kept >= n, "{per_query:?}");
                assert_eq!(run(per_query, n - 1), (whole, 0), "{per_query:?}");
            }
        });
        Ok(())
    })
    .unwrap();
}

/// The queries of the two lists below: query 0's plus strand of 200 letters, whose letters 150 to
/// 190 lie in the subject at the returned offset, and query 1's plus strand, whose first 80 letters
/// follow. `start` is the subject up to there: 40 letters, then what query 0's first 100 letters
/// become.
fn two_queries(seed: u64, start: impl FnOnce(&[u8], &mut Rng) -> Vec<u8>) -> (Lists, usize, usize) {
    let mut rng = Rng(seed);
    let contexts: Vec<Vec<u8>> = (0..4).map(|_| rng.bases(200)).collect();
    let mut subject = rng.bases(40);
    let first = start(&contexts[0], &mut rng);
    subject.extend(first);
    subject.extend(rng.bases(60));
    let other = subject.len();
    subject.extend_from_slice(&contexts[0][150..190]);
    subject.extend(rng.bases(20));
    let second = subject.len();
    subject.extend_from_slice(&contexts[2][..80]);
    subject.extend(rng.bases(20));
    (Lists::new(&contexts, subject), other, second)
}

/// The two lists' form.
const TWO_QUERIES: Form = Form {
    dp: true,
    ahead: false,
    separation: 0,
};

/// The alignments run and the hits contained in the owner loop over the hits `take` of `lists`.
fn counts(lists: &Lists, take: &[usize]) -> (usize, usize) {
    let hits: Vec<UngappedHit> = take.iter().map(|&at| lists.hits[at]).collect();
    with_search_pool(2, "blastn", |pool| {
        Ok(lists.with(pool, TWO_QUERIES, |gapped, scratch| {
            let (_, calls, skipped) = owner_loop(gapped, scratch, &hits);
            (calls, skipped)
        }))
    })
    .unwrap()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_itree.c:558-585
// The tree is not monotone, first case: a better HSP with the same start takes a kept one out of
// it. Query 0's first HSP `f` is q0-80 (60 matches, 6 mismatches, 14 matches: score 56); the
// second, `h`, is q0-60 with score 60 and unlinks `f`; the third hit lies in `f` and not in `h`,
// so it is extended (and gives an HSP elsewhere). Tasks that asked the tree of the cut as it was,
// `f` in it, would skip the third hit at the cut between `f` and `h`.
#[test]
fn a_cut_before_a_better_hsp_with_the_same_start_unlinks_the_kept_one() {
    let (mut lists, other, second) = two_queries(0x9E37_79BB, |query, _| {
        let mut letters = query[..80].to_vec();
        for base in &mut letters[60..66] {
            *base = (*base + 1) % 4;
        }
        letters
    });
    lists.hit(0, (66, 106), 14, 100, (68, 108));
    lists.hit(0, (10, 50), 40, 95, (20, 60));
    lists.hit(2, (5, second + 5), 30, 90, (10, second + 10));
    lists.hit(0, (67, 107), 11, 30, (160, other + 10));
    lists.hit(2, (40, second + 40), 30, 20, (50, second + 50));
    assert_eq!(counts(&lists, &[0, 3]), (1, 1), "`f` alone holds the hit");
    assert_eq!(counts(&lists, &[0, 1, 3]), (3, 0), "`h` unlinks `f`");
    let (_, calls, skipped) = check_every_cut(&lists, 2, TWO_QUERIES);
    assert_eq!((calls, skipped), (4, 1));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_itree.c:558-585
// Second case: the tree refuses an HSP that starts where a better one starts. Query 0's first HSP
// `f` is q0-80 with score 80; the second, `h`, is q0-100 over an insertion of 10 letters (score
// 75) and is refused; the third hit lies in `h` and not in `f`, so it is extended. A task whose
// tree did not hold `f` would take `h` in and skip the third hit at the cut between `f` and `h`.
#[test]
fn a_cut_before_a_worse_hsp_with_the_same_start_still_refuses_it() {
    let (mut lists, other, second) = two_queries(0x9E37_79BB, |query, rng| {
        [&query[..80], &rng.bases(10), &query[80..100]].concat()
    });
    lists.hit(0, (10, 50), 40, 100, (20, 60));
    lists.hit(0, (82, 132), 16, 95, (84, 134));
    lists.hit(2, (5, second + 5), 30, 90, (10, second + 10));
    lists.hit(0, (84, 134), 12, 30, (160, other + 10));
    lists.hit(2, (40, second + 40), 30, 20, (50, second + 50));
    assert_eq!(counts(&lists, &[1, 3]), (1, 1), "`h` alone holds the hit");
    assert_eq!(counts(&lists, &[0, 1, 3]), (3, 0), "`f` refuses `h`");
    let (_, calls, skipped) = check_every_cut(&lists, 2, TWO_QUERIES);
    assert_eq!((calls, skipped), (4, 1));
}

/// The random list of the chunk of 1,000 letters after `chunks` others, sorted as a chunk's list
/// is, or one in four in any order; `number` counts the HSPs, which tells two ties apart. Starts,
/// lengths and scores come from few values, so many query ranges lie within others, also outside
/// the context, and many HSPs of different contexts are ties. About a third lies over an end of the
/// chunk, mostly on one diagonal with those of the next chunk, where two chunks' HSPs merge.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn chunk_of_random_hits(rng: &mut Rng, chunks: usize, number: &mut u32) -> Vec<PrelimHit> {
    let offset = chunks * (CHUNK - OVERLAP);
    let mut hits: Vec<PrelimHit> = Vec::new();
    for _ in 0..[0, 2, 8, 24][rng.below(4)] {
        *number += 1;
        let context = rng.below(6) as u32;
        let mut hit = match rng.below(4) {
            0 if !hits.is_empty() => hits[rng.below(hits.len())].clone(),
            _ => {
                let length = 12 + rng.below(8) * 4 + rng.below(4);
                let from = rng.below(90) as i32 / 5 * 5 - 5 + rng.below(4) as i32;
                // The letter of the chunk where the query range would start, on the merges'
                // diagonal.
                let start = match rng.below(6) {
                    0 if chunks > 0 => from.max(20) as usize - 20,
                    1 => CHUNK - OVERLAP - 20 + from.max(0) as usize,
                    _ => OVERLAP + rng.below(6) * 100,
                };
                PrelimHit {
                    context_idx: 0,
                    query_idx: 0,
                    query_frame: 1,
                    query_context_offset: 0,
                    prelim_qs: from,
                    prelim_qe: from + length as i32,
                    prelim_ss: offset + start,
                    prelim_se: offset + start + length,
                    prelim_score: [30, 31, 40][rng.below(3)],
                    seed_qs: 0,
                    seed_ss: 0,
                    prelim_evalue: 0.0,
                }
            }
        };
        hit.context_idx = context;
        hit.query_idx = context / 2;
        hit.query_frame = [1, -1][context as usize % 2];
        hit.query_context_offset = *number as i32;
        hit.seed_qs = hit.prelim_qs + 5;
        hit.seed_ss = hit.prelim_ss + 5;
        hits.push(hit);
    }
    if rng.below(4) > 0 {
        hits.sort_by(score_compare_prelim_hits);
    }
    hits
}

const CHUNK: usize = 1_000;
const OVERLAP: usize = 100;

// `-subject_besthit`, three to five chunks of random lists (`chunk_of_random_hits`): the subject's
// list is the same, field by field and in order, whether each chunk's list waits whole or cut down
// (`drop_contained_prelim_hits`). (The test is here for this file's batch.) The rounds reach lists
// cut down, merges of two chunks' HSPs, and lists whose order the swaps of the whole list decide
// (`KeptChunk::merge_order`). Catches a query range widened by the filter's margin, an HSP of the
// overlap that is dropped or drops another, a tie that drops one, and the order left out.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_chunks_list_cut_down_before_it_waits_gives_the_same_best_hits() {
    use super::super::diag_spec::{HandOver, KeptChunk};
    use super::super::{drop_contained_prelim_hits, prelim_subject::merge_settled};
    let contexts: Vec<Vec<u8>> = (0..6).map(|_| vec![0; 100]).collect();
    let lists = Lists::new(&contexts, vec![0; 100]);
    let form = Form {
        dp: true,
        ahead: false,
        separation: 0,
    };
    let (mut whole_hsps, mut waiting_hsps) = (0, 0);
    let (mut merges, mut order_decides, mut unsorted) = (0, 0, 0);
    with_search_pool(1, "blastn", |pool| {
        lists.with(pool, form, |gapped, _| {
            let batch = &PrelimBatch {
                subject_besthit: true,
                query_lengths: &[100; 3],
                ..*gapped.batch
            };
            let mut rng = Rng(0x2545_F491_4F6C_DD1D);
            for round in 0..5_000 {
                let mut number = 0;
                let chunks: Vec<Vec<PrelimHit>> = (0..3 + rng.below(3))
                    .map(|chunk| chunk_of_random_hits(&mut rng, chunk, &mut number))
                    .collect();
                let overlap = |chunk: usize| if chunk == 0 { 0 } else { OVERLAP };
                let list = |cut: bool, with_order: bool| {
                    let kept = chunks.iter().enumerate().map(|(chunk, hits)| {
                        let offset = chunk * (CHUNK - OVERLAP);
                        let mut hits = hits.clone();
                        let mut merge_order = Vec::new();
                        if cut {
                            merge_order =
                                drop_contained_prelim_hits(&mut hits, offset, overlap(chunk));
                        }
                        if !with_order {
                            merge_order.clear();
                        }
                        KeptChunk {
                            offset,
                            overlap: overlap(chunk),
                            hits,
                            merge_order,
                            found: HandOver::Nothing,
                        }
                    });
                    let kept: Vec<KeptChunk> = kept.collect();
                    let waiting: usize = kept.iter().map(|chunk| chunk.hits.len()).sum();
                    let merged = match round % 2 {
                        0 => merge_settled::<false>(batch, 0, vec![kept]),
                        _ => merge_settled::<true>(batch, 0, vec![kept]),
                    };
                    (format!("{merged:?}"), merged, waiting)
                };
                let (want, merged, all) = list(false, true);
                let (got, _, waiting) = list(true, true);
                assert_eq!(got, want, "round {round}: {chunks:?}");
                assert_eq!(
                    merged.is_empty(),
                    all == 0,
                    "round {round}: a refused merge"
                );
                whole_hsps += all;
                waiting_hsps += waiting;
                merges += usize::from(
                    (merged.iter()).any(|hsp| hsp.prelim_se - hsp.prelim_ss > 12 + 7 * 4 + 3),
                );
                order_decides += usize::from(list(true, false).0 != want);
                unsorted += usize::from(chunks.iter().any(|hits| {
                    !hits.is_sorted_by(|a, b| score_compare_prelim_hits(a, b).is_le())
                }));
            }
        });
        Ok(())
    })
    .unwrap();
    eprintln!(
        "{whole_hsps} HSPs, {waiting_hsps} after the cut; rounds with a merge {merges}, where the \
         order decides {order_decides}, with an unsorted list {unsorted}"
    );
    assert!(waiting_hsps < whole_hsps);
    assert!(merges > 100 && order_decides > 10 && unsorted > 0);
}
