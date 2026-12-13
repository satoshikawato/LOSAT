use super::super::super::tests::{frame, residues};
use super::*;
use crate::utils::x_mapped::{X_MAPPED_ALLOCATOR, X_MAPPED_BYTES, X_MAPPED_FROM};

const FRAMES: [i8; 6] = [1, 2, 3, -1, -2, -3];

/// The table of the query offsets `bounds[g] <= q < bounds[g + 1]` filtered out of the full
/// table, order kept, in `BlastAaLookupFinalize`'s layout (the rule of `x_pair_par.rs`
/// `build_groups`), with the bounds of its entries.
fn filtered(full: &BlastAaLookupTable, bounds: &[i32], g: usize) -> XPairLutGroup {
    let lo = bounds[g];
    let hi = bounds.get(g + 1).copied().unwrap_or(i32::MAX);
    let mut table = BlastAaLookupTable {
        backbone: vec![BackboneCell::default(); full.backbone.len()].into(),
        overflow: Vec::new().into(),
        pv: vec![0u32; full.pv.len()],
        frame_bases: full.frame_bases.clone(),
        num_contexts: full.num_contexts,
        query_length: full.query_length,
        word_length: full.word_length,
        alphabet_size: full.alphabet_size,
        charsize: full.charsize,
        mask: full.mask,
        longest_chain: 0,
        threshold: full.threshold,
        row_max: full.row_max.clone(),
    };
    let mut overflow: Vec<i32> = Vec::new();
    let (mut q_min, mut q_max) = (u32::MAX, 0u32);
    for idx in 0..full.backbone.len() {
        let chain: Vec<i32> = full
            .get_hits(idx)
            .iter()
            .copied()
            .filter(|&q| lo <= q && q < hi)
            .collect();
        if chain.is_empty() {
            continue;
        }
        pv_set(&mut table.pv, idx);
        table.backbone[idx].num_used = chain.len() as i32;
        if chain.len() <= AA_HITS_PER_CELL {
            table.backbone[idx].entries[..chain.len()].copy_from_slice(&chain);
        } else {
            table.backbone[idx].set_cursor(overflow.len());
            overflow.extend_from_slice(&chain);
        }
        table.longest_chain = table.longest_chain.max(chain.len() as i32);
        for &q in &chain {
            q_min = q_min.min(q as u32);
            q_max = q_max.max(q as u32);
        }
    }
    table.overflow = overflow.into();
    XPairLutGroup {
        q_min: if table.longest_chain > 0 { q_min } else { 0 },
        q_max,
        table,
        rank: Vec::new(),
    }
}

/// Asserts that `wide` equals `reference` (a table of the full backbone), compacting the
/// reference where the wide table is compacted.
fn assert_same(g: usize, wide: &XPairLutGroup, mut reference: XPairLutGroup) {
    if !wide.rank.is_empty() {
        let rank = crate::algorithm::tblastx::x_scan_bf::x_compact(&mut reference.table);
        assert_eq!(wide.rank, rank, "table {g}: rank differs");
    } else {
        assert!(
            !crate::algorithm::tblastx::x_scan_bf::x_scan_bf_choice(&reference.table),
            "table {g}: the wide table is not compacted where the scan takes it"
        );
    }
    x_assert_same_group(
        g,
        &wide.table,
        (wide.q_min, wide.q_max),
        &reference.table,
        (reference.q_min, reference.q_max),
    );
}

/// The counts of `check`: the full table's entries, the tables with entries, the entries in
/// the tables' overflow arrays and the compacted tables.
#[derive(Default, Debug, Clone, Copy, PartialEq, Eq)]
struct Seen {
    entries: usize,
    with_entries: usize,
    in_overflow: usize,
    compacted: usize,
}

/// Builds the wide tables of `queries` (`matrix`, `word`-letter words, `threshold`) for the
/// group starts `starts` (None: one table per context) on `pool`, and compares each, field by
/// field, with the filter of the chain builder's full table (`build_lookup_from_prepared`) and,
/// for words of 2 and 3 letters, with `x_build_group`'s table; with one group, the table is the
/// full table itself. The stub (`x_into_stub`) carries the full table's header and
/// `longest_chain`.
fn check(
    queries: &[Vec<QueryFrame>],
    threshold: i32,
    matrix: ScoringMatrix,
    word: usize,
    starts: Option<&[usize]>,
    pool: &crate::utils::threading::SearchPool<'_>,
) -> Seen {
    let params = crate::stats::lookup_protein_params_ungapped(matrix);
    let (full, full_contexts) = crate::algorithm::tblastx::lookup::build_ncbi_lookup_for_profile(
        queries, threshold, &params, true, matrix, word,
    );
    assert_eq!(full.word_length, word as i32);
    let q = XPairLutQuery::x_prepare_for(queries, threshold, true, matrix, word)
        .expect("a builder covers the word length");
    x_assert_same_contexts(q.contexts(), &full_contexts);
    let starts: Vec<usize> = match starts {
        Some(starts) => starts.to_vec(),
        None => (0..q.contexts().len()).collect(),
    };
    let bounds: Vec<i32> = starts.iter().map(|&c| full.frame_bases[c]).collect();
    let locations = q
        .x_group_locations(&starts)
        .expect("every location inside one group");
    let wide = q.x_build_tables_wide(&locations, pool, &XRegions::new());
    assert_eq!(wide.len(), starts.len());
    // Stripes of 32 cells (as many as the backbone holds) and of 2^16 cells (one for words of up
    // to 3 letters, 14 for 4), in `Vec`s of their own (`LOSAT_X_WIDEPOOL=0`; `wide` takes the
    // pools' buffers): the same tables.
    let stripe_bits: &[u32] = &[5, 16];
    for &bits in stripe_bits {
        let striped = q.x_build_tables_wide_with(
            &locations,
            XWideOn::Pool(pool),
            Some(&XRegions::new()),
            Some(bits),
            true,
            None,
        );
        for (g, (a, b)) in wide.iter().zip(&striped).enumerate() {
            assert_eq!(
                a.rank, b.rank,
                "table {g}: rank differs with stripes of 2^{bits} cells"
            );
            x_assert_same_group(
                g,
                &b.table,
                (b.q_min, b.q_max),
                &a.table,
                (a.q_min, a.q_max),
            );
        }
    }
    let mut seen = Seen {
        entries: full.backbone.iter().map(|c| c.num_used as usize).sum(),
        ..Seen::default()
    };
    for (g, table) in wide.iter().enumerate() {
        assert_same(g, table, filtered(&full, &bounds, g));
        if x_direct_covers(word) {
            let direct = q.x_build_group(&locations[g], &XRegions::new());
            assert_eq!(
                direct.rank, table.rank,
                "table {g}: rank differs from x_build_group"
            );
            x_assert_same_group(
                g,
                &table.table,
                (table.q_min, table.q_max),
                &direct.table,
                (direct.q_min, direct.q_max),
            );
        }
        seen.with_entries += usize::from(table.table.longest_chain > 0);
        seen.in_overflow += table.table.overflow.len();
        seen.compacted += usize::from(!table.rank.is_empty());
    }
    if starts == [0] {
        // One group: the full table itself.
        let entries: Vec<i32> = (0..full.backbone.len())
            .flat_map(|idx| full.get_hits(idx).iter().copied())
            .collect();
        let reference = XPairLutGroup {
            q_min: entries.iter().map(|&q| q as u32).min().unwrap_or(0),
            q_max: entries.iter().map(|&q| q as u32).max().unwrap_or(0),
            rank: Vec::new(),
            table: BlastAaLookupTable {
                backbone: full.backbone.clone(),
                overflow: full.overflow.clone(),
                pv: full.pv.clone(),
                frame_bases: full.frame_bases.clone(),
                row_max: full.row_max.clone(),
                ..full
            },
        };
        assert_same(0, &wide[0], reference);
    }
    let (stub, contexts) = q.x_into_stub(wide.iter().map(|g| &g.table));
    x_assert_stub_scalars(&stub, &full);
    x_assert_same_contexts(&contexts, &full_contexts);
    seen
}

/// Frames of `len` random letters (1 to 27: every letter but the gap) with a SEG-like mask
/// now and then.
fn frames(seed: &mut u64, n: usize, len: usize) -> Vec<QueryFrame> {
    (0..n)
        .map(|c| {
            let len = len + 13 * c;
            let masks = match c % 3 {
                0 => vec![(5, 12)],
                1 => vec![],
                _ => vec![(0, 3), (len / 2, len / 2 + 9)],
            };
            frame(residues(seed, len), masks, FRAMES[c])
        })
        .collect()
}

/// `f` on a one-thread pool and on pools of 4 and 8 threads.
fn on_pools(f: impl Fn(&crate::utils::threading::SearchPool<'_>) + Sync) {
    f(&crate::utils::threading::SearchPool::x_serial());
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    for threads in [4usize, 8] {
        crate::utils::threading::with_search_pool(threads, "tblastx", |pool| {
            assert_eq!(x_wide_threads(XWideOn::Pool(pool)), threads);
            f(pool);
            Ok(())
        })
        .expect("search pool");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:461-467,504-509,580-590
// (cited in the module comment): the chain of every cell, then BlastAaLookupFinalize's layout.
// Words of 2, 3 and 4 letters, four matrices, thresholds 0 (no neighbours), 11 and 13, one
// query of six contexts with SEG masks, a context shorter than a word, an empty one, a context
// of a repeated letter (cells far above AA_HITS_PER_CELL), and three queries of six contexts in
// groups of one, three and all contexts, on pools of 1, 4 and 8 threads.
#[test]
fn wide_tables_equal_the_filtered_full_table() {
    let mut seed = 0x3b17_5eed_0000_0004u64;
    let mut repeated = vec![1u8; 120];
    repeated.extend(residues(&mut seed, 40));
    let one_query = vec![vec![
        frame(residues(&mut seed, 260), vec![(10, 30), (200, 201)], 1),
        frame(residues(&mut seed, 3), vec![], 2),
        frame(repeated, vec![(70, 99)], 3),
        frame(residues(&mut seed, 230), vec![(0, 5)], -1),
        frame(Vec::new(), vec![], -2),
        frame(residues(&mut seed, 240), vec![], -3),
    ]];
    let three: Vec<Vec<QueryFrame>> = (0..3).map(|_| frames(&mut seed, 6, 60)).collect();
    let matrices = [
        ScoringMatrix::Blosum62,
        ScoringMatrix::Pam30,
        ScoringMatrix::Blosum45,
        ScoringMatrix::Pam250,
    ];
    let totals = std::sync::Mutex::new(Seen::default());
    on_pools(|pool| {
        for word in [2usize, 3, 4] {
            for (m, &matrix) in matrices.iter().enumerate() {
                for threshold in [0, 11, 13] {
                    // The larger thresholds at 4 letters only with the matrices of few
                    // neighbours there (BLOSUM45 and PAM250 at 11 make millions of entries).
                    if word == 4 && threshold == 11 && m >= 2 {
                        continue;
                    }
                    let seen = check(&one_query, threshold, matrix, word, None, pool);
                    // The 3-letter context has words of 2 and 3 letters, none of 4.
                    let filled = if word <= 3 { 5 } else { 4 };
                    assert_eq!(
                        seen.with_entries, filled,
                        "word {word} threshold {threshold}"
                    );
                    let mut t = totals.lock().expect("totals");
                    t.entries += seen.entries;
                    t.in_overflow += seen.in_overflow;
                    t.compacted += seen.compacted;
                    drop(t);
                    for starts in [None, Some(&[0, 3, 6, 9, 12, 15][..]), Some(&[0, 1, 7][..])] {
                        check(&three, threshold, matrix, word, starts, pool);
                    }
                    let seen = check(&three, threshold, matrix, word, Some(&[0]), pool);
                    assert_eq!(seen.with_entries, 1);
                }
            }
        }
    });
    let t = totals.into_inner().expect("totals");
    assert!(
        t.entries > 0 && t.in_overflow > 0 && t.compacted > 0,
        "{t:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:504-509,580-582 (cited at
// `x_wide_targets`). The count of `XWideWordCount` is the number of cells `x_wide_targets` lists
// for the word, and the same for the word's letters in another order (the kept count of their
// set): words of 2, 3 and 4 letters, four matrices, thresholds 0, 11 and 13 (and 1 and INT_MIN
// at 2 and 3 letters), with letters outside the 20 amino acids; a batch's count is the sum of
// its words'.
#[test]
fn wide_word_count_is_the_cells_of_the_word() {
    let mut seed = 0x3b17_5eed_0000_0011u64;
    let matrices = [
        ScoringMatrix::Blosum62,
        ScoringMatrix::Pam30,
        ScoringMatrix::Blosum45,
        ScoringMatrix::Pam250,
    ];
    for word_length in [2usize, 3, 4] {
        for &matrix in &matrices {
            for threshold in [0, 11, 13, 1, i32::MIN] {
                if word_length == 4 && (threshold == 1 || threshold == i32::MIN) {
                    continue;
                }
                let counter = XWideWordCount::new(matrix, word_length, threshold)
                    .expect("a counter of every word length of the standard table");
                let mut query = residues(&mut seed, 60);
                // B, Z, X, U, * and the gap letter in the words too.
                query.extend_from_slice(&[2, 23, 21, 24, 25, 0, 1, 2]);
                let mut sum = 0u64;
                for word in query.windows(word_length) {
                    let mut cells = Vec::new();
                    x_wide_targets(word, word_length, &counter.scores, threshold, &mut cells);
                    let counted = counter.words(word);
                    assert_eq!(
                        counted,
                        cells.len() as u64,
                        "{matrix:?} word {word:?} threshold {threshold}"
                    );
                    let mut reversed = word.to_vec();
                    reversed.reverse();
                    assert_eq!(counter.words(&reversed), counted, "{word:?} reversed");
                    assert_eq!(counter.count(&reversed), counted, "{word:?} recounted");
                    sum += counted;
                }
                assert_eq!(
                    counter.batch_words(&mut [&query[..]].into_iter()),
                    sum,
                    "{matrix:?} word length {word_length} threshold {threshold}"
                );
            }
        }
    }
    assert_eq!(
        XWideWordCount::new(ScoringMatrix::Blosum62, 4, 11)
            .expect("counter")
            .backbone_cells(),
        compute_backbone_size(4, LOOKUP_ALPHABET_SIZE, X_WIDE_CHARSIZE) as u64
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:580-590 (cited in the
// module comment). Threshold 1 (most words are neighbours) and INT_MIN (every word, NCBI's
// conversion of a threshold beyond Int4): tables of the full backbone (more than half of the
// cells used), cells with long chains, at each word length.
#[test]
fn wide_tables_with_most_or_every_word_a_neighbour() {
    let mut seed = 0x3b17_5eed_0000_0005u64;
    let query = vec![vec![
        frame(residues(&mut seed, 9), vec![], 1),
        frame(residues(&mut seed, 8), vec![(2, 4)], 2),
        frame(residues(&mut seed, 3), vec![], 3),
        frame(residues(&mut seed, 7), vec![], -1),
    ]];
    on_pools(|pool| {
        for word in [2usize, 3, 4] {
            for matrix in [ScoringMatrix::Blosum62, ScoringMatrix::Pam30] {
                let seen = check(&query, 1, matrix, word, None, pool);
                assert!(seen.with_entries >= 3);
                let seen = check(&query, i32::MIN, matrix, word, None, pool);
                // Every valid word (28 letters) of every query word.
                let cells = 28usize.pow(word as u32);
                let words: usize = [9usize, 8, 3, 7]
                    .iter()
                    .enumerate()
                    .map(|(c, &len)| {
                        if c == 1 {
                            // The mask (2, 4) (letters 2 and 3) leaves [0, 1] and [4, 7].
                            [2usize, 4]
                                .iter()
                                .map(|&l| (l + 1).saturating_sub(word))
                                .sum()
                        } else {
                            (len + 1).saturating_sub(word)
                        }
                    })
                    .sum();
                assert_eq!(seen.entries, words * cells, "word {word}");
                // Every table with entries holds every valid word: of the full backbone; the
                // context of 3 letters has no 4-letter word (an empty table, compacted).
                let filled = if word <= 3 { 4 } else { 3 };
                assert_eq!(
                    (seen.with_entries, seen.compacted),
                    (filled, 4 - filled),
                    "word {word}: every table with entries of the full backbone"
                );
                check(&query, i32::MIN, matrix, word, Some(&[0]), pool);
            }
        }
    });
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1045-1047 (cited at
// `x_group_locations`). Contexts masked from end to end, groups without a location, and a
// query without any word: the tables without entries are empty in both builders.
#[test]
fn wide_tables_of_masked_and_empty_groups() {
    let mut seed = 0x3b17_5eed_0000_0006u64;
    let masked: Vec<Vec<QueryFrame>> = vec![(0..6)
        .map(|c| {
            let masks = if c % 2 == 0 {
                vec![(0, 50)]
            } else {
                vec![(3, 9)]
            };
            frame(residues(&mut seed, 50), masks, FRAMES[c])
        })
        .collect()];
    let none: Vec<Vec<QueryFrame>> = vec![(0..6)
        .map(|c| frame(residues(&mut seed, 30), vec![(0, 30)], FRAMES[c]))
        .collect()];
    on_pools(|pool| {
        for word in [2usize, 3, 4] {
            let seen = check(&masked, 13, ScoringMatrix::Blosum62, word, None, pool);
            assert_eq!(seen.with_entries, 3);
            let seen = check(&none, 13, ScoringMatrix::Blosum62, word, None, pool);
            assert_eq!(
                (seen.entries, seen.with_entries, seen.in_overflow),
                (0, 0, 0)
            );
        }
    });
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:461-467 (cited in the
// module comment).
// Item SC9 of line NP: the table of 4-letter words of one list of all the lookup locations
// (`x_build_full_wide`, from a lookup query handed over, `x_from_prepared`; the query here is
// TBLASTX's, BLASTX's own is `blastx::seed`'s test) is the reference builder's full table field by
// field, never compacted, built on this thread and in 4 parts on pools of 1, 4 and 8 threads,
// also with stripes of 32 and of 2^16 cells; with a query of SEG
// masks, a context shorter than a word, an empty one and a repeated letter, three matrices and
// thresholds 0, 11 and 13.
#[test]
fn blastx_s_full_table_of_four_letters_is_the_reference_table() {
    let mut seed = 0x3b17_5eed_0000_0009u64;
    let mut repeated = vec![1u8; 120];
    repeated.extend(residues(&mut seed, 40));
    let query = vec![vec![
        frame(residues(&mut seed, 260), vec![(10, 30), (200, 201)], 1),
        frame(residues(&mut seed, 3), vec![], 2),
        frame(repeated, vec![(70, 99)], 3),
        frame(residues(&mut seed, 230), vec![(0, 5)], -1),
        frame(Vec::new(), vec![], -2),
        frame(residues(&mut seed, 240), vec![], -3),
    ]];
    on_pools(|pool| {
        for matrix in [
            ScoringMatrix::Blosum62,
            ScoringMatrix::Pam30,
            ScoringMatrix::Blosum45,
        ] {
            for threshold in [0, 11, 13] {
                let params = crate::stats::lookup_protein_params_ungapped(matrix);
                let (full, _) = crate::algorithm::tblastx::lookup::build_ncbi_lookup_for_profile(
                    &query, threshold, &params, true, matrix, 4,
                );
                let prepared = XPairLutQuery::x_prepare_for(&query, threshold, true, matrix, 4)
                    .expect("the joint builder covers 4 letters")
                    .prepared;
                let q = XPairLutQuery::x_from_prepared(prepared, threshold, matrix, 4);
                for parts in [1, 4] {
                    let table = pool.install(|| q.x_build_full_wide(parts));
                    x_assert_same_table_as(
                        &format!("{matrix:?} threshold {threshold} parts {parts}:"),
                        &table,
                        &full,
                    );
                    for bits in [5, 16] {
                        let tables = [q.prepared.lookup_locations.clone()];
                        let mut built = pool.install(|| {
                            q.x_build_tables_wide_with(
                                &tables,
                                XWideOn::Here(parts),
                                None,
                                Some(bits),
                                false,
                                None,
                            )
                        });
                        x_assert_same_table_as(
                            &format!(
                                "{matrix:?} threshold {threshold} parts {parts} stripes of \
                                     2^{bits} cells:"
                            ),
                            &built.pop().expect("one table").table,
                            &full,
                        );
                    }
                }
            }
        }
    });
}

// No NCBI counterpart (placement only): the full table of 4-letter words (BLASTX, BLASTP's
// `x_build_full_wide_on`, TBLASTN, TBLASTX's reference frame loop), built in 1 and 4 parts and on
// the pool, on pools of 1, 4 and 8 threads, has its backbone and overflow at `x_mapped_capacity`
// (`XWideBlocks::x_backbone`, `x_overflow`; the backbone, 14 MiB, at the capacity that glibc maps
// whatever its size) with the lists' pool (`LOSAT_X_WIDEPOOL` on, as in the tests), so that its
// free leaves glibc's mmap threshold as it is; built without the pool (`LOSAT_X_WIDEPOOL=0`), its
// backbone and overflow have their own size, as before the switch. Each is the reference
// builder's table.
#[test]
fn the_full_table_s_backbone_is_mapped_with_the_pool_only() {
    let mut seed = 0x3b17_5eed_0000_000du64;
    let query = vec![frames(&mut seed, 6, 120)];
    let matrix = ScoringMatrix::Blosum62;
    let params = crate::stats::lookup_protein_params_ungapped(matrix);
    let (full, _) = crate::algorithm::tblastx::lookup::build_ncbi_lookup_for_profile(
        &query, 11, &params, true, matrix, 4,
    );
    let prepared = XPairLutQuery::x_prepare_for(&query, 11, true, matrix, 4)
        .expect("the joint builder covers 4 letters")
        .prepared;
    let q = XPairLutQuery::x_from_prepared(prepared, 11, matrix, 4);
    on_pools(|pool| {
        let pooled = x_wide_buffers().is_some();
        for (at, with_pool, table) in [
            ("1 part", pooled, pool.install(|| q.x_build_full_wide(1))),
            ("4 parts", pooled, pool.install(|| q.x_build_full_wide(4))),
            ("on the pool", pooled, q.x_build_full_wide_on(pool)),
            (
                "1 part without the lists' pool",
                false,
                pool.install(|| q.x_build_full_wide_with(XWideOn::Here(1), None)),
            ),
            (
                "on the pool without the lists' pool",
                false,
                q.x_build_full_wide_with(XWideOn::Pool(pool), None),
            ),
        ] {
            x_assert_same_table_as(&format!("{at}:"), &table, &full);
            let bytes = table.backbone.capacity() * std::mem::size_of::<BackboneCell>();
            if !with_pool {
                assert_eq!(
                    (table.backbone.capacity(), table.overflow.capacity()),
                    (table.backbone.len(), table.overflow.len()),
                    "{at}: the backbone and overflow at their own size"
                );
            } else {
                assert_eq!(
                    (table.backbone.capacity(), table.overflow.capacity()),
                    (
                        x_mapped_capacity(
                            table.backbone.len(),
                            std::mem::size_of::<BackboneCell>()
                        ),
                        x_mapped_capacity(table.overflow.len(), std::mem::size_of::<i32>())
                    ),
                    "{at}: the backbone and overflow at the capacity of their pools"
                );
                if X_MAPPED_ALLOCATOR {
                    assert!(
                        bytes >= X_MAPPED_BYTES,
                        "{at}: a backbone of {bytes} bytes of capacity"
                    );
                }
            }
        }
    });
}

// No NCBI counterpart: the word lengths each builder takes.
#[test]
fn the_builders_cover_words_of_two_to_four_letters() {
    assert!(!x_wide_covers(0));
    assert!((1..=4).all(x_wide_covers));
    assert!(!x_wide_covers(5));
    assert!((2..=4).all(x_tables_cover));
    assert!(x_direct_covers(3) && !x_direct_covers(4));
}

/// No NCBI counterpart: the idle bound of the tests' own pools (1 GiB: every buffer they are
/// given stays).
fn x_test_idle() -> usize {
    1 << 30
}

/// No NCBI counterpart: the pools of the full table's blocks of the tests that give no table
/// back (they stay empty).
static X_TEST_BLOCKS: XWideBlocks = XWideBlocks::new(x_test_idle, x_test_idle);

/// No NCBI counterpart: every buffer the pool of `pools` lent a build went back to it or was
/// forgotten (`XPool::x_disown`, a `targets` buffer that moved as it grew), and the build freed
/// every idle buffer of the pool when its lists were made.
fn assert_none_lent_none_idle(at: &str, pools: XWideBuffers<'_>) {
    assert_eq!(
        pools.targets.x_lent_count(),
        0,
        "{at}: buffers lent and neither given back nor forgotten"
    );
    assert!(
        pools.targets.x_idle().is_empty(),
        "{at}: idle buffers left in the pool after the build"
    );
}

/// No NCBI counterpart: `built` equals `reference` table by table, every field.
fn assert_same_tables(at: &str, built: &[XPairLutGroup], reference: &[XPairLutGroup]) {
    assert_eq!(built.len(), reference.len(), "{at}: tables");
    for (g, (a, b)) in built.iter().zip(reference).enumerate() {
        assert_eq!(
            (a.q_min, a.q_max, &a.rank),
            (b.q_min, b.q_max, &b.rank),
            "{at}: table {g}"
        );
        x_assert_same_table_as(&format!("{at}: table {g}:"), &a.table, &b.table);
    }
}

// No NCBI counterpart: LOSAT_X_WIDEPOOL (placement only). The tables built in buffers of a pool
// (the test's own, so that the builds of other tests do not take them) equal those built in
// `Vec`s of their own (`=0`), every field: words of 3 and 4 letters, one table of all the
// locations and a table per context (masked contexts give empty ones), queries with SEG-like
// masks, of three queries, masked from end to end and without any word, the build in 1, 4 and 16
// parts on pools of 1, 4 and 8 threads, stripes of 32 cells and of the built-in size. A range
// takes the lists' buffer an earlier range of its build wrote, and each build leaves the pool
// empty.
#[test]
fn pooled_buffers_give_the_tables_of_vectors_of_their_own() {
    static TARGETS: XPool<u32> = XPool::new(x_test_idle);
    let pools = XWideBuffers {
        targets: &TARGETS,
        room: x_unthresholded_capacity(0, std::mem::size_of::<u32>()),
        blocks: &X_TEST_BLOCKS,
    };
    let mut seed = 0x3b17_5eed_0000_000au64;
    let one = vec![frames(&mut seed, 6, 200)];
    let three: Vec<Vec<QueryFrame>> = (0..3).map(|_| frames(&mut seed, 6, 50)).collect();
    let masked: Vec<Vec<QueryFrame>> = vec![(0..6)
        .map(|c| {
            let masks = if c % 2 == 0 {
                vec![(0, 50)]
            } else {
                vec![(3, 9)]
            };
            frame(residues(&mut seed, 50), masks, FRAMES[c])
        })
        .collect()];
    let none: Vec<Vec<QueryFrame>> = vec![(0..6)
        .map(|c| frame(residues(&mut seed, 30), vec![(0, 30)], FRAMES[c]))
        .collect()];
    let builds = std::sync::atomic::AtomicUsize::new(0);
    on_pools(|pool| {
        for word in [3usize, 4] {
            for (name, query) in [
                ("one", &one),
                ("three", &three),
                ("masked", &masked),
                ("none", &none),
            ] {
                let q =
                    XPairLutQuery::x_prepare_for(query, 11, true, ScoringMatrix::Blosum62, word)
                        .expect("the joint builder covers 3 and 4 letters");
                let all = [q.prepared.lookup_locations.clone()];
                let starts: Vec<usize> = (0..q.contexts().len()).collect();
                let per_context = q
                    .x_group_locations(&starts)
                    .expect("every location inside one group");
                // The full table's blocks with the pool are `X_TEST_BLOCKS`'s (no regions); the
                // group tables' are carved from regions, as a TBLASTX batch's.
                let regions = XRegions::new();
                for (tables, compactable, regions) in [
                    (&all[..], false, None),
                    (&per_context[..], true, Some(&regions)),
                ] {
                    for parts in [1usize, 4, 16] {
                        for bits in [None, Some(5)] {
                            let build = |buffers: Option<XWideBuffers<'_>>| {
                                pool.install(|| {
                                    q.x_build_tables_wide_with(
                                        tables,
                                        XWideOn::Here(parts),
                                        regions,
                                        bits,
                                        compactable,
                                        buffers,
                                    )
                                })
                            };
                            let own = build(None);
                            let pooled = build(Some(pools));
                            builds.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            let at = format!(
                                "word {word} {name} {} tables, {parts} parts, stripes {bits:?}",
                                tables.len()
                            );
                            assert_same_tables(&at, &pooled, &own);
                            assert_none_lent_none_idle(&at, pools);
                        }
                    }
                }
            }
        }
    });
    assert!(builds.into_inner() > 1);
}

// No NCBI counterpart: LOSAT_X_WIDEPOOL. A range whose lists pass the room of the buffer its pool
// lent it (the pool forgets the buffer, which then grows as a `Vec` does) gives the table of
// `Vec`s of their own, also when the grown buffer is lent again to the next range: every
// 3-letter word a neighbour of every query word (threshold INT_MIN: 28^3 cells a source), its
// sources in 4 ranges on one thread, a room of `X_MAPPED_FROM` bytes, and in the pool before the
// first build a buffer of that room whose every element was written.
#[test]
fn a_range_past_its_lent_room_gives_the_same_table() {
    static TARGETS: XPool<u32> = XPool::new(x_test_idle);
    let room = X_MAPPED_FROM / std::mem::size_of::<u32>();
    let mut written = vec![u32::MAX; room];
    assert_eq!(written.capacity(), room);
    TARGETS.give(&mut written);
    let pools = XWideBuffers {
        targets: &TARGETS,
        room,
        blocks: &X_TEST_BLOCKS,
    };
    let mut seed = 0x3b17_5eed_0000_000bu64;
    let query = vec![vec![frame(residues(&mut seed, 60), vec![], 1)]];
    let q = XPairLutQuery::x_prepare_for(&query, i32::MIN, true, ScoringMatrix::Blosum62, 3)
        .expect("a builder covers 3 letters");
    let tables = [q.prepared.lookup_locations.clone()];
    // Each source lists every cell, and each of the 4 ranges holds at least a quarter of the
    // sources: more than the room.
    let sources = XWideSources::new(&q.prepared.concat_query, &tables, 3);
    assert!(sources.cells.len() / 4 * 28usize.pow(3) > room);
    let serial = crate::utils::threading::SearchPool::x_serial();
    let build = |buffers: Option<XWideBuffers<'_>>| {
        serial.install(|| {
            q.x_build_tables_wide_with(&tables, XWideOn::Here(1), None, None, false, buffers)
        })
    };
    let own = build(None);
    assert_eq!(x_wide_threads(XWideOn::Here(1)), 1);
    for round in 0..2 {
        let at = format!("round {round}");
        assert_same_tables(&at, &build(Some(pools)), &own);
        assert_none_lent_none_idle(&at, pools);
    }
}

// No NCBI counterpart: LOSAT_X_WIDEPOOL's pool (64-bit Linux with glibc; elsewhere it keeps
// nothing). A build on one thread (4 ranges, one after another, each taking the `targets` buffer
// the range before gave back) frees the pool's idle buffers when its lists are made: the buffer
// the pool held before it (made with the room glibc maps whatever its size, as a range makes one)
// and those its ranges gave back. No buffer is lent after it, the next build, of the same table,
// finds the pool empty, and both give the table of `Vec`s of their own.
#[test]
fn a_build_leaves_no_buffer_to_the_next() {
    static TARGETS: XPool<u32> = XPool::new(x_test_idle);
    let room = x_unthresholded_capacity(0, std::mem::size_of::<u32>());
    let pools = XWideBuffers {
        targets: &TARGETS,
        room,
        blocks: &X_TEST_BLOCKS,
    };
    let mut idle: Vec<u32> = Vec::with_capacity(room);
    TARGETS.give(&mut idle);
    assert_eq!(TARGETS.x_idle().len(), usize::from(X_MAPPED_ALLOCATOR));
    let mut seed = 0x3b17_5eed_0000_000cu64;
    let query = vec![frames(&mut seed, 6, 120)];
    let q = XPairLutQuery::x_prepare_for(&query, 11, true, ScoringMatrix::Blosum62, 4)
        .expect("the joint builder covers 4 letters");
    let tables = [q.prepared.lookup_locations.clone()];
    let serial = crate::utils::threading::SearchPool::x_serial();
    let build = |buffers: Option<XWideBuffers<'_>>| {
        serial.install(|| {
            q.x_build_tables_wide_with(&tables, XWideOn::Here(1), None, None, false, buffers)
        })
    };
    let own = build(None);
    assert_eq!(x_wide_threads(XWideOn::Here(1)), 1);
    for at in ["first build", "second build"] {
        assert_same_tables(at, &build(Some(pools)), &own);
        // The pool lent nothing and holds no idle buffer.
        assert_none_lent_none_idle(at, pools);
    }
}

// A dropped full table's mapped backbone and overflow (`XWideBlocks::x_give_back`) go to the next
// build, which takes them (the same addresses) and makes the same table; pools that no build has
// asked for a block keep nothing, and a block over its pool's bound is freed and not counted kept;
// a kept overflow is shrunk or grown to the capacity a new one would have, and the pages it keeps
// resident count when it is given back. Elsewhere than glibc nothing is kept.
#[test]
fn a_dropped_table_s_blocks_go_to_the_next_build() {
    fn one_mib() -> usize {
        1 << 20
    }
    static TARGETS: XPool<u32> = XPool::new(x_test_idle);
    static BLOCKS: XWideBlocks = XWideBlocks::new(x_test_idle, x_test_idle);
    static UNTAKEN: XWideBlocks = XWideBlocks::new(x_test_idle, x_test_idle);
    // Its overflows' bound is below the table's overflow.
    static TIGHT: XWideBlocks = XWideBlocks::new(x_test_idle, one_mib);
    let pools = XWideBuffers {
        targets: &TARGETS,
        room: x_unthresholded_capacity(0, std::mem::size_of::<u32>()),
        blocks: &BLOCKS,
    };
    // Every word a neighbour: each cell holds the 5 words of the 8 letters, all in the overflow
    // (5 x 28^4 entries, 12 MiB).
    let mut seed = 0x3b17_5eed_0000_000eu64;
    let query = vec![vec![frame(residues(&mut seed, 8), vec![], 1)]];
    let matrix = ScoringMatrix::Blosum62;
    let params = crate::stats::lookup_protein_params_ungapped(matrix);
    let (full, _) = crate::algorithm::tblastx::lookup::build_ncbi_lookup_for_profile(
        &query,
        i32::MIN,
        &params,
        true,
        matrix,
        4,
    );
    assert!(full.overflow.len() * std::mem::size_of::<i32>() >= X_MAPPED_FROM);
    let prepared = XPairLutQuery::x_prepare_for(&query, i32::MIN, true, matrix, 4)
        .expect("the joint builder covers 4 letters")
        .prepared;
    let q = XPairLutQuery::x_from_prepared(prepared, i32::MIN, matrix, 4);
    let serial = crate::utils::threading::SearchPool::x_serial();
    let build = || serial.install(|| q.x_build_full_wide_with(XWideOn::Here(1), Some(pools)));
    let mut first = build();
    x_assert_same_table_as("first build:", &first, &full);
    let blocks = (first.backbone.as_ptr(), first.overflow.as_ptr());
    let capacities = (first.backbone.capacity(), first.overflow.capacity());
    assert_eq!(UNTAKEN.x_give_back(&mut first), 0);
    assert_eq!(
        (first.backbone.capacity(), first.overflow.capacity()),
        capacities,
        "pools no build asked keep nothing"
    );
    // The overflow (12 MiB touched) over the tight pool's bound is freed at once: only the
    // backbone counts as kept (`[X_STATS] WIDEPOOL kept=`).
    let mut tight = build();
    TIGHT
        .takes
        .store(true, std::sync::atomic::Ordering::Relaxed);
    assert_eq!(
        TIGHT.x_give_back(&mut tight),
        usize::from(X_MAPPED_ALLOCATOR)
    );
    assert_eq!(
        (
            tight.backbone.capacity() == 0,
            tight.overflow.capacity() == 0
        ),
        (X_MAPPED_ALLOCATOR, X_MAPPED_ALLOCATOR)
    );
    assert_eq!(
        (
            TIGHT.backbones.x_idle_count(),
            TIGHT.overflows.x_idle_count()
        ),
        (usize::from(X_MAPPED_ALLOCATOR), 0)
    );
    TIGHT.backbones.x_clear_idle();
    drop(tight);
    assert_eq!(
        BLOCKS.x_give_back(&mut first),
        2 * usize::from(X_MAPPED_ALLOCATOR)
    );
    assert_eq!(
        (
            first.backbone.capacity() == 0,
            first.overflow.capacity() == 0
        ),
        (X_MAPPED_ALLOCATOR, X_MAPPED_ALLOCATOR),
        "the mapped blocks are kept"
    );
    drop(first);
    let mut second = build();
    x_assert_same_table_as("second build:", &second, &full);
    if !X_MAPPED_ALLOCATOR {
        return;
    }
    assert_eq!(
        (second.backbone.as_ptr(), second.overflow.as_ptr()),
        blocks,
        "the next build takes the kept blocks"
    );
    assert_eq!(
        BLOCKS.backbones.x_idle().len() + BLOCKS.overflows.x_idle().len(),
        0
    );
    // A kept overflow larger than a new one is shrunk to its capacity, a smaller one grown; given
    // back empty, the shrunk one counts the touched pages it keeps (its capacity's: all of them
    // were touched), not its length.
    let floor = X_MAPPED_BYTES.div_ceil(std::mem::size_of::<i32>());
    // The taken overflow is dropped, not given back: its pool forgets it.
    BLOCKS.overflows.x_disown(&second.overflow);
    let mut larger = Vec::with_capacity(2 * floor);
    larger.resize(2 * floor, 7);
    second.overflow = XStore::from(larger);
    assert_eq!(BLOCKS.x_give_back(&mut second), 2);
    // An overflow of 1 MiB, the least that is mapped.
    let small = X_MAPPED_FROM / std::mem::size_of::<i32>();
    let mut shrunk = BLOCKS.x_overflow(small);
    assert_eq!((shrunk.len(), shrunk.capacity()), (small, floor));
    let shrunk_addr = shrunk.as_ptr() as usize;
    shrunk.fill(std::mem::MaybeUninit::new(0));
    // SAFETY: every element was written above.
    second.overflow = unsafe { shrunk.x_assume_init() };
    assert_eq!(BLOCKS.x_give_back(&mut second), 1);
    assert_eq!(
        BLOCKS.overflows.x_idle(),
        [(shrunk_addr, floor, floor * std::mem::size_of::<i32>())]
    );
    let grown = BLOCKS.x_overflow(3 * floor);
    assert_eq!(grown.len(), 3 * floor);
    assert!(grown.capacity() >= 3 * floor);
    assert!(BLOCKS.overflows.x_idle().is_empty());
    assert_eq!(BLOCKS.overflows.x_lent_count(), 1);
}

// A table whose backbone and overflow are blocks of regions (as TBLASTX's group tables are) gives
// none of them to the pools, also at glibc's ceiling or more, where pools that a build asked keep
// a vector: the blocks stay with the table, to be freed with their regions
// (`XStore::x_into_heap_vec`), and the pools stay empty.
#[test]
fn blocks_of_regions_are_never_kept() {
    static BLOCKS: XWideBlocks = XWideBlocks::new(x_test_idle, x_test_idle);
    BLOCKS
        .takes
        .store(true, std::sync::atomic::Ordering::Relaxed);
    let mut seed = 0x3b17_5eed_0000_000fu64;
    let query = vec![frames(&mut seed, 6, 30)];
    let matrix = ScoringMatrix::Blosum62;
    let params = crate::stats::lookup_protein_params_ungapped(matrix);
    let (mut table, _) = crate::algorithm::tblastx::lookup::build_ncbi_lookup_for_profile(
        &query, 11, &params, true, matrix, 4,
    );
    let regions = XRegions::new();
    table.backbone = XStore::x_zeroed(
        &regions,
        X_MAPPED_BYTES.div_ceil(std::mem::size_of::<BackboneCell>()),
    );
    table.overflow = XStore::x_zeroed(
        &regions,
        X_MAPPED_BYTES.div_ceil(std::mem::size_of::<i32>()),
    );
    let blocks = (table.backbone.as_ptr(), table.overflow.as_ptr());
    let lens = (table.backbone.len(), table.overflow.len());
    assert_eq!(BLOCKS.x_give_back(&mut table), 0);
    assert_eq!(
        (table.backbone.as_ptr(), table.overflow.as_ptr()),
        blocks,
        "the blocks stay with the table"
    );
    assert_eq!((table.backbone.len(), table.overflow.len()), lens);
    assert_eq!(
        (
            BLOCKS.backbones.x_idle_count(),
            BLOCKS.overflows.x_idle_count()
        ),
        (0, 0)
    );
}

// `x_wide_free`'s channel holds one at most: a second send while the first waits is given back,
// for its caller to free at once, and so is a send once the thread is gone.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn a_full_free_channel_gives_the_scratch_back_to_free_at_once() {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Arc;
    struct Counted(Arc<AtomicUsize>);
    impl Drop for Counted {
        fn drop(&mut self) {
            self.0.fetch_add(1, Ordering::SeqCst);
        }
    }
    let dropped = Arc::new(AtomicUsize::new(0));
    let (to_free, freed) = x_wide_free_channel();
    assert!(x_wide_send_free(&to_free, Box::new(Counted(dropped.clone()))).is_none());
    let back = x_wide_send_free(&to_free, Box::new(Counted(dropped.clone())));
    assert!(back.is_some(), "the channel holds one at most");
    assert_eq!(dropped.load(Ordering::SeqCst), 0);
    drop(back);
    assert_eq!(dropped.load(Ordering::SeqCst), 1);
    drop(freed.recv().expect("the first send waits in the channel"));
    assert_eq!(dropped.load(Ordering::SeqCst), 2);
    drop(freed);
    let back = x_wide_send_free(&to_free, Box::new(Counted(dropped.clone())));
    assert!(back.is_some(), "no thread: given back");
    drop(back);
    assert_eq!(dropped.load(Ordering::SeqCst), 3);
}

// `x_wide_free_thread` frees what it is sent, on a thread of its own (`losat-free`); what
// `x_wide_free` is given is freed (there, or at once where its channel is full).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn the_free_thread_frees_what_it_is_sent() {
    use std::sync::mpsc::{channel, Sender};
    use std::time::Duration;
    struct Signal(Sender<Option<String>>);
    impl Drop for Signal {
        fn drop(&mut self) {
            let _ = self.0.send(std::thread::current().name().map(String::from));
        }
    }
    let (tx, rx) = channel();
    let to_free = x_wide_free_thread().expect("the thread starts");
    assert!(x_wide_send_free(&to_free, Box::new(Signal(tx.clone()))).is_none());
    let on = rx.recv_timeout(Duration::from_secs(60)).expect("freed");
    assert_eq!(on.as_deref(), Some("losat-free"));
    x_wide_free(Signal(tx));
    assert!(rx.recv_timeout(Duration::from_secs(60)).is_ok(), "freed");
}
