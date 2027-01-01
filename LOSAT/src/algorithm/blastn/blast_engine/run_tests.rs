use super::*;

// No NCBI counterpart (a check of the scans' reads): every megablast scan
// (`scan_subject_kmers_range_mb_*`, which read their three or four bytes with one test of the
// length, `x_be_bytes`, or none in the rounds `x_whole_rounds` counts) gives, for random packed subjects (with and without a byte past the
// last base) and ranges from every offset modulo 4, the words at `start`, `start + scan_step`,
// ... up to `end`, each the word `packed_kmer_at` reads there; the scan of any stride also for
// a masked subject (no aligned read), and its aligned read from aligned starts. The stride-2
// scans of 9 and 10 bases take even starts only (NCBI's s_MBScanSubject_9_2 and _10_2 enter at
// an offset of 0 or 2 modulo 4, blast_nascan.c:1733, 1863).
#[test]
fn the_megablast_scans_give_the_word_at_each_step_of_their_range() {
    let mut seed = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed as usize
    };
    macro_rules! got {
        ($scan:expr) => {{
            let mut got = Vec::new();
            $scan(&mut |pos: usize, kmer: u64| {
                got.push((pos, kmer));
                true
            });
            got
        }};
    }
    let mut checked = 0usize;
    for round in 0..4000 {
        let len = 12 + next() % 150;
        let packed: Vec<u8> = (0..len.div_ceil(COMPRESSION_RATIO) + round % 2)
            .map(|_| next() as u8)
            .collect();
        let p = packed.as_slice();
        // `m`: the starts a scan takes are multiples of `m` (NCBI's stride-2 scans of 9 and 10
        // bases start on an even offset, its aligned read on a byte).
        let range = |lut: usize, m: usize, next: &mut dyn FnMut() -> usize| {
            let last = len - lut;
            let mut start = next() % (last + 1);
            start -= start % m;
            (start, start + next() % (last - start + 1))
        };
        let want = |lut: usize, step: usize, (start, end): (usize, usize)| -> Vec<(usize, u64)> {
            (start..=end)
                .step_by(step)
                .map(|pos| (pos, packed_kmer_at(p, pos, lut)))
                .collect()
        };
        type Scan = fn(&[u8], usize, usize, usize, usize, &mut dyn FnMut(usize, u64) -> bool);
        let fixed: [(usize, usize, Scan); 9] = [
            (9, 1, |p, l, s, a, b, f| {
                scan_subject_kmers_range_mb_9_1(p, l, s, a, b, &mut |x, y| f(x, y))
            }),
            (9, 2, |p, l, s, a, b, f| {
                scan_subject_kmers_range_mb_9_2(p, l, s, a, b, &mut |x, y| f(x, y))
            }),
            (10, 1, |p, l, s, a, b, f| {
                scan_subject_kmers_range_mb_10_1(p, l, s, a, b, &mut |x, y| f(x, y))
            }),
            (10, 2, |p, l, s, a, b, f| {
                scan_subject_kmers_range_mb_10_2(p, l, s, a, b, &mut |x, y| f(x, y))
            }),
            (10, 3, |p, l, s, a, b, f| {
                scan_subject_kmers_range_mb_10_3(p, l, s, a, b, &mut |x, y| f(x, y))
            }),
            (11, 1, |p, l, s, a, b, f| {
                scan_subject_kmers_range_mb_11_1mod4(p, l, s, a, b, &mut |x, y| f(x, y))
            }),
            (11, 2, |p, l, s, a, b, f| {
                scan_subject_kmers_range_mb_11_2mod4(p, l, s, a, b, &mut |x, y| f(x, y))
            }),
            (11, 3, |p, l, s, a, b, f| {
                scan_subject_kmers_range_mb_11_3mod4(p, l, s, a, b, &mut |x, y| f(x, y))
            }),
            (11, 1, |p, l, s, a, b, f| {
                scan_subject_kmers_range_mb_11_1mod4(p, l, s, a, b, &mut |x, y| f(x, y))
            }),
        ];
        for (i, &(lut, base_step, scan)) in fixed.iter().enumerate() {
            // The 11-base scans take any stride of their class modulo 4 (the last row: 17).
            let step = if lut == 11 {
                base_step + 4 * (next() % 5)
            } else {
                base_step
            };
            let step = if i == 8 { 17 } else { step };
            let m = if base_step == 2 && lut < 11 { 2 } else { 1 };
            // A random range, and the whole subject from each offset modulo 4 that the scan
            // takes (the rounds of `x_whole_rounds` up to the last byte, then the tail).
            let r = range(lut, m, &mut next);
            let whole = (0..COMPRESSION_RATIO).step_by(m).map(|s| (s, len - lut));
            for r in std::iter::once(r).chain(whole.filter(|&(s, last)| s <= last)) {
                let got =
                    got!(|f: &mut dyn FnMut(usize, u64) -> bool| scan(p, len, step, r.0, r.1, f));
                assert_eq!(
                    got,
                    want(lut, step, r),
                    "lut {lut} step {step} range {r:?} len {len}"
                );
                checked += got.len();
            }
        }
        for lut in 9..=12 {
            for step in [1 + next() % 24, 4 * (1 + next() % 6)] {
                for masked in [false, true] {
                    let aligned = step % COMPRESSION_RATIO == 0 && !masked;
                    let r = range(lut, if aligned { COMPRESSION_RATIO } else { 1 }, &mut next);
                    let got = got!(|f: &mut dyn FnMut(usize, u64) -> bool| {
                        scan_subject_kmers_range_mb_any(
                            p,
                            len,
                            lut,
                            step,
                            masked,
                            r.0,
                            r.1,
                            &mut |x, y| f(x, y),
                        )
                    });
                    assert_eq!(
                        got,
                        want(lut, step, r),
                        "any: lut {lut} step {step} masked {masked} range {r:?} len {len}"
                    );
                    checked += got.len();
                }
            }
        }
    }
    assert!(checked > 400_000, "{checked} words");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1647-1668 (cited at
// `scan_subject_kmers_with_ranges`); SURVEY §10 of M4a-2, review 1 T3 of M4a-2a. With
// `-db_soft_mask` every database sequence is a masked subject, those without masks too
// (decision D3: `subject_masked` is the option, seqsrc_seqdb.cpp:399-405): its one range
// `[0, length)` is scanned from `word_length - lut_word_length` with the scanner of any
// stride, where an unmasked subject is scanned from 0 with the scanner of the lookup width
// and stride (the aligned one of a stride of four bases). Both visit every `scan_step`-th
// offset to `length - lut_word_length`.
#[test]
fn a_masked_subject_without_masks_starts_its_scan_after_the_word_s_head() {
    let letters: Vec<u8> = (0..403u32)
        .map(|i| b"ACGT"[((i * 7 + i / 3 + i / 11) % 4) as usize])
        .collect();
    let packed = crate::core::blast_encoding::encode_subject_ncbi2na_packed(&letters);
    let length = letters.len();
    let whole = [(0i32, length as i32)];
    // (word_length, lut_word_length, scan_step): megablast with lookup widths 11 and 12,
    // blastn (8-base lookup, aligned scan), blastn-short (7 and 7).
    for (word_length, lut_word_length, scan_step) in
        [(28, 11, 18), (28, 12, 17), (11, 8, 4), (7, 7, 1)]
    {
        let starts = |masked: bool| {
            let mut starts = Vec::new();
            scan_subject_kmers_with_ranges(
                &packed,
                length,
                word_length,
                lut_word_length,
                scan_step,
                &whole,
                masked,
                select_mb_scan_kind(lut_word_length, scan_step, masked),
                (),
                |start, _, _| starts.push(start),
            );
            starts
        };
        let last = length - lut_word_length;
        let case = (word_length, lut_word_length, scan_step);
        assert_eq!(
            starts(false),
            (0..=last).step_by(scan_step).collect::<Vec<_>>(),
            "unmasked {case:?}"
        );
        assert_eq!(
            starts(true),
            (word_length - lut_word_length..=last)
                .step_by(scan_step)
                .collect::<Vec<_>>(),
            "masked {case:?}"
        );
    }
}

// `-soft_masking false`: each context's masks become Ns in the buffer (the minus context's
// are its own, already reversed), the returned copy keeps the letters, and the contexts no
// longer hold their masks; without any mask nothing is copied and nothing changes.
#[test]
fn the_masks_are_written_into_the_searched_query() {
    let context = |offset: i32, len: usize, masks: Vec<MaskedInterval>| QueryContext {
        query_idx: 0,
        frame: if offset == 0 { 1 } else { -1 },
        query_offset: offset,
        len,
        masks,
    };
    let plus = vec![MaskedInterval::new(1, 3)];
    let minus = reverse_mask_intervals(&plus, 5);
    let buffer = vec![15, 0, 1, 2, 3, 0, 15, 3, 2, 1, 0, 3, 15];
    let mut searched = buffer.clone();
    let mut contexts = vec![context(0, 5, plus.clone()), context(6, 5, minus.clone())];
    let nomask = mask_query_letters(&mut searched, &mut contexts, &[plus, minus]);
    assert_eq!(nomask.as_deref(), Some(buffer.as_slice()));
    assert_eq!(searched, [15, 0, 14, 14, 3, 0, 15, 3, 2, 14, 14, 3, 15]);
    assert!(contexts.iter().all(|context| context.masks.is_empty()));

    let mut searched = buffer.clone();
    let mut contexts = vec![context(0, 5, Vec::new()), context(6, 5, Vec::new())];
    let nomask = mask_query_letters(&mut searched, &mut contexts, &[Vec::new(), Vec::new()]);
    assert!(nomask.is_none());
    assert_eq!(searched, buffer);
}

// QueryContextIndex answers the value of `direct_map` at every offset, through whichever form
// the layout allows (LOSAT_X_CTXO1: division, or the block table, here with the
// runs for its crowded blocks in the second case: a query of 3 letters among 500 of 300).
#[test]
fn the_context_index_answers_the_table_at_every_offset() {
    let mut crowded = vec![300usize; 1000];
    crowded[200] = 3;
    crowded[201] = 3;
    crowded.extend([0, 0]);
    for (case, lengths) in [
        vec![24usize; 40],
        crowded,
        vec![0, 0, 18, 18, 30, 30, 25, 25, 19, 19],
        vec![5000, 5000],
    ]
    .into_iter()
    .enumerate()
    {
        let mut contexts = Vec::new();
        let mut offset = 0usize;
        for (i, &len) in lengths.iter().enumerate() {
            contexts.push(QueryContext {
                query_idx: (i / 2) as u32,
                frame: if i % 2 == 0 { 1 } else { -1 },
                query_offset: offset as i32,
                len,
                masks: Vec::new(),
            });
            offset += if len == 0 { 0 } else { len + 1 };
        }
        let total = contexts
            .iter()
            .map(|c| c.query_offset as usize + c.len)
            .max()
            .unwrap();
        let mut table = vec![0usize; total];
        for (idx, c) in contexts.iter().enumerate() {
            let start = c.query_offset as usize;
            table[start..start + c.len].fill(idx);
        }
        let index = QueryContextIndex::new(&contexts, false);
        if case == 1 {
            if let Some(o1) = &index.x_o1 {
                assert!(o1.needs_runs() && !index.x_ranges.is_empty());
            }
        }
        for (n, &want) in table.iter().enumerate() {
            assert_eq!(
                index.context_for_offset(n),
                want,
                "offset {n} of {lengths:?}"
            );
        }
        // past the table: NCBI's search, as before the forms
        for n in total..total + 40 {
            assert_eq!(index.context_for_offset(n), bsearch_context_info(n, &index));
        }
    }
}

/// The records of a FASTA text as NCBI's reader reads them (`config`).
fn reader_records(fasta: &str, config: ReaderConfig) -> Vec<FastaRecord> {
    crate::blastinput::fasta_reader::read_all(
        &mut FastaInputSource::from_bytes(fasta.as_bytes(), config),
        &mut |_| Ok(()),
    )
    .unwrap()
}

/// The query buffer as it was built from per-context IUPAC copies: every context encoded
/// on its own, then copied into the block and into the block with sentinels.
fn query_buffers_from_context_copies(
    queries: &[&[u8]],
    offsets: &[i32],
    concat_len: usize,
) -> (Vec<u8>, Vec<u8>) {
    let mut logical = vec![NUCL_SENTINEL; concat_len];
    let mut with_sentinels = vec![NUCL_SENTINEL; concat_len + 2];
    for (q, seq) in queries.iter().enumerate() {
        let contexts = [
            encode_iupac_to_blastna(seq),
            encode_iupac_to_blastna(&super::super::super::lookup::reverse_complement(seq)),
        ];
        for (encoded, &offset) in contexts.iter().zip(&offsets[2 * q..2 * q + 2]) {
            let start = offset.max(0) as usize;
            let end = start.saturating_add(encoded.len());
            if start >= end || end > logical.len() {
                continue;
            }
            logical[start..end].copy_from_slice(encoded);
            with_sentinels[start + 1..end + 1].copy_from_slice(encoded);
        }
    }
    (logical, with_sentinels)
}

// One buffer written context by context equals the two buffers of the IUPAC copies,
// with an empty query (no room) between queries and letters of both cases.
#[test]
fn kept_query_buffer_equals_a_new_one() {
    // (letters, offsets, concatenated length) of a batch of `queries`, laid out as above.
    let layout = |queries: &[&[u8]]| {
        let mut offsets = Vec::new();
        let mut at = 0usize;
        let room = |length: usize| if length == 0 { 0 } else { length + 1 };
        for seq in queries {
            offsets.push(at as i32);
            at += room(seq.len());
            offsets.push(at as i32);
            at += room(seq.len());
        }
        (offsets, at - 1)
    };
    let (long, mid) = (vec![b'G'; 3 << 20], vec![b'c'; 1 << 20]);
    let huge = vec![b'T'; 17 << 20];
    let batches: [Vec<&[u8]>; 8] = [
        vec![&b"ACGTTGCAAC"[..], &b"acgtnRYKMSWBDHVNu-acgt"[..]],
        vec![&b"A"[..]],
        vec![&long[..], &b"TTTT"[..]],
        vec![&mid[..], &b"GA"[..]],
        vec![&b"GGGGCCCCTTTTAAAAccgg*0"[..], &b""[..], &b"CA"[..]],
        vec![&long[..]],
        vec![&huge[..], &b"G"[..]],
        vec![&b"ACGT"[..]],
    ];
    let mut keep = Vec::new();
    let mut blocks = Vec::new();
    for queries in &batches {
        let (offsets, concat_len) = layout(&queries[..]);
        fill_query_blastna_buffer(&queries[..], &offsets, concat_len, &mut keep);
        assert_eq!(
            keep,
            build_query_blastna_buffer(&queries[..], &offsets, concat_len)
        );
        blocks.push((keep.as_ptr(), keep.capacity()));
        for strand in [QueryStrand::Plus, QueryStrand::Minus] {
            let mut kept = keep.clone();
            kept.extend_from_slice(b"stale bytes past the length");
            fill_strand_query_blastna_buffer(&queries[..], &offsets, concat_len, strand, &mut kept);
            assert_eq!(
                kept,
                build_strand_query_blastna_buffer(&queries[..], &offsets, concat_len, strand)
            );
        }
    }
    if crate::utils::x_mapped::X_MAPPED_ALLOCATOR {
        // the 3 MiB batch made a mapped buffer; the shorter one of the same class, the batch
        // below 1 MiB and the next 3 MiB batch wrote the same block again (it is not mapped
        // again); the 34 MiB batch, past the ceiling, took a block of its own length, and the
        // short batch after it did not keep that block
        assert!(blocks[2].1 > 32 << 20);
        assert_eq!(blocks[3], blocks[2]);
        assert_eq!(blocks[4], blocks[2]);
        assert_eq!(blocks[5], blocks[2]);
        assert!(blocks[6].1 > blocks[2].1);
        assert!(blocks[7].1 < 1 << 20);
    }
}

#[test]
fn query_buffer_equals_the_buffers_of_the_context_copies() {
    let queries: [&[u8]; 5] = [
        b"ACGTTGCAAC",
        b"",
        b"acgtnRYKMSWBDHVNu-acgt",
        b"A",
        b"GGGGCCCCTTTTAAAAccgg*0",
    ];
    let mut offsets = Vec::new();
    let mut at = 0usize;
    let room = |length: usize| if length == 0 { 0 } else { length + 1 };
    for seq in &queries {
        offsets.push(at as i32);
        at += room(seq.len());
        offsets.push(at as i32);
        at += room(seq.len());
    }
    let concat_len = at - 1;
    let (logical, with_sentinels) =
        query_buffers_from_context_copies(&queries, &offsets, concat_len);
    let buffer = build_query_blastna_buffer(&queries[..], &offsets, concat_len);
    assert_eq!(buffer, with_sentinels);
    assert_eq!(&buffer[1..concat_len + 1], logical.as_slice());
    assert_eq!(
        (buffer[0], buffer[concat_len + 1]),
        (NUCL_SENTINEL, NUCL_SENTINEL)
    );
}

/// The contexts of `lengths` (query letters) searched on `strand`: offset and length of
/// each of the two contexts of a query, laid out as NCBI's `s_QueryInfo_SetContext` does.
fn strand_contexts(lengths: &[usize], strand: QueryStrand) -> Vec<QueryContext> {
    let (plus_on, minus_on) = strand.searched();
    let room = |length: usize| if length == 0 { 0 } else { length + 1 };
    let mut contexts = Vec::new();
    let mut at = 0usize;
    for (q, &length) in lengths.iter().enumerate() {
        for (frame, on) in [(1, plus_on), (-1, minus_on)] {
            let len = if on { length } else { 0 };
            contexts.push(QueryContext {
                query_idx: q as u32,
                frame,
                query_offset: at as i32,
                len,
                masks: Vec::new(),
            });
            at += room(len);
        }
    }
    contexts
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:71-81,229-243
// The buffer of a search of one strand holds only the contexts of that strand, each
// followed by a sentinel, and equals the one laid out naively; queries of 10, 3, 10
// letters and an empty query.
#[test]
fn a_single_strand_query_buffer_holds_only_the_strand_it_searches() {
    let queries: [&[u8]; 5] = [b"ACGTTGCAAC", b"ACN", b"", b"GGRYCCTTAA", b"T"];
    for strand in [QueryStrand::Plus, QueryStrand::Minus] {
        let lengths: Vec<usize> = queries.iter().map(|q| q.len()).collect();
        let contexts = strand_contexts(&lengths, strand);
        let offsets: Vec<i32> = contexts.iter().map(|c| c.query_offset).collect();
        let last = contexts.last().unwrap();
        let concat_len =
            (last.query_offset as usize + last.len + if last.len == 0 { 1 } else { 2 })
                .saturating_sub(2);
        // the naive buffer: a sentinel, then each searched context and a sentinel
        let mut naive = vec![NUCL_SENTINEL];
        for letters in &queries {
            if letters.is_empty() {
                continue;
            }
            let encoded = if strand == QueryStrand::Plus {
                encode_iupac_to_blastna(letters)
            } else {
                encode_iupac_to_blastna(&super::super::super::lookup::reverse_complement(letters))
            };
            naive.extend(encoded);
            naive.push(NUCL_SENTINEL);
        }
        assert_eq!(naive.len(), concat_len + 2, "{strand:?}");
        let buffer = build_strand_query_blastna_buffer(&queries[..], &offsets, concat_len, strand);
        assert_eq!(buffer, naive, "{strand:?}");
    }
    // an empty query alone, and a single query, build a block of sentinels / its letters
    let buffer =
        build_strand_query_blastna_buffer(&[&b"AC"[..]][..], &[0, 3], 2, QueryStrand::Plus);
    assert_eq!(buffer, [NUCL_SENTINEL, 0, 1, NUCL_SENTINEL]);
    let buffer =
        build_strand_query_blastna_buffer(&[&b"AC"[..]][..], &[0, 0], 2, QueryStrand::Minus);
    assert_eq!(buffer, [NUCL_SENTINEL, 2, 3, NUCL_SENTINEL]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:219-243
// With one strand searched the context of every offset inside a valid context is that
// context, through the index (whichever form the environment chooses), the table, the
// runs, the constant-time form and `bsearch_context_info` (with `min_length` 0).
#[test]
fn a_single_strand_layout_maps_every_offset_to_its_context() {
    for lengths in [
        vec![10usize, 3, 10],
        vec![10, 3, 0, 10, 1],
        vec![0, 7, 7, 7],
        vec![5000, 17, 5000, 2],
        vec![1],
    ] {
        for strand in [QueryStrand::Plus, QueryStrand::Minus, QueryStrand::Both] {
            let contexts = strand_contexts(&lengths, strand);
            let index = QueryContextIndex::new(&contexts, strand != QueryStrand::Both);
            let total = contexts
                .iter()
                .map(|c| c.query_offset as usize + c.len)
                .max()
                .unwrap();
            let o1 = x_ctx_o1::CtxO1::build(&contexts, total);
            for (idx, ctx) in contexts.iter().enumerate() {
                for n in ctx.query_offset as usize..ctx.query_offset as usize + ctx.len {
                    let want = (idx, format!("{lengths:?} {strand:?} offset {n}"));
                    assert_eq!(index.context_for_offset(n), want.0, "{}", want.1);
                    // (With both strands NCBI's bounds of `min_length` need every query to
                    // have letters; the one-strand layouts have `min_length` 0.)
                    if strand != QueryStrand::Both || lengths.iter().all(|&len| len > 0) {
                        assert_eq!(bsearch_context_info(n, &index), want.0, "{}", want.1);
                    }
                    if !index.direct_map.is_empty() {
                        assert_eq!(index.direct_map[n] as usize, want.0, "{}", want.1);
                    }
                    if index.x_total_len > n {
                        assert_eq!(index.x_direct(n), want.0, "{}", want.1);
                    }
                    if let Some(o1) = &o1 {
                        if let Some(context) = o1.get(n) {
                            assert_eq!(context, want.0, "{}", want.1);
                        }
                    }
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:225-229
// The diagonal hash starts above 8000 on the LAST context's end: with `-strand plus` that
// is the empty minus context, one past the plus context, so a query of exactly 8000 letters
// takes the hash; with `minus` the last context is the searched one; with both strands the
// value is odd (two contexts and the gap between them).
#[test]
fn the_diagonal_hash_starts_at_the_end_of_the_last_context() {
    let hash = |lengths: &[usize], strand| {
        diag_container_query_length(&strand_contexts(lengths, strand)) > 8000
    };
    // plus
    assert!(!hash(&[7999], QueryStrand::Plus));
    assert!(hash(&[8000], QueryStrand::Plus));
    assert!(!hash(&[4000, 3998], QueryStrand::Plus));
    assert!(hash(&[4000, 3999], QueryStrand::Plus));
    // minus
    assert!(!hash(&[8000], QueryStrand::Minus));
    assert!(hash(&[8001], QueryStrand::Minus));
    assert!(!hash(&[4000, 3999], QueryStrand::Minus));
    assert!(hash(&[4000, 4000], QueryStrand::Minus));
    // both
    assert!(!hash(&[3999], QueryStrand::Both));
    assert!(hash(&[4000], QueryStrand::Both));
    // The value is the searched block's length (the query buffer without its sentinels)
    // plus 1 for `plus`, and that length otherwise.
    for (lengths, strand, extra) in [
        (vec![10usize, 3, 10], QueryStrand::Plus, 1),
        (vec![10, 3, 10], QueryStrand::Minus, 0),
        (vec![10, 3, 10], QueryStrand::Both, 0),
    ] {
        let contexts = strand_contexts(&lengths, strand);
        let last = contexts.last().unwrap();
        let concat_len =
            (last.query_offset as usize + last.len + if last.len == 0 { 1 } else { 2 })
                .saturating_sub(2);
        assert_eq!(
            diag_container_query_length(&contexts),
            concat_len + extra,
            "{strand:?}"
        );
    }
    assert_eq!(diag_container_query_length(&[]), 0);
}

#[test]
fn evalue_reap_keeps_unless_greater_than_cutoff() {
    assert!(hsp_survives_evalue_reap(10.0, 10.0));
    assert!(!hsp_survives_evalue_reap(1e-180, 0.0));
    assert!(hsp_survives_evalue_reap(0.0, 0.0));
    assert!(!hsp_survives_evalue_reap(10.000001, 10.0));
    assert!(hsp_survives_evalue_reap(f64::NAN, 10.0));
    assert!(hsp_survives_evalue_reap(10.0, f64::NAN));
    assert!(hsp_survives_evalue_reap(f64::INFINITY, f64::INFINITY));
    assert!(!hsp_survives_evalue_reap(f64::INFINITY, f64::MAX));
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:125-148
fn make_equal_prelim_hit(query_idx: u32, seed_qs: i32, seed_ss: usize) -> PrelimHit {
    PrelimHit {
        context_idx: 0,
        query_idx,
        query_frame: 1,
        query_context_offset: 0,
        prelim_qs: 10,
        prelim_qe: 30,
        prelim_ss: 20,
        prelim_se: 40,
        prelim_score: 50,
        seed_qs,
        seed_ss,
        prelim_evalue: 0.0,
    }
}

#[allow(clippy::too_many_arguments)]
fn prelim_hit(
    context_idx: u32,
    query_frame: i32,
    prelim_qs: i32,
    prelim_qe: i32,
    prelim_ss: usize,
    prelim_se: usize,
    prelim_score: i32,
) -> PrelimHit {
    PrelimHit {
        context_idx,
        query_idx: 0,
        query_frame,
        query_context_offset: 0,
        prelim_qs,
        prelim_qe,
        prelim_ss,
        prelim_se,
        prelim_score,
        seed_qs: prelim_qs,
        seed_ss: prelim_ss,
        prelim_evalue: 0.0,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2912-2945
#[test]
fn a_query_split_merges_hsps_across_the_split_on_either_strand() {
    let split = HspListSplit::Query {
        offsets: [1000, 5000],
    };
    // Plus strand: the earlier chunk's HSP ends after the split point, the later
    // chunk's starts before its overlap ends.
    let mut combined = vec![prelim_hit(0, 1, 900, 1050, 100, 250, 150)];
    let incoming = vec![prelim_hit(0, 1, 1000, 1200, 200, 400, 200)];
    merge_prelim_hit_lists(&mut combined, incoming, split, 100, true).unwrap();
    assert_eq!(combined.len(), 1);
    assert_eq!((combined[0].prelim_qs, combined[0].prelim_qe), (900, 1200));
    // The score density of the two (350 / 350) over the merged 300 residues.
    assert_eq!(combined[0].prelim_score, 300);
    // Minus strand: the later chunk comes first on the strand, so the tests swap.
    let mut combined = vec![prelim_hit(1, -1, 4950, 5200, 1000, 1250, 150)];
    let incoming = vec![prelim_hit(1, -1, 4800, 5050, 850, 1100, 150)];
    merge_prelim_hit_lists(&mut combined, incoming, split, 100, true).unwrap();
    assert_eq!(combined.len(), 1);
    assert_eq!((combined[0].prelim_qs, combined[0].prelim_qe), (4800, 5200));
    // The same pair on the plus strand is not in the strips (the earlier HSP does not
    // end after the split point): both stay.
    let mut combined = vec![prelim_hit(0, 1, 800, 950, 1000, 1150, 150)];
    let incoming = vec![prelim_hit(0, 1, 700, 850, 900, 1050, 150)];
    merge_prelim_hit_lists(&mut combined, incoming, split, 100, true).unwrap();
    assert_eq!(combined.len(), 2);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2757-2766,2890-2910
#[test]
fn a_merge_that_leaves_nothing_of_the_second_list_sorts_the_first() {
    let split = HspListSplit::Subject { offset: 5_000 };
    let order = |hsps: &[PrelimHit]| -> Vec<(i32, usize)> {
        hsps.iter().map(|h| (h.prelim_score, h.prelim_ss)).collect()
    };
    // The HSP across the split point goes to the front for the merge, before a better one.
    let mut combined = vec![
        prelim_hit(0, 1, 0, 900, 100, 1_000, 900),
        prelim_hit(0, 1, 0, 200, 4_880, 5_080, 200),
    ];
    let incoming = vec![prelim_hit(0, 1, 120, 300, 5_000, 5_180, 180)];
    let left = merge_prelim_hit_lists(&mut combined, incoming, split, 100, true).unwrap();
    assert!(left.is_empty());
    assert_eq!(order(&combined), [(900, 100), (300, 4_880)]);
    // The merge raises the score of the second of two HSPs in the strip above the first's.
    let mut combined = vec![
        prelim_hit(0, 1, 2_000, 2_250, 4_840, 5_090, 250),
        prelim_hit(0, 1, 0, 200, 4_880, 5_080, 200),
    ];
    let incoming = vec![prelim_hit(0, 1, 120, 300, 5_000, 5_180, 180)];
    let left = merge_prelim_hit_lists(&mut combined, incoming, split, 100, true).unwrap();
    assert!(left.is_empty());
    assert_eq!(order(&combined), [(300, 4_880), (250, 4_840)]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1526,2991-2995
// PD-LOSAT-NCBI-DEFECTS 1.21 / 1.122 (rule 3): merging two HSPs whose density-scaled score leaves
// `Int4` must return `ChunkMergeUndefined` (and a typed `ShortChunkSeedRefusal` naming the OID in
// `merge_prelim_hit_list`) instead of panicking.
#[test]
fn merge_prelim_hit_lists_refuses_scaled_score_outside_int4() {
    let mut combined = vec![prelim_hit(0, 1, 0, 1_100, 0, 1_100, 1_500_000_000)];
    let incoming = vec![prelim_hit(0, 1, 1_000, 2_100, 1_000, 2_100, 1_500_000_000)];
    let split = HspListSplit::Subject { offset: 1_000 };
    assert!(matches!(
        merge_prelim_hit_lists(&mut combined, incoming, split, 100, true),
        Err(crate::core::blast_hits::ChunkMergeUndefined)
    ));

    // Query-chunk merge surfaces a typed `ShortChunkSeedRefusal` naming the mapped database OID
    // rather than the internal ordinal id (`PrelimHspList::oid`).
    let mut hitlist1 = HitList::new(3);
    hitlist1.update(PrelimHspList {
        oid: 42,
        hsps: vec![prelim_hit(0, 1, 1_000, 2_100, 1_000, 2_100, 1_500_000_000)],
        best_evalue: 0.0,
    });
    let mut combined_hl = HitList::new(3);
    combined_hl.update(PrelimHspList {
        oid: 42,
        hsps: vec![prelim_hit(0, 1, 0, 1_100, 0, 1_100, 1_500_000_000)],
        best_evalue: 0.0,
    });
    let mut combined_opt = Some(combined_hl);
    let error = merge_prelim_hit_list(
        hitlist1,
        &mut combined_opt,
        [1_000, -1],
        100,
        |ordinal| ordinal + 100,
        "BLASTN",
    )
    .expect_err("scaled score > Int4::MAX must be refused");
    assert!(
        error.is::<crate::algorithm::common::hard_chunk_scan::ShortChunkSeedRefusal>(),
        "expected ShortChunkSeedRefusal, got {error:?}"
    );
    let text = error.to_string();
    assert!(text.contains("BLASTN: sequence of OID 142"), "{text}");
    assert!(!text.contains("OID 42"), "{text}");
    assert!(text.contains("undefined in NCBI BLAST+"), "{text}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1330-1355
#[test]
fn stable_prelim_sort_preserves_equal_complete_record_order() {
    let mut hsps = vec![
        make_equal_prelim_hit(7, 101, 201),
        make_equal_prelim_hit(3, 102, 202),
        make_equal_prelim_hit(9, 103, 203),
    ];

    qsort_prelim_hits_by(&mut hsps, score_compare_prelim_hits);

    assert_eq!(
        hsps.iter().map(|hsp| hsp.query_idx).collect::<Vec<_>>(),
        vec![7, 3, 9]
    );
    assert_eq!(
        hsps.iter()
            .map(|hsp| (hsp.seed_qs, hsp.seed_ss))
            .collect::<Vec<_>>(),
        vec![(101, 201), (102, 202), (103, 203)]
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2478-2532
#[test]
fn prelim_purge_retains_the_first_complete_equal_record() {
    let first = make_equal_prelim_hit(7, 101, 201);
    let second = make_equal_prelim_hit(3, 102, 202);

    let kept = purge_prelim_hits_with_common_endpoints(vec![first, second]);

    assert_eq!(kept.len(), 1);
    assert_eq!(kept[0].query_idx, 7);
    assert_eq!((kept[0].seed_qs, kept[0].seed_ss), (101, 201));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:689-706
// Each range starts at the last letter of the previous mask, as NCBI's ranges read
// from `TSequenceRanges::get_data` (seqdb.hpp:280-282).
#[test]
fn test_build_subject_seq_ranges_from_masks() {
    let masks = vec![MaskedInterval::new(2, 5), MaskedInterval::new(8, 12)];
    let ranges = build_subject_seq_ranges_from_masks(&masks, 10);
    assert_eq!(ranges, vec![(0, 2), (4, 8), (9, 10)]);
    let masks = vec![MaskedInterval::new(0, 5)];
    assert_eq!(
        build_subject_seq_ranges_from_masks(&masks, 32),
        vec![(0, 0), (4, 32)]
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1122-1132
#[test]
fn test_adjust_blastn_offsets_minus_query_keeps_internal_subject_order() {
    let adjusted = adjust_blastn_offsets(10, 20, 30, 40, 100, -1);
    assert_eq!(adjusted, (81, 90, 40, 31));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1887-1890
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1923-1928
#[test]
fn test_blastn_context_statistics_uses_supplied_eff_searchsp() {
    let params = crate::stats::KarlinParams {
        lambda: 0.625,
        k: 0.41,
        h: 0.78,
        alpha: 1.0,
        beta: -1.0,
    };
    let eff_searchsp = 44_573_947_800_i64;
    let raw_score = 46;

    let (bit_score, evalue) =
        calculate_blastn_context_statistics(raw_score, &params, eff_searchsp, false);

    let expected_bit_score =
        (params.lambda * raw_score as f64 - params.k.glibc_ln()) / NCBIMATH_LN2;
    let expected_evalue = (eff_searchsp as f64)
        * (-(params.lambda) * raw_score as f64 + params.k.glibc_ln()).glibc_exp();

    assert_eq!(bit_score, expected_bit_score);
    assert_eq!(evalue, expected_evalue);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1864-1870
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1923-1928
#[test]
fn test_blastn_context_statistics_rounds_evalue_score_only() {
    let params = crate::stats::KarlinParams {
        lambda: 0.625,
        k: 0.41,
        h: 0.78,
        alpha: 0.8,
        beta: -2.0,
    };
    let eff_searchsp = 86_850_803_746_i64;
    let raw_score = 45;

    let (bit_score, evalue) =
        calculate_blastn_context_statistics(raw_score, &params, eff_searchsp, true);

    let expected_bit_score =
        (params.lambda * raw_score as f64 - params.k.glibc_ln()) / NCBIMATH_LN2;
    let expected_evalue_score = raw_score & !1;
    let expected_evalue = (eff_searchsp as f64)
        * (-(params.lambda) * expected_evalue_score as f64 + params.k.glibc_ln()).glibc_exp();

    assert_eq!(bit_score, expected_bit_score);
    assert_eq!(evalue, expected_evalue);
}
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:204-210;
// c++/src/algo/blast/core/blast_parameters.c:925-946
// NCBI BLAST+ 2.17.0+ raw output is frozen for three unequal subjects.
// Their combined search space excludes weak word7 seeds which could grow
// into extra gapped HSPs under an incorrectly lowered per-subject cutoff.
#[test]
fn word7_uses_subject_set_cutoffs() {
    let sequence: String = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fasta/small_test.fasta"
    ))
    .lines()
    .filter(|line| !line.starts_with('>'))
    .map(str::trim)
    .collect();
    let query: String = (0..3)
        .map(|index| format!(">seq{index}\n{}\n", &sequence[..900]))
        .collect();
    let subject: String = [899, 900, 903]
        .into_iter()
        .enumerate()
        .map(|(index, length)| format!(">seq{index}\n{}\n", &sequence[..length]))
        .collect();
    let expected = include_bytes!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/unit/helpers/ncbi_reference_data/blastn_word7_subject_set.out"
    ));
    let threads: &[usize] = if cfg!(feature = "parallel") {
        &[1, 4, 8, 16]
    } else {
        &[1]
    };
    for n in threads {
        let options = crate::cli::try_parse_from([
            "losat",
            "blastn",
            "-query",
            "memory-query",
            "-subject",
            "memory-subject",
            "-task",
            "blastn",
            "-word_size",
            "7",
            "-outfmt",
            "6",
            "-num_threads",
            &n.to_string(),
        ])
        .unwrap();
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:836-847
        let mut output = Vec::new();
        let mut stderr = std::io::stderr();
        run_local(
            options.blastn(),
            &reader_records(&query, ReaderConfig::query("BLASTN", false, false)),
            &crate::api::QueryEnd::Input,
            &reader_records(&subject, ReaderConfig::subject("BLASTN", false, false)),
            &mut ReportOutputs::single("6", OutputSink::Writer(&mut output), &mut stderr),
        )
        .unwrap();
        assert_eq!(output, expected.as_slice(), "n{n}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:403-406,509-513,583-612
// Repeated, unequal-length gapped matches generate dependent prelim HSPs
// across batch boundaries. Raw tabular bytes guard accepted HSP order and
// endpoints; the DP check below compares scores and complete edit scripts.
#[cfg(feature = "parallel")]
#[test]
fn speculative_traceback_preserves_ordered_gapped_hsps() {
    use rayon::prelude::*;
    let mut state = 0x12345678_u32;
    let query: Vec<u8> = (0..512)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            b"ACGT"[(state & 3) as usize]
        })
        .collect();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4170-4189
    // Subjects shorter than `MAX_SUBJECT_OFFSET` keep a zero `start_shift` and return early.
    // Exercise a real subject shift and more than one 16-HSP batch.
    let mut subject = vec![b'N'; 91_000];
    for i in 0..20 {
        subject.extend_from_slice(&query[..240]);
        subject.extend_from_slice(b"GATTACA");
        subject.extend_from_slice(&query[240..512 - i * 13]);
        subject.extend_from_slice(&[b'N'; 64]);
    }
    let directory = crate::utils::test_dir::temp_dir().join(format!(
        "losat-traceback-regression-{}-{}",
        crate::utils::test_dir::process_id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    std::fs::create_dir(&directory).unwrap();
    let query_path = directory.join("query.fa");
    let subject_path = directory.join("subject.fa");
    let output_path = directory.join("output.txt");
    std::fs::write(
        &query_path,
        format!(">query\n{}\n", String::from_utf8(query).unwrap()),
    )
    .unwrap();
    std::fs::write(
        &subject_path,
        format!(">subject\n{}\n", String::from_utf8(subject).unwrap()),
    )
    .unwrap();
    let execute = |threads: usize, outfmt: &str| {
        let args = crate::cli::try_parse_from([
            "losat",
            "blastn",
            "-query",
            query_path.to_str().unwrap(),
            "-subject",
            subject_path.to_str().unwrap(),
            "-task",
            "blastn",
            "-word_size",
            "11",
            "-num_threads",
            &threads.to_string(),
            "-outfmt",
            outfmt,
            "-out",
            output_path.to_str().unwrap(),
        ])
        .unwrap()
        .blastn();
        run(
            args,
            crate::blastinput::ncbi_environment::ApplicationSettings::default(),
        )
        .unwrap();
        std::fs::read(&output_path).unwrap()
    };
    let sequential = execute(1, "6");
    let text = std::str::from_utf8(&sequential).unwrap();
    assert!(
        text.lines().count() >= 20,
        "must cross the sixteen-HSP batch boundary"
    );
    assert!(text
        .lines()
        .any(|line| line.split('\t').nth(5).unwrap() != "0"));
    for threads in [4, 2, 4] {
        assert_eq!(execute(threads, "6"), sequential, "n{threads}");
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:509-513
    // Multiple seeds extend to the same gapped HSP. Compute in reverse input
    // order with independent scratch, then replay in the original seed order.
    let q = encode_iupac_to_blastna(
        reader_records(
            &std::fs::read_to_string(&query_path).unwrap(),
            ReaderConfig::query("BLASTN", false, false),
        )[0]
        .seq(),
    );
    let subj = encode_iupac_to_blastna(
        reader_records(
            &std::fs::read_to_string(&subject_path).unwrap(),
            ReaderConfig::subject("BLASTN", false, false),
        )[0]
        .seq(),
    );
    let matrix = build_blastna_matrix(2, -3);
    let seeds = [60, 200, 300, 400, 80, 180, 320, 420];
    let dp = |index: usize, scratch: &mut GapAlignScratch| {
        let qs = seeds[index];
        extend_gapped_heuristic_with_traceback_with_scratch(
            &q,
            &subj,
            qs,
            91_000 + qs + if qs >= 240 { 7 } else { 0 },
            1,
            2,
            -3,
            &matrix,
            5,
            2,
            60,
            scratch,
        )
    };
    let mut scratch = GapAlignScratch::new();
    let ordered: Vec<_> = (0..8).map(|i| dp(i, &mut scratch)).collect();
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:177-188
    let reversed: Vec<_> = crate::utils::threading::with_search_pool(4, "blastn", |pool| {
        Ok(pool.install(|| {
            (0..8)
                .into_par_iter()
                .rev()
                .map_init(GapAlignScratch::new, |scratch, i| dp(i, scratch))
                .collect()
        }))
    })
    .unwrap();
    assert_eq!(ordered, reversed.into_iter().rev().collect::<Vec<_>>());
    assert!(ordered.iter().all(|hsp| hsp.7 > 0 && !hsp.9.is_empty()));
    std::fs::remove_dir_all(directory).unwrap();
}

fn query_prelim_hit(query_idx: u32, prelim_score: i32) -> PrelimHit {
    PrelimHit {
        query_idx,
        ..prelim_hit(query_idx * 2, 1, 10, 30, 20, 40, prelim_score)
    }
}

fn prelim_scores(hit_list: &HitList<PrelimHspList>) -> Vec<(u32, Vec<i32>)> {
    hit_list
        .hsplist_array
        .iter()
        .map(|list| {
            (
                list.oid,
                list.hsps.iter().map(|hsp| hsp.prelim_score).collect(),
            )
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_collector.c:105-153
#[test]
fn the_collector_keeps_prelim_hitlist_size_subjects_per_query() {
    let subject_hits = vec![
        vec![query_prelim_hit(0, 30), query_prelim_hit(1, 90)],
        vec![query_prelim_hit(0, 50)],
        vec![query_prelim_hit(0, 40), query_prelim_hit(0, 45)],
        Vec::new(),
    ];
    let mut hit_lists = collect_prelim_hit_lists(subject_hits, 3, 2);
    assert!(hit_lists[2].is_none());
    let mut query0 = hit_lists[0].take().unwrap();
    // Subject 2 replaces subject 0 (the worst first score); a list that enters the
    // heap is sorted by e-value, then score (`Blast_HSPListSortByEvalue`).
    query0.sort_by_evalue();
    assert_eq!(
        prelim_scores(&query0),
        vec![(1, vec![50]), (2, vec![45, 40])]
    );
    let mut query1 = hit_lists[1].take().unwrap();
    query1.sort_by_evalue();
    assert_eq!(prelim_scores(&query1), vec![(0, vec![90])]);
}

// The traceback of a subject set reads the subjects with a kept HSP alone, ascending, each with the
// kept lists of the queries, a query after another. Catches a subject without one in the list (a
// pass over every subject of the set again) and an entry with another subject's index.
#[test]
fn the_traceback_reads_the_subjects_with_kept_hsps_alone() {
    let subject_hits = vec![
        Vec::new(),
        vec![query_prelim_hit(1, 90), query_prelim_hit(0, 30)],
        Vec::new(),
        vec![query_prelim_hit(0, 50)],
        Vec::new(),
    ];
    let hit_lists = collect_prelim_hit_lists(subject_hits, 2, 5);
    let kept: Vec<(u32, Vec<i32>)> = prelim_hits_by_subject(hit_lists, 5)
        .into_iter()
        .map(|(oid, hits)| (oid, hits.iter().map(|hit| hit.prelim_score).collect()))
        .collect();
    assert_eq!(kept, vec![(1, vec![30, 90]), (3, vec![50])]);
}

// `LOSAT_X_BNHITGROUP`: the lists made from a subject's HSPs alone equal the lists made with
// one list per query of the batch, in every hit list (its fields and each list's best e-value),
// with the HSPs of a list in their order (each HSP has its own score); the slots' counts are 0
// and their touched list empty after each subject. Queries in random order, in runs and all in
// one query.
#[test]
fn grouped_hit_lists_equal_the_lists_per_query() {
    // A hit list's fields beside its lists, and each list's best e-value (a list's capacity is
    // not compared: `add_per_query`'s lists grow by `push`).
    type Fields = (usize, usize, u64, i32, bool, usize, Vec<u64>);
    let fields = |list: &HitList<PrelimHspList>| -> Fields {
        (
            list.hsplist_count,
            list.hsplist_max,
            list.worst_evalue.to_bits(),
            list.low_score,
            list.heapified,
            list.hsplist_current,
            list.hsplist_array
                .iter()
                .map(|hsps| hsps.best_evalue.to_bits())
                .collect(),
        )
    };
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let mut next = move |below: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % below
    };
    for round in 0..200u64 {
        let num_queries = 1 + next(40) as usize;
        let size = 1 + next(5) as usize;
        let mut per_query = PrelimHitCollector::new(num_queries, size);
        let mut grouped = PrelimHitCollector::new(num_queries, size);
        let mut score = 0;
        for oid in 0..30 {
            let count = next(25);
            let run = 1 + next(4);
            let mut hits = Vec::new();
            for i in 0..count {
                let query = match round % 3 {
                    0 => next(num_queries as u64),
                    1 => (i / run).min(num_queries as u64 - 1),
                    _ => num_queries as u64 - 1,
                };
                score += 1;
                hits.push(query_prelim_hit(query as u32, score));
            }
            if hits.is_empty() {
                continue;
            }
            per_query.add_per_query(oid, hits.clone());
            grouped.x_add_grouped(oid, hits);
            assert!(grouped.x_slots.counts.iter().all(|&count| count == 0));
            assert!(grouped.x_slots.touched.is_empty());
        }
        for (a, b) in per_query.hit_lists.iter().zip(&grouped.hit_lists) {
            assert_eq!(a.as_ref().map(prelim_scores), b.as_ref().map(prelim_scores));
            assert_eq!(a.as_ref().map(fields), b.as_ref().map(fields));
            assert_eq!(a.is_some(), b.is_some());
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2163-2210
#[test]
fn merging_prelim_hit_lists_appends_shared_subjects_and_keeps_the_size() {
    let list = |oid: u32, scores: &[i32]| PrelimHspList {
        oid,
        hsps: scores
            .iter()
            .map(|&score| query_prelim_hit(0, score))
            .collect(),
        best_evalue: 0.0,
    };
    let mut hitlist1 = HitList::new(3);
    hitlist1.update(list(4, &[50]));
    hitlist1.update(list(2, &[70]));
    let mut combined = HitList::new(3);
    combined.update(list(9, &[80]));
    combined.update(list(2, &[60]));
    combined.update(list(7, &[40]));
    let mut combined = Some(combined);
    merge_prelim_hit_list(
        hitlist1,
        &mut combined,
        [0, 0],
        100,
        |ordinal| ordinal,
        "BLASTN",
    )
    .unwrap();
    let mut merged = combined.unwrap();
    assert_eq!(merged.hsplist_max, 3);
    merged.sort_by_evalue();
    assert_eq!(
        prelim_scores(&merged),
        vec![(9, vec![80]), (2, vec![70, 60]), (4, vec![50])]
    );
    let mut empty = None;
    let mut single = HitList::new(3);
    single.update(list(5, &[10]));
    merge_prelim_hit_list(single, &mut empty, [0, 0], 100, |ordinal| ordinal, "BLASTN").unwrap();
    assert_eq!(prelim_scores(empty.as_ref().unwrap()), vec![(5, vec![10])]);
}

/// The NCBI errors of BLASTN's `-outfmt` at NCBI's positions (blast_args.cpp:2745-2748,
/// 2874-2886, 2975-2977; blastn_app.cpp:255-258).
#[test]
fn output_formats_raise_ncbis_errors_where_ncbi_does() {
    let args = |words: &[&str]| {
        let mut argv = vec!["losat", "blastn", "-query", "q", "-subject", "s"];
        argv.extend_from_slice(words);
        crate::cli::try_parse_from(argv).unwrap().blastn()
    };
    let native = |error: anyhow::Error| {
        let native = error.downcast::<crate::cli::NativeError>().unwrap();
        (native.exit, String::from_utf8(native.message).unwrap())
    };
    let options = |text: &str| {
        (
            1,
            format!(
                "LOSAT query/options error: {text}\n{}\n",
                crate::wording::USER_MANUAL_FOOTER
            ),
        )
    };
    // The CLI: a format that NCBI rejects later has no report (`cli_output_formats`).
    let file = Some(std::path::Path::new("o.json"));
    for outfmt in ["13", "14", "19", "21"] {
        assert!(
            cli_output_formats(outfmt, None, false).unwrap().is_empty(),
            "{outfmt}"
        );
    }
    assert!(
        cli_output_formats("13", Some(std::path::Path::new("-")), false)
            .unwrap()
            .is_empty()
    );
    // 13 and 14 to a file are written (OF5c part 1): the XML2 / JSON documents as files.
    for (outfmt, kind) in [
        ("13", crate::report::blast_xml2::Xml2Kind::Files13),
        ("14", crate::report::blast_xml2::Xml2Kind::Files14),
    ] {
        assert_eq!(
            cli_output_formats(outfmt, file, false).unwrap(),
            [BlastnOutputFormat::Xml2(kind)],
            "{outfmt}"
        );
    }
    // Line RG T3b: the query-anchored formats 1 to 4, outfmt 0's report with another section.
    assert_eq!(
        cli_output_formats("1", file, false).unwrap(),
        [BlastnOutputFormat::Pairwise(
            crate::report::pairwise::PairwiseView::QueryAnchored {
                identity: true,
                anchored: true
            }
        )]
    );
    // Outfmt 18, the organism report (line RG T2), rides the custom tabular report's hit
    // lists; NCBI keeps no field list for it.
    for outfmt in ["18", "18 qseqid"] {
        let formats = cli_output_formats(outfmt, file, false).unwrap();
        assert!(
            matches!(
                formats.as_slice(),
                [BlastnOutputFormat::CustomTabular(spec)]
                    if spec.kind == crate::report::tabular::TabularKind::TaxReport
                        && spec.fields.is_empty()
            ),
            "{outfmt}: {formats:?}"
        );
    }
    // SAM (OF6) reads its words and ignores the rest and a delimiter.
    assert_eq!(
        cli_output_formats("17", file, false).unwrap(),
        [BlastnOutputFormat::Sam(
            crate::report::sam::SamSpec::default()
        )]
    );
    assert_eq!(
        cli_output_formats(" 17 delim=, SR SQ foo", None, false).unwrap(),
        [BlastnOutputFormat::Sam(crate::report::sam::SamSpec {
            subject_as_reference: true,
            sequence: true
        })]
    );
    assert_eq!(
        cli_output_formats("0 qaccver", None, false).unwrap(),
        [BlastnOutputFormat::Pairwise(
            crate::report::pairwise::PairwiseView::Pairwise
        )]
    );
    // A field list, a delimiter, and outfmt 10 and 20 are the custom tabular report (line CLI
    // C2); the default 6 and 7 (`std` with a tab) keep their own writers.
    let custom = |outfmt: &str| match cli_output_formats(outfmt, None, false).unwrap().as_slice() {
        [BlastnOutputFormat::CustomTabular(spec)] => (*spec).clone(),
        other => panic!("{outfmt}: {other:?}"),
    };
    assert_eq!(
        custom("7 qaccver").fields,
        [crate::report::tabular::TabularField::QueryAccessionVersion]
    );
    assert_eq!(custom("6 delim=, std").delimiter, b",");
    assert_eq!(
        custom("20").kind,
        crate::report::tabular::TabularKind::CsvWithHeader
    );
    assert_eq!(
        cli_output_formats("6 std", None, false).unwrap(),
        [BlastnOutputFormat::Tabular]
    );
    // A tab given as `delim=` keeps the default writer; NCBI takes `delim=\t` as written, a
    // backslash and a `t`.
    assert_eq!(
        cli_output_formats("7 delim=\t std", None, false).unwrap(),
        [BlastnOutputFormat::TabularWithComments]
    );
    assert_eq!(custom(r"7 delim=\t").delimiter, br"\t");
    assert_eq!(
        native(cli_output_formats("22", None, false).unwrap_err()),
        (
            255,
            "Error: Formatting choice is out of range\n".to_string()
        )
    );
    // The formatting handler raises its errors before its warning; 13 passes it.
    for (outfmt, error) in [
        (
            "19",
            Some("AIRR rearrangement format is only applicable to igblastn"),
        ),
        (
            "21",
            Some("FASTA output format is only applicable to magicblast"),
        ),
        ("13", None),
    ] {
        let mut diagnostics = Vec::new();
        let mut sink = Vec::new();
        let mut outputs =
            ReportOutputs::single(outfmt, OutputSink::Writer(&mut sink), &mut diagnostics);
        let result = process_options(&mut args(&["-max_target_seqs", "1"]), &mut outputs);
        drop(outputs);
        match error {
            Some(error) => {
                assert_eq!(native(result.unwrap_err()), options(error), "{outfmt}");
                assert!(diagnostics.is_empty(), "{outfmt}");
            }
            None => {
                result.unwrap();
                assert_eq!(
                    String::from_utf8(diagnostics).unwrap(),
                    "Warning: [blastn] Examining 5 or more matches is recommended\n"
                );
            }
        }
    }
    // An ungapped search writes the Seq-aligns (8, 9, 11, 12: Dense-diags) and SAM (17, a
    // subject's HSPs joined into one record).
    for outfmt in ["8", "9", "11", "12", "17", "17 SR"] {
        let mut diagnostics = Vec::new();
        let mut sink = Vec::new();
        let mut outputs =
            ReportOutputs::single(outfmt, OutputSink::Writer(&mut sink), &mut diagnostics);
        let result = process_options(
            &mut args(&["-ungapped", "-max_target_seqs", "1"]),
            &mut outputs,
        );
        drop(outputs);
        result.unwrap_or_else(|error| panic!("{outfmt}: {error}"));
    }
    // `run_local`'s formats that NCBI rejects later are left out, as the command line's
    // (`cli_output_formats`): NCBI's formatting handler (`process_options`, above) and
    // `search` (the XInclude formats without a file) raise their errors after `-out` is made.
    for outfmt in ["13", "14", "19", "21"] {
        assert_eq!(
            parse_output_formats([("6", None), (outfmt, None)], false).unwrap(),
            [BlastnOutputFormat::Tabular],
            "{outfmt}"
        );
    }
    assert_eq!(
        parse_output_formats([("0", None), ("6", None), ("07", None)], false).unwrap(),
        [
            BlastnOutputFormat::Pairwise(crate::report::pairwise::PairwiseView::Pairwise),
            BlastnOutputFormat::Tabular,
            BlastnOutputFormat::TabularWithComments
        ]
    );
    assert_eq!(
        parse_output_formats([("17", None), ("17 SQ SR", None)], false).unwrap(),
        [
            BlastnOutputFormat::Sam(crate::report::sam::SamSpec::default()),
            BlastnOutputFormat::Sam(crate::report::sam::SamSpec {
                subject_as_reference: true,
                sequence: true
            })
        ]
    );
}

// SubjectHits::ByQuery: the lists of a subject's queries, each sorted by score, give the hit
// lists that their join sorted by score (stable, as `x_qgroup_par::sort_stable`) gave as one
// subject list: ties of score and place within and across queries, queries without HSPs, a
// query past the batch, several subjects and hit lists that drop subjects.
#[test]
fn query_lists_give_the_hit_lists_of_the_sorted_subject_list() {
    let mut state = 0x9E37_79B9_7F4A_7C15u64;
    let mut below = |n: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % n.max(1)
    };
    type Row = (u32, u32, i32, i32, i32, usize, usize, u64, u64);
    let rows = |hit_lists: &[Option<BlastnHitList>]| -> Vec<Option<Vec<(u32, u32, Vec<Row>)>>> {
        hit_lists
            .iter()
            .map(|list| {
                list.as_ref().map(|list| {
                    list.hsplist_array
                        .iter()
                        .map(|hsps| {
                            let rows = hsps
                                .hsps
                                .iter()
                                .map(|h| {
                                    (
                                        h.q_idx,
                                        h.s_idx,
                                        h.raw_score,
                                        h.internal_q_offset_0,
                                        h.internal_q_end_0,
                                        h.internal_s_offset_0,
                                        h.internal_s_end_0,
                                        h.e_value.to_bits(),
                                        h.bit_score.to_bits(),
                                    )
                                })
                                .collect();
                            (hsps.oid, hsps.query_index, rows)
                        })
                        .collect()
                })
            })
            .collect()
    };
    for _ in 0..300 {
        let queries = 1 + below(10) as usize;
        let subjects = 1 + below(4) as u32;
        let hitlist_size = 1 + below(3) as usize;
        let mut joined: Vec<Option<BlastnHitList>> = (0..queries).map(|_| None).collect();
        let mut by_query: Vec<Option<BlastnHitList>> = (0..queries).map(|_| None).collect();
        let mut scratch = XQuerySlots::default();
        for s_idx in 0..subjects {
            let mut lists = Vec::new();
            // one query past the batch now and then (both paths drop its HSPs)
            for q_idx in 0..queries as u32 + u32::from(below(8) == 0) {
                if below(3) == 0 {
                    continue;
                }
                let mut list: Vec<BlastnHsp> = (0..1 + below(6))
                    .map(|_| {
                        let q = below(4) as usize;
                        let s = below(4) as usize;
                        BlastnHsp {
                            identity: 100.0,
                            length: 10,
                            mismatch: 0,
                            gapopen: 0,
                            q_start: q + 1,
                            q_end: q + 10,
                            s_start: s + 1,
                            s_end: s + 10,
                            e_value: below(5) as f64 * 1e-3,
                            bit_score: below(50) as f64,
                            num_ident: 10,
                            query_frame: 1,
                            query_length: 100,
                            q_idx,
                            s_idx,
                            raw_score: below(4) as i32,
                            internal_q_offset_0: q as i32,
                            internal_q_end_0: (q + 1 + below(2) as usize) as i32,
                            internal_s_offset_0: s,
                            internal_s_end_0: s + 1 + below(2) as usize,
                            internal_query_context_offset: 0,
                            gap_info: None,
                            num_positives: 10,
                        }
                    })
                    .collect();
                sort_hsps_by_score(&mut list);
                lists.push(list);
            }
            let mut sorted: Vec<BlastnHsp> = lists.iter().flatten().cloned().collect();
            sorted.sort_by(crate::algorithm::blastn::hsp::score_compare_hsps);
            update_hitlists_with_subject_hits(
                &mut joined,
                SubjectHits::Mixed(sorted),
                hitlist_size,
                &mut scratch,
            );
            update_hitlists_with_subject_hits(
                &mut by_query,
                SubjectHits::ByQuery(lists),
                hitlist_size,
                &mut scratch,
            );
        }
        assert_eq!(rows(&by_query), rows(&joined));
    }
}

// `LOSAT_X_BNHITGROUP` in the final hit lists: a subject's HSPs put in lists for its queries alone
// (`x_update_grouped`) give the hit lists of a list per query of the batch (`update_per_query`):
// every field of the hit lists and of their HSP lists and HSPs, the HSPs in the same order (ties
// of score keep the order they came in, which NCBI's sort reads; `num_ident` tells the HSPs
// apart) and reserved alike. A few queries of 10,000 in any order, one query, every query, a
// query past the batch and no HSP; the batch's scratch is left at 0 and its slots empty after
// each subject.
#[test]
fn hit_lists_of_a_subject_s_queries_equal_the_lists_per_query() {
    let mut state = 0x6A09_E667_F3BC_C908u64;
    let mut below = move |n: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state % n.max(1)
    };
    // Every field of each hit list (hsplist_count, hsplist_max, worst_evalue, low_score,
    // heapified, hsplist_current, and the array's capacity), of each of its HSP lists (oid,
    // query_index, best_evalue, and the HSPs' capacity) and of each HSP (`Debug` prints them all).
    type Hsps = (u32, u32, u64, usize, Vec<String>);
    type List = (usize, usize, u64, i32, bool, usize, usize, Vec<Hsps>);
    let rows = |hit_lists: &[Option<BlastnHitList>]| -> Vec<Option<List>> {
        hit_lists
            .iter()
            .map(|list| {
                list.as_ref().map(|list| {
                    let hsps: Vec<Hsps> = list
                        .hsplist_array
                        .iter()
                        .map(|hsps| {
                            (
                                hsps.oid,
                                hsps.query_index,
                                hsps.best_evalue.to_bits(),
                                hsps.hsps.capacity(),
                                hsps.hsps.iter().map(|h| format!("{h:?}")).collect(),
                            )
                        })
                        .collect();
                    (
                        list.hsplist_count,
                        list.hsplist_max,
                        list.worst_evalue.to_bits(),
                        list.low_score,
                        list.heapified,
                        list.hsplist_current,
                        list.hsplist_array.capacity(),
                        hsps,
                    )
                })
            })
            .collect()
    };
    // (queries in the batch, the queries of the subjects' HSPs)
    let cases: [(usize, Vec<u32>); 5] = [
        (10_000, vec![9_999, 17, 4_242]),
        (1, vec![0]),
        (40, (0..40).collect()),
        (10_000, vec![3, 10_000]),
        (5, Vec::new()),
    ];
    for (num_queries, queries) in &cases {
        for _ in 0..20 {
            let hitlist_size = 1 + below(3) as usize;
            let mut dense: Vec<Option<BlastnHitList>> = (0..*num_queries).map(|_| None).collect();
            let mut grouped: Vec<Option<BlastnHitList>> = (0..*num_queries).map(|_| None).collect();
            let mut scratch = XQuerySlots::default();
            let mut tag = 0usize;
            for s_idx in 0..6u32 {
                // Each query once in the first subject, then any of them, shuffled.
                let extra = below(3 * queries.len() as u64 + 1) as usize;
                let mut picks: Vec<u32> = if s_idx == 0 {
                    queries.clone()
                } else {
                    Vec::new()
                };
                picks.extend((0..extra).map(|_| queries[below(queries.len() as u64) as usize]));
                for i in (1..picks.len()).rev() {
                    picks.swap(i, below(i as u64 + 1) as usize);
                }
                let hits: Vec<BlastnHsp> = picks
                    .into_iter()
                    .map(|q_idx| {
                        tag += 1;
                        let s = below(2) as usize;
                        BlastnHsp {
                            identity: 100.0,
                            length: 10,
                            mismatch: 0,
                            gapopen: 0,
                            q_start: 1,
                            q_end: 10,
                            s_start: s + 1,
                            s_end: s + 10,
                            e_value: below(4) as f64 * 1e-3,
                            bit_score: 20.0,
                            num_ident: tag,
                            query_frame: 1,
                            query_length: 100,
                            q_idx,
                            s_idx,
                            raw_score: below(3) as i32,
                            internal_q_offset_0: 0,
                            internal_q_end_0: 10,
                            internal_s_offset_0: s,
                            internal_s_end_0: s + 10,
                            internal_query_context_offset: 0,
                            gap_info: None,
                            num_positives: 10,
                        }
                    })
                    .collect();
                update_per_query(&mut dense, hits.clone(), hitlist_size);
                x_update_grouped(&mut grouped, hits, hitlist_size, &mut scratch);
                assert!(scratch.counts.iter().all(|&count| count == 0));
                assert!(scratch.slots.iter().all(|slot| slot.capacity() == 0));
                assert!(scratch.touched.is_empty());
            }
            let (dense, grouped) = (rows(&dense), rows(&grouped));
            assert_eq!(dense, grouped);
            let listed: Vec<usize> = (0..*num_queries)
                .filter(|&q_idx| dense[q_idx].is_some())
                .collect();
            let mut expected: Vec<usize> = queries
                .iter()
                .map(|&q_idx| q_idx as usize)
                .filter(|&q_idx| q_idx < *num_queries)
                .collect();
            expected.sort_unstable();
            assert_eq!(listed, expected);
        }
    }
    // No HSP: no hit list.
    let mut hit_lists: Vec<Option<BlastnHitList>> = (0..3).map(|_| None).collect();
    let mut scratch = XQuerySlots::default();
    update_hitlists_with_subject_hits(
        &mut hit_lists,
        SubjectHits::Mixed(Vec::new()),
        1,
        &mut scratch,
    );
    assert!(hit_lists.iter().all(Option::is_none));
}

/// One chunk of NCBI's `s_GetNextSubjectChunk` model: offset, length, the seq_ranges and
/// the overlap of `Blast_HSPListsMerge`.
type ModelChunk = (i32, i32, Vec<(i32, i32)>, i32);

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-310 (cited at
// `SubjectSplitState::next_chunk`), 579-584 (the overlap), 145-179 (`s_BackupSubject`).
/// NCBI's chunks of a nucleotide subject of `length` letters with the hard ranges `hard`
/// (`None`: `&full_range`) and the soft ranges `soft` (`None`: `&full_range`), statement by
/// statement in `Int4` (the mask type is hard with `hard`, soft with `soft`). The overlap
/// after the last hard range reads one range past the list in NCBI (stale memory); the model
/// reads the full range's end there, LOSAT's choice (decision H5).
fn ncbi_chunks(
    length: i32,
    hard: Option<&[(i32, i32)]>,
    soft: Option<&[(i32, i32)]>,
) -> Vec<ModelChunk> {
    ncbi_ranged_chunks(length, hard, soft)
        .into_iter()
        .map(|(chunk, _)| chunk)
        .collect()
}

/// `ncbi_chunks` with each chunk's hard range (`hm_index` when it is cut).
fn ncbi_ranged_chunks(
    length: i32,
    hard: Option<&[(i32, i32)]>,
    soft: Option<&[(i32, i32)]>,
) -> Vec<(ModelChunk, usize)> {
    const MAX: i32 = 5_000_000;
    const OVERLAP: i32 = 100;
    let full = [(0, length)];
    let hard_ranges = hard.unwrap_or(&full);
    let soft_ranges = soft.unwrap_or(&full);
    let soft_masking = soft.is_some();
    let (mut hm_index, mut sm_index) = (0usize, 0usize);
    let mut offset = hard_ranges[0].0;
    let mut next = offset;
    let mut chunks = Vec::new();
    loop {
        if next >= length {
            return chunks;
        }
        let residual = next % 4;
        offset = next - residual;
        let range = hm_index;
        let subject_length;
        if offset + MAX < hard_ranges[hm_index].1 {
            subject_length = MAX;
            next = offset + MAX - OVERLAP;
        } else {
            subject_length = hard_ranges[hm_index].1 - offset;
            hm_index += 1;
            next = if hm_index < hard_ranges.len() {
                hard_ranges[hm_index].0
            } else {
                length
            };
        }
        let seq_ranges: Vec<(i32, i32)> = if offset == 0 && residual == 0 && next == length {
            soft_ranges.to_vec()
        } else if !soft_masking {
            vec![(residual, subject_length)]
        } else {
            let start = offset;
            let end = start + subject_length;
            let mut i = sm_index;
            while soft_ranges[i].1 < start {
                i += 1;
            }
            let first = i;
            while i < soft_ranges.len() && soft_ranges[i].0 < end {
                i += 1;
            }
            let len = i - first;
            sm_index = i - 1;
            if len == 0 {
                continue;
            }
            let mut ranges: Vec<(i32, i32)> = soft_ranges[first..first + len]
                .iter()
                .map(|&(left, right)| (left - offset, right - offset))
                .collect();
            if ranges[0].0 < 0 {
                ranges[0].0 = 0;
            }
            if ranges[len - 1].1 > subject_length {
                ranges[len - 1].1 = subject_length;
            }
            ranges
        };
        let range_left = if hm_index < hard_ranges.len() {
            hard_ranges[hm_index].0
        } else {
            length
        };
        let overlap = if offset == range_left { 0 } else { OVERLAP };
        chunks.push(((offset, subject_length, seq_ranges, overlap), range));
    }
}

/// `SubjectSplitState`'s chunks, as the model gives them. A hard-masked subject has no soft
/// ranges (`read_db_seq_ranges`): its chunks carry their ranges inline (`next_hard_chunk`).
fn losat_chunks(
    length: i32,
    hard: Option<&[(i32, i32)]>,
    soft: Option<&[(i32, i32)]>,
) -> Vec<ModelChunk> {
    let masked = hard.is_some() || soft.is_some();
    let soft_ranges = match soft {
        Some(soft) => soft.to_vec(),
        None => Vec::new(),
    };
    let mut state = SubjectSplitState::new(length as usize, soft_ranges);
    let mut hard_state = HardSplitState::default();
    if let Some(hard) = hard {
        hard_state.start(length as usize, hard.to_vec(), true);
    }
    let mut scratch = Vec::new();
    let mut chunks = Vec::new();
    loop {
        let next = if hard.is_some() {
            next_subject_chunk::<true>(&mut state, &mut hard_state, masked, DBSEQ_CHUNK_OVERLAP)
        } else {
            next_subject_chunk::<false>(&mut state, &mut hard_state, masked, DBSEQ_CHUNK_OVERLAP)
        };
        match next {
            SubjectChunkStatus::Done => return chunks,
            SubjectChunkStatus::NoRange => continue,
            SubjectChunkStatus::Ok(chunk) => {
                let ranges = chunk
                    .seq_ranges
                    .as_slice(
                        &state.soft_ranges,
                        &mut scratch,
                        chunk.offset as i32,
                        chunk.length as i32,
                    )
                    .to_vec();
                chunks.push((
                    chunk.offset as i32,
                    chunk.length as i32,
                    ranges,
                    chunk.overlap as i32,
                ));
            }
        }
    }
}

/// The complement of sorted, disjoint masks (as `core::subject_split::complement_masks`).
fn complement(masks: &[(i32, i32)], length: i32) -> Vec<(i32, i32)> {
    let mut ranges = Vec::new();
    let mut left = 0;
    for &(start, end) in masks {
        ranges.push((left, start));
        left = end;
    }
    ranges.push((left, length));
    ranges
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-310, 579-584 (quoted
// at `SubjectSplitState::next_chunk`)
// `-db_hard_mask`'s chunks (series NP, M4a-2b decision H1) against the model of NCBI's
// `s_GetNextSubjectChunk` above: a mask at 0 (a chunk of no letters), adjacent masks, residuals
// 0 to 3 (the chunk starts up to three masked letters before its range), one-letter masks, a
// range longer than MAX_DBSEQ_LEN (full chunks with the overlap 100, the first of a range that
// starts on a multiple of four with 0), masks at the end; then random sorted masks. The soft and
// unmasked chunks of the same subjects stay NCBI's too. One chunk differs from NCBI's by
// design (series NP, M4a-2c, `blastinput::db_mask::TAIL_MASK_SEARCHED_WORD`): where the "no
// chunking" branch gives a chunk shorter than the subject the full range (a mask that runs to
// the end after the chunk from 0), LOSAT scans the chunk, `[0, length)`; every other chunk,
// the "no chunking" branch's of a chunk of the whole subject included, is NCBI's.
#[test]
fn hard_masked_chunks_follow_ncbi_s_get_next_subject_chunk() {
    let check = |length: i32, masks: &[(i32, i32)]| {
        let hard = complement(masks, length);
        let found = losat_chunks(length, Some(&hard), None);
        let ncbi_but_the_exception: Vec<ModelChunk> = ncbi_chunks(length, Some(&hard), None)
            .into_iter()
            .map(|(offset, chunk_length, ranges, overlap)| {
                if offset == 0 && chunk_length < length && ranges == [(0, length)] {
                    (offset, chunk_length, vec![(0, chunk_length)], overlap)
                } else {
                    (offset, chunk_length, ranges, overlap)
                }
            })
            .collect();
        assert_eq!(found, ncbi_but_the_exception, "{length} {masks:?}");
        for chunk in &found {
            assert!(chunk.1 >= 0, "{length} {masks:?}: {chunk:?}");
        }
        let soft = complement(masks, length);
        assert_eq!(
            losat_chunks(length, None, Some(&soft)),
            ncbi_chunks(length, None, Some(&soft)),
            "soft {length} {masks:?}"
        );
        assert_eq!(
            losat_chunks(length, None, None),
            ncbi_chunks(length, None, None)
        );
        found
    };
    // A mask at 0: a chunk of length 0 at 0, then the chunk after the mask (residual 2).
    assert_eq!(
        check(1200, &[(0, 102)]),
        [(0, 0, vec![(0, 0)], 100), (100, 1100, vec![(2, 1100)], 100)]
    );
    // Adjacent masks: the hard range between them has no letters (residual 0, length 0).
    assert_eq!(
        check(1200, &[(100, 200), (200, 300)]),
        [
            (0, 100, vec![(0, 100)], 100),
            (200, 0, vec![(0, 0)], 100),
            (300, 900, vec![(0, 900)], 100),
        ]
    );
    for residual in 0..4 {
        let end = 600 + residual;
        let found = check(1200, &[(500, end)]);
        assert_eq!(found[1].0, 600);
        assert_eq!(found[1].2, vec![(residual, 600)]);
    }
    // One-letter masks whose chunks start before them (their HSP lists can merge).
    check(1200, &[(301, 302), (500, 503), (703, 706)]);
    // A range longer than MAX_DBSEQ_LEN: full chunks of it, the first with the overlap 0.
    let long = check(12_000_000, &[(100, 204), (11_000_000, 11_000_010)]);
    assert_eq!(long[1], (204, 5_000_000, vec![(0, 5_000_000)], 0));
    assert_eq!(long[2].0, 204 + 5_000_000 - 100);
    assert_eq!(long[2].3, 100);
    check(12_000_000, &[(100, 202)]);
    // A last mask at the end (the empty last range is not a chunk), masks at both ends.
    check(1200, &[(10, 20), (1100, 1200)]);
    check(1200, &[(0, 100), (1100, 1200)]);
    // Empty masks at 0 before a mask that runs to the end (review F1 of M4a-2b): the chunk
    // from 0 takes NCBI's "no chunking" branch, whose full range LOSAT does not scan past the
    // chunk (M4a-2c); so does a mask that runs to the end alone, and a subject masked whole
    // (a chunk of no letters).
    let found = check(1200, &[(0, 0), (1000, 1200)]);
    assert_eq!(found[1], (0, 1000, vec![(0, 1000)], 100));
    assert_eq!(
        check(1200, &[(1000, 1200)]),
        [(0, 1000, vec![(0, 1000)], 100)]
    );
    assert_eq!(check(1200, &[(0, 1200)]), [(0, 0, vec![(0, 0)], 100)]);
    // A mask of no letters at the end: the one chunk is the whole subject, NCBI's own.
    assert_eq!(
        check(1200, &[(1200, 1200)]),
        [(0, 1200, vec![(0, 1200)], 100)]
    );
    // Random sorted, disjoint masks (empty ones too, some sets starting with empty masks at
    // 0), every shape: the chunks are NCBI's arithmetic, refused or not.
    let mut seed = 0x9E37_79B9_7F4A_7C15u64;
    let mut next = |bound: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % bound) as i32
    };
    for case in 0..2000 {
        let length = if case % 50 == 0 {
            5_000_000 + next(3_000_000)
        } else {
            1 + next(3000)
        };
        let mut masks = vec![(0, 0); (next(4) - 1).max(0) as usize];
        let mut at = 0;
        for _ in 0..next(6) {
            let start = at + next(400) * (1 + length / 3000);
            let end = start + next(60);
            if end > length {
                break;
            }
            masks.push((start, end));
            at = end;
        }
        check(length, &masks);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:279-308 (cited at
// `SubjectSplitState::next_chunk` and `cut_soft_ranges`)
// `PrelimBatch::ranges_can_step_back` is decided on a sequence's masks, the word finder scans the
// ranges of its chunks: with masks in the order of their start (`masks_in_start_order`) the
// ranges with letters of every chunk ascend from its start, also when they are cut for the chunks
// of a sequence over MAX_DBSEQ_LEN and the masks overlap or nest. The first case is why the order
// of the starts decides and not the ranges of the whole sequence: they ascend, and yet the last
// chunk gets a range that starts before it.
#[test]
fn the_soft_ranges_of_every_chunk_ascend_with_masks_in_start_order() {
    use crate::core::subject_split::masks_in_start_order;
    let length = 12_000_000;
    // Whether the ranges with letters ascend from 0: in the whole sequence, and in every chunk.
    let ascend = |ranges: &[(i32, i32)]| {
        let mut read = 0;
        ranges
            .iter()
            .filter(|range| range.0 < range.1)
            .all(|range| {
                let after = range.0 >= read;
                read = range.1;
                after
            })
    };
    let chunks_ascend = |masks: &[(i32, i32)]| {
        losat_chunks(length, None, Some(&complement(masks, length)))
            .iter()
            .all(|chunk| ascend(&chunk.2))
    };
    let stored = |masks: &[(i32, i32)]| -> Vec<(u32, u32)> {
        masks.iter().map(|&(s, e)| (s as u32, e as u32)).collect()
    };
    let masks = [
        (590, 585_293),
        (5_000_274, 10_221_682),
        (10_000_067, 10_000_269),
        (5_000_078, 9_764_910),
        (5_000_410, 5_000_416),
        (9_999_917, 10_000_007),
    ];
    assert!(ascend(&complement(&masks, length)) && !chunks_ascend(&masks));
    assert!(!masks_in_start_order(&stored(&masks)));
    let mut seed = 0x9E37_79B9_7F4A_7C15u64;
    let mut next = |bound: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % bound) as i32
    };
    for _ in 0..3000 {
        // Masks that crowd around the ends of the chunks (5,000,000 less the overlap apart).
        let mut masks: Vec<(i32, i32)> = (0..1 + next(12))
            .map(|_| {
                let start = 4_999_900 * next(3) + next(600);
                let longest = if next(4) == 0 { 7_000_000 } else { 300 };
                (start, (start + next(longest)).min(length))
            })
            .collect();
        masks.sort_by_key(|&(start, _)| start);
        assert!(masks_in_start_order(&stored(&masks)));
        assert!(chunks_ascend(&masks), "{masks:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-310, 579-584 (quoted
// at `SubjectSplitState::next_chunk`); na_ungapped.c:1647-1668, masksubj.inl:43-58,
// blast_engine.c:493-500, 565 and blast_hits.c:2873-2911, 2956 (cited at `HardMaskShape::of_scan`)
// The refusals of `-db_hard_mask` against NCBI's chunks (the model above, not the chunker
// that the refusals run; reviews F1-F3 and T1 of M4a-2b, review 2 F1 and T1): a shape is
// refused as `TailMask` exactly when a chunk shorter than the sequence scans the full range
// and the scan reads a word (`length >= word`), at a word below `TAIL_MASK_SEARCHED_WORD`
// (series NP, M4a-2c: at 11 and more LOSAT searches it), and as `ShortLastMask` exactly when NCBI's
// merge after the final chunk can take an HSP of an earlier chunk by the overlap that it reads
// past its list: the final chunk is of the last hard range and scans a word (else NCBI does
// not merge it), and an earlier chunk of another hard range that scans a word ends after the
// final chunk's offset (`hspcnt1`; a chunk of the same range is LOSAT's overlap, decision
// B-d); an accepted shape has neither. A chunk scans a word when one of its `seq_ranges`
// holds `word` letters (`s_DetermineScanningOffsets`). Random sorted masks of sequences of 1
// to 64 letters (a third of the sets with empty masks at 0 first, words of 4 to 16 letters),
// and of sequences of up to 15,000,000 letters with one to four masks of 0 to 5 letters (some
// longer) at random places (words of 4 to 28 letters), where ranges over MAX_DBSEQ_LEN letters
// are cut into several chunks and the final chunk can follow a full chunk of its own range.
#[test]
fn hard_mask_refusals_are_the_merges_that_ncbi_decides_past_its_list() {
    use crate::blastinput::db_mask::{HardMaskShape, HardScan, TAIL_MASK_SEARCHED_WORD};
    let mut seed = 0x2545_F491_4F6C_DD1Du64;
    let mut next = |bound: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % bound) as i32
    };
    // tails, shorts, accepted; of the long sequences: shorts, accepted with the final chunk
    // after a chunk of its own range (B-d), and accepted where only chunks that scan no word
    // end after the final chunk's offset (review 2 F1).
    let mut counts = [0usize; 6];
    for case in 0..40_000 {
        let long = case % 2 == 1;
        let (length, word) = if long {
            (1 + next(15_000_000), 4 + next(25))
        } else {
            (1 + next(64), 4 + next(13))
        };
        let mut masks = vec![
            (0, 0);
            if next(3) == 0 {
                1 + next(3) as usize
            } else {
                0
            }
        ];
        let mut at = 0;
        for _ in 0..1 + next(4) {
            let (start, end) = if long {
                let start = at + next((length - at).max(1) as u64);
                let letters = if next(8) == 0 { next(5_000) } else { next(6) };
                (start, (start + letters).min(length))
            } else {
                let start = at + next(8);
                (start, (start + next(12)).min(length))
            };
            if start > length {
                break;
            }
            masks.push((start, end));
            at = end;
        }
        let hard = complement(&masks, length);
        let chunks = ncbi_ranged_chunks(length, Some(&hard), None);
        let scans = |chunk: &ModelChunk| chunk.2.iter().any(|&(left, right)| left + word <= right);
        let scans_past = chunks
            .iter()
            .any(|(chunk, _)| chunk.1 < length && chunk.2 == [(0, length)] && length >= word);
        // The final chunk of the last hard range, after which NCBI reads the overlap past
        // the list (the loop ends there), and the earlier chunks that end after its offset.
        let (merges_past, after_own_range, only_no_word) = match chunks.split_last() {
            Some(((last, range), earlier)) if *range == hard.len() - 1 => {
                let reach = |chunk: &ModelChunk| chunk.0 + chunk.1 > last.0;
                (
                    scans(last)
                        && earlier
                            .iter()
                            .any(|(chunk, other)| other != range && scans(chunk) && reach(chunk)),
                    earlier.last().is_some_and(|(_, other)| other == range),
                    scans(last)
                        && earlier
                            .iter()
                            .any(|(chunk, other)| other != range && reach(chunk))
                        && !earlier
                            .iter()
                            .any(|(chunk, other)| other != range && scans(chunk) && reach(chunk)),
                )
            }
            _ => (false, false, false),
        };
        let stored: Vec<(u32, u32)> = masks
            .iter()
            .map(|&(start, end)| (start as u32, end as u32))
            .collect();
        let scan = HardScan::Nucleotide {
            scanned_word: word as usize,
            lead: 0,
            ungapped: false,
            window: 0,
        };
        let shape = HardMaskShape::of_scan(&stored, None, &|| Some(length as usize), scan, None);
        // The same shape from the bounds of the length that the index gives (the packed bytes
        // and 0 to 3 letters in the last one; review 2 S4).
        let low = (length - length % 4) as usize;
        assert_eq!(
            HardMaskShape::of_scan(
                &stored,
                Some((low, low + 3)),
                &|| Some(length as usize),
                scan,
                None,
            ),
            shape,
            "{length} {masks:?} word {word}: bounds"
        );
        match shape {
            Ok(Some(HardMaskShape::TailMask { .. })) => counts[0] += 1,
            Ok(Some(HardMaskShape::ShortLastMask { .. })) => {
                counts[1] += 1;
                counts[3] += usize::from(long);
            }
            Ok(None) => {
                counts[2] += 1;
                counts[4] += usize::from(long && after_own_range);
                counts[5] += usize::from(only_no_word);
            }
            other => panic!("{length} {masks:?}: {other:?}"),
        }
        assert_eq!(
            matches!(shape, Ok(Some(HardMaskShape::TailMask { .. }))),
            scans_past && (word as usize) < TAIL_MASK_SEARCHED_WORD,
            "{length} {masks:?} word {word}: {chunks:?}"
        );
        assert_eq!(
            matches!(shape, Ok(Some(HardMaskShape::ShortLastMask { .. }))),
            merges_past && !scans_past,
            "{length} {masks:?} word {word}: {chunks:?}"
        );
    }
    assert!(
        counts[0] > 300
            && counts[1] > 1000
            && counts[2] > 10_000
            && counts[3] > 100
            && counts[4] > 1000
            && counts[5] > 100,
        "{counts:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2384-2388
// A saved hit of context 2 (offset 1302 of the concatenated query) whose walk took 1082 letters
// of the contexts before it keeps NCBI's context-relative `Int4` start, -1082, its length, and
// the greedy seed `q_start + length/2` (blast_gapalign.c:4012-4017), negative here; the sort
// compares the concatenated query's start (`score_compare_match`, blast_extend.c:271-304),
// which no hit of the context before it (offset 1001) shares.
#[test]
fn a_hit_that_starts_left_of_its_context_keeps_ncbis_signed_start() {
    // The batch's contexts (`UngappedHit::context_idx` indexes them): 0 and 1 of query 0, 2 of
    // query 1.
    let contexts = [
        QueryContext {
            query_idx: 0,
            frame: 1,
            query_offset: 0,
            len: 1000,
            masks: Vec::new(),
        },
        QueryContext {
            query_idx: 0,
            frame: -1,
            query_offset: 1001,
            len: 300,
            masks: Vec::new(),
        },
        QueryContext {
            query_idx: 1,
            frame: 1,
            query_offset: 1302,
            len: 300,
            masks: Vec::new(),
        },
    ];
    let ctx = &contexts[2];
    let ungapped = UngappedData {
        q_start: 220,
        s_start: 0,
        length: 1382,
        score: i32::MAX - 40,
    };
    let hit = UngappedHit::saved(2, ctx, 1302 + 250, 1332, &ungapped);
    assert_eq!(
        (hit.qs(&contexts), hit.qe(&contexts), hit.length()),
        (-1082, 300, 1382)
    );
    assert_eq!((hit.seed_q_off, hit.seed_s_off), (250, 1332));
    assert_eq!(hit.greedy_seed(&contexts), (-391, 691));
    let in_context = UngappedHit::saved(
        2,
        ctx,
        1302 + 250,
        1332,
        &UngappedData {
            q_start: 1302 + 200,
            s_start: 1232,
            length: 100,
            score: 90,
        },
    );
    assert_eq!(
        (in_context.qs(&contexts), in_context.qe(&contexts)),
        (200, 300)
    );
    assert_eq!(in_context.greedy_seed(&contexts), (250, 1282));
    let before = UngappedHit::saved(
        1,
        &contexts[1],
        1001 + 10,
        1332,
        &UngappedData {
            q_start: 221,
            ..ungapped
        },
    );
    // The same score, subject start and length: the concatenated query's start decides.
    assert_eq!(
        score_compare_ungapped_hits(&hit, &before),
        std::cmp::Ordering::Less
    );
    assert_eq!(
        score_compare_ungapped_hits(&before, &hit),
        std::cmp::Ordering::Greater
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:699-715 (the re-evaluation
// loop, `Blast_HSPReevaluateWithAmbiguitiesUngapped`) and :453-456 (the kept offsets)
// An `-ungapped` HSP of context 1 whose NCBI start lies 21 letters before it (20 letters of
// context 0 and the sentinel) is read from there: a part before the context below the cutoff
// is dropped at the sentinel (the HSP is the context's), one at the cutoff or more stays the
// HSP unless the context's letters score more (then the HSP is theirs), and where it stays
// NCBI's offsets are negative, kept (`PrelimHit::prelim_qs`, `prelim_qe`) with the identities
// of its letters before the context (`-perc_identity 100` keeps it).
#[test]
fn an_ungapped_hsp_is_reevaluated_from_ncbis_start_before_its_context() {
    let matrix = build_blastna_matrix(2, -3);
    // BLASTNA A, C, G, T = 0..3; `other` is a mismatch of each.
    let other = |b: u8| (b + 1) % 4;
    let ctx0: Vec<u8> = (0..20u8).map(|i| (i * 7 + 3) % 4).collect();
    let ctx1: Vec<u8> = (0..40u8).map(|i| (i * 5 + 1) % 4).collect();
    let concat: Vec<u8> = [ctx0.as_slice(), &[15], ctx1.as_slice()].concat();
    // `before` letters of ctx0's tail match the subject (the rest mismatch), then the letter
    // against the sentinel, then the first `inside` letters of ctx1 match.
    let run = |before: usize, inside: usize, percent_identity: f64| {
        let mut subject: Vec<u8> = ctx0
            .iter()
            .enumerate()
            .map(|(i, &b)| if i >= 20 - before { b } else { other(b) })
            .collect();
        subject.push(0);
        subject.extend(
            ctx1.iter()
                .enumerate()
                .map(|(i, &b)| if i < inside { b } else { other(b) }),
        );
        // NCBI's offsets -21 and 40.
        let mut hits = vec![PrelimHit {
            context_idx: 1,
            query_idx: 0,
            query_frame: -1,
            query_context_offset: 21,
            prelim_qs: -21,
            prelim_qe: 40,
            prelim_ss: 0,
            prelim_se: 61,
            prelim_score: i32::MAX - 5,
            seed_qs: 0,
            seed_ss: 21,
            prelim_evalue: 0.0,
        }];
        ungapped_subject_stage(
            &mut hits,
            subject.len(),
            &|from, to, out: &mut [u8]| {
                out.copy_from_slice(&subject[from..to]);
                Ok::<(), std::convert::Infallible>(())
            },
            &crate::utils::threading::SearchPool::x_serial(),
            &concat,
            &concat,
            &matrix,
            &[10, 10],
            percent_identity,
            |_| 0.0,
            PrelimReap::Evalue(10.0),
        )
        .unwrap();
        hits.iter()
            .map(|h| {
                (
                    h.prelim_qs,
                    h.prelim_qe,
                    h.prelim_ss,
                    h.prelim_se,
                    h.prelim_score,
                    h.prelim_qe - h.prelim_qs,
                )
            })
            .collect::<Vec<_>>()
    };
    // Below the cutoff before the context (2 matches, 4 < 10): the context's 15 matches.
    assert_eq!(run(2, 15, 0.0), vec![(0, 15, 21, 36, 30, 15)]);
    // At the cutoff or more before it (12 matches, 24) and 10 matches inside (20): the piece
    // before it, at NCBI's offsets -13 and -1, all 12 letters identical.
    assert_eq!(run(12, 10, 100.0), vec![(-13, -1, 8, 20, 24, 12)]);
    // The same piece before it, and 30 matches inside (60 > 24): the context's piece.
    assert_eq!(run(12, 30, 0.0), vec![(0, 30, 21, 51, 60, 30)]);
    // Ties keep the piece before the context (`sum > score`): 12 matches each side.
    assert_eq!(run(12, 12, 0.0), vec![(-13, -1, 8, 20, 24, 12)]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:466-469,503-507,599
// A megablast traceback start more than 3000 letters outside its 30-letter context on a
// subject of 100000 letters (remaining-gaps X1b-o review 2 M1). Past the context's end
// `AdjustSubjectRange` gives a range shorter than the start (`s_avail` -1001) and the greedy
// aligns to the left of the start only; before the context it gives a start of -1001 in the
// range and the greedy aligns to the right only, also when the shift passes the subject's end
// (range length -1). Each alignment is the run of letters set to match, and its subject
// offsets after the shift are those letters' (no HSP is dropped and no slice panics).
#[test]
fn a_traceback_start_far_outside_its_context_aligns_on_a_long_subject() {
    // Contexts 0 (5000 letters), 1 (30 A) and 2 (5000), sentinels between them; contexts 0
    // and 2 cycle through the four letters, so no gap meets a run of matches.
    let cycle = |n: usize, a: usize| (0..n).map(|i| ((i * 7 + a) % 4) as u8).collect::<Vec<_>>();
    let concat = [
        cycle(5000, 1),
        vec![15],
        vec![0; 30],
        vec![15],
        cycle(5000, 2),
    ]
    .concat();
    let ctx = QueryContext {
        query_idx: 0,
        frame: 1,
        query_offset: 5001,
        len: 30,
        masks: Vec::new(),
    };
    let query = context_query(&concat, &ctx);
    // A subject of 100000 C (no match of the A context) with `run` (concatenated query
    // places) copied at `at`; the traceback from NCBI's start `(q_start, s_start)`, its
    // range, and the alignment's query offsets, subject offsets after the shift and score.
    let trace = |q_start: i32, s_start: usize, run: std::ops::Range<usize>, at: usize| {
        let mut subject = vec![1u8; 100_000];
        subject[at..at + run.len()].copy_from_slice(&concat[run]);
        let mut s_adj = s_start as i32;
        let mut s_len = subject.len() as i32;
        let shift = adjust_subject_range(&mut s_adj, &mut s_len, q_start, query.len);
        let start: traceback_hsp::TraceStart = (q_start, s_start, shift, s_len, s_adj, 0);
        let (qs, qe, ss, se, score, _, ops) = greedy_gapped_alignment_with_traceback(
            query,
            traceback_hsp::adjusted_subject((&subject, 0), &start),
            subject.len(),
            q_start,
            s_adj,
            1,
            -2,
            0,
            0,
            54,
            &mut GreedyAlignScratch::new(),
        )
        .expect("NCBI aligns from a start outside its context");
        (
            (shift, s_len, s_adj),
            (qs, qe, ss + shift, se + shift, score),
            ops,
        )
    };
    // Past the end: context 2's first 4000 letters end at offset 4031, copied to end at 4093.
    assert_eq!(
        trace(4031, 4093, 5032..9032, 93),
        (
            (0, 3092, 4093),
            (31, 4031, 93, 4093, 4000),
            vec![GapEditOp::Sub(4000)]
        )
    );
    // Before the start: context 0's last 4000 letters from offset -4001, copied from 50000.
    assert_eq!(
        trace(-4001, 50_000, 1000..5000, 50_000),
        (
            (51_001, 6030, -1001),
            (-4001, -1, 50_000, 54_000, 4000),
            vec![GapEditOp::Sub(4000)]
        )
    );
    // The same start near the subject's end: the shift passes it, and the right extension
    // reads the subject's last 1000 letters.
    assert_eq!(
        trace(-4001, 99_000, 1000..2000, 99_000),
        (
            (100_001, -1, -1001),
            (-4001, -3001, 99_000, 100_000, 1000),
            vec![GapEditOp::Sub(1000)]
        )
    );
}

// An HSP outside its query context (`BlastnHsp::internal_q_offset_0`: a start below 0 or an
// end past the context's length) reaches the reports; the search fails or refuses a batch
// where one has a Seq-align query start below 0 (`BlastnHsp::seqalign_query_start`,
// `left_of_query_refusal`: a plus-strand start left of the context, or a minus-strand
// end past it), and the reports show one past the query's end (remaining-gaps X1b-p). The
// drops before it compare NCBI's signed offsets: an HSP left of its context sorts before one
// at offset 0 with the same score and subject range.
#[test]
fn an_hsp_outside_its_context_sorts_by_ncbis_offsets() {
    let hsp = |offset: i32, end: i32| BlastnHsp {
        identity: 100.0,
        length: (end - offset) as usize,
        mismatch: 0,
        gapopen: 0,
        q_start: 0,
        q_end: 0,
        s_start: 0,
        s_end: 0,
        e_value: 0.0,
        bit_score: 0.0,
        num_ident: (end - offset) as usize,
        query_frame: 1,
        query_length: 100,
        q_idx: 0,
        s_idx: 0,
        raw_score: 24,
        internal_q_offset_0: offset,
        internal_q_end_0: end,
        internal_s_offset_0: 8,
        internal_s_end_0: 20,
        internal_query_context_offset: 0,
        gap_info: None,
        num_positives: (end - offset) as usize,
    };
    let left = hsp(-13, -1);
    assert_eq!(left.seqalign_query_start(), -13);
    assert_eq!(hsp(100, 112).seqalign_query_start(), 100);
    let mut minus = hsp(-12, -2);
    minus.query_frame = -1;
    assert_eq!(minus.seqalign_query_start(), 102);
    // `starts_left_of_record` is `record_query_start(..) < 0`, tested first as X1b-o tested an
    // HSP outside its context: inside it (and on its right) no start is below 0.
    assert!(left.outside_query_context() && left.starts_left_of_record(0, false));
    assert!(left.starts_left_of_record(12, false) && left.starts_left_of_record(12, true));
    assert!(!left.starts_left_of_record(13, true));
    assert!(minus.outside_query_context() && !minus.starts_left_of_record(0, true));
    for inside in [hsp(0, 12), hsp(88, 100)] {
        assert!(!inside.outside_query_context());
        assert!(!inside.starts_left_of_record(0, false) && !inside.starts_left_of_record(0, true));
    }
    assert!(hsp(-1, 11).outside_query_context() && hsp(100, 112).outside_query_context());
    assert!(!hsp(100, 112).starts_left_of_record(0, false));
    (minus.internal_q_offset_0, minus.internal_q_end_0) = (95, 104);
    assert_eq!(minus.seqalign_query_start(), -4);
    assert!(minus.starts_left_of_record(0, false) && minus.starts_left_of_record(3, true));
    assert!(!minus.starts_left_of_record(4, true) && minus.starts_left_of_record(4, false));
    assert_eq!(
        crate::algorithm::blastn::hsp::score_compare_hsps(&left, &hsp(0, 12)),
        std::cmp::Ordering::Less
    );
}

// No NCBI counterpart (caller contract of LOSAT's `run_local` entry): a `-db` search must call
// `run_local_database`, and callers of `run_local` with WindowMasker or `-filtering_db` must
// populate the counts source, registry, or resolved repeat filter before calling `run_local`.
#[test]
fn run_local_refuses_database_and_unresolved_filter_inputs() {
    let parse = |words: &[&str]| {
        let mut argv = vec!["losat", "blastn", "-query", "q"];
        argv.extend_from_slice(words);
        crate::cli::try_parse_from(argv).unwrap().blastn()
    };
    let call = |args: BlastnArgs, outfmt: &str| {
        let (mut sink, mut diagnostics) = (Vec::new(), Vec::new());
        let result = {
            let mut outputs =
                ReportOutputs::single(outfmt, OutputSink::Writer(&mut sink), &mut diagnostics);
            run_local(args, &[], &crate::api::QueryEnd::Input, &[], &mut outputs)
        };
        (result, sink, diagnostics)
    };

    let assert_refused = |args: BlastnArgs, outfmt: &str, expected: &str, label: &str| {
        let (result, sink, diagnostics) = call(args, outfmt);
        assert_eq!(format!("{:#}", result.unwrap_err()), expected, "{label}");
        assert!(sink.is_empty() && diagnostics.is_empty(), "{label}");
    };

    let db_msg = "-db (a database search) is run by run_local_database, not run_local";
    for outfmt in ["6", "11"] {
        assert_refused(parse(&["-db", "nt"]), outfmt, db_msg, outfmt);
    }

    let wm_db_msg = "-window_masker_db (a WindowMasker counts file) needs its counts source set before calling run_local (BlastnArgs::window_masker_counts)";
    assert_refused(
        parse(&["-subject", "s", "-window_masker_db", "counts.obinary"]),
        "6",
        wm_db_msg,
        "window_masker_db",
    );

    let wm_taxid_msg = "-window_masker_taxid (a directory of WindowMasker counts files) needs its registry and counts source set before calling run_local (BlastnArgs::window_masker_registry, BlastnArgs::window_masker_counts)";
    let taxid_cases: [(&str, fn(&mut BlastnArgs)); 3] = [
        ("missing both", |_| {}),
        ("missing counts", |a| {
            a.window_masker_registry = Some(Ok(
                crate::blastinput::ncbi_environment::WindowMaskerRegistry::default(),
            ));
        }),
        ("missing registry", |a| {
            a.window_masker_counts = Some(Arc::new(crate::utils::winmask::FileCounts));
        }),
    ];
    for (label, configure) in taxid_cases {
        let mut args = parse(&["-subject", "s", "-window_masker_taxid", "9606"]);
        configure(&mut args);
        assert_refused(args, "6", wm_taxid_msg, label);
    }

    // `-window_masker_taxid 0` disables WindowMasker, so it passes the guard and reaches the
    // empty-subject check (`check_subjects_not_empty`).
    let (result, sink, diagnostics) =
        call(parse(&["-subject", "s", "-window_masker_taxid", "0"]), "6");
    let native = result
        .unwrap_err()
        .downcast::<crate::cli::NativeError>()
        .expect("taxid 0 reaches check_subjects_not_empty");
    assert_eq!(native.exit, 3);
    assert!(String::from_utf8(native.message)
        .unwrap()
        .contains("Empty CBlastQueryVector"));
    assert!(sink.is_empty() && diagnostics.is_empty());

    let rpt_msg = "-filtering_db (a BLAST database of repeats) needs its repeat filter resolved with the run's settings (BlastnArgs::resolve_repeat_filter)";
    assert_refused(
        parse(&["-subject", "s", "-filtering_db", "repeats"]),
        "6",
        rpt_msg,
        "filtering_db",
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-996
// NCBI reference (598d8ae6): c++/src/algo/blast/api/traceback_stage.cpp:231-253
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback_mt_priv.c:218-228
// `gap_align_setup_error` checks the statistics count 0 first, then the average subject length
// (using the caller's `subject_error`, e.g. `Traceback failed` for the batch traceback set-up
// after all split chunks were invalid), and only after that the greedy set-up refusals.
#[test]
fn gap_align_setup_error_orders_count_subject_and_greedy_checks() {
    let parse = |words: &[&str]| {
        let mut argv = vec!["losat", "blastn", "-query", "q", "-subject", "s"];
        argv.extend_from_slice(words);
        crate::cli::try_parse_from(argv).unwrap().blastn()
    };
    let prepared = PreparedSubjects {
        records: &[],
        stores: None,
        metadata: SubjectMetadata {
            db_len_total: 0,
            db_num_seqs: 0,
        },
        packed: std::sync::OnceLock::from(PackedRecords::default()),
    };
    let subjects = SubjectSource::Prepared(&prepared);
    let seq_data = |db_len_total: i64, db_num_seqs: i32| SequenceData {
        queries: &[],
        query_masks: Vec::new(),
        db_len_total,
        db_num_seqs,
    };

    // Count 0 beats both subject-length and greedy refusals.
    let mo00 = parse(&[
        "-task",
        "megablast",
        "-reward",
        "0",
        "-penalty",
        "0",
        "-gapopen",
        "0",
        "-gapextend",
        "0",
    ]);
    let count0 = context_statistics::gap_align_setup_error(
        &mo00,
        subjects,
        &seq_data(100, 0),
        false,
        crate::blastinput::app::TRACEBACK_FAILED,
    )
    .expect("count 0 refused");
    assert!(count0
        .to_string()
        .starts_with(crate::algorithm::common::database::STATISTICS_COUNT_ZERO));

    // Average subject length < 1 beats greedy refusals and uses the caller's engine message.
    let short = context_statistics::gap_align_setup_error(
        &mo00,
        subjects,
        &seq_data(1, 3),
        false,
        crate::blastinput::app::TRACEBACK_FAILED,
    )
    .expect("short average subject length fails");
    let native = short
        .downcast::<crate::cli::NativeError>()
        .expect("engine error");
    assert_eq!(native.exit, 3);
    assert_eq!(native.message, b"LOSAT engine error: Traceback failed\n");

    // When subjects pass, the greedy set-up refusal fires.
    let greedy = context_statistics::gap_align_setup_error(
        &mo00,
        subjects,
        &seq_data(1000, 10),
        false,
        crate::blastinput::app::TRACEBACK_FAILED,
    )
    .expect("matrix-only greedy refused");
    assert!(greedy.downcast_ref::<crate::cli::NativeError>().is_none());
    assert!(greedy.to_string().contains("reward 0 and penalty 0"));
}

// No NCBI counterpart (EXPERIMENT LOSAT_X_BNSORTINPLACE): the batch's contexts of the sort tests,
// two strands of each of `queries` queries, the first at offset 0 and each context 300 letters
// after a sentinel (so the second context of the first query starts at 1001 and the third at
// 1302 when `first_len` is 1000).
fn x_sort_test_contexts(queries: u32, first_len: usize) -> Vec<QueryContext> {
    let mut contexts = Vec::new();
    let mut offset = 0usize;
    for query_idx in 0..queries {
        for frame in [1, -1] {
            let len = if offset == 0 { first_len } else { 300 };
            contexts.push(QueryContext {
                query_idx,
                frame,
                query_offset: offset as i32,
                len,
                masks: Vec::new(),
            });
            offset += len + 1;
        }
    }
    contexts
}

// No NCBI counterpart (EXPERIMENT LOSAT_X_BNSORTINPLACE): `n` initial hits saved as the seed
// stages save them (`UngappedHit::saved`), each value of the comparator drawn from two to four
// (a score below 0 and one near `INT4_MAX`, a start in the concatenated query below 0 and starts
// left of the hit's context), the context drawn apart from them (so hits of other contexts have
// the same values), and the subject offset of the word hit the hit's index (its identity in the
// comparisons); with `balanced` the contexts are taken in turn (each query holds as many hits).
// Each hit's `ordinal` is left stale (the reverse of its place).
fn x_sort_test_hits(
    n: usize,
    contexts: &[QueryContext],
    seed: u64,
    balanced: bool,
) -> Vec<UngappedHit> {
    let mut state = seed | 1;
    let mut next = move |m: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % m as u64) as usize
    };
    let scores = [-7, 90, i32::MAX - 40];
    let s_starts = [0usize, 1232, 4_999_999];
    let lengths = [1usize, 100, 1382];
    let q_starts = [(-5i64) as usize, 220, 1302 + 200, 1001 + 10];
    let mut hits: Vec<UngappedHit> = (0..n)
        .map(|index| {
            let context_idx = if balanced {
                index % contexts.len()
            } else {
                next(contexts.len())
            };
            let ctx = &contexts[context_idx];
            UngappedHit::saved(
                context_idx as u32,
                ctx,
                ctx.query_offset as usize + next(ctx.len),
                index,
                &UngappedData {
                    q_start: q_starts[next(q_starts.len())],
                    s_start: s_starts[next(s_starts.len())],
                    length: lengths[next(lengths.len())],
                    score: scores[next(scores.len())],
                },
            )
        })
        .collect();
    for (place, hit) in hits.iter_mut().enumerate() {
        hit.ordinal = (n - place) as u32;
    }
    hits
}

// No NCBI counterpart: every field of the hits but the ordinal, in their order.
fn x_sort_test_fields(hits: &[UngappedHit]) -> Vec<(u64, u64, u32, u32, u32)> {
    hits.iter()
        .map(|hit| {
            (
                hit.k1,
                hit.k2,
                hit.context_idx,
                hit.seed_q_off,
                hit.seed_s_off,
            )
        })
        .collect()
}

// No NCBI counterpart (EXPERIMENT LOSAT_X_BNSORTINPLACE): the pool of the sort tests, apart from
// `X_SORT`, which other tests of the process use.
fn x_sort_test_idle_bytes() -> usize {
    1 << 30
}
static X_SORT_TEST_POOL: crate::utils::x_mapped::XPool<UngappedHit> =
    crate::utils::x_mapped::XPool::new(x_sort_test_idle_bytes);

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:306-310 (the sort by score,
// glibc 2.39's stable qsort with `score_compare_match`, blast_extend.c:271-304)
// EXPERIMENT (LOSAT_X_BNSORTINPLACE): the hits numbered and sorted in place on `(k1, k2,
// ordinal)` come in the order of the stable sort with the comparator (`=0`'s, with `sort_by`'s
// scratch and with a mapped one), for no hits, one, 100 with the same values, 200 and 40,000
// (above the 1 MiB from which the stable sort's scratch is mapped) with two to four values per
// key; and so does a chunk's sort (`x_sort_chunk_hits`, the switch's side). The hits' ordinals are
// stale before the sort (the reverse of their places), so a sort that left them out of its key or
// did not number the hits first would reorder the hits with the same keys in the lists of 200 and
// 40,000 random hits (the 100 hits with the same values are one run that the unstable sort leaves
// as it is, so that list does not catch it); one that sorted on a key without its `!` (score or
// length ascending) or with a sign not flipped (`-7` above `90`, `-5` above `220`) would reorder
// the hits with other values.
#[test]
fn the_hits_sorted_in_place_come_in_the_stable_sorts_order() {
    let contexts = x_sort_test_contexts(2, 1000);
    let mut lists = vec![
        Vec::new(),
        x_sort_test_hits(1, &contexts, 3, false),
        x_sort_test_hits(200, &contexts, 5, false),
        x_sort_test_hits(200, &contexts, 7, false),
        x_sort_test_hits(40_000, &contexts, 11, false),
    ];
    let mut same = x_sort_test_hits(100, &contexts, 13, false);
    let first = same[0];
    for (index, hit) in same.iter_mut().enumerate() {
        *hit = UngappedHit {
            seed_s_off: index as u32,
            ordinal: hit.ordinal,
            ..first
        };
    }
    lists.push(same);
    for hits in lists {
        let mut expected = hits.clone();
        expected.sort_by(score_compare_ungapped_hits);
        let expected = x_sort_test_fields(&expected);

        let mut in_place = hits.clone();
        x_number_hits(&mut in_place);
        x_sort_ungapped_hits(&mut in_place, true, None);
        assert_eq!(x_sort_test_fields(&in_place), expected, "{}", hits.len());

        let mut stable = hits.clone();
        x_sort_ungapped_hits(&mut stable, false, None);
        assert_eq!(x_sort_test_fields(&stable), expected, "{}", hits.len());

        let mut mapped = hits.clone();
        x_sort_ungapped_hits(&mut mapped, false, Some(&X_SORT_TEST_POOL));
        assert_eq!(x_sort_test_fields(&mapped), expected, "{}", hits.len());

        let mut chunk = hits.clone();
        x_sort_chunk_hits(&mut chunk);
        assert_eq!(x_sort_test_fields(&chunk), expected, "{}", hits.len());
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2384-2392 (the saved hit),
// :4012-4017 (the greedy seed), c++/src/algo/blast/core/blast_extend.c:271-304
// (`score_compare_match`)
// The values the 32-byte hit gives (`UngappedHit`'s accessors) are those the 44-byte hit held,
// computed here as `saved` computed them, for hits of both strands of three queries (contexts
// at 0, 1001, 1302, ...), with starts left of their contexts and in the concatenated query below
// 0; and its keys order two hits as the comparator of those values does. A key or accessor that
// lost the sign of a value, or a subject end that is not the start plus the length, fails here.
#[test]
fn the_32_byte_hit_gives_the_values_the_44_byte_hit_held() {
    let contexts = x_sort_test_contexts(3, 1000);
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let mut next = move |m: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % m as u64) as usize
    };
    let old_compare = |a: &(i32, u32, i32, i32), b: &(i32, u32, i32, i32)| {
        // (score, s_start, length, q_start in the concatenated query)
        b.0.cmp(&a.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| b.2.cmp(&a.2))
            .then_with(|| a.3.cmp(&b.3))
            .then_with(|| b.2.cmp(&a.2))
    };
    let mut saved = Vec::new();
    for _ in 0..2000 {
        let context_idx = next(contexts.len());
        let ctx = &contexts[context_idx];
        let q_start = match next(3) {
            0 => (-(next(40) as i64)) as usize,
            1 => (ctx.query_offset as usize).saturating_sub(next(1500)),
            _ => ctx.query_offset as usize + next(ctx.len),
        };
        let ungapped = UngappedData {
            q_start,
            s_start: next(5_000_000),
            length: 1 + next(2000),
            score: next(200) as i32 - 100 + [0, i32::MAX - 300, i32::MIN + 300][next(3)],
        };
        let q_off = ctx.query_offset as usize + next(ctx.len);
        let s_off = next(5_000_000);
        let hit = UngappedHit::saved(context_idx as u32, ctx, q_off, s_off, &ungapped);
        // The 44-byte hit's fields, as `saved` set them.
        let qs = ungapped.q_start as i32 - ctx.query_offset;
        let qe = qs + ungapped.length as i32;
        let ss = ungapped.s_start as u32;
        let se = (ungapped.s_start + ungapped.length) as u32;
        assert_eq!(
            (hit.qs(&contexts), hit.qe(&contexts), hit.ss(), hit.se()),
            (qs, qe, ss, se)
        );
        assert_eq!(
            (hit.score(), hit.length(), hit.q_concat()),
            (ungapped.score, qe - qs, ctx.query_offset + qs)
        );
        assert_eq!(
            (
                hit.query_idx(&contexts),
                hit.context(&contexts).frame,
                hit.query_context_offset(&contexts)
            ),
            (ctx.query_idx, ctx.frame, ctx.query_offset)
        );
        assert_eq!(
            (hit.context_idx, hit.seed_q_off, hit.seed_s_off),
            (
                context_idx as u32,
                (q_off - ctx.query_offset as usize) as u32,
                s_off as u32
            )
        );
        let half = (qe - qs) / 2;
        assert_eq!(hit.greedy_seed(&contexts), (qs + half, ss as i32 + half));
        saved.push((hit, (ungapped.score, ss, qe - qs, ctx.query_offset + qs)));
    }
    for _ in 0..20_000 {
        let (a, a_old) = &saved[next(saved.len())];
        let (b, b_old) = &saved[next(saved.len())];
        let old = old_compare(a_old, b_old);
        assert_eq!((a.k1, a.k2).cmp(&(b.k1, b.k2)), old);
        assert_eq!(score_compare_ungapped_hits(a, b), old);
    }
}

// No NCBI counterpart (EXPERIMENT LOSAT_X_QGROUPPAR, LOSAT_X_BNSORTINPLACE): the hits of a chunk
// grouped by query for the query group tasks (`sort_ungapped_hits_for_gapped`, the production
// call), each query's sorted as its task sorts them (`gapped_hsp_list`: in place with the switch,
// else `sort_by`), are the chunk's sorted hits of that query, in their order: the hits are
// numbered in the order they were saved before they are grouped. Five queries hold a fifth of the
// hits each (their contexts taken in turn, so the plan runs the tasks); the hits' ordinals are
// stale before the call, so a grouping that did not number them first would reorder the hits with
// the same values.
#[test]
fn each_querys_hits_sorted_in_its_group_are_the_chunks_sorted_hits_of_that_query() {
    let contexts = x_sort_test_contexts(5, 300);
    let queries: Vec<FastaRecord> = (0..5)
        .map(|index| FastaRecord::new(format!("Query_{index}"), b"q", b"ACGT"))
        .collect();
    for (n, seed) in [(200usize, 17u64), (5_000, 19)] {
        let hits = x_sort_test_hits(n, &contexts, seed, true);
        let mut whole = hits.clone();
        whole.sort_by(score_compare_ungapped_hits);

        let mut grouped = hits.clone();
        let (census, order, _, total) = prelim_hsp_list::sort_ungapped_hits_for_gapped(
            &mut grouped,
            &contexts,
            prelim_hsp_list::PerQuery::FromStart,
            None,
            &queries,
        );
        let census = census.expect("grouped by query");
        assert!(order.is_some(), "the plan runs the query tasks: {census:?}");
        assert_eq!(total, n);
        // Every query has hits, so group `g` is query `g`; the slices cover the list.
        assert_eq!(census.len(), 5);
        assert_eq!(census.range(4).end, n);
        for query in 0..5u32 {
            assert_eq!(census.query(query), query);
            let slice = &mut grouped[census.range(query)];
            x_sort_ungapped_hits(slice, x_bn_sort_in_place(), None);
            let expected: Vec<UngappedHit> = whole
                .iter()
                .copied()
                .filter(|hit| hit.query_idx(&contexts) == query)
                .collect();
            assert_eq!(
                x_sort_test_fields(slice),
                x_sort_test_fields(&expected),
                "query {query} of {n}"
            );
        }
    }
}

// EXPERIMENT (LOSAT_X_BNUNITS): the gapped loop takes a chunk's list from its best hit on in pieces
// (`x_give_back_hits`): the pieces put one after the other are the list, each begins at the place
// it is given with, none is longer than the piece, and the list has given its memory back. Lists
// of no hit, one piece, one hit more, several pieces and a rest.
#[test]
fn the_pieces_of_the_gapped_loop_are_the_list_in_its_order() {
    let contexts = x_sort_test_contexts(5, 300);
    for n in [0usize, 1, 99, 100, 101, 200, 1_234] {
        let mut hits = x_sort_test_hits(n, &contexts, 23, true);
        let expected = x_sort_test_fields(&hits);
        let (mut seen, mut calls) = (Vec::new(), 0);
        let rest = prelim_hsp_list::x_give_back_hits(&mut hits, 100, |taken, first| {
            assert_eq!(first, seen.len(), "{n} hits: the piece's place");
            assert!(taken.len() <= 100, "{n} hits: a piece of {}", taken.len());
            seen.extend(x_sort_test_fields(taken));
            calls += 1;
            None
        });
        assert_eq!(rest, None);
        assert!(seen == expected, "{n} hits: the order");
        assert_eq!(calls, n.div_ceil(100).max(1), "{n} hits: the pieces");
        if n > 100 {
            assert_eq!(hits.capacity(), 0, "{n} hits: the list's memory");
        }
    }
    // A mapped list, whose read pages go back to the system piece by piece: none of a hit that is
    // still to be read.
    let list = x_sort_test_hits(50_000, &contexts, 31, true);
    let expected = x_sort_test_fields(&list);
    let mut hits = Vec::new();
    crate::utils::x_mapped::x_reserve_mapped(&mut hits, list.len());
    hits.extend_from_slice(&list);
    let mut seen = Vec::new();
    prelim_hsp_list::x_give_back_hits(&mut hits, 7_001, |taken, _| {
        seen.extend(x_sort_test_fields(taken));
        None
    });
    assert!(seen == expected, "a mapped list: the order");
    // A stop at a hit (the first, one inside a piece, the last of a piece, the first of the next,
    // the last of all): the hits before it were run, and the list holds the others in its order.
    for stop in [0usize, 5_000, 7_000, 7_001, 30_000, 49_999] {
        for mapped in [true, false] {
            let mut hits = Vec::new();
            if mapped {
                crate::utils::x_mapped::x_reserve_mapped(&mut hits, list.len());
            }
            hits.extend_from_slice(&list);
            let mut seen = Vec::new();
            let rest = prelim_hsp_list::x_give_back_hits(&mut hits, 7_001, |taken, first| {
                let at = stop.checked_sub(first).filter(|&at| at < taken.len());
                seen.extend(x_sort_test_fields(&taken[..at.unwrap_or(taken.len())]));
                at
            });
            let rest = rest.expect("a stop");
            assert_eq!(seen.len(), stop);
            seen.extend(x_sort_test_fields(&hits[rest..]));
            assert!(seen == expected, "stopped at {stop}: the order");
        }
    }
}

// No NCBI counterpart (X_HITS_MAX, decision X-68-3): a list of initial hits stops at the bound
// (here this thread's bound of 1,000, `XHitsMaxGuard`): pushes past it are dropped with no panic,
// its capacity never passes it (a doubling that would is cut at it, `x_reserve_ungapped`), and it
// is then full (`x_hits_full`), which ends the search (`prelim_subject::chunk_hsp_list`). The
// largest list that is not full (999 hits of five queries that hold as many) goes through both
// sorts, the chunk's (`x_sort_chunk_hits`) and the grouping for the query group tasks
// (`sort_ungapped_hits_for_gapped`), which number and group it within `u32`s. On the code before
// the bound the list took all 1,500 hits.
#[test]
fn a_list_of_initial_hits_stops_full_at_the_bound() {
    let _bound = XHitsMaxGuard::set(1_000);
    let contexts = x_sort_test_contexts(5, 300);
    let hits = x_sort_test_hits(1_500, &contexts, 29, true);
    let mut list = Vec::new();
    for &hit in &hits {
        x_push_ungapped(&mut list, hit);
        assert!(list.capacity() <= 1_000, "capacity {}", list.capacity());
    }
    assert_eq!(list.len(), 1_000);
    assert!(x_hits_full(&list));
    assert_eq!(
        x_sort_test_fields(&list),
        x_sort_test_fields(&hits[..1_000])
    );
    assert!(!x_grow_ungapped(&mut list), "a full list does not grow");

    // a doubling past the bound is cut at it, for the seed stages' growth and the merge's
    for mapped in [true, false] {
        let mut list: Vec<UngappedHit> = Vec::with_capacity(600);
        list.extend_from_slice(&hits[..600]);
        x_reserve_ungapped(&mut list, 1, mapped);
        assert!(
            (601..=1_000).contains(&list.capacity()),
            "mapped {mapped}: capacity {}",
            list.capacity()
        );
    }

    // the largest list that is not full
    let mut chunk = hits[..999].to_vec();
    assert!(!x_hits_full(&chunk));
    x_sort_chunk_hits(&mut chunk);
    let mut whole = hits[..999].to_vec();
    whole.sort_by(score_compare_ungapped_hits);
    assert_eq!(x_sort_test_fields(&chunk), x_sort_test_fields(&whole));
    let queries: Vec<FastaRecord> = (0..5)
        .map(|index| FastaRecord::new(format!("Query_{index}"), b"q", b"ACGT"))
        .collect();
    let mut grouped = hits[..999].to_vec();
    let (census, order, _, total) = prelim_hsp_list::sort_ungapped_hits_for_gapped(
        &mut grouped,
        &contexts,
        prelim_hsp_list::PerQuery::FromStart,
        None,
        &queries,
    );
    assert!(order.is_some(), "the plan runs the query tasks: {census:?}");
    assert_eq!(census.expect("grouped by query").total(), 999);
    assert_eq!(total, 999);
}

// No NCBI counterpart (X_HITS_MAX, decision X-68-3; review R2 F3 of RG-X C4): a search whose
// chunk's list of initial hits is full ends with LOSAT's out-of-memory report, exit status 4
// (the full-list branch of `prelim_subject::chunk_hsp_list`): a subject of 30 copies of the query
// gives 30 hits, past this thread's bound of 10 (`XHitsMaxGuard`; one thread, so the search runs
// on this thread), with outfmt 0 and 6 and with `-ungapped`, and writes no hit; the same search
// without the bound reports its hits. Without the branch the full list goes on to the sort and
// the search does not end with the report.
#[test]
fn a_search_with_a_full_list_ends_with_the_out_of_memory_report() {
    let mut state = 0x9E37_79B9_u32;
    let mut letters = |n: usize| -> String {
        (0..n)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 17;
                state ^= state << 5;
                b"ACGT"[(state >> 7) as usize % 4] as char
            })
            .collect()
    };
    let query_letters = letters(200);
    let subject_letters: String = (0..30)
        .map(|_| format!("{query_letters}{}", letters(60)))
        .collect();
    let query = format!(">q\n{query_letters}\n");
    let subject = format!(">s\n{subject_letters}\n");
    let search = |outfmt: &str, ungapped: bool| {
        let mut argv = vec![
            "losat",
            "blastn",
            "-query",
            "memory-query",
            "-subject",
            "memory-subject",
            "-outfmt",
            outfmt,
            "-num_threads",
            "1",
        ];
        if ungapped {
            argv.push("-ungapped");
        }
        let options = crate::cli::try_parse_from(argv).unwrap();
        let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
        let result = run_local(
            options.blastn(),
            &reader_records(&query, ReaderConfig::query("BLASTN", false, false)),
            &crate::api::QueryEnd::Input,
            &reader_records(&subject, ReaderConfig::subject("BLASTN", false, false)),
            &mut ReportOutputs::single(outfmt, OutputSink::Writer(&mut output), &mut diagnostics),
        );
        (result, output)
    };
    for (outfmt, ungapped) in [("6", false), ("0", false), ("6", true)] {
        let label = format!("outfmt {outfmt}, ungapped {ungapped}");
        let (result, output) = search(outfmt, ungapped);
        let hits = String::from_utf8(output).unwrap();
        assert!(result.is_ok(), "{label}: {result:?}");
        let reported = |text: &str| {
            if outfmt == "0" {
                text.contains("Sbjct")
            } else {
                !text.is_empty()
            }
        };
        assert!(reported(&hits), "{label}: {hits}");

        let _bound = XHitsMaxGuard::set(10);
        let (result, output) = search(outfmt, ungapped);
        let native = result
            .expect_err("a full list ends the search")
            .downcast::<crate::cli::NativeError>()
            .expect("LOSAT's out-of-memory report");
        assert_eq!(native.exit, 4, "{label}");
        assert_eq!(
            native.message,
            crate::cli::NativeError::out_of_memory().message,
            "{label}"
        );
        let output = String::from_utf8(output).unwrap();
        assert!(!reported(&output), "{label}: {output}");
    }
}

// No NCBI counterpart (EXPERIMENT LOSAT_X_BNSORTINPLACE): the in-place sort takes no scratch:
// a list of 40,000 hits (1.25 MiB, whose stable sort takes a mapped scratch from the pool and
// gives it back idle) leaves the pool without an idle buffer; the stable sort (`=0`) leaves one
// where buffers are mapped (`X_MAPPED_ALLOCATOR`). An in-place side that took the stable sort's
// path leaves one too.
#[test]
fn the_in_place_sort_takes_no_scratch_from_the_pool() {
    static POOL: crate::utils::x_mapped::XPool<UngappedHit> =
        crate::utils::x_mapped::XPool::new(x_sort_test_idle_bytes);
    let contexts = x_sort_test_contexts(2, 1000);
    let hits = x_sort_test_hits(40_000, &contexts, 23, false);
    let mut in_place = hits.clone();
    x_number_hits(&mut in_place);
    x_sort_ungapped_hits(&mut in_place, true, Some(&POOL));
    assert_eq!(POOL.x_idle_count(), 0);
    let mut stable = hits;
    x_sort_ungapped_hits(&mut stable, false, Some(&POOL));
    assert_eq!(
        POOL.x_idle_count(),
        usize::from(crate::utils::x_mapped::X_MAPPED_ALLOCATOR)
    );
    assert_eq!(x_sort_test_fields(&in_place), x_sort_test_fields(&stable));
}

// Line RG-XT item X7-6, fix round F4 of #1991 (review RR3-b, N1 and N3): of the batches that the
// loop takes out of a store in a run with `-subject` finds, it keeps the records whose ids the
// scope relates to a `-subject` record (`IdScope::collision` not `None`: own, a generated
// record's, weak, weak by the weak keys alone, several queries of one record), reads the others
// as records without ids and stops at the records without Seq-ids (`TakenFindRecords`);
// `kept_before` gives the records of the batches before a batch: every one, where a writer keeps
// them all, else those that a run with finds keeps, else none.
#[test]
fn a_run_with_subject_finds_keeps_the_related_records_of_the_batches_taken() {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    use crate::seqid::id_scope::{IdScope, RecordMark};
    let read = |text: &[u8]| {
        let config = ReaderConfig::query("BLASTN", false, false).with_parse_deflines(true);
        read_all(&mut FastaInputSource::from_bytes(text, config), &mut |_| {
            Ok(())
        })
        .unwrap()
    };
    let mark = |letters: &[u8]| Some(RecordMark::new(b">x", false, letters, std::iter::empty()));
    let scope = IdScope::new();
    let subjects = read(b">lcl|kco1 s\nTTTT\n>gb|KCW91004| s\nTTTT\n>pir|AB12| s\nTTTT\n");
    for subject in &subjects {
        scope.add_record(&subject.believed().unwrap().ids, mark(b"TTTT"), "subject");
    }
    // A record whose id is generated (`lcl|Subject_1`), which the reader adds without a mark.
    let generated = read(b">lcl|Subject_1 s\nTTTT\n");
    scope.add_record(&generated[0].believed().unwrap().ids, None, "subject");
    let mut first = read(
        b">lcl|kco1 own\nACGT\n>lcl|qa none\nACGT\n>gb|KCW91004.1| weak\nACGT\n\
          >gb|KCW91004.2| several\nACGT\n>pir||AB12 superset\nACGT\n>lcl|Subject_1 generated\nACGT\n",
    );
    // A record without Seq-ids (`FastaRecord::believed`).
    first.insert(2, FastaRecord::new("Query_3".to_string(), b"q", b"ACGT"));
    let second = read(b">lcl|qb none\nACGT\n");
    for record in first.iter().chain(&second) {
        if let Some(believed) = record.believed() {
            scope.add_record(&believed.ids, mark(b"ACGT"), "query");
        }
    }
    let mut taken = TakenFindRecords::default();
    taken.note(&first, 0, &scope);
    taken.note(&second, first.len(), &scope);
    assert_eq!(taken.end, 8);
    assert_eq!(taken.unbelieved, [2]);
    let input = first.iter().chain(&second).collect::<Vec<_>>();
    // `Some(None)`: read as a record without ids.
    let read_as = |kept: KeptBefore<'_>, item: usize| {
        kept.get(item).map(|before| match before {
            Before::Record(record) => Some(record.local_id.clone()),
            Before::Unrelated => None,
        })
    };
    let local_id = |item: usize| Some(Some(input[item].local_id.clone()));
    let none = x_query_stream::Kept::default();
    let related = kept_before(&none, &taken, 8);
    assert!(matches!(related, KeptBefore::Related(_)));
    let expected = [
        local_id(0),
        Some(None),
        None,
        local_id(3),
        local_id(4),
        local_id(5),
        local_id(6),
        Some(None),
        None,
    ];
    for (item, expected) in expected.into_iter().enumerate() {
        assert_eq!(read_as(related, item), expected, "record {item}");
    }
    // Nothing kept for a batch that the noted batches do not end at, nor for the first batch.
    assert!(matches!(kept_before(&none, &taken, 7), KeptBefore::Nothing));
    assert!(matches!(
        kept_before(&none, &TakenFindRecords::default(), 0),
        KeptBefore::Nothing
    ));
    // A writer that keeps every record of the batches before: every one, whatever its ids.
    let mut every = x_query_stream::Kept::default();
    every.searched = first.clone();
    let all = kept_before(&every, &taken, first.len());
    assert!(matches!(all, KeptBefore::Every(_)));
    for item in 0..first.len() {
        assert_eq!(read_as(all, item), local_id(item), "record {item}");
    }
    assert_eq!(read_as(all, first.len()), None);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:243-250
// No NCBI counterpart (the cut of the subject's bytes): `SubjectChunk::packed_range` hands a chunk
// the bytes from that of its first letter through that of the letter after its last, or to the
// subject's stored end where that comes first: chunks at offsets 0 to 60 of every length 1 to 64
// ending anywhere modulo 4, in subjects stored with NCBI's last byte (`length / 4 + 1` bytes) and
// without it (`length.div_ceil(4)`).
#[test]
fn a_chunk_s_packed_letters_end_at_the_byte_after_its_last_letter() {
    let chunk = |offset: usize, length: usize| SubjectChunk {
        offset,
        length,
        seq_ranges: SeqRanges::Inline {
            range: (0, length as i32),
        },
        masked: false,
        overlap: 0,
    };
    let mut checked = 0usize;
    for subject_length in [124usize, 125, 126, 127, 128] {
        for stored in [
            subject_length / COMPRESSION_RATIO + 1,
            subject_length.div_ceil(COMPRESSION_RATIO),
        ] {
            let full: Vec<u8> = (0..stored).map(|byte| byte as u8).collect();
            for offset in (0..=60).step_by(COMPRESSION_RATIO) {
                for length in 1..=64usize.min(subject_length - offset) {
                    let end = offset + length;
                    let chunk = chunk(offset, length);
                    let (from, to) = chunk.packed_range(full.len());
                    assert_eq!(
                        from,
                        offset / COMPRESSION_RATIO,
                        "{offset}+{length} of {stored}"
                    );
                    // The byte of the letter after the chunk's last, where the subject has it.
                    assert_eq!(
                        to,
                        (end / COMPRESSION_RATIO + 1).min(stored),
                        "{offset}+{length} of {stored}"
                    );
                    // Every letter of the chunk is in the cut; when the chunk ends on a byte, so
                    // is the next byte (the small-NA word's right read), unless the subject's
                    // stored letters end there.
                    assert!((end - 1) / COMPRESSION_RATIO < to);
                    if end.is_multiple_of(COMPRESSION_RATIO) && end / COMPRESSION_RATIO < stored {
                        assert_eq!(to, end / COMPRESSION_RATIO + 1);
                    }
                    // The last chunk of a subject stored with NCBI's last byte gets the whole tail.
                    if end == subject_length && stored == subject_length / COMPRESSION_RATIO + 1 {
                        assert_eq!(to, stored);
                    }
                    checked += 1;
                }
            }
        }
    }
    assert!(checked > 3_000, "{checked}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:298-308
// No NCBI counterpart (the bytes that a chunk's readers hold): every range that
// `SeqRanges::cut_soft_ranges` gives a chunk ends in the letters of `SubjectChunk::packed_range`,
// with sorted soft ranges, which it cuts as NCBI does, and with the ranges of inverted stored masks,
// which end past a chunk.
#[test]
fn a_chunk_s_cut_ranges_end_in_its_packed_letters() {
    let length = 12_000_003usize;
    let end = length as i32;
    let sorted: Vec<(i32, i32)> = (0..end / 1000)
        .map(|i| (i * 1000, i * 1000 + 900))
        .collect();
    let mut past = 0usize;
    for ranges in [
        vec![(0, end)],
        sorted,
        vec![(0, 6_000_001), (4_900_000, end)],
        vec![
            (10, 20),
            (30, 11_000_000),
            (4_999_999, 5_000_100),
            (5_000_050, end),
        ],
        // The last chunk: a range that ends at the end of the last stored byte.
        vec![(0, end + 1), (11_900_000, end)],
    ] {
        let mut split = SubjectSplitState::new(length, ranges);
        let mut chunks = 0usize;
        loop {
            let chunk = match split.next_chunk(true, DBSEQ_CHUNK_OVERLAP) {
                SubjectChunkStatus::Ok(chunk) => chunk,
                SubjectChunkStatus::NoRange => continue,
                SubjectChunkStatus::Done => break,
            };
            chunks += 1;
            let mut scratch = Vec::new();
            let (offset, chunk_length) = (chunk.offset as i32, chunk.length as i32);
            let cut =
                chunk
                    .seq_ranges
                    .as_slice(&split.soft_ranges, &mut scratch, offset, chunk_length);
            let held = (chunk.packed_range(usize::MAX).1 * COMPRESSION_RATIO) as i32 - offset;
            assert!(cut.iter().all(|&(_, right)| right <= held));
            assert!(cut.last().is_some_and(|&(_, right)| right <= chunk_length));
            let SeqRanges::SoftRangesSlice { start_idx, count } = chunk.seq_ranges else {
                panic!("a masked chunk of a long subject has a slice of its ranges");
            };
            let stored = &split.soft_ranges[start_idx..start_idx + count];
            for (&(_, cut), &(_, right)) in cut.iter().zip(&stored[..count - 1]) {
                assert_eq!(cut, (right - offset).min(held));
                past += usize::from(right - offset > held);
            }
            if chunk.offset + chunk.length == length {
                let inner = &stored[..count - 1];
                assert!(inner.iter().all(|&(_, right)| right - offset <= held));
            }
        }
        assert!(chunks >= 3);
    }
    assert!(past >= 2, "{past} ranges past their chunk's bytes");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2876-2881
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:578-580
// The chunk model of the past-end refusal (`blastinput::db_mask::first_past_scan` reads
// `common::translated_chunks::soft_chunk_scan_ranges` for BLASTN too) gives `SubjectSplitState`'s
// soft chunks: the same offsets, lengths, cut ranges (but for a range before the chunk's last that
// ends past it, which `SeqRanges::cut_soft_ranges` cuts to the chunk's bytes; no case here has one)
// and the overlaps that a merge reads, with masks stored in order and out of order, chunks without
// a range (NCBI's `SUBJECT_SPLIT_NO_RANGE`) and ranges whose `Int4` ends lie below 0 or past the
// sequence; and the clamp of the soft ranges (`core::subject_split::clip_to_packed`,
// `BlastnDatabase::seq_ranges_into`) leaves the chunks of a searched (not refused) sequence as
// they are. The merge after the chunk at offset 0 reads no overlap (NCBI's merge into an empty
// list keeps the chunk's list as it is), so the test compares 0 there: of a subject of one
// chunk, whose overlap NCBI reads from past its one hard range, `SubjectSplitState` keeps the
// chunk overlap and `TranslatedChunk::new` 0.
#[test]
fn soft_chunks_follow_the_past_end_model_and_the_clamp() {
    use crate::algorithm::common::translated_chunks::soft_chunk_scan_ranges;
    use crate::core::subject_split::{clip_to_packed, complement_masks};
    let read = |chunks: Vec<ModelChunk>| -> Vec<ModelChunk> {
        chunks
            .into_iter()
            .map(|(offset, length, ranges, overlap)| {
                (
                    offset,
                    length,
                    ranges,
                    if offset == 0 { 0 } else { overlap },
                )
            })
            .collect()
    };
    let model = |length: usize, ranges: &[(i32, i32)]| -> Vec<ModelChunk> {
        soft_chunk_scan_ranges(ranges, length)
            .unwrap()
            .into_iter()
            .map(|(chunk, ranges)| {
                (
                    chunk.offset as i32,
                    chunk.length as i32,
                    ranges,
                    chunk.overlap as i32,
                )
            })
            .collect()
    };
    let cases: [(usize, &[(u32, u32)], bool); 6] = [
        (1200, &[(600, 700), (100, 200)], true),
        (12_000_000, &[(100, 204), (11_000_000, 11_000_010)], true),
        (12_000_000, &[(100, 10_500_000)], true),
        (
            6_000_000,
            &[
                (3_000_000_000, 1_000_000_000),
                (3_000_000_000, 50),
                (100, 200),
            ],
            true,
        ),
        (
            12_000_000,
            &[
                (100, 5_200_000),
                (4_000_000, 3_000_000_000),
                (5_500_000, 5_600_000),
            ],
            true,
        ),
        // Refused (a scanned range reads before the sequence): the model alone.
        (
            6_000_000,
            &[(4_999_950, 3_000_000_000), (5_500_000, 5_600_000)],
            false,
        ),
    ];
    for (length, masks, searched) in cases {
        let mut ranges = Vec::new();
        complement_masks(masks, length, &mut ranges);
        let found = losat_chunks(length as i32, None, Some(&ranges));
        assert_eq!(
            read(found.clone()),
            read(model(length, &ranges)),
            "{length} {masks:?}"
        );
        if searched {
            let clamped: Vec<_> = ranges
                .iter()
                .map(|&range| clip_to_packed(range, length))
                .collect();
            assert_eq!(
                losat_chunks(length as i32, None, Some(&clamped)),
                found,
                "clamped {length} {masks:?}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1647-1674
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1354
// A subject shorter than a word is taken with a database mask, and its chunk scanned where a range
// that ends past it holds a word: the scan of 27 letters with the range [0, 28) gives the word of
// 28; the ranges inside the chunk stay out.
#[test]
fn a_masked_subject_shorter_than_a_word_is_scanned_to_its_range() {
    use super::prelim_subject::{scans_past, shortest_subject};
    assert_eq!(shortest_subject(28, false), 28);
    assert_eq!(shortest_subject(28, true), 1);
    assert!(scans_past(&[(0, 28)], 27));
    assert!(scans_past(&[(0, 4), (9, 28)], 27));
    assert!(!scans_past(&[(0, 27)], 27));
    assert!(!scans_past(&[(0, 4), (2000, 27)], 27));
    let packed = [0b00_01_10_11u8; 7];
    for (range, words) in [((0, 28), 1), ((0, 27), 0)] {
        for lut_word_length in [11usize, 12] {
            let mut starts = Vec::new();
            scan_subject_kmers_with_ranges(
                &packed,
                27,
                28,
                lut_word_length,
                28 - lut_word_length + 1,
                &[range],
                true,
                select_mb_scan_kind(lut_word_length, 28 - lut_word_length + 1, true),
                (),
                |start, end, _| starts.push((start, end)),
            );
            assert_eq!(starts.len(), words, "{range:?} {lut_word_length}");
            assert!(starts.iter().all(|&(_, end)| end == 28));
        }
    }
}

/// Letters that no piece holds are not given and count as a fence that the thread met, with which
/// the caller marks the sequence (`TracedLetters::around`).
#[test]
fn letters_that_no_piece_holds_count_as_a_fence() {
    use super::traceback_subject::TracedLetters;
    use std::sync::atomic::{AtomicBool, Ordering};
    let pieces = crate::seqdb::BasePieces::new(vec![(10, 20), (30, 40)], 40);
    let buffer = [1u8; 20];
    let letters = TracedLetters::in_pieces(40, &buffer, &pieces);
    for (from, to, held) in [
        (10, 20, true),
        (40, 40, true),
        (12, 31, false),
        (9, 12, false),
        (35, 41, false),
        (25, 25, false),
    ] {
        let fenced = AtomicBool::new(false);
        let mark = x_fence::x_fence_mark(Some(&fenced));
        let got = letters.around(from, to);
        x_fence::x_fence_note(Some(&fenced), mark);
        assert_eq!(got.is_some(), held, "{from}..{to}");
        assert_eq!(fenced.load(Ordering::Relaxed), !held, "{from}..{to}");
        // From a piece found before, the right one or another, the same piece and the same count.
        for piece in 0..2 {
            let before = x_fence::x_fence_count();
            let found = letters.piece_with_from(piece, from, to);
            assert_eq!(
                found.map(|at| letters.piece(at)),
                got,
                "{piece}: {from}..{to}"
            );
            assert_eq!(x_fence::x_fence_count() - before, u64::from(!held));
        }
    }
}

/// Each step of a subject's traceback that needs letters which no piece holds marks the sequence
/// and keeps no hit of them: the traceback loop, the re-evaluation and the hits of an `-ungapped`
/// search. With the whole sequence held each gives the hit and marks nothing.
#[test]
fn each_traceback_step_marks_a_sequence_whose_pieces_miss_its_letters() {
    use super::traceback_subject::{ungapped_traceback_hits, TracedLetters};
    use crate::seqdb::BasePieces;
    use std::sync::atomic::{AtomicBool, Ordering};
    // A subject of 3,000 random letters; the query is its letters 1,000 to 1,100.
    let mut state = 0x2545_f491_4f6c_dd1du64;
    let subject: Vec<u8> = (0..3_000)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 40) as u8 & 3
        })
        .collect();
    let query = &subject[1_000..1_100];
    let concat = [query, &[NUCL_SENTINEL]].concat();
    let contexts = [QueryContext {
        query_idx: 0,
        frame: 1,
        query_offset: 0,
        len: query.len(),
        masks: Vec::new(),
    }];
    let kept = [PrelimHit {
        context_idx: 0,
        query_idx: 0,
        query_frame: 1,
        query_context_offset: 0,
        prelim_qs: 0,
        prelim_qe: 100,
        prelim_ss: 1_000,
        prelim_se: 1_100,
        prelim_score: 100,
        seed_qs: 50,
        seed_ss: 1_050,
        prelim_evalue: 0.0,
    }];
    let block = crate::stats::KarlinParams::default();
    let karlin = vec![ContextKarlin {
        ungapped: block,
        gapped: block,
    }];
    let (queries, cutoffs, searchsp) = (vec![query], vec![20], vec![1_000_000]);
    let matrix = build_blastna_matrix(1, -2);
    let pool = crate::utils::threading::SearchPool::x_serial();
    let schedule = traceback_list::TraceSchedule {
        speculative_traceback: false,
        x_greedy_spec: false,
        x_ahead_window: None,
        num_threads: 1,
        parallel_pool: &pool,
        x_idle: None,
        x_units: None,
    };
    // The hit that the loop makes on the whole sequence, for the re-evaluation in both rounds.
    let mut traced: Vec<BlastnHsp> = Vec::new();
    // The second buffer ends inside the HSP.
    for held in [subject.len(), 1_050] {
        let pieces = BasePieces::new(vec![(0, held)], subject.len());
        let fenced = AtomicBool::new(false);
        let ctx = traceback_finish::TracebackCtx {
            timing_ref: None,
            timing_enabled: false,
            blastn_trace_enabled: false,
            s_idx: 0,
            s_id: "s",
            s_seq_blastna: TracedLetters::in_pieces(subject.len(), &subject[..held], &pieces),
            x_fenced: Some(&fenced),
            x_walk_fenced: None,
            x_walk_ends: &[],
            encoded_queries_blastna: &queries,
            encoded_queries_nomask: &queries,
            encoded_query_concat_blastna: &concat,
            encoded_query_concat_nomask: &concat,
            query_contexts: &contexts,
            query_lengths: &[100],
            cutoff_scores: &cutoffs,
            hit_saving_cutoff_scores: &cutoffs,
            query_eff_searchsp: &searchsp,
            search_karlin_ref: &karlin,
            round_down_evalue_score: false,
            reward: 1,
            penalty: -2,
            gap_open: 0,
            gap_extend: 0,
            x_drop_final: 54,
            score_matrix: &matrix,
            use_dp: false,
            percent_identity: 0.0,
            min_diag_separation: 6,
            evalue_threshold: 10.0,
        };
        let whole = held == subject.len();
        // One step's hits and its mark, which is taken back for the next step.
        let check = |step: &str, hits: &[BlastnHsp]| {
            let spans: Vec<(usize, usize)> = hits
                .iter()
                .map(|hit| (hit.internal_s_offset_0, hit.internal_s_end_0))
                .collect();
            let want: &[(usize, usize)] = if whole { &[(1_000, 1_100)] } else { &[] };
            assert_eq!(spans, want, "{step}, {held} letters held");
            let marked = fenced.swap(false, Ordering::Relaxed);
            assert_eq!(marked, !whole, "{step}, {held} letters held");
        };
        let mut hits = Vec::new();
        traceback_list::trace_hsp_list(
            &ctx,
            &schedule,
            &kept,
            traceback_list::TraceListState {
                interval_tree: &mut BlastIntervalTree::new(0, 101, 0, 3_001),
                gap_scratch: &mut GapAlignScratch::new(),
                greedy_align_scratch: &mut GreedyAlignScratch::new(),
                x_spec_scratch: None,
                hits: &mut hits,
                traceback_edit_script_lengths: &mut Vec::new(),
                traceback_alignment_lengths: &mut Vec::new(),
            },
        );
        check("the traceback loop", &hits);
        if whole {
            traced = hits;
        }
        let purged = traceback_finish::traceback_post_purge(&ctx, traced.clone());
        check("the re-evaluation", &purged.0);
        check("-ungapped", &ungapped_traceback_hits(&ctx, &kept));
    }
}
