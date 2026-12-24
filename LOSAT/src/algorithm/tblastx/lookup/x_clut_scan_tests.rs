use super::*;

// A xorshift generator for the random subjects and queries.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

// NCBISTDAA codes of the 20 standard amino acids.
const STANDARD: [u8; 20] = [
    1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22,
];
// Letters outside the compressed alphabets (NULLB, X, U, *, O), codes past NCBISTDAA, and bytes of
// 32 and more (the vector listing's other test), with B, Z and J (inside them).
const OTHER: [u8; 18] = [
    0, 21, 24, 25, 26, 28, 29, 31, 32, 64, 127, 128, 200, 255, 2, 23, 27, 0,
];

fn random_letters(rng: &mut Rng, length: usize, other_one_in: usize) -> Vec<u8> {
    (0..length)
        .map(|_| {
            if other_one_in > 0 && rng.below(other_one_in) == 0 {
                OTHER[rng.below(OTHER.len())]
            } else {
                STANDARD[rng.below(STANDARD.len())]
            }
        })
        .collect()
}

// The tables of word sizes 5 to 7 of a random query: `i32` (tblastn's builder) and `u16`
// (BLASTX's), at dense, default and sparse thresholds, and at word sizes 6 and 7 at threshold 100,
// which no word reaches (no letter pair scores over about 11.5, W with W): the cells of these
// hold only the query's own words, under 1,500 of the 11,390,626 and the 10,000,001 cells (at
// most 1 %), so their presence bits are made at the larger shift, 7 (`presence_shifts`).
fn tables(
    rng: &mut Rng,
) -> (
    Vec<u8>,
    Vec<XFlatCompressedLookup>,
    Vec<XFlatCompressedLookup<u16>>,
) {
    let query = random_letters(rng, 1_500, 0);
    let segments = [(2, 700), (702, 1_499)];
    let mut wide = Vec::new();
    let mut narrow = Vec::new();
    for (word, threshold) in [
        (5, 11.0),
        (5, 20.0),
        (5, 30.0),
        (6, 21.0),
        (6, 100.0),
        (7, 20.25),
        (7, 100.0),
    ] {
        let scaled = x_compressed_scaled_threshold(threshold);
        match x_tbn_build_compressed_lookup(word, scaled, &query, &segments) {
            Some(Ok(XCompressedLookup::Flat(table))) => wide.push(table),
            _ => panic!("a flat table of word size {word}"),
        }
        let built = match word {
            5 => x_bx_build_compressed_lookup::<5>(scaled, &query, &segments, 1),
            6 => x_bx_build_compressed_lookup::<6>(scaled, &query, &segments, 1),
            _ => x_bx_build_compressed_lookup::<7>(scaled, &query, &segments, 1),
        };
        match built {
            Some(Ok(XBxCompressedLookup::Flat(table))) => narrow.push(table),
            _ => panic!("a u16 flat table of word size {word}"),
        }
    }
    (query, wide, narrow)
}

// Subjects with pieces of the query (cells with hits), letters outside the alphabet at every
// density, and the lengths around a block's and a vector step's edges.
fn subjects(rng: &mut Rng, query: &[u8], word: usize) -> Vec<Vec<u8>> {
    let mut lengths = vec![1, word - 1, word, word + 1, 15, 16, 17, 23, 24, 25, 100];
    lengths.extend([4_095, 4_096, 4_097, 8_192].map(|n| n + word - 1));
    lengths.extend([9_001, 1 + rng.below(12_000)]);
    let mut out = Vec::new();
    for (n, &length) in lengths.iter().enumerate() {
        let other_one_in = [0, 50, 6, 2][n % 4];
        let mut subject = random_letters(rng, length, other_one_in);
        let mut at = 0;
        while at + 60 < length {
            let from = rng.below(query.len() - 40);
            subject[at..at + 40].copy_from_slice(&query[from..from + 40]);
            at += 40 + rng.below(200);
        }
        out.push(subject);
    }
    out
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:274-341
// The starts NCBI's scan tests, written out: each start whose `W` letters are in the alphabet and
// whose index (the sum of its digits, each times A to the power of its place) has its presence
// bit, in order, with the index and subject offset.
fn ncbi_tested<H: XQueryOffset>(
    table: &XFlatCompressedLookup<H>,
    word: usize,
    letters: &[u8],
    b0: u32,
) -> Vec<(u32, u32)> {
    let a = table.compressed_alphabet_size;
    let scale = a.pow(word as u32 - 1);
    let mut out = Vec::new();
    for k in 0..=letters.len() - word {
        let scaled: Vec<i32> = letters[k..k + word]
            .iter()
            .map(|&l| table.scaled_compress_table_u8[usize::from(l)])
            .collect();
        if scaled.iter().any(|&c| c < 0) {
            continue;
        }
        let index: i32 = scaled
            .iter()
            .enumerate()
            .map(|(i, &c)| c / scale * a.pow(i as u32))
            .sum();
        if compressed_pv_test(&table.pv, index as usize, table.pv_array_bts as usize) {
            out.push((index as u32, b0 + k as u32));
        }
    }
    out
}

// The listings of one form on `letters` (`digits`: the table's, `XC6Table::vector_digits`).
fn listed<const W: usize>(
    table: &XC6Table<'_>,
    digits: &[u8; 32],
    form: u8,
    letters: &[u8],
    b0: u32,
) -> Vec<(u32, u32)> {
    let mut index = vec![u32::MAX; X_C6_ROOM];
    let mut s_off = vec![u32::MAX; X_C6_ROOM];
    let n = match form {
        #[cfg(target_arch = "x86_64")]
        // SAFETY: the callers run the AVX2 forms where x_c6_form chose them (AVX2, POPCNT, the
        // table fits); `digits` is the table's.
        X_C6_GATHER => unsafe {
            x_c6_list_avx2::<W, true>(table, digits, letters, b0, &mut index, &mut s_off)
        },
        #[cfg(target_arch = "x86_64")]
        // SAFETY: as above.
        X_C6_LOADS => unsafe {
            x_c6_list_avx2::<W, false>(table, digits, letters, b0, &mut index, &mut s_off)
        },
        _ => x_c6_list_portable::<W>(table, letters, b0, &mut index, &mut s_off),
    };
    index[..n]
        .iter()
        .copied()
        .zip(s_off[..n].iter().copied())
        .collect()
}

fn check_listings<H: XQueryOffset, const W: usize>(
    rng: &mut Rng,
    query: &[u8],
    table: &XFlatCompressedLookup<H>,
    seen: &mut Vec<(usize, u32, u8)>,
) {
    let t = XC6Table::new(table);
    let digits = t
        .vector_digits::<W>()
        .unwrap_or_else(|| panic!("word size {W}: the vector listings fit"));
    for (n, subject) in subjects(rng, query, W).iter().enumerate() {
        if subject.len() < W {
            continue;
        }
        let letters = &subject[..subject.len().min(X_C6_BLOCK + W - 1)];
        let b0 = [0u32, 1, 7, 1 << 20][n % 4];
        let want = ncbi_tested(table, W, letters, b0);
        for form in [X_C6_PORTABLE, X_C6_GATHER, X_C6_LOADS] {
            let form = x_c6_form(form, true);
            assert_eq!(
                listed::<W>(&t, &digits, form, letters, b0),
                want,
                "word size {W}, form {form}, subject {n} of {} letters",
                letters.len()
            );
            seen.push((W, t.pv_bts, form));
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1182-1222
// The presence shifts the builders can choose for a table of word size `word` and alphabet size
// `alphabet` (NCBI's `finalize`; x_clut_block.rs:1671-1674, x_clut_par.rs:2560-2563): 5, and where
// at most 1 % of the `alphabet^word + 1` cells hold hits, 5 plus `ilog2` of the cells over 8 times
// `X_TARGET_PV_BYTES`: 5 only at word size 5 (15 letters, 759,376 cells), 5 and 7 at word sizes 6
// (15 letters) and 7 (10 letters).
fn presence_shifts(word: usize, alphabet: usize) -> [u32; 2] {
    let cells = alphabet.pow(word as u32) + 1;
    let sparse = PV_ARRAY_BTS + ilog2(cells / (8 * X_TARGET_PV_BYTES));
    [PV_ARRAY_BTS as u32, sparse as u32]
}

// The portable and both AVX2 listings list the starts NCBI's scan tests (with their indexes and
// offsets, in order) for word sizes 5 to 7 at every presence shift the builders can choose
// (`presence_shifts`), letters outside the alphabet at every density, block lengths around the
// vector step's and the block's edges and tails.
#[test]
fn the_listings_equal_the_starts_ncbi_tests() {
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    let (query, wide, narrow) = tables(&mut rng);
    let mut seen = Vec::new();
    for table in &wide {
        match table.word_length {
            5 => check_listings::<i32, 5>(&mut rng, &query, table, &mut seen),
            6 => check_listings::<i32, 6>(&mut rng, &query, table, &mut seen),
            _ => check_listings::<i32, 7>(&mut rng, &query, table, &mut seen),
        }
    }
    for table in narrow.iter().filter(|t| t.word_length == 7) {
        check_listings::<u16, 7>(&mut rng, &query, table, &mut seen);
    }
    let met: std::collections::BTreeSet<(usize, u32)> =
        seen.iter().map(|&(w, s, _)| (w, s)).collect();
    for table in &wide {
        let word = table.word_length as usize;
        for shift in presence_shifts(word, table.compressed_alphabet_size as usize) {
            assert!(
                met.contains(&(word, shift)),
                "word size {word} with presence shift {shift}: met {met:?}"
            );
        }
    }
    for (word, alphabet, shifts) in [(5, 15, [5, 5]), (6, 15, [5, 7]), (7, 10, [5, 7])] {
        assert_eq!(presence_shifts(word, alphabet), shifts, "word size {word}");
    }
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("popcnt") {
        for form in [X_C6_GATHER, X_C6_LOADS] {
            assert!(seen.iter().any(|&(_, _, f)| f == form), "form {form} ran");
        }
    }
}

// The digits kept per thread follow the table: tables of word sizes 5, 6, 7 and 5 again, each the
// uncached check's.
#[test]
fn the_kept_digits_follow_the_table() {
    let mut rng = Rng(0x0123_4567_89ab_cdef);
    let (_, wide, _) = tables(&mut rng);
    let mut list = XC6List {
        index: Vec::new(),
        s_off: Vec::new(),
        checked: [0; 256],
        checked_alphabet: 0,
        checked_word: 0,
        checked_digits: None,
    };
    for table in wide.iter().chain(wide.first()) {
        let t = XC6Table::new(table);
        let (kept, want) = match table.word_length {
            5 => (list.digits::<5>(&t), t.vector_digits::<5>()),
            6 => (list.digits::<6>(&t), t.vector_digits::<6>()),
            _ => (list.digits::<7>(&t), t.vector_digits::<7>()),
        };
        assert!(want.is_some());
        assert_eq!(kept, want, "word size {}", table.word_length);
    }
    // A letter from code 32 in the alphabet, or a scaled letter that is not a digit's: no vector form.
    let t = XC6Table::new(&wide[0]);
    let mut scaled = *t.scaled;
    scaled[40] = 0;
    assert_eq!(x_c6_letter_digits::<5>(&scaled, t.alphabet), None);
    let mut scaled = *t.scaled;
    let first = scaled.iter().position(|&c| c > 0).unwrap();
    scaled[first] += 1;
    assert_eq!(x_c6_letter_digits::<5>(&scaled, t.alphabet), None);
}

// One call's result: the number returned, the pairs written and `s_range` after it.
type Call = (i32, Vec<(u32, u32)>, [i32; 3]);

// The calls of a caller's loop (`while s_range[1] <= s_range[2]`, as tblastn's and blastx's) of one
// scan from `s_range`, with an array of `array_size` pairs.
fn calls<F>(ranges: &[(i32, i32)], start: [i32; 3], array_size: usize, mut scan: F) -> Vec<Call>
where
    F: FnMut(&[(i32, i32)], &mut [OffsetPair], i32, &mut [i32; 3]) -> i32,
{
    let mut pairs = vec![OffsetPair::default(); array_size];
    let mut s_range = start;
    let mut out = Vec::new();
    while s_range[1] <= s_range[2] {
        let n = scan(ranges, &mut pairs, array_size as i32, &mut s_range);
        let got = pairs[..n as usize]
            .iter()
            .map(|p| (p.q_off, p.s_off))
            .collect();
        out.push((n, got, s_range));
        assert!(out.len() < 200_000, "the scan stops");
    }
    out
}

// The ranges of a subject of `length` letters: the whole subject; masked (random ranges in order,
// the first clamped to its left end where shorter than a word, as the two-hit callers do); and
// one range on its last letters, clamped, whose word runs past the subject (read as 0).
fn range_cases(rng: &mut Rng, length: usize, word: usize) -> Vec<(Vec<(i32, i32)>, [i32; 3])> {
    let (len, w) = (length as i32, word as i32);
    let mut out = Vec::new();
    if length >= word {
        out.push((vec![(0, len)], [0, 0, len - w]));
    }
    let mut ranges = Vec::new();
    let mut at = rng.below(4) as i32;
    while at < len {
        let right = (at + 1 + rng.below(3_000) as i32).min(len);
        ranges.push((at, right));
        at = right + 1 + rng.below(40) as i32;
    }
    if let Some(&(left, right)) = ranges.first() {
        out.push((ranges.clone(), [0, left, (right - w).max(left)]));
    }
    let left = (len - 2).max(0);
    out.push((vec![(left, len)], [0, left, left]));
    out
}

fn check_scan<H: XQueryOffset, const FORM: u8>(
    rng: &mut Rng,
    query: &[u8],
    table: &XFlatCompressedLookup<H>,
) {
    let word = table.word_length as usize;
    let longest = (table.starts.windows(2).map(|w| w[1] - w[0]).max().unwrap() as usize).max(1);
    for (n, subject) in subjects(rng, query, word).iter().enumerate() {
        for (ranges, start) in range_cases(rng, subject.len(), word) {
            for array_size in [longest, longest + 1, 2 * longest + 3, X_C6_BLOCK + longest] {
                let want = calls(&ranges, start, array_size, |r, p, size, s| {
                    table.scan_subject::<X_TBLASTN>(subject, r, p, size, s)
                });
                let got = calls(&ranges, start, array_size, |r, p, size, s| {
                    table.x_scan_blocks::<X_TBLASTN, FORM>(subject, r, p, size, s)
                });
                assert_eq!(
                    got.len(),
                    want.len(),
                    "word {word}, form {FORM}, subject {n}, ranges {ranges:?}, array {array_size}"
                );
                for (call, (g, w)) in got.iter().zip(&want).enumerate() {
                    assert_eq!(
                        g, w,
                        "word {word}, form {FORM}, subject {n}, array {array_size}, call {call}"
                    );
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:264-409
// The block scan of each form gives `scan_subject`'s pairs, return value and `s_range` on every
// call of a caller's loop: whole, masked and clamped ranges, arrays from the longest cell up (a
// call stopping in a block, the next listing it again from there), `i32` and `u16` tables of word
// sizes 5 to 7.
#[test]
fn the_block_scan_equals_scan_subject_on_every_call() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let (query, wide, narrow) = tables(&mut rng);
    for table in &wide {
        check_scan::<i32, X_C6_PORTABLE>(&mut rng, &query, table);
        check_scan::<i32, X_C6_GATHER>(&mut rng, &query, table);
        check_scan::<i32, X_C6_LOADS>(&mut rng, &query, table);
    }
    for table in &narrow {
        check_scan::<u16, X_C6_PORTABLE>(&mut rng, &query, table);
        check_scan::<u16, X_C6_GATHER>(&mut rng, &query, table);
        check_scan::<u16, X_C6_LOADS>(&mut rng, &query, table);
    }
}
