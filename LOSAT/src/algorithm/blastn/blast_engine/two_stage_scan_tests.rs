use super::super::x_bnunits::SplitAt;
use super::*;
use std::collections::VecDeque;

type W = (usize, usize, u64);

/// A FIFO of `depth` words like the head's ring: a push enters the word and, once `depth`
/// words are in, hands the oldest over to `emit` (and says so); a flush hands over the rest.
struct Fifo {
    q: VecDeque<W>,
    depth: usize,
    pushes: usize,
}

impl x_dc_csr::XRing<W> for Fifo {
    fn push(&mut self, w: W, _cell: impl Fn(&W) -> usize, emit: &mut impl FnMut(W, usize)) -> bool {
        self.pushes += 1;
        self.q.push_back(w);
        if self.q.len() > self.depth {
            emit(self.q.pop_front().unwrap(), 0);
            true
        } else {
            false
        }
    }

    fn flush(&mut self, _cell: impl Fn(&W) -> usize, emit: &mut impl FnMut(W, usize)) {
        while let Some(w) = self.q.pop_front() {
            emit(w, 0);
        }
    }
}

/// `XWordBatch` hands the ring the words that pass, in the scan's order, so the ring hands
/// over the same words in the same order as when each passing word is pushed as it comes:
/// with a ring that fills at once, after a few words, at the scans' depth or never; across full
/// batches and the last part (`finish`); with none, every and every k-th word passing, and with
/// pseudo-random words and passes.
#[test]
fn the_word_batch_hands_the_ring_the_passing_words_in_order() {
    let mut x = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    let lens = [0, 1, 2, 31, 32, 33, 63, 64, 65, 96, 1000];
    for depth in [0, 1, 5, x_dc_csr::RING, 10_000] {
        for len in lens {
            for rule in 0..6u64 {
                let words: Vec<(W, bool)> = (0..len)
                    .map(|i| {
                        let r = next();
                        let pass = match rule {
                            0 => false,
                            1 => true,
                            2 => i % 2 == 0,
                            3 => i % X_WORD_BATCH == X_WORD_BATCH - 1,
                            4 => r % 10 != 0,
                            _ => r % 7 == 0,
                        };
                        ((i, (r >> 40) as usize, r), pass)
                    })
                    .collect();
                let mut ring = Fifo {
                    q: VecDeque::new(),
                    depth,
                    pushes: 0,
                };
                let mut out = Vec::new();
                let mut emit = |w: W, _: usize| out.push(w);
                let mut batch = XWordBatch::new(&mut ring, &mut emit);
                for &(w, pass) in &words {
                    if pass {
                        batch.keep(w.0, w.1, w.2);
                    }
                }
                batch.finish();
                x_dc_csr::XRing::flush(&mut ring, |w: &W| w.2 as usize, &mut emit);
                let want: Vec<W> = words.iter().filter(|w| w.1).map(|w| w.0).collect();
                assert_eq!(
                    ring.pushes,
                    want.len(),
                    "depth {depth} len {len} rule {rule}"
                );
                assert_eq!(out, want, "depth {depth} len {len} rule {rule}");
            }
        }
    }
}

/// Each word that leaves a scan's ring: the word (subject offset, scan range end, cell), its run's
/// element of the head, and the run (the query offsets of its pairs, in order).
type Left = Vec<(W, usize, Vec<u32>)>;

/// The scan of `x_scan_csr!` over a packed head (the test of each word: the presence vector first
/// when `pv_first`, then the head's bit; `XWordBatch`, the head's ring), every word that leaves.
#[allow(clippy::too_many_arguments)]
fn x_ring_scan(
    two_stage: &TwoStageLookup,
    head: x_dc_csr::XPacked<'_>,
    pv_first: bool,
    packed: &[u8],
    s_len: usize,
    word_length: usize,
    scan_step: usize,
    ranges: &[(i32, i32)],
    masked: bool,
) -> Left {
    use x_dc_csr::XHead;
    let lut = two_stage.lut_word_length();
    let pv = two_stage.x_pv_view();
    let mut out = Vec::new();
    let mut emit = |w: W, e: usize| out.push((w, e, head.run_at(e).to_vec()));
    let mut ring = head.ring::<W>();
    let mut words = XWordBatch::new(&mut ring, &mut emit);
    scan_subject_kmers_with_ranges(
        packed,
        s_len,
        word_length,
        lut,
        scan_step,
        ranges,
        masked,
        select_mb_scan_kind(lut, scan_step, masked),
        (),
        |s_off, s_range, k| {
            if (!pv_first || pv.has_hits(k)) && head.x_present(k as usize) {
                words.keep(s_off, s_range, k);
            }
        },
    );
    words.finish();
    x_dc_csr::XRing::flush(&mut ring, |w: &W| w.2 as usize, &mut emit);
    out
}

/// `x_scan_tiled` over the same head, every word that leaves, and the words it counted.
#[allow(clippy::too_many_arguments)]
fn x_tile_scan(
    two_stage: &TwoStageLookup,
    head: x_dc_csr::XPacked<'_>,
    packed: &[u8],
    s_len: usize,
    word_length: usize,
    scan_step: usize,
    ranges: &[(i32, i32)],
    masked: bool,
) -> (Left, usize) {
    let (out, total, ()) = x_tile_scan_with(
        two_stage,
        head,
        packed,
        s_len,
        word_length,
        scan_step,
        ranges,
        masked,
        (),
    );
    (out, total)
}

/// `x_tile_scan` with a split hook, and what the walk returned (LOSAT_X_BNUNITS).
#[allow(clippy::too_many_arguments)]
fn x_tile_scan_with<H: ScanHook>(
    two_stage: &TwoStageLookup,
    head: x_dc_csr::XPacked<'_>,
    packed: &[u8],
    s_len: usize,
    word_length: usize,
    scan_step: usize,
    ranges: &[(i32, i32)],
    masked: bool,
    hook: H,
) -> (Left, usize, H::Out) {
    let mut out = Vec::new();
    let mut total = 0usize;
    let mut emit = |w: W, e: usize| out.push((w, e, head.run_at(e).to_vec()));
    let stop = x_scan_tiled(
        head,
        packed,
        s_len,
        word_length,
        two_stage.lut_word_length(),
        scan_step,
        ranges,
        masked,
        hook,
        &mut total,
        &mut emit,
    );
    (out, total, stop)
}

/// The words of a full tile of `x_scan_tiled`.
const TILE: usize = X_TILE;

/// LOSAT_X_BNSCANTILE: the tile scan of a packed head hands over the words of `x_scan_csr!`'s scan
/// (with the presence vector in front and without), in the same order with the same elements and
/// runs, so the offset pairs and their order are the same: tables of 4^11 and 4^12 cells (most cells
/// empty and many filled), each scan kind of their steps (the Any scanner of a masked subject among
/// them), subjects unmasked and masked (scan ranges of every length, some shorter than a word, one
/// at the subject's end, one past it), subjects of no word, a few words (the ring never fills) and of word counts
/// that end inside a tile, most of them with words of empty cells while the ring fills; every word
/// scanned is counted once; with a split hook the scan stops where the reference walk does and a
/// scan from there hands over the rest. Each random subject has
/// more words with hits than two tiles hold, so the two sides cannot agree by both finding nothing.
#[test]
fn the_tile_scan_hands_over_the_ring_scans_words_in_order() {
    use crate::algorithm::blastn::lookup::build_two_stage_lookup_kept;
    use crate::core::blast_encoding::{encode_iupac_to_blastna, encode_subject_ncbi2na_packed};
    let mut x = 0x2545_f491_4f6c_dd1du64;
    let mut below = move |n: u64| {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x % n
    };
    let dna = |len: usize, below: &mut dyn FnMut(u64) -> u64| -> Vec<u8> {
        (0..len).map(|_| b"ACGT"[below(4) as usize]).collect()
    };
    // (lut, word lengths: steps of every residue mod 4 at lut 11, megablast's at 12; query letters)
    let tables: [(usize, &[usize], usize); 3] = [
        (11, &[25, 26, 27, 28], 30_000),
        (11, &[28], 600_000),
        (12, &[28, 24], 900_000),
    ];
    let mut checked = 0usize;
    let mut stops = 0usize;
    let mut past_end = 0usize;
    for &(lut, word_lengths, q_len) in &tables {
        let query = dna(q_len, &mut below);
        let blastna = encode_iupac_to_blastna(&query);
        let refs: Vec<&[u8]> = vec![blastna.as_slice()];
        for &word_length in word_lengths {
            let lookup = build_two_stage_lookup_kept(
                &refs,
                &[0],
                word_length,
                lut,
                &[Vec::new()],
                None,
                0,
                q_len,
                false,
                None,
                false,
                Some(u64::MAX),
            );
            assert_eq!(lookup.lut_word_length(), lut);
            let head = lookup
                .x_mb_csr()
                .and_then(|c| c.x_packed())
                .expect("a packed CSR head");
            let scan_step = word_length - lut + 1;
            // the random subjects end with a piece of the query of three tiles' words, so each of
            // them has more words with hits than two tiles hold (the pieces before it may all be
            // random letters), and the words before it fill the ring with words of empty cells
            // among them
            let lead = 3 * TILE * scan_step + word_length;
            for case in 0..12 {
                // subjects: pieces of the query (words with hits) and random letters, of lengths
                // from none to about 60 kb
                let s_len = match case {
                    0 => 0,
                    1 => word_length - 1,
                    2 => word_length + 3 * scan_step,
                    3 => word_length + 70 * scan_step + 5,
                    _ => lead + below(60_000) as usize,
                };
                let mut subject = Vec::with_capacity(s_len);
                while subject.len() < s_len {
                    let len = (30 + below(3000) as usize).min(s_len - subject.len());
                    if below(2) == 0 {
                        let at = below((q_len - len) as u64) as usize;
                        subject.extend_from_slice(&query[at..at + len]);
                    } else {
                        subject.extend(dna(len, &mut below));
                    }
                }
                if case >= 4 {
                    let at = below((q_len - lead) as u64) as usize;
                    subject[s_len - lead..].copy_from_slice(&query[at..at + lead]);
                }
                let packed = encode_subject_ncbi2na_packed(&subject);
                let masked = case % 2 == 1 && s_len > 0;
                let ranges = if masked {
                    let mut ranges = Vec::new();
                    let mut at = below(30) as usize;
                    while at < s_len {
                        let len = if below(8) == 0 {
                            1 + below(30) as usize
                        } else {
                            30 + below(4000) as usize
                        };
                        let end = (at + len).min(s_len);
                        ranges.push((at as i32, end as i32));
                        at = end + 1 + below(200) as usize;
                    }
                    if ranges.is_empty() {
                        ranges.push((0, s_len as i32));
                    }
                    if case % 4 == 1 {
                        // the last range ends past the sequence, at the end of its last packed byte
                        let end = packed.len() * COMPRESSION_RATIO;
                        ranges.last_mut().expect("a range").1 = end as i32;
                        past_end += usize::from(end > s_len);
                    }
                    ranges
                } else {
                    vec![(0i32, s_len as i32)]
                };
                let (tiled, total) = x_tile_scan(
                    &lookup,
                    head,
                    &packed,
                    s_len,
                    word_length,
                    scan_step,
                    &ranges,
                    masked,
                );
                let mut scanned = 0usize;
                scan_subject_kmers_with_ranges(
                    &packed,
                    s_len,
                    word_length,
                    lut,
                    scan_step,
                    &ranges,
                    masked,
                    select_mb_scan_kind(lut, scan_step, masked),
                    (),
                    |_, _, _| scanned += 1,
                );
                let what = format!("lut {lut} word {word_length} case {case} s_len {s_len}");
                assert_eq!(total, scanned, "{what}: words counted");
                for pv_first in [false, true] {
                    let ring = x_ring_scan(
                        &lookup,
                        head,
                        pv_first,
                        &packed,
                        s_len,
                        word_length,
                        scan_step,
                        &ranges,
                        masked,
                    );
                    assert_eq!(tiled, ring, "{what} pv_first {pv_first}");
                }
                // LOSAT_X_BNUNITS: the tile scan with a split hook stops where the walk of the
                // words does, and the words before the stop and from it are the whole scan's.
                for seg in [1 + below(200) as usize, TILE, 1 << 14] {
                    let checks = scanned / seg + ranges.len();
                    let at = below(checks as u64 + 2) as usize;
                    let hook = |at, from| SplitAt {
                        seg,
                        at,
                        from,
                        checks: 0,
                    };
                    let walk_stop = scan_subject_kmers_with_ranges(
                        &packed,
                        s_len,
                        word_length,
                        lut,
                        scan_step,
                        &ranges,
                        masked,
                        select_mb_scan_kind(lut, scan_step, masked),
                        hook(at, ScanPoint::START),
                        |_, _, _| {},
                    );
                    let part = |hook| {
                        x_tile_scan_with(
                            &lookup,
                            head,
                            &packed,
                            s_len,
                            word_length,
                            scan_step,
                            &ranges,
                            masked,
                            hook,
                        )
                    };
                    let (mut words, mut count, stop) = part(hook(at, ScanPoint::START));
                    let what = format!("{what} seg {seg} at {at}");
                    assert_eq!(stop, walk_stop, "{what}: the stop");
                    if let Some(from) = stop {
                        let (rest, rest_count, end) = part(hook(usize::MAX, from));
                        assert_eq!(end, None, "{what}: the rest runs to its end");
                        words.extend(rest);
                        count += rest_count;
                        stops += 1;
                    }
                    assert_eq!(count, total, "{what}: words counted");
                    assert_eq!(words, tiled, "{what}");
                }
                for (w, _, run) in &tiled {
                    assert_eq!(
                        run.as_slice(),
                        head.run(w.2 as usize),
                        "{what}: the cell's run"
                    );
                }
                if case >= 4 {
                    assert!(tiled.len() > 2 * TILE, "{what}: too few words with hits");
                }
                checked += tiled.len();
            }
        }
    }
    assert!(checked > 10_000);
    assert!(stops > 20, "{stops} stops");
    assert!(past_end > 0);
}

/// LOSAT_X_BNSCANTILE: the tile scan hands over exactly the words of non-empty cells, at their
/// positions and in order, wherever they stand in their tiles: no word, one word, word counts around
/// one and two tiles, with no word, every word, only the first or the last word of each tile (and
/// both) and every other word with a hit, in an unmasked subject and in the ranges of a masked one
/// (each range starts its own tile, so all but the last end inside or at the end of one). The
/// subject is laid down word by word (the scan's step is larger than the lookup word), so what is
/// expected comes from the layout and not from another scan.
#[test]
fn the_tile_scan_hands_over_every_place_of_a_tile() {
    use crate::algorithm::blastn::lookup::build_two_stage_lookup_kept;
    use crate::core::blast_encoding::{encode_iupac_to_blastna, encode_subject_ncbi2na_packed};
    let (lut, word_length) = (11usize, 28usize);
    let scan_step = word_length - lut + 1;
    let mut x = 0x9e37_79b9_7f4a_7c15u64;
    let query: Vec<u8> = (0..20_000)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x >> 33) as usize % 4]
        })
        .collect();
    let blastna = encode_iupac_to_blastna(&query);
    let refs: Vec<&[u8]> = vec![blastna.as_slice()];
    let lookup = build_two_stage_lookup_kept(
        &refs,
        &[0],
        word_length,
        lut,
        &[Vec::new()],
        None,
        0,
        query.len(),
        false,
        None,
        false,
        Some(u64::MAX),
    );
    let head = lookup
        .x_mb_csr()
        .and_then(|c| c.x_packed())
        .expect("a packed CSR head");
    let cell = |w: &[u8]| {
        w.iter().fold(0u64, |v, c| {
            (v << 2) | b"ACGT".iter().position(|b| b == c).unwrap() as u64
        })
    };
    let miss = &b"AAAAAAAAAAA"[..lut];
    assert!(!head.x_present(cell(miss) as usize));
    let rules: [fn(usize) -> bool; 6] = [
        |_| false,
        |_| true,
        |i| i % TILE == 0,
        |i| i % TILE == TILE - 1,
        |i| i % TILE == 0 || i % TILE == TILE - 1,
        |i| i % 2 == 1,
    ];
    let counts = [
        0,
        1,
        2,
        TILE - 1,
        TILE,
        TILE + 1,
        2 * TILE - 1,
        2 * TILE,
        2 * TILE + 1,
        300,
    ];
    let mut handed_on = 0usize;
    // `words[k]` words in range `k`; the ranges lie one after the other, `gap` letters apart
    let mut check = |masked: bool, words: &[usize], hit: fn(usize) -> bool, what: &str| {
        let gap = 7;
        let mut subject: Vec<u8> = Vec::new();
        let mut ranges = Vec::new();
        let mut want: Vec<W> = Vec::new();
        for &n in words {
            let left = subject.len();
            // a masked range's first word ends where its first word of `word_length` does
            if masked {
                subject.resize(left + word_length - lut, b'A');
            }
            let first = subject.len();
            for i in 0..n {
                let word = if hit(i) {
                    &query[37 * i..37 * i + lut]
                } else {
                    miss
                };
                subject.resize(first + i * scan_step, b'A');
                subject.extend_from_slice(word);
            }
            if n == 0 {
                // one letter short of a word
                subject.resize(first + lut - 1, b'A');
            }
            let right = subject.len();
            for i in (0..n).filter(|&i| hit(i)) {
                want.push((
                    first + i * scan_step,
                    right,
                    cell(&query[37 * i..37 * i + lut]),
                ));
            }
            ranges.push((left as i32, right as i32));
            if masked {
                subject.resize(right + gap, b'A');
            }
        }
        let packed = encode_subject_ncbi2na_packed(&subject);
        let (out, total) = x_tile_scan(
            &lookup,
            head,
            &packed,
            subject.len(),
            word_length,
            scan_step,
            &ranges,
            masked,
        );
        assert_eq!(total, words.iter().sum::<usize>(), "{what}: words counted");
        let got: Vec<W> = out.iter().map(|(w, _, _)| *w).collect();
        assert_eq!(got, want, "{what}");
        for (w, _, run) in &out {
            assert_eq!(run.as_slice(), head.run(w.2 as usize), "{what}: the run");
        }
        handed_on += got.len();
    };
    for (r, &hit) in rules.iter().enumerate() {
        for n in counts {
            check(false, &[n], hit, &format!("unmasked, {n} words, rule {r}"));
            check(true, &[n], hit, &format!("one range, {n} words, rule {r}"));
            check(
                true,
                &[n, 5, 0, n, TILE],
                hit,
                &format!("ranges of {n} words, rule {r}"),
            );
        }
    }
    assert!(handed_on > 1_000);
}

/// LOSAT_X_BNSCANTILE: a tile's mask holds the presence bit of the word each position has
/// (`packed_kmer_at_seed_mask`), the first word's highest, for lookup words of 9 to 12 letters, steps
/// of 1 to 28, a first word at each place of its byte and every number of words up to a tile, in a
/// subject that ends with the last word's last byte (so the last reads have no four bytes) or some
/// bytes later; `x_word_at` reads the same word. Half of the cells, at random, are non-empty.
#[test]
fn a_tiles_mask_has_the_bit_of_the_word_at_every_position() {
    let mut x = 0x1234_5678_9abc_def1u64;
    let mut next = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    let letters: Vec<u8> = (0..600).map(|_| (next() >> 30) as u8).collect();
    for lut in 9..=12usize {
        let bits: Vec<u64> = (0..(1usize << (2 * lut)) / 64 * 2)
            .map(|_| next())
            .collect();
        for step in 1..=28usize {
            for first in 0..8usize {
                let reads = XTileReads::new(first, step, lut);
                for n in 1..=TILE {
                    let end = (first + (n - 1) * step + lut).div_ceil(COMPRESSION_RATIO);
                    for packed in [&letters[..end], &letters[..end + n % 6]] {
                        let mut want = 0u64;
                        for i in 0..n {
                            let pos = first + i * step;
                            let kmer =
                                mask_lookup_index(packed_kmer_at_seed_mask(packed, pos, lut), lut);
                            assert_eq!(x_word_at(packed, pos, lut), kmer);
                            let cells = bits[(kmer as usize >> 6) << 1];
                            want |= (cells >> (kmer % 64) & 1) << (TILE - 1 - i);
                        }
                        let what = format!("lut {lut} step {step} first {first} words {n}");
                        assert_eq!(reads.bits(&bits, packed, first, n), want, "{what}");
                    }
                }
            }
        }
    }
}
