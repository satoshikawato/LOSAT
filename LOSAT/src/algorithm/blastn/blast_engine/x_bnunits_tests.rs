use super::super::{
    first_scan_range, scan_subject_disc_words_with_ranges, scan_subject_kmers_with_offsets,
    scan_subject_kmers_with_ranges, select_mb_scan_kind,
};
use super::*;
use crate::algorithm::blastn::disc_lookup::DiscWordType;
use crate::algorithm::blastn::lookup::{
    build_disc_mb_lookup, reverse_complement, DiscTemplates, TwoStageLookup,
};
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
        self.next() % n.max(1)
    }
}

fn random_dna(rng: &mut Lcg, len: usize) -> Vec<u8> {
    (0..len).map(|_| b"ACGT"[rng.below(4) as usize]).collect()
}

/// A subject as the walks read it: its packed letters, length, scan ranges (NCBI's `seq_ranges`,
/// right end exclusive) and whether it is masked.
struct Subject {
    packed: Vec<u8>,
    s_len: usize,
    seq_ranges: Vec<(i32, i32)>,
    masked: bool,
}

/// Random ranges from `at` to the subject's end: most 30-2,029 bases long, one in ten 1-20 bases
/// (shorter than most words: the walk skips them), with gaps of 1-120 bases, the last perhaps at
/// the subject's end.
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

/// Three subjects of `s_len` random letters: unmasked; masked with random ranges; masked with
/// ranges stored out of order (600-699 before 100-199) and short ones (3-17, 250, 900-919) before
/// random ranges.
fn subjects(rng: &mut Lcg, s_len: usize) -> Vec<Subject> {
    let letters = random_dna(rng, s_len);
    let packed = encode_subject_ncbi2na_packed(&letters);
    let mut random = Vec::new();
    let at = rng.below(30) as usize;
    random_ranges(rng, at, s_len, &mut random);
    let mut out_of_order = vec![(600, 700), (100, 200), (3, 18), (250, 251), (900, 920)];
    random_ranges(rng, 1000, s_len, &mut out_of_order);
    [
        (vec![(0, s_len as i32)], false),
        (random, true),
        (out_of_order, true),
    ]
    .into_iter()
    .map(|(seq_ranges, masked)| Subject {
        packed: packed.clone(),
        s_len,
        seq_ranges,
        masked,
    })
    .collect()
}

/// One word of a walk: its start, `s_range`, its index (the lookup word, or the first template's)
/// and the second template's index.
type Word = (usize, usize, u64, Option<u64>);

/// A reference scan: the contiguous scan of a lookup table (word length, lookup width, step) or
/// the discontiguous scan of a template table.
#[derive(Clone, Copy)]
enum Walk<'a> {
    Kmers {
        word_length: usize,
        lut_word_length: usize,
        scan_step: usize,
    },
    Disc(&'a DiscTemplates),
}

impl Walk<'_> {
    fn step(self) -> usize {
        match self {
            Walk::Kmers { scan_step, .. } => scan_step,
            Walk::Disc(_) => 1,
        }
    }

    /// The words of the scan of `s` with `hook`, and what the scan returns.
    fn words<H: ScanHook>(self, s: &Subject, hook: H) -> (Vec<Word>, H::Out) {
        let mut words = Vec::new();
        let out = match self {
            Walk::Kmers {
                word_length,
                lut_word_length,
                scan_step,
            } => scan_subject_kmers_with_ranges(
                &s.packed,
                s.s_len,
                word_length,
                lut_word_length,
                scan_step,
                &s.seq_ranges,
                s.masked,
                select_mb_scan_kind(lut_word_length, scan_step, s.masked),
                hook,
                |s_off, s_range, kmer| words.push((s_off, s_range, kmer, None)),
            ),
            Walk::Disc(disc) => scan_subject_disc_words_with_ranges(
                &s.packed,
                s.s_len,
                disc,
                &s.seq_ranges,
                s.masked,
                hook,
                |s_off, s_range, index, index2| words.push((s_off, s_range, index, index2)),
            ),
        };
        (words, out)
    }

    /// The scan ranges of the walk of `s`, by ordinal: each one's first grid point and the last
    /// point a word may start at.
    fn ranges(self, s: &Subject) -> Vec<(usize, usize)> {
        let (word_length, lut_word_length) = match self {
            Walk::Kmers {
                word_length,
                lut_word_length,
                ..
            } => (word_length, lut_word_length),
            Walk::Disc(disc) => (disc.template_length, disc.template_length),
        };
        let mut ranges = Vec::new();
        let first = first_scan_range(
            &s.seq_ranges,
            s.s_len,
            word_length,
            lut_word_length,
            s.masked,
        );
        scan_subject_kmers_with_offsets(
            &s.seq_ranges,
            word_length,
            lut_word_length,
            first,
            |start, end| ranges.push((start, end)),
        );
        ranges
    }
}

/// A walk that never stops, from `from`, in segments of `seg` grid points.
fn whole_from(seg: usize, from: ScanPoint) -> SplitAt {
    SplitAt {
        seg,
        at: usize::MAX,
        from,
        checks: 0,
    }
}

/// A walk from `from` that stops at its check `at`.
fn stop_at(seg: usize, at: usize, from: ScanPoint) -> SplitAt {
    SplitAt {
        seg,
        at,
        from,
        checks: 0,
    }
}

/// `a == b`, or a panic that names the first word that differs.
fn same(a: &[Word], b: &[Word], what: &str) {
    if a != b {
        let at = a.iter().zip(b).position(|(x, y)| x != y);
        panic!(
            "{what}: {} words against {}, first difference at {at:?}: {:?} against {:?}",
            a.len(),
            b.len(),
            at.map(|i| a[i]),
            at.map(|i| b[i]),
        );
    }
}

/// The discontiguous tables of every template (word size 11 and 12, coding, optimal and both,
/// lengths 16, 18 and 21) for a random query (the walks read only their templates).
fn disc_tables(rng: &mut Lcg) -> Vec<TwoStageLookup> {
    let q_len = 1200;
    let query = random_dna(rng, q_len);
    let minus = reverse_complement(&query);
    let ctx_seqs = [
        encode_iupac_to_blastna(&query),
        encode_iupac_to_blastna(&minus),
    ];
    let ctx_refs: Vec<&[u8]> = ctx_seqs.iter().map(Vec::as_slice).collect();
    let offsets = [0i32, q_len as i32 + 1];
    let masks: [Vec<MaskedInterval>; 2] = [Vec::new(), Vec::new()];
    let mut tables = Vec::new();
    for word_size in [11usize, 12] {
        for word_type in [
            DiscWordType::Coding,
            DiscWordType::Optimal,
            DiscWordType::TwoTemplates,
        ] {
            for template_length in [16usize, 18, 21] {
                tables.push(build_disc_mb_lookup(
                    &ctx_refs,
                    &offsets,
                    word_size,
                    template_length,
                    word_type,
                    &masks,
                    2 * q_len + 1,
                ));
            }
        }
    }
    tables
}

/// Every reference scan: the 14 contiguous tables of PAIRPAR's test (word length, lookup width;
/// the step is their difference plus one) and blastn's (11, 8) and megablast's (28, 11), the na
/// tables (word length = lookup width 4 to 8, step 1), and the discontiguous tables of `tables`.
fn walks(tables: &[TwoStageLookup]) -> Vec<(String, Walk<'_>)> {
    let contiguous: [(usize, usize); 16] = [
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
        (11, 8),
        (28, 11),
    ];
    let mut walks = Vec::new();
    for (word_length, lut_word_length) in contiguous {
        walks.push((
            format!("contiguous ({word_length}, {lut_word_length})"),
            Walk::Kmers {
                word_length,
                lut_word_length,
                scan_step: word_length - lut_word_length + 1,
            },
        ));
    }
    for word_length in 4..=8 {
        walks.push((
            format!("na {word_length}"),
            Walk::Kmers {
                word_length,
                lut_word_length: word_length,
                scan_step: 1,
            },
        ));
    }
    for (k, table) in tables.iter().enumerate() {
        let disc = table.disc().expect("a discontiguous table");
        walks.push((
            format!(
                "disc {k} (template {}, two {})",
                disc.template_length, disc.two_templates
            ),
            Walk::Disc(disc),
        ));
    }
    walks
}

/// The checks of a walk from `START` in segments of `seg`: one per segment of each range.
fn checks_of(ranges: &[(usize, usize)], step: usize, seg: usize) -> usize {
    ranges
        .iter()
        .map(|&(start, end)| ((end - start) / step + 1).div_ceil(seg))
        .sum()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684
// A walk in segments that never stops gives the reference's words: for every reference scan (the
// ten contiguous kernels, the na tables and the four discontiguous kernels), on an unmasked
// subject and on masked ones (short ranges, ranges out of order), segments of 1, 3, 4, 64 and
// 2^14 grid points (each segment's kernel call restarts at a grid point; 1 and 3 restart off the
// byte boundary) give the same words, starts, `s_range`s and indexes in the same order as `()`,
// and return no stop.
#[test]
fn segments_give_the_reference_words() {
    let mut rng = Lcg(0xB2_0517_5EED);
    let tables = disc_tables(&mut rng);
    let walks = walks(&tables);
    let subjects = subjects(&mut rng, 20_000);
    for (k, s) in subjects.iter().enumerate() {
        for (name, walk) in &walks {
            let ranges = walk.ranges(s);
            assert!(!ranges.is_empty(), "{name}, subject {k}: no range");
            let (reference, ()) = walk.words(s, ());
            assert!(!reference.is_empty(), "{name}, subject {k}: no word");
            for seg in [1usize, 3, 4, 64, 1 << 14] {
                let (words, stop) = walk.words(s, whole_from(seg, ScanPoint::START));
                assert_eq!(stop, None, "{name}, subject {k}, seg {seg}");
                same(
                    &words,
                    &reference,
                    &format!("{name}, subject {k}, seg {seg}"),
                );
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684
// A stop leaves a prefix of the reference's words, and its point resumes them: for every check `j`
// (random ones when a walk has more than 24 checks), the walk that stops at check `j` returns the
// words before it, `W_j`, and the point `P_j`, the start of that check's segment (a grid point of
// range `P_j.range`, a whole number of segments after the range's start); the walk from `P_j`
// gives the rest, `R_j`, and `W_j ++ R_j` is the reference's words. A walk from `P_j` that stops
// at its first check scans nothing and returns `P_j`. A check index past the last check returns no
// stop and the whole walk. A chain of walks, each from the last one's stop at a random check,
// gives the reference's words too.
#[test]
fn a_split_leaves_a_prefix_and_its_point_resumes_it() {
    let mut rng = Lcg(0x5711_7A7E);
    let tables = disc_tables(&mut rng);
    let walks = walks(&tables);
    let subjects = subjects(&mut rng, 3_000);
    for (k, s) in subjects.iter().enumerate() {
        for (name, walk) in &walks {
            let ranges = walk.ranges(s);
            let step = walk.step();
            let (whole, ()) = walk.words(s, ());
            for seg in [1usize, 64, 1 << 14] {
                let what = format!("{name}, subject {k}, seg {seg}");
                let checks = checks_of(&ranges, step, seg);
                let js: Vec<usize> = if checks <= 24 {
                    (0..=checks + 1).collect()
                } else {
                    let mut js = vec![0, 1, checks - 1, checks, checks + 7];
                    js.extend((0..20).map(|_| rng.below(checks as u64) as usize));
                    js
                };
                for j in js {
                    let (prefix, stop) = walk.words(s, stop_at(seg, j, ScanPoint::START));
                    let Some(p) = stop else {
                        assert!(j >= checks, "{what}: no stop at check {j} of {checks}");
                        same(&prefix, &whole, &format!("{what}, past the last check {j}"));
                        continue;
                    };
                    assert!(j < checks, "{what}: a stop at check {j} of {checks}");
                    let (start, end) = ranges[p.range];
                    assert!(
                        start <= p.s && p.s <= end && (p.s - start) % (seg * step) == 0,
                        "{what}: {p:?} is not a segment's start in range {start}..={end}"
                    );
                    let (rest, none) = walk.words(s, whole_from(seg, p));
                    assert_eq!(none, None, "{what}, from {p:?}");
                    assert!(
                        prefix.len() + rest.len() == whole.len(),
                        "{what}: {} + {} words from check {j}, {} in all",
                        prefix.len(),
                        rest.len(),
                        whole.len()
                    );
                    same(
                        &prefix,
                        &whole[..prefix.len()],
                        &format!("{what}, before {j}"),
                    );
                    same(
                        &rest,
                        &whole[prefix.len()..],
                        &format!("{what}, from {p:?}"),
                    );
                    let (nothing, again) = walk.words(s, stop_at(seg, 0, p));
                    assert!(
                        nothing.is_empty(),
                        "{what}: words before {p:?}'s first check"
                    );
                    assert_eq!(again, Some(p), "{what}: the first check from {p:?}");
                }
                // a chain of stops, each walk from the last one's point
                let mut from = ScanPoint::START;
                let mut chain = Vec::new();
                let mut walks_run = 0usize;
                loop {
                    let at = 1 + rng.below(6) as usize;
                    let (words, stop) = walk.words(s, stop_at(seg, at, from));
                    chain.extend(words);
                    walks_run += 1;
                    assert!(walks_run <= checks + 1, "{what}: the chain does not end");
                    match stop {
                        Some(p) => {
                            let (start, _) = ranges[p.range];
                            assert_eq!((p.s - start) % (seg * step), 0, "{what}: chain {p:?}");
                            from = p;
                        }
                        None => break,
                    }
                }
                same(&chain, &whole, &format!("{what}, chain"));
            }
        }
    }
}

// What a walk from a point scans of each range: nothing of the ranges before it, its range from
// the point (from the range's start when the point is before it; nothing when it is past the
// range's last point), every later range whole.
#[test]
fn clip_skips_and_cuts() {
    let start = ScanPoint::START;
    assert_eq!(start.clip(0, 5, 10), Some(5));
    assert_eq!(start.clip(0, 0, 0), Some(0));
    assert_eq!(start.clip(3, 7, 20), Some(7));
    let p = ScanPoint { range: 2, s: 40 };
    assert_eq!(p.clip(0, 0, 100), None);
    assert_eq!(p.clip(1, 0, 100), None);
    assert_eq!(p.clip(2, 10, 100), Some(40));
    assert_eq!(p.clip(2, 40, 100), Some(40));
    assert_eq!(p.clip(2, 10, 40), Some(40));
    assert_eq!(p.clip(2, 10, 39), None);
    assert_eq!(p.clip(2, 50, 100), Some(50));
    assert_eq!(p.clip(3, 0, 100), Some(0));
    assert_eq!(p.clip(3, 120, 200), Some(120));
}

// The hook of every caller never splits, walks from the start and returns nothing.
#[test]
fn the_unit_hook_is_the_reference_walk() {
    const { assert!(!<() as ScanHook>::SPLITS) };
    assert_eq!(<() as ScanHook>::seg(&()), usize::MAX);
    assert_eq!(<() as ScanHook>::from(&()), ScanPoint::START);
    assert!(!<() as ScanHook>::split(&mut (), ScanLeft::default()));
}

// Stage D2c: the default hook stops only where two strips or more are left, whatever threads are
// idle (stage D2b stopped before any segment, for a stage of one strip), and closes the chunk's
// offers from the last segment on, not before.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn the_split_hook_shares_no_single_strip_and_closes_at_the_last_segment() {
    use crate::utils::threading::{XHelpers, XIdle};
    let idle = XIdle::new(2);
    let _busy = idle.busy();
    let offers = XOffers::new();
    let _claim = XOffersHeld::hold(offers.clone());
    let helpers = XHelpers::new(&idle);
    let left = |ranges, points| ScanLeft { ranges, points };
    let mut split = Split::new(&helpers, "bnunitshook");
    {
        let _none = idle.try_take().expect("an idle thread");
        assert!(!split.split(left(1, SPLIT_SEG + 1)), "no helper");
        assert!(!split.split(left(2, 1)), "no helper");
        assert!(offers.is_open(), "a segment is left after this one");
        assert!(!split.split(left(1, SPLIT_SEG)), "no helper");
        assert!(!offers.is_open(), "the last segment");
    }
    assert_eq!(idle.idle(), 1);
    assert!(!split.split(left(1, 512)), "one strip");
    assert_eq!(idle.idle(), 1, "and no token taken for it");
    assert!(split.split(left(1, 513)), "two strips");
    assert_eq!(idle.idle(), 0);
}

// A chunk of one of several sequences of a block (`XItemOfMany`) stops for an idle thread only
// once a segment of grid points is behind it: not at its start, nor after short ranges that add up to
// less (a masked sequence of about 1 kb has many).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn the_split_hook_waits_for_a_segment_in_one_of_many_sequences() {
    use crate::utils::threading::{XHelpers, XIdle, XItemOfMany};
    let idle = XIdle::new(2);
    let _busy = idle.busy();
    let items = XItemOfMany::here();
    items.set(true);
    let helpers = XHelpers::new(&idle);
    let left = |ranges, points| ScanLeft { ranges, points };
    let mut split = Split::new(&helpers, "bnunitswaits");
    assert!(!split.split(left(5, 3 * SPLIT_SEG)), "the first check");
    assert!(!split.split(left(4, 3 * SPLIT_SEG - 100)), "a short range");
    assert!(!split.split(left(3, 2 * SPLIT_SEG + 1)), "a point too few");
    assert_eq!(idle.idle(), 1);
    assert!(split.split(left(2, 2 * SPLIT_SEG)), "a segment behind it");
    assert_eq!(idle.idle(), 0);
}

/// A subject of the end-to-end splits: random letters around four diverged copies of `query`
/// (two of them reverse complements; about one letter in 40, then one in 12, drawn again), so
/// that every part of the chunk has initial hits.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn split_subject(rng: &mut Lcg, query: &[u8]) -> Vec<u8> {
    let mut subject = Vec::new();
    for copy in 0..4u64 {
        subject.extend(random_dna(rng, 10_000));
        let mut part = if copy % 2 == 0 {
            query.to_vec()
        } else {
            reverse_complement(query)
        };
        let every = if copy < 2 { 40 } else { 12 };
        for letter in &mut part {
            if rng.below(every) == 0 {
                *letter = b"ACGT"[rng.below(4) as usize];
            }
        }
        subject.extend(part);
    }
    subject.extend(random_dna(rng, 10_000));
    subject
}

/// One search of `query` against the one subject `key` on 2 threads (`-outfmt 6`, then `extra`),
/// with the tests' split `split` set for that subject (`None`: none, the default path): its
/// report and what the split recorded.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn split_search(
    key: &str,
    query: &[u8],
    subject: &[u8],
    extra: &[&str],
    split: Option<TestSplit>,
) -> (String, TestRecord) {
    let record = split.map(|split| TestRecord {
        split: Some(split),
        ..TestRecord::default()
    });
    followed_search(key, query, subject, extra, "2", record)
}

/// One search of `query` against the one subject `key` on `threads` threads (`-outfmt 6`, then
/// `extra`), with `record` set for that subject (`None`: none followed): its report and what was
/// recorded (a record without a split follows the default path).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn followed_search(
    key: &str,
    query: &[u8],
    subject: &[u8],
    extra: &[&str],
    threads: &str,
    record: Option<TestRecord>,
) -> (String, TestRecord) {
    if let Some(record) = record {
        test_splits().push((key.to_string(), record));
    }
    let dir = crate::utils::test_dir::temp_dir();
    let stem = format!("losat_{key}_{}", crate::utils::test_dir::process_id());
    let (query_path, subject_path, out) = (
        dir.join(format!("{stem}_q.fa")),
        dir.join(format!("{stem}_s.fa")),
        dir.join(format!("{stem}_out")),
    );
    std::fs::write(&query_path, [&b">q\n"[..], query, &b"\n"[..]].concat()).unwrap();
    std::fs::write(
        &subject_path,
        [format!(">{key}\n").as_bytes(), subject, &b"\n"[..]].concat(),
    )
    .unwrap();
    let mut argv = vec![
        "losat",
        "blastn",
        "-query",
        query_path.to_str().unwrap(),
        "-subject",
        subject_path.to_str().unwrap(),
        "-num_threads",
        threads,
        "-outfmt",
        "6",
        "-out",
        out.to_str().unwrap(),
    ];
    argv.extend_from_slice(extra);
    let args = crate::cli::try_parse_from(argv).unwrap().blastn();
    let result = crate::algorithm::blastn::run(
        args,
        crate::blastinput::ncbi_environment::ApplicationSettings::default(),
    );
    let report = std::fs::read_to_string(&out).unwrap_or_default();
    for path in [query_path, subject_path, out] {
        let _ = std::fs::remove_file(path);
    }
    let record = {
        let mut splits = test_splits();
        splits
            .iter()
            .position(|(id, _)| id == key)
            .map(|at| splits.remove(at).1)
            .unwrap_or_default()
    };
    result.unwrap();
    (report, record)
}

/// The search of one configuration with the tests' split of its subject (`seg` grid points per
/// segment): a split that never stops gives the default path's report, every chunk scanned by
/// `kind`; a stop at each check (each one up to 16, then 32, 64, ... until a search makes no
/// stop: every check of a chunk of about 8 segments), at checks of one and three grid point
/// segments (stops off the byte boundary) and at three random checks of random segments gives
/// the same report and, chunk by chunk, the same kernel and the same initial hits (the stage
/// from the stop point leaves the table and hits of the reference scan).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn splits_give_the_reference(
    key: &str,
    query: &[u8],
    subject: &[u8],
    extra: &[&str],
    seg: usize,
    kind: &str,
) {
    use std::sync::atomic::Ordering;
    let split = |seg, at| Some(TestSplit { seg, at, checks: 0 });
    let (default, none) = split_search(key, query, subject, extra, None);
    assert!(none.kinds.is_empty());
    assert!(
        default.lines().any(|line| line.starts_with("q\t")),
        "{key}: the search finds no hit"
    );
    let (report, base) = split_search(key, query, subject, extra, split(seg, usize::MAX));
    assert!(
        report == default,
        "{key}: the split hook changes the report"
    );
    assert_eq!(base.stops, 0, "{key}: a split that never stops stopped");
    assert!(
        !base.kinds.is_empty() && base.kinds.iter().all(|&k| k == kind),
        "{key}: chunks scanned by {:?}, not {kind}",
        base.kinds
    );
    assert!(
        base.hits.iter().any(|hits| !hits.is_empty()),
        "{key}: no initial hit"
    );
    assert_eq!(
        base.stages,
        vec![ChunkStage::Alone; base.kinds.len()],
        "{key}: the stages of a split that never stops"
    );
    let check = |seg: usize, at: usize| {
        let (report, record) = split_search(key, query, subject, extra, split(seg, at));
        assert!(
            report == default,
            "{key}: a stop at check {at} of segments of {seg} changes the report"
        );
        assert_eq!(record.kinds, base.kinds, "{key}: seg {seg} at {at}");
        assert!(
            record.hits == base.hits,
            "{key}: a stop at check {at} of segments of {seg} changes the initial hits \
             (chunk sizes {:?}, reference {:?})",
            record.hits.iter().map(Vec::len).collect::<Vec<_>>(),
            base.hits.iter().map(Vec::len).collect::<Vec<_>>()
        );
        assert_eq!(
            (
                record.stages.len(),
                record
                    .stages
                    .iter()
                    .filter(|&&stage| stage == ChunkStage::Split)
                    .count()
            ),
            (record.kinds.len(), record.stops),
            "{key}: seg {seg} at {at}: the stages counted {:?}",
            record.stages
        );
        record.stops
    };
    let mut at = 0usize;
    while check(seg, at) > 0 {
        at = if at < 16 { at + 1 } else { at * 2 };
    }
    assert!(
        at >= 2,
        "{key}: segments of {seg} give fewer than 2 checks; the test wants a stop past the \
         first segment"
    );
    assert!(
        check(1, 5) > 0,
        "{key}: no stop in segments of one grid point"
    );
    assert!(
        check(3, 2) > 0,
        "{key}: no stop in segments of three grid points"
    );
    let mut rng = Lcg(key
        .bytes()
        .fold(7u64, |h, b| h.wrapping_mul(31).wrapping_add(u64::from(b))));
    for _ in 0..3 {
        let seg = 1 + rng.below(2 * seg as u64) as usize;
        let at = rng.below(8) as usize;
        check(seg, at);
    }
    assert_eq!(
        crate::utils::threading::X_IDLE_UNBALANCED.load(Ordering::SeqCst),
        0
    );
}

/// The query and subject of the end-to-end splits: a random query of `len` letters and its
/// subject (`split_subject`).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn split_inputs(seed: u64, len: usize) -> (Vec<u8>, Vec<u8>) {
    let mut rng = Lcg(seed);
    let query = random_dna(&mut rng, len);
    let subject = split_subject(&mut rng, &query);
    (query, subject)
}

// EXPERIMENT (LOSAT_X_BNUNITS): a megablast chunk (word 28; a query of 8,500 letters: the
// diagonal hash) whose stage found no idle thread is split by the reference scan at any check,
// and the stage from that point gives the reference's report and initial hits.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn a_megablast_split_at_any_check_gives_the_reference() {
    let (query, subject) = split_inputs(101, 8_500);
    // scan step 18 (word 28, lookup word 11): about 8 segments
    let seg = subject.len() / 18 / 8;
    splits_give_the_reference(
        "bnunitssplitmb28",
        &query,
        &subject,
        &["-task", "megablast", "-evalue", "1e-3"],
        seg,
        "two_stage",
    );
}

// The same with word 16 (scan step 6, the other megablast stage form).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn a_megablast_word_16_split_at_any_check_gives_the_reference() {
    let (query, subject) = split_inputs(102, 8_500);
    let seg = subject.len() / 6 / 8;
    splits_give_the_reference(
        "bnunitssplitmb16",
        &query,
        &subject,
        &["-task", "megablast", "-word_size", "16", "-evalue", "1e-3"],
        seg,
        "two_stage",
    );
}

// The same for the na tables' stage (blastn-short, one hit: `-window_size 0`; scan step 1).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn an_na_split_at_any_check_gives_the_reference() {
    let (query, subject) = split_inputs(103, 8_500);
    let seg = subject.len() / 8;
    splits_give_the_reference(
        "bnunitssplitna",
        &query,
        &subject,
        &[
            "-task",
            "blastn-short",
            "-window_size",
            "0",
            "-evalue",
            "1e-3",
        ],
        seg,
        "na",
    );
}

// The same for discontiguous megablast on the diagonal hash: one template (a query of 8,500
// letters) and two (`-template_type coding_and_optimal -template_length 18`).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn a_dc_megablast_split_at_any_check_gives_the_reference() {
    let (query, subject) = split_inputs(104, 8_500);
    let seg = subject.len() / 8;
    splits_give_the_reference(
        "bnunitssplitdc1",
        &query,
        &subject,
        &["-task", "dc-megablast", "-evalue", "1e-3"],
        seg,
        "two_stage",
    );
    splits_give_the_reference(
        "bnunitssplitdc2",
        &query,
        &subject,
        &[
            "-task",
            "dc-megablast",
            "-template_type",
            "coding_and_optimal",
            "-template_length",
            "18",
            "-evalue",
            "1e-3",
        ],
        seg,
        "two_stage",
    );
}

// The same for discontiguous megablast on the diagonal array (a query of 3,000 letters).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn a_dc_megablast_array_split_at_any_check_gives_the_reference() {
    let (query, subject) = split_inputs(105, 3_000);
    let seg = subject.len() / 8;
    splits_give_the_reference(
        "bnunitssplitdcarr",
        &query,
        &subject,
        &["-task", "dc-megablast", "-evalue", "1e-3"],
        seg,
        "two_stage",
    );
}

// A real search of several subjects on 4 threads counts its threads (each subject's search, the
// chunk tasks, the helper jobs) and ends its batch with none counted and no token out (the
// count's drop records an unbalanced end; a debug build also asserts it).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn a_multi_thread_subject_search_ends_with_no_thread_counted() {
    use std::sync::atomic::Ordering;
    fn letters(length: usize, seed: u64) -> String {
        let mut state = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (0..length)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(state >> 33) as usize % 4] as char
            })
            .collect()
    }
    let query = letters(600, 1);
    let mut subjects = String::new();
    for index in 0..6u64 {
        let (head, tail) = (letters(3000, 10 + index), letters(2000, 20 + index));
        subjects.push_str(&format!(">s{index}\n{head}{query}{tail}\n"));
    }
    let dir = crate::utils::test_dir::temp_dir();
    let stem = format!("losat_xidle_{}", crate::utils::test_dir::process_id());
    let (query_path, subject_path, out) = (
        dir.join(format!("{stem}_q.fa")),
        dir.join(format!("{stem}_s.fa")),
        dir.join(format!("{stem}_out")),
    );
    std::fs::write(&query_path, format!(">q\n{query}\n")).unwrap();
    std::fs::write(&subject_path, subjects).unwrap();
    let entered = crate::utils::threading::X_IDLE_ENTERED.load(Ordering::SeqCst);
    let argv = [
        "losat",
        "blastn",
        "-query",
        query_path.to_str().unwrap(),
        "-subject",
        subject_path.to_str().unwrap(),
        "-num_threads",
        "4",
        "-outfmt",
        "6",
        "-out",
        out.to_str().unwrap(),
    ];
    let args = crate::cli::try_parse_from(argv).unwrap().blastn();
    let result = crate::algorithm::blastn::run(
        args,
        crate::blastinput::ncbi_environment::ApplicationSettings::default(),
    );
    let report = std::fs::read_to_string(&out).unwrap_or_default();
    for path in [query_path, subject_path, out] {
        let _ = std::fs::remove_file(path);
    }
    result.unwrap();
    assert!(
        report
            .lines()
            .filter(|line| line.starts_with("q\t"))
            .count()
            >= 6
    );
    assert!(crate::utils::threading::X_IDLE_ENTERED.load(Ordering::SeqCst) > entered);
    assert_eq!(
        crate::utils::threading::X_IDLE_UNBALANCED.load(Ordering::SeqCst),
        0
    );
}

/// With the switch on, a `-subject` search of one subject of one chunk on a pool of 4 threads
/// (nothing else of the batch counted busy or holding a token) gives the chunk's stage its helpers
/// at the chunk's start, for each stage (PAIRPAR, PAIRPARNA, PAIRPARDISC, PAIRPARDISCARR), 20
/// times: every chunk in a stage's scope is counted `Start` and none goes to the reference scan.
/// A gate that sent such a chunk to the reference scan would leave it without its stage at the
/// start (a split, or the reference to the end). In a search of one chunk nothing comes before the
/// stage in its batch (`XIdle` is new per batch, `run.rs`), so a guard that counted a thread busy
/// too long or a token not given back fails here only through `XIdle`'s debug assertion at the
/// batch's end (`Drop for XIdle`: a thread or a token still counted).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn a_lone_subject_takes_its_stage_at_the_start() {
    let (query, subject) = split_inputs(106, 8_500);
    let (short_query, short_subject) = split_inputs(107, 3_000);
    let megablast = ["-task", "megablast", "-evalue", "1e-3"];
    let na = [
        "-task",
        "blastn-short",
        "-window_size",
        "0",
        "-evalue",
        "1e-3",
    ];
    let dc = ["-task", "dc-megablast", "-evalue", "1e-3"];
    let cases: [(&str, &[u8], &[u8], &[&str]); 4] = [
        ("bnunitsstartmb", &query, &subject, &megablast),
        ("bnunitsstartna", &query, &subject, &na),
        ("bnunitsstartdchash", &query, &subject, &dc),
        ("bnunitsstartdcarr", &short_query, &short_subject, &dc),
    ];
    for (key, query, subject, extra) in cases {
        for round in 0..20 {
            let (report, record) =
                followed_search(key, query, subject, extra, "4", Some(TestRecord::default()));
            assert!(
                report.lines().any(|line| line.starts_with("q\t")),
                "{key} round {round}: the search finds no hit"
            );
            assert!(
                !record.stages.is_empty()
                    && record
                        .stages
                        .iter()
                        .all(|&stage| stage == ChunkStage::Start),
                "{key} round {round}: the stages {:?}",
                record.stages
            );
            assert!(
                record.kinds.is_empty() && record.stops == 0,
                "{key} round {round}: chunks scanned by {:?}, {} stops",
                record.kinds,
                record.stops
            );
        }
    }
}

// Stage D2c: a chunk whose scan is one strip (400 grid points at most) runs no stage with helpers
// (dc-megablast runs its stage on the chunk's thread alone) although three threads are idle: nothing of it can be shared. Fails on stage D2b, where such a chunk took
// its stage at the start (tables, strip buffers and a merge for a helper without a strip).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn a_chunk_of_one_strip_runs_no_stage() {
    let query = random_dna(&mut Lcg(108), 8_500);
    let subject = &query[2_000..2_400];
    for (key, task) in [
        ("bnunitsonemb", "megablast"),
        ("bnunitsonedc", "dc-megablast"),
    ] {
        let (report, record) = followed_search(
            key,
            &query,
            subject,
            &["-task", task],
            "4",
            Some(TestRecord::default()),
        );
        assert!(
            report.lines().any(|line| line.starts_with("q\t")),
            "{key}: the search finds no hit"
        );
        assert!(
            !record.stages.is_empty()
                && record
                    .stages
                    .iter()
                    .all(|&stage| stage == ChunkStage::Alone),
            "{key}: the stages {:?}",
            record.stages
        );
        assert_eq!(record.stops, 0, "{key}");
    }
}

// Stage D1: the ordered claim of a subject's chunks (`x_claim_chunks`), with stand-ins for the
// chunks' searches (a list per chunk) and the merge (its order).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
mod claims {
    use super::super::super::prelim_subject::chunk_helpers;
    use super::super::{x_claim_chunks, XUnits, LIVE_MAX};
    use crate::utils::thread_wait_tests::wait_for;
    use crate::utils::threading::{XHelpers, XOffers, XOffersHeld};
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    use std::sync::{Arc, Mutex};
    use std::time::{Duration, Instant};

    fn pool(threads: usize) -> rayon::ThreadPool {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("a test pool")
    }

    // Waits until `flag` is set, at most a minute; whether it was.
    fn set_in_time(flag: &AtomicBool) -> bool {
        let start = Instant::now();
        while !flag.load(Ordering::SeqCst) && start.elapsed() < Duration::from_secs(60) {
            std::thread::yield_now();
        }
        flag.load(Ordering::SeqCst)
    }

    // `run` on a thread of its own; fails if it does not end (a hang of the claims) or panics.
    fn in_time<T: Send + 'static>(run: impl FnOnce() -> T + Send + 'static) -> T {
        use std::sync::mpsc::RecvTimeoutError;
        let (send, receive) = std::sync::mpsc::channel();
        let thread = std::thread::spawn(move || {
            let _ = send.send(run());
        });
        match receive.recv_timeout(Duration::from_secs(120)) {
            Ok(got) => got,
            Err(RecvTimeoutError::Timeout) => panic!("the claims did not end"),
            Err(RecvTimeoutError::Disconnected) => match thread.join() {
                Err(panic) => std::panic::resume_unwind(panic),
                Ok(()) => unreachable!("a run that ended sent its result"),
            },
        }
    }

    // Chunk 0's search waits until chunk 1's has ended (another thread claims it): the lists are
    // merged in chunk order all the same, and both were alive at once. Catches a merge in the
    // order the lists come.
    #[test]
    fn merges_follow_chunk_order_when_chunk_1_ends_before_chunk_0() {
        let units = XUnits::new(4);
        let job_ends: Vec<usize> = (1..=6).collect();
        let ended = Mutex::new(Vec::new());
        let one_ended = AtomicBool::new(false);
        let search = |_: &mut (), i: usize| {
            // The chunk's seed stage is over, and its offers closed: another chunk can be claimed.
            drop(XHelpers::new(units.idle()));
            if i == 0 {
                set_in_time(&one_ended);
            }
            ended.lock().unwrap().push(i);
            if i == 1 {
                one_ended.store(true, Ordering::SeqCst);
            }
            vec![i; 3]
        };
        let merge = |merged: &mut Vec<usize>, i: usize, list: Vec<usize>| {
            assert_eq!(list, vec![i; 3], "chunk {i}'s own list");
            merged.push(i);
            true
        };
        let (merged, every) = pool(4)
            .install(|| x_claim_chunks(&units, &job_ends, 4, &|| (), &search, Vec::new(), &merge));
        assert!(every);
        assert_eq!(merged, (0..6).collect::<Vec<_>>());
        let ended = ended.into_inner().unwrap();
        let at = |chunk: usize| ended.iter().position(|&i| i == chunk);
        assert!(at(1) < at(0), "chunk 1 ended first: {ended:?}");
        assert_eq!(units.live.load(Ordering::SeqCst), 0, "every list left");
        assert!(LIVE_MAX.load(Ordering::Relaxed) >= 2);
    }

    // The chunks of a job (a hard-masked subject's run of short chunks) are searched one after
    // another by one claimant with its state; jobs `0..2`, `2..3`, `3..5`. Catches a job cut
    // across claimants.
    #[test]
    fn a_job_of_chunks_stays_with_one_claimant() {
        let units = XUnits::new(3);
        let job_ends = [2, 3, 5];
        let made = AtomicUsize::new(0);
        let seen = Mutex::new(vec![None; 5]);
        let search = |state: &mut usize, i: usize| {
            seen.lock().unwrap()[i] = Some(*state);
            i
        };
        let new_state = || made.fetch_add(1, Ordering::SeqCst);
        let merge = |merged: &mut Vec<usize>, _: usize, i: usize| {
            merged.push(i);
            true
        };
        let (merged, every) = pool(3).install(|| {
            x_claim_chunks(
                &units,
                &job_ends,
                3,
                &new_state,
                &search,
                Vec::new(),
                &merge,
            )
        });
        assert!(every);
        assert_eq!(merged, vec![0, 1, 2, 3, 4]);
        let seen = seen.into_inner().unwrap();
        assert_eq!(seen[0], seen[1], "{seen:?}");
        assert_eq!(seen[3], seen[4], "{seen:?}");
        assert!(made.load(Ordering::SeqCst) <= 3);
    }

    // A refused merge (an undefined score, `merge_prelim_hit_lists`) stops the claims: the lists
    // after it are not merged, and the subject ends without its list. Catches a merge after the
    // refusal.
    #[test]
    fn a_refused_merge_stops_the_claims() {
        let units = XUnits::new(4);
        let job_ends: Vec<usize> = (1..=30).collect();
        let merge = |merged: &mut Vec<usize>, i: usize, _: usize| {
            if i == 2 {
                return false;
            }
            merged.push(i);
            true
        };
        let (merged, every) = pool(4).install(|| {
            x_claim_chunks(
                &units,
                &job_ends,
                4,
                &|| (),
                &|_: &mut (), i| i,
                Vec::new(),
                &merge,
            )
        });
        assert!(!every);
        assert_eq!(merged, vec![0, 1]);
        assert_eq!(units.live.load(Ordering::SeqCst), 0, "every list left");
    }

    // A panic in a claimed chunk's search stops the claims and comes out of the claims (as a
    // failed search ends a pass, `x_bnstream`), within the test's timeout. Catches a claimant or
    // the subject's thread left waiting for a list that never comes.
    #[test]
    fn a_panic_in_a_claimed_chunk_ends_the_claims_without_a_hang() {
        let (send, receive) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let units = XUnits::new(4);
            let job_ends: Vec<usize> = (1..=40).collect();
            let searched = AtomicUsize::new(0);
            let search = |_: &mut (), i: usize| {
                searched.fetch_add(1, Ordering::SeqCst);
                if i == 3 {
                    panic!("chunk 3 fails");
                }
                std::thread::sleep(Duration::from_millis(2));
                i
            };
            let merge = |sum: &mut usize, _: usize, i: usize| {
                *sum += i;
                true
            };
            let run = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                pool(4).install(|| x_claim_chunks(&units, &job_ends, 4, &|| (), &search, 0, &merge))
            }));
            send.send((run.is_err(), searched.load(Ordering::SeqCst)))
                .unwrap();
        });
        let (failed, searched) = receive
            .recv_timeout(Duration::from_secs(120))
            .expect("the claims end after a panic");
        assert!(failed, "the panic comes out of the claims");
        assert!(
            searched < 40,
            "the claims stopped: {searched} chunks searched"
        );
    }

    // Stage D2c: while chunk 0 is open (its helpers hold its claim's offers), chunk 1 is not
    // claimed though a thread is free: that thread offers itself to chunk 0, and is not idle
    // meanwhile. Once chunk 0 closes, chunk 1 is claimed. Catches a claim before the offer, and a
    // claimant counted idle (stage D2b).
    #[test]
    fn a_second_chunk_is_claimed_only_once_the_first_closes() {
        let merged = in_time(|| {
            let units = XUnits::new(2);
            let one_started = AtomicBool::new(false);
            let search = |_: &mut (), i: usize| {
                let helpers = XHelpers::new(units.idle());
                if i == 1 {
                    one_started.store(true, Ordering::SeqCst);
                } else {
                    // (both threads are counted busy: what a split takes then is an offer)
                    let start = Instant::now();
                    while units.idle().idle() > 0 || !helpers.split() {
                        assert!(start.elapsed() < Duration::from_secs(60), "no offer");
                        std::thread::yield_now();
                    }
                    std::thread::sleep(Duration::from_millis(20));
                    assert_eq!(units.idle().idle(), 0, "a claimant is not idle");
                    assert!(!one_started.load(Ordering::SeqCst), "chunk 0 is open");
                    helpers.close_unless_wanted();
                    assert!(set_in_time(&one_started), "chunk 0 is closed");
                }
                i
            };
            let merge = |merged: &mut Vec<usize>, _: usize, i: usize| {
                merged.push(i);
                true
            };
            pool(2)
                .install(|| x_claim_chunks(&units, &[1, 2], 2, &|| (), &search, Vec::new(), &merge))
        });
        assert_eq!(merged, (vec![0, 1], true));
    }

    // While the pass has a subject to claim a claimant claims the next chunk at once, though chunk 0
    // is open (chunk 0 waits for chunk 1's start, with no offer standing); a claimant that already
    // offers itself to chunk 0 when the pass gets one (`late`) stops waiting and claims. Catches
    // chunks shared in strips while there is whole work for every thread, and a join that outlasts
    // that.
    #[test]
    fn a_pass_with_a_subject_to_claim_shares_no_chunk() {
        for late in [false, true] {
            let merged = in_time(move || {
                let units = XUnits::new(2);
                let source = units.pass_source();
                source.set(!late);
                let one_started = AtomicBool::new(false);
                let search = |_: &mut (), i: usize| {
                    let held = XHelpers::new(units.idle());
                    if i == 1 {
                        one_started.store(true, Ordering::SeqCst);
                    } else {
                        if late {
                            // (both threads are counted busy: the other one is in `join`)
                            let start = Instant::now();
                            while units.idle().idle() > 0 {
                                assert!(start.elapsed() < Duration::from_secs(60));
                                std::thread::yield_now();
                            }
                            std::thread::sleep(Duration::from_millis(5));
                            assert!(!one_started.load(Ordering::SeqCst), "chunk 0 is open");
                            source.set(true);
                        }
                        assert!(set_in_time(&one_started), "chunk 1 beside chunk 0");
                    }
                    drop(held);
                    i
                };
                let merge = |merged: &mut Vec<usize>, _: usize, i: usize| {
                    merged.push(i);
                    true
                };
                pool(2).install(|| {
                    x_claim_chunks(&units, &[1, 2], 2, &|| (), &search, Vec::new(), &merge)
                })
            });
            assert_eq!(merged, (vec![0, 1], true), "late: {late}");
        }
    }

    // Stage D2c: a chunk of another subject that found no helper, and every idle thread promised to
    // other stages for as long as this subject is searched, hold up none of its claims. Fails on
    // stage D2b (b8cf72021e: `XIdle::try_ask` is `None` meanwhile, and the claims never end).
    #[test]
    fn other_subjects_chunks_hold_up_no_claim() {
        let merged = in_time(|| {
            let units = XUnits::new(2);
            let tokens = [units.idle().try_take(), units.idle().try_take()];
            assert!(tokens.iter().all(Option::is_some));
            let other = XHelpers::new(units.idle());
            assert_eq!(other.top_up(1), 0);
            assert!(other.wanted(), "the other subject's chunk wants a helper");
            let search = |_: &mut (), i: usize| {
                drop(XHelpers::new(units.idle()));
                i
            };
            let merge = |merged: &mut Vec<usize>, _: usize, i: usize| {
                merged.push(i);
                true
            };
            let job_ends: Vec<usize> = (1..=12).collect();
            pool(2).install(|| {
                x_claim_chunks(&units, &job_ends, 2, &|| (), &search, Vec::new(), &merge)
            })
        });
        assert_eq!(merged, ((0..12).collect::<Vec<_>>(), true));
    }

    // Stage D2c: the subject's own thread, inside its item's guard and in a pass also the pass's,
    // claims chunk 2 only once chunk 1, another claimant's, closes. Catches guards of the
    // subject's own search taken for a search it is nested in, whose thread never waits.
    #[test]
    fn the_subjects_thread_waits_to_claim_in_a_pass_too() {
        for in_pass in [false, true] {
            let merged = in_time(move || {
                let units = XUnits::new(2);
                let (one_open, two_started) = (AtomicBool::new(false), AtomicBool::new(false));
                let search = |_: &mut (), i: usize| {
                    let helpers = XHelpers::new(units.idle());
                    match i {
                        0 => {
                            drop(helpers);
                            assert!(set_in_time(&one_open), "the other thread has chunk 1");
                        }
                        1 => {
                            // (both threads are in a chunk)
                            assert_eq!(helpers.top_up(1), 0);
                            one_open.store(true, Ordering::SeqCst);
                            std::thread::sleep(Duration::from_millis(20));
                            assert!(!two_started.load(Ordering::SeqCst), "chunk 1 is open");
                            drop(helpers);
                            assert!(set_in_time(&two_started), "chunk 1 is closed");
                        }
                        _ => two_started.store(true, Ordering::SeqCst),
                    }
                    i
                };
                let merge = |merged: &mut Vec<usize>, _: usize, i: usize| {
                    merged.push(i);
                    true
                };
                pool(2).install(|| {
                    let _pass = in_pass.then(|| (units.enter_pass(), units.idle().busy()));
                    let _item = units.idle().busy();
                    x_claim_chunks(&units, &[1, 2, 3], 2, &|| (), &search, Vec::new(), &merge)
                })
            });
            assert_eq!(merged, (vec![0, 1, 2], true), "in a pass: {in_pass}");
        }
    }

    // Stage D2c: of 24 chunks at 8 threads one at a time is in its seed stage (from its claim to
    // its helpers' drop: it is open), with no guard around the claims and in a pass. Catches a claim
    // beside an open chunk, and claimants that leave a chunk together and claim one each (`choose`
    // without its lock): then up to 8 chunks are in it at once, and their lists alive.
    #[test]
    fn one_chunk_at_a_time_is_in_its_seed_stage() {
        for in_pass in [false, true] {
            let peak = in_time(move || {
                let units = XUnits::new(8);
                let job_ends: Vec<usize> = (1..=24).collect();
                let (staged, peak) = (AtomicUsize::new(0), AtomicUsize::new(0));
                let search = |_: &mut (), i: usize| {
                    let helpers = XHelpers::new(units.idle());
                    let now = staged.fetch_add(1, Ordering::SeqCst) + 1;
                    peak.fetch_max(now, Ordering::SeqCst);
                    helpers.top_up(1);
                    std::thread::sleep(Duration::from_millis(5));
                    staged.fetch_sub(1, Ordering::SeqCst);
                    drop(helpers);
                    i
                };
                let merge = |merged: &mut usize, _: usize, _: usize| {
                    *merged += 1;
                    true
                };
                let merged = pool(8).install(|| {
                    let _guards = in_pass.then(|| {
                        let (pass, own) = (units.enter_pass(), units.idle().busy());
                        // (dropped in this order)
                        (units.idle().busy(), own, pass)
                    });
                    x_claim_chunks(&units, &job_ends, 8, &|| (), &search, 0, &merge)
                });
                assert_eq!(merged, (24, true));
                assert_eq!(units.live.load(Ordering::SeqCst), 0, "every list left");
                peak.into_inner()
            });
            assert_eq!(peak, 1, "in a pass: {in_pass}");
        }
    }

    // Stage D2c: the statement by which a chunk without a stage (the indexed word finder's,
    // `prelim_chunk_hits`) closes its claim's offers before its search. Catches claimants that
    // offer themselves to such a chunk for the whole of its search.
    #[test]
    fn a_chunk_without_a_stage_closes_its_offers() {
        let units = XUnits::new(2);
        let offers = XOffers::new();
        let _claim = XOffersHeld::hold(offers.clone());
        assert!(offers.is_open());
        drop(chunk_helpers(Some(units.idle()), "s"));
        assert!(!offers.is_open(), "closed while its claim lives");
    }

    // Stage D2b: a claimant job that starts inside chunk 0 (its thread runs a pending job, as a
    // stage's wait does) claims nothing there: it gives its role back, the next claim hands it out
    // again, and every chunk is merged. The pool's other thread is held until then, so only this
    // thread can start the job. Catches a claimant's loop nested in a chunk, and a lost role.
    #[test]
    fn a_claimant_job_started_inside_a_chunk_gives_its_role_back() {
        let merged = in_time(|| {
            let units = XUnits::new(2);
            let release = Arc::new(AtomicBool::new(false));
            let searching = AtomicBool::new(false);
            let search = |_: &mut (), i: usize| {
                // (no chunk here has helpers, so each is open until it ends: one at a time)
                let nested = searching.swap(true, Ordering::SeqCst);
                assert!(!nested, "chunk {i} started inside another");
                if i == 0 {
                    assert!(units.claims_open(), "spawned, and no thread to start it");
                    let ran = rayon::yield_now();
                    assert!(matches!(ran, Some(rayon::Yield::Executed)));
                    assert!(!units.claims_open(), "it started here");
                } else if i == 1 {
                    assert!(units.claims_open(), "the role is handed out again");
                    release.store(true, Ordering::SeqCst);
                }
                searching.store(false, Ordering::SeqCst);
                i
            };
            let merge = |merged: &mut Vec<usize>, _: usize, i: usize| {
                merged.push(i);
                true
            };
            pool(2).install(|| {
                let held = Arc::new(AtomicBool::new(false));
                let (holds, until) = (Arc::clone(&held), Arc::clone(&release));
                rayon::spawn(move || {
                    holds.store(true, Ordering::SeqCst);
                    set_in_time(&until);
                });
                assert!(set_in_time(&held));
                x_claim_chunks(
                    &units,
                    &[1, 2, 3, 4],
                    2,
                    &|| (),
                    &search,
                    Vec::new(),
                    &merge,
                )
            })
        });
        assert_eq!(merged, (vec![0, 1, 2, 3], true));
    }

    // Stage D2c: searches that never make a chunk's helpers (a chunk without a seed stage) leave
    // their claims' offers to the claimants, which close them: the claims end, in chunk order.
    // Catches a chunk left open, after which no thread claims.
    #[test]
    fn chunks_without_helpers_are_claimed_to_the_end() {
        for chunks in [1, 2, 3, 40] {
            let merged = in_time(move || {
                let units = XUnits::new(4);
                let job_ends: Vec<usize> = (1..=chunks).collect();
                let merge = |merged: &mut Vec<usize>, _: usize, i: usize| {
                    merged.push(i);
                    true
                };
                let merged = pool(4).install(|| {
                    x_claim_chunks(
                        &units,
                        &job_ends,
                        4,
                        &|| (),
                        &|_: &mut (), i| i,
                        Vec::new(),
                        &merge,
                    )
                });
                assert_eq!(units.idle().idle(), 4, "no thread and no token counted");
                merged
            });
            assert_eq!(merged, ((0..chunks).collect::<Vec<usize>>(), true));
        }
    }

    // Stage D2d: a subject's claims as a source of items to claim (`XUnits::to_claim`): on while a
    // job is left to claim, off from the last claim on (seen from the last chunk's search), and off
    // when the claims are over. One claimant (`threads` = 1), so each chunk is searched before the
    // next claim. Catches a source that stays on to the last merge, which keeps the look-ahead
    // helpers off while nothing is left to claim, and one that never goes on.
    #[test]
    fn claims_are_a_source_until_the_last_claim() {
        let (merged, seen) = in_time(|| {
            let units = XUnits::new(2);
            assert!(!units.to_claim());
            let search = |_: &mut (), _: usize| units.to_claim();
            let merge = |merged: &mut Vec<bool>, _: usize, seen: bool| {
                merged.push(seen);
                true
            };
            let merged = pool(2)
                .install(|| x_claim_chunks(&units, &[1, 2, 3], 1, &|| (), &search, vec![], &merge));
            (merged, units.sources.load(Ordering::SeqCst))
        });
        assert_eq!(merged, (vec![true, true, false], true));
        assert_eq!(seen, 0);
    }

    // Stage D2d: claims that stop with jobs left are no source from the stop on: chunk 0's merge is
    // refused, or its search panics, while another claimant searches chunk 1 of 4, whose search
    // ends only once the source is off. Catches a source left on until the claims' end (then this
    // waits in vain and fails), which would keep the look-ahead helpers off for the whole of a
    // long chunk, or one counted off twice (at the stop and at the drop).
    #[test]
    fn stopped_claims_are_no_source() {
        for panics in [false, true] {
            let (ended, sources) = in_time(move || {
                let units = XUnits::new(2);
                let one_started = AtomicBool::new(false);
                let search = |_: &mut (), i: usize| {
                    // (the chunk's scan is closed: a claimant claims the next chunk, not a part of
                    // this one)
                    drop(XHelpers::new(units.idle()));
                    if i == 0 {
                        wait_for(|| one_started.load(Ordering::SeqCst), "chunk 1's claimant");
                        assert!(!panics, "chunk 0 fails");
                    } else {
                        assert!(units.to_claim(), "chunks 2 and 3 are left");
                        one_started.store(true, Ordering::SeqCst);
                        wait_for(|| !units.to_claim(), "the source off at the stop");
                    }
                    i
                };
                let merge = |_: &mut (), _: usize, _: usize| false;
                let ended = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                    pool(2).install(|| {
                        x_claim_chunks(&units, &[1, 2, 3, 4], 2, &|| (), &search, (), &merge)
                    })
                }));
                let ended = ended.map_err(|panic| panic.downcast_ref::<&str>().copied());
                (ended, units.sources.load(Ordering::SeqCst))
            });
            let want = if panics {
                Err(Some("chunk 0 fails"))
            } else {
                Ok(((), false))
            };
            assert_eq!(ended, want);
            assert_eq!(sources, 0, "chunk 0 panics: {panics}");
        }
    }
}
