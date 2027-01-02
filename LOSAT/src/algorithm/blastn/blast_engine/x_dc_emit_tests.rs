//! Tests of the block scan of LOSAT_X_DCEMITHOIST (`x_dc_emit.rs`): the seeds and the stops of
//! `emit::scan_table` against those of `scan_strip_disc_ref`, the scan of `LOSAT_X_DCEMITHOIST=0`,
//! which calls `seed_of_pair` for every pair.

use super::*;
use std::collections::BTreeSet;

/// A query and the masks of its plus strand.
type Query = (Vec<u8>, Vec<(usize, usize)>);

/// The case of several queries, both strands of each a context (the minus strand with the masks
/// mirrored), and a subject. Only what the scans read: no query buffer (a discontiguous word has no
/// word extension).
fn case_of_queries(queries: &[Query], subject: &[u8]) -> Case {
    let (mut contexts, mut ctx_seqs) = (Vec::new(), Vec::new());
    let (mut offsets, mut all_masks) = (Vec::new(), Vec::new());
    let mut at = 0usize;
    for (query_idx, (query, masks)) in queries.iter().enumerate() {
        let len = query.len();
        let mirrored = masks.iter().rev().map(|&(s, e)| (len - e, len - s));
        let strands = [
            (1, query.clone(), masks.clone()),
            (-1, reverse_complement(query), mirrored.collect()),
        ];
        for (frame, letters, masks) in strands {
            let masks: Vec<MaskedInterval> = masks
                .iter()
                .map(|&(start, end)| MaskedInterval { start, end })
                .collect();
            contexts.push(QueryContext {
                query_idx: query_idx as u32,
                frame,
                query_offset: at as i32,
                len,
                masks: masks.clone(),
            });
            ctx_seqs.push(encode_iupac_to_blastna(&letters));
            offsets.push(at as i32);
            all_masks.push(masks);
            at += len + 1;
        }
    }
    let index = QueryContextIndex::new(&contexts, false);
    Case {
        contexts,
        index,
        ctx_seqs,
        offsets,
        masks: all_masks,
        concat: vec![0; at - 1],
        concat_sentinels: Vec::new(),
        packed: encode_subject_ncbi2na_packed(subject),
        s_len: subject.len(),
        seq_ranges: vec![(0, subject.len() as i32)],
        masked: false,
        score_matrix: *build_blastna_matrix(2, -3),
        nucl_score_table: build_nucl_score_table(2, -3),
    }
}

/// Queries for a template of `t` letters: one of `long` letters with a repeat (long chains) and
/// masks, one exactly as long as the template, one a letter shorter (no word), one whose masks leave
/// exactly the template's length at both its ends, and one of 600 letters.
fn queries_for(rng: &mut Lcg, t: usize, long: usize) -> Vec<Query> {
    let mut first = random_dna(rng, long);
    let motif = random_dna(rng, 40);
    for k in 0..20 {
        first[k * 97..k * 97 + 40].copy_from_slice(&motif);
    }
    vec![
        (
            first,
            vec![(100, 180), (1000, 1013), (long - 300, long - 270)],
        ),
        (random_dna(rng, t), Vec::new()),
        (random_dna(rng, t - 1), Vec::new()),
        (random_dna(rng, 2 * t + 30), vec![(t, t + 30)]),
        (random_dna(rng, 600), vec![(0, 25), (580, 600)]),
    ]
}

/// A subject of about `len` letters: pieces of the queries on both strands with 6 % of their letters
/// replaced (every second piece from the first query's repeat), whole copies of the short queries,
/// and random letters.
fn subject_for(rng: &mut Lcg, queries: &[Query], len: usize) -> Vec<u8> {
    let mut subject = Vec::new();
    while subject.len() < len {
        for (query, _) in &queries[1..4] {
            subject.extend_from_slice(query);
            subject.extend(reverse_complement(query));
        }
        for pick in 0..4 {
            let query = &queries[if pick == 3 { 4 } else { 0 }].0;
            let piece = 40 + rng.below(400) as usize;
            let starts = if pick % 2 == 0 { 1900 } else { query.len() };
            let at = rng.below((starts.min(query.len()) - piece) as u64) as usize;
            let mut letters = query[at..at + piece].to_vec();
            if rng.below(2) == 0 {
                letters = reverse_complement(&letters);
            }
            for b in &mut letters {
                if rng.below(100) < 6 {
                    *b = b"ACGT"[rng.below(4) as usize];
                }
            }
            subject.extend(letters);
        }
        let random = rng.below(300) as usize;
        subject.extend(random_dna(rng, random));
    }
    subject
}

/// A word of a strip whose presence bit is set: its place, whether it is the second template's, and
/// its cell.
type Word = (usize, bool, u32);

/// The words of the strip `job` whose presence bit is set, in the scan's order.
fn words_of(x: &Inputs<'_>, disc: &DiscTemplates, job: &StripJob) -> Vec<Word> {
    let pv = x.two_stage.x_pv_view();
    let mut words = Vec::new();
    disc_word_scan_subject_until(
        choose_disc_scan_subject(disc.template_type, disc.two_templates),
        x.search_seq_packed,
        disc.template_type,
        disc.second_template_type,
        disc.template_length as i32,
        [job.start as i32, job.end as i32],
        &mut |s, cell, cell2| {
            for (second, cell) in [(false, Some(cell)), (true, cell2)] {
                if let Some(cell) = cell.filter(|&cell| pv.has_hits(u64::from(cell))) {
                    words.push((s as usize, second, cell));
                }
            }
            true
        },
    );
    words
}

/// The group of a word at `s` of a template of `t` letters: the byte with its last letter.
fn group_of(s: usize, t: usize) -> usize {
    (s + t - 1) / 4
}

/// The number of words of each block that `words` make: a block ends with the first group (of
/// templates of `t` letters) that brings it to `emit::BLOCK` words.
fn blocks_of(words: &[Word], t: usize) -> Vec<usize> {
    let (mut blocks, mut n) = (Vec::new(), 0usize);
    for group in words.chunk_by(|a, b| group_of(a.0, t) == group_of(b.0, t)) {
        n += group.len();
        if n >= emit::BLOCK {
            blocks.push(n);
            n = 0;
        }
    }
    blocks.extend((n > 0).then_some(n));
    blocks
}

/// What the cases of a test covered.
#[derive(Default, Debug)]
struct Seen {
    seeds: usize,
    /// The numbers of words with a presence bit of the strips.
    words: BTreeSet<usize>,
    /// The sizes of the blocks.
    blocks: BTreeSet<usize>,
    /// Stops of a piece: past the first pair of a cell, in the second template's chain, past the
    /// first pair of the second's, at the first word of a later block, at a full block's last word.
    inside: usize,
    second: usize,
    inside_second: usize,
    block_first: usize,
    block_last: usize,
    /// Seeds of a query exactly as long as the template.
    whole_query: usize,
    /// The groups of one word with a presence bit: the word's place in the group, and whether it is
    /// the second template's.
    alone: BTreeSet<(usize, bool)>,
    /// The places in their groups of the first and the last word of the strips with a seed that lie
    /// in one group, and of the longer ones.
    in_a_group: BTreeSet<(usize, usize)>,
    ends: BTreeSet<(usize, usize)>,
}

/// Whether `got`, seeds of the block scan, are the reference's: the same pairs in the same order,
/// with the context left to `seed_context`, which gives the reference's.
fn assert_same_seeds(x: &Inputs<'_>, got: &[Seed], want: &[Seed], at: &str) {
    assert_eq!(got.len(), want.len(), "{at}: the number of seeds");
    for (k, (g, w)) in got.iter().zip(want).enumerate() {
        let context = seed_context(x, g) as u32;
        assert_eq!(
            (g.context, Seed { context, ..*g }),
            (0, *w),
            "{at}: seed {k}"
        );
    }
}

/// The block scan of the strip `job` against the reference's: whole into a list (`Vec`'s
/// `x_push_all`) and into a sink with `push` alone, then, with `limits`, in pieces of each of those
/// numbers of seeds and of the first block's seeds and one less (so that a stop falls at the block's
/// edge; LOSAT_X_SEEDPIECE's cut): each piece's seeds and its stop.
fn check_strip(x: &Inputs<'_>, job: &StripJob, limits: &[usize], seen: &mut Seen, at: &str) {
    let disc = x.two_stage.disc().expect("a discontiguous table");
    let from = Resume::at(job.start);
    let mut want: Vec<Seed> = Vec::new();
    let stop = scan_strip_disc_ref::<_, false>(x, disc, job, from, &mut want);
    assert_eq!(stop, None, "{at}");
    let mut got: Vec<Seed> = Vec::new();
    let stop = emit::scan_table::<_, false>(x, disc, job, from, &mut got);
    assert_eq!(stop, None, "{at}");
    assert_same_seeds(x, &got, &want, at);
    let mut pushed = Capped {
        seeds: Vec::new(),
        limit: usize::MAX,
    };
    emit::scan_table::<_, false>(x, disc, job, from, &mut pushed);
    assert_eq!(pushed.seeds, got, "{at}: through push");
    let words = words_of(x, disc, job);
    let t = disc.template_length;
    seen.seeds += got.len();
    for group in words.chunk_by(|a, b| group_of(a.0, t) == group_of(b.0, t)) {
        if let &[(s, second, _)] = group {
            seen.alone.insert(((s + t - 1) % 4, second));
        }
    }
    if !want.is_empty() {
        let ends = ((job.start + t - 1) % 4, (job.end + t - 1) % 4);
        if group_of(job.start, t) == group_of(job.end, t) {
            seen.in_a_group.insert(ends);
        } else {
            seen.ends.insert(ends);
        }
    }
    seen.words.insert(words.len());
    seen.blocks.extend(blocks_of(&words, t));
    seen.whole_query += want
        .iter()
        .filter(|s| x.query_contexts[s.context as usize].len == disc.template_length)
        .count();
    let heads = x.two_stage.x_disc_chains(disc).0;
    let mut limits = limits.to_vec();
    if let (false, Some(&first)) = (limits.is_empty(), blocks_of(&words, t).first()) {
        if let Some(next) = words.get(first) {
            let seeds = want.iter().filter(|s| (s.s as usize) < next.0).count();
            limits.extend([seeds.saturating_sub(1), seeds]);
            limits.retain(|&limit| limit > 0);
        }
    }
    for limit in limits {
        let at = format!("{at} pieces of {limit}");
        let want_pieces = pieces_of(limit, job.start, |from, out| {
            scan_strip_disc_ref::<_, true>(x, disc, job, from, out)
        });
        let got_pieces = pieces_of(limit, job.start, |from, out| {
            emit::scan_table::<_, true>(x, disc, job, from, out)
        });
        assert_eq!(got_pieces.len(), want_pieces.len(), "{at}: pieces");
        let mut place = job.start;
        for (k, (g, w)) in got_pieces.iter().zip(&want_pieces).enumerate() {
            assert_same_seeds(x, &g.0, &w.0, &format!("{at}, piece {k}"));
            assert_eq!(g.1, w.1, "{at}: the stop of piece {k}");
            let Some(stop) = g.1 else { break };
            assert_eq!(g.0.len(), limit, "{at}: piece {k} is not full");
            // where the stop fell: in its cell, and among the blocks of the piece's words
            let piece = &words[words.partition_point(|word| word.0 < place)..];
            let nth = piece
                .iter()
                .position(|word| (word.0, word.1) == (stop.s, stop.second))
                .expect("the word of the stop");
            let inside = if disc.x_csr().is_some() {
                stop.skip > 0
            } else {
                heads[usize::from(stop.second)][piece[nth].2 as usize] != stop.node
            };
            seen.inside += usize::from(inside);
            seen.second += usize::from(stop.second);
            seen.inside_second += usize::from(inside && stop.second);
            let mut end = 0usize;
            for block in blocks_of(piece, t) {
                seen.block_first += usize::from(end > 0 && nth == end);
                end += block;
                seen.block_last += usize::from(block >= emit::BLOCK && nth + 1 == end);
            }
            place = stop.s;
        }
        let whole: Vec<Seed> = got_pieces.into_iter().flat_map(|piece| piece.0).collect();
        assert!(whole == got, "{at}: the pieces together");
    }
}

/// Whether the cases had a word with a presence bit alone in its group at each place (of each
/// template), and strips with seeds that start and end at each place of a group, inside one group
/// and over more.
fn assert_groups_seen(seen: &Seen, two: bool) {
    assert_eq!(seen.alone.len(), if two { 8 } else { 4 }, "{seen:?}");
    assert_eq!(seen.in_a_group.len(), 10, "{seen:?}");
    assert_eq!(seen.ends.len(), 16, "{seen:?}");
}

/// `check_strip` on the strips of a subject whole and masked (`plan_strips`), and on strips of the
/// whole subject with chosen numbers of words with a presence bit: none, one, and those around one
/// block and two.
fn check_case(rng: &mut Lcg, c: &Case, lookup: &TwoStageLookup, seen: &mut Seen, at: &str) {
    let t = lookup.word_length();
    let mut masked = Vec::new();
    let mut place = rng.below(30) as usize;
    while place < c.s_len {
        let len = match rng.below(6) {
            0 => 1 + rng.below(20) as usize,
            1 => t,
            _ => 30 + rng.below(2000) as usize,
        };
        let end = (place + len).min(c.s_len);
        masked.push((place as i32, end as i32));
        place = end + 1 + rng.below(120) as usize;
    }
    for (is_masked, ranges) in [(false, &c.seq_ranges), (true, &masked)] {
        let x = Inputs {
            subject_seq_ranges: ranges,
            subject_masked: is_masked,
            ..inputs(c, lookup, 0, 40)
        };
        for strips in [1usize, 5] {
            let jobs = plan_strips(
                ranges,
                c.s_len,
                t,
                t,
                1,
                is_masked,
                strips,
                ScanPoint::START,
            );
            assert!(!jobs.is_empty());
            for job in &jobs {
                let limits: &[usize] = if strips == 5 { &[3, 1000] } else { &[] };
                let at = format!("{at} masked {is_masked} strips {strips} {job:?}");
                check_strip(&x, job, limits, seen, &at);
            }
        }
    }
    let x = inputs(c, lookup, 0, 40);
    let disc = lookup.disc().expect("a discontiguous table");
    let full = plan_strips(&c.seq_ranges, c.s_len, t, t, 1, false, 1, ScanPoint::START)[0];
    let words = words_of(&x, disc, &full);
    let places: Vec<(usize, usize)> = words
        .chunk_by(|a, b| a.0 == b.0)
        .map(|place| (place[0].0, place.len()))
        .collect();
    let mut jobs = vec![StripJob {
        start: full.start + 10,
        end: full.start + 9,
        ..full
    }];
    for want in [1usize, 2, 63, 64, 65, 66, 127, 128, 129, 200] {
        // (two templates: a strip of whole places can miss the number, so other places are tried)
        let job = (0..1000).find_map(|_| {
            let first = rng.below(places.len() as u64) as usize;
            let (mut n, mut last) = (0usize, first);
            while n < want {
                n += places.get(last)?.1;
                last += 1;
            }
            // (it ends anywhere before the next place with a word)
            let next = places.get(last)?.0;
            let end = places[last - 1].0;
            (n == want).then(|| StripJob {
                start: places[first].0,
                end: end + rng.below((next - end) as u64) as usize,
                ..full
            })
        });
        jobs.push(job.unwrap_or_else(|| panic!("{at}: no strip of {want} words")));
    }
    // strips of 1 to 9 places around a word with a presence bit, from each place of a byte, and
    // those of up to 20 groups (`disc_scan_groups` hands over four at once)
    for len in (1..10).chain((11..=80).step_by(3)) {
        for shift in 0..4 {
            let word = places[rng.below(places.len() as u64) as usize].0;
            let start = (word - word % 4 + shift).saturating_sub(rng.below(len as u64) as usize);
            jobs.push(StripJob {
                start,
                end: (start + len - 1).min(full.end),
                ..full
            });
        }
    }
    for job in &jobs {
        let at = format!("{at} {job:?}");
        check_strip(&x, job, &[1, 2, 7, 50, 64, 65, 200], seen, &at);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1406-1418,1428-1444,1456-1469
// The block scan on chains, for every template (word sizes 11 and 12, coding, optimal and both
// templates, lengths 16, 18 and 21), with several queries: masked ranges, a query and an unmasked
// range exactly as long as the template (the pairs whose query offset is the last that the bounds
// test of `seed_of_pair` lets pass; none fails it).
#[test]
fn the_block_scan_gives_the_seeds_and_stops_of_the_scan_of_chains() {
    let mut rng = Lcg(0xE317_0010);
    for two in [false, true] {
        let mut seen = Seen::default();
        for word_size in [11usize, 12] {
            for t in [16usize, 18, 21] {
                let queries = queries_for(&mut rng, t, 3000);
                let subject = subject_for(&mut rng, &queries, 8000);
                let c = case_of_queries(&queries, &subject);
                let word_types: &[DiscWordType] = if two {
                    &[DiscWordType::TwoTemplates]
                } else {
                    &[DiscWordType::Coding, DiscWordType::Optimal]
                };
                for &word_type in word_types {
                    let lookup = build_disc_mb_lookup(
                        &ctx_refs(&c),
                        &c.offsets,
                        word_size,
                        t,
                        word_type,
                        &c.masks,
                        c.concat.len(),
                    );
                    let disc = lookup.disc().expect("a discontiguous table");
                    assert!(disc.x_csr().is_none() && disc.two_templates == two);
                    let at = format!("word {word_size} {word_type:?} {t}");
                    let before = seen.whole_query;
                    check_case(&mut rng, &c, &lookup, &mut seen, &at);
                    assert!(seen.whole_query > before, "{at}: the query of {t} letters");
                }
            }
        }
        for words in [0, 1, 63, 64, 65, 128] {
            assert!(seen.words.contains(&words), "{words} words: {seen:?}");
        }
        // (a block is full at 64 words, and ends with the group, of four words or of eight)
        assert!(seen.blocks.last() <= Some(&(emit::BLOCK + if two { 7 } else { 3 })));
        assert_groups_seen(&seen, two);
        assert!(
            seen.blocks.contains(&emit::BLOCK)
                && seen.blocks.contains(&(emit::BLOCK + 2))
                && seen.seeds > 100_000
                && seen.inside > 1000
                && seen.block_first > 10
                && seen.block_last > 10
                && (seen.second > 1000) == two
                && (seen.inside_second > 100) == two,
            "two {two}: {seen:?}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1406-1418,1456-1469
// The block scan on a CSR (a query long enough for LOSAT_X_DCCSR's size rule: 2 x 530,000 letters
// for 4^11 cells, 2 x 2,110,000 for 4^12), for every template of one word, with the queries of the
// test above.
#[test]
fn the_block_scan_gives_the_seeds_and_stops_of_the_scan_of_a_csr() {
    let mut rng = Lcg(0xE317_0011);
    let mut seen = Seen::default();
    for (word_size, long) in [(11usize, 530_000usize), (12, 2_110_000)] {
        for t in [16usize, 18, 21] {
            let queries = queries_for(&mut rng, t, long);
            let subject = subject_for(&mut rng, &queries, 6000);
            let c = case_of_queries(&queries, &subject);
            for word_type in [DiscWordType::Coding, DiscWordType::Optimal] {
                let lookup = build_disc_mb_lookup(
                    &ctx_refs(&c),
                    &c.offsets,
                    word_size,
                    t,
                    word_type,
                    &c.masks,
                    c.concat.len(),
                );
                let disc = lookup.disc().expect("a discontiguous table");
                if disc.x_csr().is_none() {
                    let switch = std::env::var("LOSAT_X_DCCSR");
                    assert_eq!(switch.as_deref(), Ok("0"), "no CSR table");
                    return;
                }
                let at = format!("CSR word {word_size} {word_type:?} {t}");
                let before = seen.whole_query;
                check_case(&mut rng, &c, &lookup, &mut seen, &at);
                assert!(seen.whole_query > before, "{at}: the query of {t} letters");
            }
        }
    }
    for words in [0, 1, 63, 64, 65, 128] {
        assert!(seen.words.contains(&words), "{words} words: {seen:?}");
    }
    assert_groups_seen(&seen, false);
    assert!(
        seen.blocks.contains(&(emit::BLOCK + 2))
            && seen.blocks.last() <= Some(&(emit::BLOCK + 3))
            && seen.seeds > 100_000
            && seen.inside > 1000
            && seen.block_first > 10
            && seen.block_last > 10,
        "{seen:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1647-1674
// A soft range of a masked subject can end past the subject's letters (`-db_soft_mask`): the scan
// goes on to the range's end, over the bytes that follow the letters in the packed sequence, and
// `seed_of_pair` bounds a pair by the range, not by the subject's length. The query holds the
// subject's end and the letters those bytes read as, so pairs lie there, and the block scan gives
// them as the reference does.
#[test]
fn the_block_scan_goes_to_the_end_of_a_range_past_the_letters() {
    let mut rng = Lcg(0xE317_0012);
    for word_type in [DiscWordType::Coding, DiscWordType::TwoTemplates] {
        for s_len in 1200usize..1204 {
            for past in [1usize, 4, 9] {
                let t = 18;
                let subject = random_dna(&mut rng, s_len);
                let mut packed = encode_subject_ncbi2na_packed(&subject);
                packed.extend((0..4).map(|_| rng.below(256) as u8));
                let read =
                    (s_len - 60..s_len + past).map(|s| (packed[s / 4] >> (6 - 2 * (s % 4))) & 3);
                let mut query = random_dna(&mut rng, 300);
                query.extend(read.map(|b| b"ACGT"[b as usize]));
                query.extend(random_dna(&mut rng, 200));
                let mut c = case_of_queries(&[(query, Vec::new())], &subject);
                c.packed = packed;
                c.seq_ranges = vec![(10, 500), (530, (s_len + past) as i32)];
                c.masked = true;
                let lookup = build_disc_mb_lookup(
                    &ctx_refs(&c),
                    &c.offsets,
                    11,
                    t,
                    word_type,
                    &c.masks,
                    c.concat.len(),
                );
                let x = inputs(&c, &lookup, 0, 40);
                let disc = lookup.disc().expect("a discontiguous table");
                for strips in [1usize, 3] {
                    let jobs = plan_strips(
                        &c.seq_ranges,
                        s_len,
                        t,
                        t,
                        1,
                        true,
                        strips,
                        ScanPoint::START,
                    );
                    let last = jobs.last().expect("strips");
                    assert_eq!((last.end + t, last.s_range), (s_len + past, s_len + past));
                    let mut seeds = Vec::new();
                    for job in &jobs {
                        let at = format!("{word_type:?} {s_len} + {past} {job:?}");
                        check_strip(&x, job, &[1, 3], &mut Seen::default(), &at);
                        emit::scan_table::<_, false>(
                            &x,
                            disc,
                            job,
                            Resume::at(job.start),
                            &mut seeds,
                        );
                    }
                    let beyond = |s: &&Seed| s.s as usize + t > s_len;
                    assert!(
                        seeds.iter().filter(beyond).count() >= past,
                        "{word_type:?} {s_len} + {past}: no pair past the letters"
                    );
                }
            }
        }
    }
}
