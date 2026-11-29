//! Tests of the occupied-pair representation and the isolated-hit equivalence.
//! Complete raw-hit enumeration exists only in this test module, not in the index.

use super::*;
use crate::algorithm::common::diag_entry::{x_test_hit, DiagStruct};

// No NCBI counterpart: finite test budgets, not performance tuning or runtime defaults.
fn limits() -> PairLimits {
    PairLimits {
        max_index_bytes: 16 * 1024 * 1024,
        max_scratch_bytes: 1024 * 1024,
        max_probe_steps: 100_000_000,
    }
}

// NCBI reference (598d8ae6): c++/src/util/tables/sm_blosum62.c:38-92
fn matrix() -> [[i32; 28]; 28] {
    std::array::from_fn(|q| {
        std::array::from_fn(|s| {
            crate::utils::matrix::blosum62_score_ncbistdaa_direct(q as u8, s as u8)
        })
    })
}

// No NCBI counterpart: deterministic test input generator.
fn random(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut value = *state;
    value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:79-87
fn words(sequence: &[u8]) -> Vec<u16> {
    sequence
        .windows(3)
        .map(|w| (u16::from(w[0]) << 10) | (u16::from(w[1]) << 5) | u16::from(w[2]))
        .collect()
}

// No NCBI counterpart: reverse occurrence order inside a source word deliberately
// exercises the supplied lookup-order contract instead of assuming ascending q.
fn ranks(query: &[u16], eligible: &[u8]) -> Vec<u32> {
    let mut positions: Vec<usize> = (0..query.len()).filter(|&q| eligible[q] != 0).collect();
    positions.sort_unstable_by_key(|&q| (query[q], std::cmp::Reverse(q)));
    let mut order = vec![0; query.len()];
    for (rank, q) in positions.into_iter().enumerate() {
        order[q] = rank as u32;
    }
    order
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:492-519
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:580-590
fn neighbour(query: u16, subject: u16, threshold: i32, scores: &[[i32; 28]; 28]) -> bool {
    if threshold == 0 {
        return query == subject;
    }
    if query == subject {
        return true;
    }
    let q = letters(query).expect("test word");
    let s = letters(subject).expect("test word");
    (0..3).map(|i| scores[q[i]][s[i]]).sum::<i32>() >= threshold
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83-114
// Diagnostic test oracle only: this deliberately enumerates all H hits.
fn all_hits(
    query: &[u16],
    qe: &[u8],
    order: &[u32],
    subject: &[u16],
    se: &[u8],
    threshold: i32,
) -> Vec<Endpoint> {
    let scores = matrix();
    let mut hits = Vec::new();
    for (s, &sw) in subject.iter().enumerate() {
        if se[s] == 0 {
            continue;
        }
        let start = hits.len();
        for (q, &qw) in query.iter().enumerate() {
            if qe[q] != 0 && neighbour(qw, sw, threshold, &scores) {
                hits.push(Endpoint {
                    q: q as u32,
                    s: s as u32,
                });
            }
        }
        hits[start..].sort_unstable_by_key(|p| order[p.q as usize]);
    }
    hits
}

// No NCBI counterpart: an independent linear oracle over an already materialized
// test stream. Adjacent events on a ring suffice to mark the complete nonisolated union.
fn retained_mask(events: &[Endpoint], window: u32, ring: usize) -> Vec<bool> {
    let mut previous = vec![usize::MAX; ring];
    let mut keep = vec![false; events.len()];
    for (i, &p) in events.iter().enumerate() {
        let key = p.q.wrapping_sub(p.s) as usize & (ring - 1);
        let prev = previous[key];
        if prev != usize::MAX {
            let distance = p.s - events[prev].s;
            assert_ne!(
                distance, 0,
                "ordinary eligible hit streams have no duplicate ring event"
            );
            if distance < window {
                keep[prev] = true;
                keep[i] = true;
            }
        }
        previous[key] = i;
    }
    keep
}

// No NCBI counterpart: the observable arguments and a deterministic extension stand-in.
// Real NCBI ungapped extension is checked by the independent C and full-engine gates.
#[derive(Debug, Default, Eq, PartialEq)]
struct Trace {
    candidates: Vec<(u32, u32, i32, i32, u32)>,
    extensions: Vec<(u32, u32, i32, bool, i32)>,
    hsps: Vec<(u32, u32, i32, i32)>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:510-607
// The existing scalar diagonal test is reused. The pure callback varies context
// rejection, failed left reach, accepted HSPs, and long extension barriers.
#[allow(clippy::too_many_arguments)]
fn consume(
    p: Endpoint,
    table: &mut [DiagStruct],
    offset: i32,
    window: i32,
    subject_len: i32,
    contexts: &[u32],
    trace: &mut Trace,
) -> u32 {
    let key = p.q.wrapping_sub(p.s) as usize & (table.len() - 1);
    let entry = &mut table[key];
    if let Some((last, distance)) = x_test_hit(entry, p.s as i32, offset, window, 3) {
        let context = *contexts.iter().rev().find(|&&start| start <= p.q).unwrap();
        trace.candidates.push((p.q, p.s, last, distance, context));
        if i64::from(p.q) - i64::from(distance) < i64::from(context) {
            entry.set_last_hit(p.s as i32 + offset);
            return entry.raw_bits();
        }
        let mut seed = (u64::from(p.q) << 32) ^ u64::from(p.s) ^ (last as u64).rotate_left(17);
        let value = random(&mut seed);
        let right = value % 3 != 0;
        let score = ((value >> 8) % 80) as i32 - 12;
        let end =
            (p.s as i32 + 3 + ((value >> 17) % (3 * window as u64 + 1)) as i32).min(subject_len);
        trace.extensions.push((p.q, p.s, score, right, end));
        if score >= 24 {
            trace.hsps.push((p.q, p.s, score, end));
        }
        if right {
            entry.set_flag(1);
            entry.set_last_hit(end - 2 + offset);
        } else {
            entry.set_last_hit(p.s as i32 + offset);
        }
    }
    entry.raw_bits()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:42-65
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
// Compare each retained event's cell after processing and every callback field.
// Untouched stale cells at exit may differ; later subjects must still agree.
fn compare_subjects(
    subjects: &[(usize, Vec<Endpoint>)],
    query_span: usize,
    window: u32,
    contexts: &[u32],
) {
    let ring = (query_span + window as usize).next_power_of_two();
    let mut full = vec![DiagStruct::default(); ring];
    let mut selected = full.clone();
    let mut full_trace = Trace::default();
    let mut selected_trace = Trace::default();
    let mut offset = window as i32;
    for (length, events) in subjects {
        let keep = retained_mask(events, window, ring);
        let mut expected = Vec::new();
        for (&event, &retained) in events.iter().zip(&keep) {
            let bits = consume(
                event,
                &mut full,
                offset,
                window as i32,
                *length as i32,
                contexts,
                &mut full_trace,
            );
            if retained {
                expected.push((event, bits));
            }
        }
        for (event, bits) in expected {
            assert_eq!(
                consume(
                    event,
                    &mut selected,
                    offset,
                    window as i32,
                    *length as i32,
                    contexts,
                    &mut selected_trace
                ),
                bits,
                "retained event {event:?}"
            );
        }
        assert_eq!(full_trace, selected_trace);
        offset += *length as i32 + window as i32;
    }
}

// No NCBI counterpart: exhaustive finite streams test this transformation, not new biology.
#[test]
fn isolation_exhaustive_candidates_and_next_subject() {
    let next: Vec<Endpoint> = (0..13)
        .map(|s| Endpoint {
            q: (s * 7 + 3) % 25,
            s,
        })
        .collect();
    for window in [4, 5, 7] {
        for subset in 0u32..(1 << 12) {
            let events = (0..12)
                .filter(|&s| subset & (1 << s) != 0)
                .map(|s| Endpoint { q: s + 3, s })
                .collect();
            compare_subjects(
                &[(16, events), (16, next.clone())],
                28,
                window,
                &[0, 7, 13, 21],
            );
        }
    }
}

// No NCBI counterpart: true ring aliasing, long barriers and concatenated contexts.
#[test]
fn isolation_random_contexts_barriers_and_aliases() {
    let mut seed = 0x4b23_9532_8272_11f4;
    for window in [4, 7, 40] {
        for _ in 0..40 {
            let mut subjects = Vec::new();
            for length in [211usize, 173, 307] {
                let mut events = Vec::new();
                for s in 0..length - 2 {
                    let first = events.len();
                    for q in 0..29 {
                        if random(&mut seed) & 15 == 0 {
                            events.push(Endpoint { q, s: s as u32 });
                        }
                    }
                    events[first..].reverse();
                }
                subjects.push((length, events));
            }
            compare_subjects(&subjects, 31, window, &[0, 8, 19, 27]);
        }
    }
}

// No NCBI counterpart: overlapping support must be retained even though it cannot extend.
#[test]
fn zero_one_forty_keeps_overlap_support() {
    let events = vec![
        Endpoint { q: 0, s: 0 },
        Endpoint { q: 1, s: 1 },
        Endpoint { q: 40, s: 40 },
    ];
    assert_eq!(retained_mask(&events, 40, 128), vec![true, true, true]);
    let mut table = vec![DiagStruct::default(); 128];
    let mut trace = Trace::default();
    for &event in &events {
        consume(event, &mut table, 40, 40, 43, &[0], &mut trace);
    }
    assert!(trace.candidates.is_empty());
    let mut wrong_table = vec![DiagStruct::default(); 128];
    let mut wrong = Trace::default();
    for &event in &events[1..] {
        consume(event, &mut wrong_table, 40, 40, 43, &[0], &mut wrong);
    }
    assert_eq!(wrong.candidates.len(), 1);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:492-519
// Exact words with low self score and threshold zero are separate contracts.
#[test]
fn exact_selfword_and_threshold_zero_survive_prefix_pruning() {
    let qw = vec![0u16; 7];
    let enabled = vec![1u8; qw.len()];
    let rank: Vec<u32> = (0..qw.len() as u32).collect();
    for threshold in [0, 11, 200_000] {
        let index =
            PairIndex::build(&qw, &enabled, &rank, &matrix(), threshold, 40, limits()).unwrap();
        let mut scratch = PairScratch::new(limits()).unwrap();
        let result = index
            .scan_block(&qw, &enabled, 0, qw.len(), &mut scratch)
            .unwrap();
        let all = all_hits(&qw, &enabled, &rank, &qw, &enabled, threshold);
        let keep = retained_mask(&all, 40, 64);
        let expected: Vec<_> = all
            .iter()
            .zip(keep)
            .filter_map(|(&p, yes)| yes.then_some(p))
            .collect();
        assert_eq!(result, expected);
        assert!(!result.is_empty());
    }
}

// No NCBI counterpart: independently expand all H in tests and compare the endpoint union.
#[test]
fn occupied_pair_join_matches_all_hits_only_in_tests() {
    let mut seed = 0xe32b_5f90_8d0c_1973;
    for alphabet in [3u8, 28] {
        for threshold in [0, 11, 20] {
            for window in [4, 7, 40] {
                for _ in 0..6 {
                    let qseq: Vec<u8> = (0..25)
                        .map(|_| (random(&mut seed) % u64::from(alphabet)) as u8)
                        .collect();
                    let sseq: Vec<u8> = (0..31)
                        .map(|_| (random(&mut seed) % u64::from(alphabet)) as u8)
                        .collect();
                    let query = words(&qseq);
                    let subject = words(&sseq);
                    let qe: Vec<u8> = (0..query.len())
                        .map(|_| u8::from(random(&mut seed) & 7 != 0))
                        .collect();
                    let se: Vec<u8> = (0..subject.len())
                        .map(|_| u8::from(random(&mut seed) & 7 != 0))
                        .collect();
                    let order = ranks(&query, &qe);
                    let index = PairIndex::build(
                        &query,
                        &qe,
                        &order,
                        &matrix(),
                        threshold,
                        window,
                        limits(),
                    )
                    .unwrap();
                    let all = all_hits(&query, &qe, &order, &subject, &se, threshold);
                    let keep = retained_mask(
                        &all,
                        window,
                        (qseq.len() + window as usize).next_power_of_two(),
                    );
                    let expected: Vec<_> = all
                        .iter()
                        .zip(keep)
                        .filter_map(|(&p, yes)| yes.then_some(p))
                        .collect();
                    let mut scratch = PairScratch::new(limits()).unwrap();
                    for size in [1, 2, 5, 17, 257] {
                        let mut actual = Vec::new();
                        for begin in (0..subject.len()).step_by(size) {
                            let end = (begin + size).min(subject.len());
                            actual.extend_from_slice(
                                index
                                    .scan_block(&subject, &se, begin, end, &mut scratch)
                                    .unwrap(),
                            );
                        }
                        assert_eq!(
                            actual, expected,
                            "threshold={threshold}, window={window}, block={size}"
                        );
                    }
                }
            }
        }
    }
}

// No NCBI counterpart: halos retain support on both sides without duplicate replay.
#[test]
fn block_halos_and_original_lookup_order_are_preserved() {
    let query = words(&[1; 15]);
    let subject = words(&[1; 13]);
    let qe = vec![1; query.len()];
    let se = vec![1; subject.len()];
    let order = ranks(&query, &qe);
    let index = PairIndex::build(&query, &qe, &order, &matrix(), 11, 40, limits()).unwrap();
    let mut scratch = PairScratch::new(limits()).unwrap();
    let all = all_hits(&query, &qe, &order, &subject, &se, 11);
    let keep = retained_mask(&all, 40, 64);
    let expected: Vec<_> = all
        .iter()
        .zip(keep)
        .filter_map(|(&p, yes)| yes.then_some(p))
        .collect();
    let mut replay = Vec::new();
    for s in 0..subject.len() {
        replay.extend_from_slice(
            index
                .scan_block(&subject, &se, s, s + 1, &mut scratch)
                .unwrap(),
        );
    }
    assert_eq!(replay, expected);
    assert!(replay
        .windows(2)
        .any(|p| p[0].s == p[1].s && p[0].q > p[1].q));
}

// No NCBI counterpart: budget rejection returns no replayable partial result.
#[test]
fn pair_join_falls_back_before_any_replay() {
    let query = words(&[1; 33]);
    let subject = words(&[1; 21]);
    let qe = vec![1; query.len()];
    let se = vec![1; subject.len()];
    let rank = ranks(&query, &qe);
    let tiny_work = PairLimits {
        max_probe_steps: 3,
        ..limits()
    };
    let index = PairIndex::build(&query, &qe, &rank, &matrix(), 11, 40, tiny_work).unwrap();
    let mut scratch = PairScratch::new(tiny_work).unwrap();
    let mut committed = Vec::new();
    match index.scan_block(&subject, &se, 0, subject.len(), &mut scratch) {
        Ok(events) => committed.extend_from_slice(events),
        Err(reason) => assert_eq!(reason, Fallback::WorkBudget),
    }
    assert!(committed.is_empty());
    assert_eq!(scratch.stats().fallback, Some(Fallback::WorkBudget));
    let tiny_index = PairLimits {
        max_index_bytes: 1,
        ..limits()
    };
    assert!(matches!(
        PairIndex::build(&query, &qe, &rank, &matrix(), 11, 40, tiny_index),
        Err(Fallback::IndexMemory)
    ));
    let mut narrow = PairScratch::new(PairLimits {
        max_scratch_bytes: 512,
        ..limits()
    })
    .unwrap();
    let full_index = PairIndex::build(&query, &qe, &rank, &matrix(), 11, 40, limits()).unwrap();
    assert_eq!(
        full_index
            .scan_block(&subject, &se, 0, subject.len(), &mut narrow)
            .unwrap_err(),
        Fallback::EndpointCapacity
    );
    assert!(narrow.stats().unique_endpoints > 0);
    // The same scratch can be reused after the failed partial attempt.
    assert!(full_index
        .scan_block(&subject, &se, 0, 0, &mut narrow)
        .unwrap()
        .is_empty());
    assert_eq!(narrow.stats().unique_endpoints, 0);
}

// No NCBI counterpart: a caller may mix completed filtered blocks with ordinary
// fallback blocks. Each block commits once, then the unchanged next subject runs.
#[test]
fn mixed_fallback_blocks_preserve_candidates_and_next_subject() {
    let mut seed = 0x53ed_4db3_29cd_a611;
    for _ in 0..12 {
        let qseq: Vec<u8> = (0..29).map(|_| 1 + (random(&mut seed) % 4) as u8).collect();
        let mut sseq: Vec<u8> = (0..79).map(|_| 1 + (random(&mut seed) % 4) as u8).collect();
        sseq[25..54].copy_from_slice(&qseq);
        let query = words(&qseq);
        let subject = words(&sseq);
        let qe = vec![1; query.len()];
        let se = vec![1; subject.len()];
        let order = ranks(&query, &qe);
        let all = all_hits(&query, &qe, &order, &subject, &se, 11);
        let mut index = PairIndex::build(&query, &qe, &order, &matrix(), 11, 40, limits()).unwrap();
        let mut scratch = PairScratch::new(limits()).unwrap();
        let mut mixed = Vec::new();
        let mut fallback_blocks = 0;
        for (block, begin) in (0..subject.len()).step_by(7).enumerate() {
            let end = (begin + 7).min(subject.len());
            index.limits.max_probe_steps = if block % 2 == 0 {
                3
            } else {
                limits().max_probe_steps
            };
            match index.scan_block(&subject, &se, begin, end, &mut scratch) {
                Ok(events) => mixed.extend_from_slice(events),
                Err(Fallback::WorkBudget) => {
                    fallback_blocks += 1;
                    mixed.extend(
                        all.iter()
                            .copied()
                            .filter(|p| begin <= p.s as usize && (p.s as usize) < end),
                    );
                }
                Err(reason) => panic!("unexpected fallback {reason:?}"),
            }
        }
        assert!(fallback_blocks > 0);
        let ring = (qseq.len() + 40).next_power_of_two();
        let mut full = vec![DiagStruct::default(); ring];
        let mut filtered = full.clone();
        let mut full_trace = Trace::default();
        let mut filtered_trace = Trace::default();
        let mut expected = Vec::new();
        for &event in &all {
            expected.push(consume(
                event,
                &mut full,
                40,
                40,
                sseq.len() as i32,
                &[0, 9, 19],
                &mut full_trace,
            ));
        }
        let mut at = 0;
        for event in mixed {
            while all[at] != event {
                at += 1;
            }
            assert_eq!(
                consume(
                    event,
                    &mut filtered,
                    40,
                    40,
                    sseq.len() as i32,
                    &[0, 9, 19],
                    &mut filtered_trace
                ),
                expected[at]
            );
            at += 1;
        }
        assert_eq!(full_trace, filtered_trace);
        let next_offset = 40 + sseq.len() as i32 + 40;
        for &event in &all {
            assert_eq!(
                consume(
                    event,
                    &mut full,
                    next_offset,
                    40,
                    sseq.len() as i32,
                    &[0, 9, 19],
                    &mut full_trace
                ),
                consume(
                    event,
                    &mut filtered,
                    next_offset,
                    40,
                    sseq.len() as i32,
                    &[0, 9, 19],
                    &mut filtered_trace
                )
            );
        }
        assert_eq!(full_trace, filtered_trace);
    }
}

// No NCBI counterpart: both integer-width boundaries are exercised without a huge index.
#[test]
fn compact_offset_width_and_payload_accounting() {
    for n in [65_536usize, 65_537] {
        let query = vec![1057u16; n];
        let mut enabled = vec![0; n];
        enabled[n - 2] = 1;
        enabled[n - 1] = 1;
        let rank: Vec<u32> = (0..n as u32).collect();
        let index = PairIndex::build(&query, &enabled, &rank, &matrix(), 11, 4, limits()).unwrap();
        let stats = index.stats();
        assert_eq!(stats.query_pairs, 1);
        assert_eq!(stats.permutation_bytes, if n == 65_536 { 2 } else { 4 });
        assert!(stats.index_payload_bytes <= limits().max_index_bytes);
        assert!(stats.construction_temp_bytes <= limits().max_scratch_bytes);
        assert_eq!(index.window(), 4);
        assert_eq!(index.query_span(), n);
        let mut scratch = PairScratch::new(limits()).unwrap();
        let result = index
            .scan_block(&[1057, 1057], &[1, 1], 0, 2, &mut scratch)
            .unwrap();
        assert_eq!(
            result,
            &[
                Endpoint {
                    q: (n - 2) as u32,
                    s: 0
                },
                Endpoint {
                    q: (n - 1) as u32,
                    s: 1
                }
            ]
        );
        assert_eq!(
            scratch.stats().scratch_payload_bytes,
            scratch.payload_bytes()
        );
    }
}

// No NCBI counterpart: malformed adapters select the reference path rather than guessing.
#[test]
fn invalid_domains_are_rejected() {
    let scores = matrix();
    assert!(matches!(
        PairIndex::build(&[1057], &[1], &[0], &scores, 11, 0, limits()),
        Err(Fallback::InvalidInput)
    ));
    assert!(matches!(
        PairIndex::build(&[INVALID_WORD], &[1], &[0], &scores, 11, 40, limits()),
        Err(Fallback::InvalidInput)
    ));
    assert!(matches!(
        PairIndex::build(&[1057, 1057], &[1, 1], &[0, 0], &scores, 11, 40, limits()),
        Err(Fallback::InvalidInput)
    ));
    let index = PairIndex::build(&[1057], &[1], &[0], &scores, 11, 40, limits()).unwrap();
    let mut scratch = PairScratch::new(limits()).unwrap();
    assert_eq!(
        index
            .scan_block(&[1057], &[], 0, 1, &mut scratch)
            .unwrap_err(),
        Fallback::InvalidInput
    );
}
