use super::super::tests::query_prelim_hit;
use super::super::{PrelimHit, PrelimHitCollector};
use super::*;
use crate::utils::random_tests::Random;
use std::collections::VecDeque;

fn hit(query: u32, evalue: f64, score: i32) -> PrelimHit {
    PrelimHit {
        prelim_evalue: evalue,
        ..query_prelim_hit(query, score)
    }
}

/// The bars after query 0's only list (hit list size 1) has met a second, worse one.
fn bars_of(evalue: f64, score: i32) -> HitListBars {
    let bars = HitListBars::new(1);
    let mut collector = PrelimHitCollector::new(1, 1, Some(&bars));
    collector.add(0, vec![hit(0, evalue, score)]);
    assert_eq!(bars.0[0].load(Ordering::Relaxed), 0);
    collector.add(1, vec![hit(0, 1e12, 1)]);
    assert_eq!(
        collector.hit_lists[0].as_ref().unwrap().hsplist_array[0].oid,
        0
    );
    bars
}

#[test]
fn a_bar_rejects_only_what_is_after_the_root_whatever_the_ordinal_id() {
    let bars = bars_of(1e-20, 50);
    assert!(bars.rejects(&hit(0, 2e-20, 60)));
    assert!(!bars.rejects(&hit(0, 1e-20, 40)));
    assert!(!bars.rejects(&hit(0, 1e-21, 40)));
    assert!(!bars.rejects(&hit(1, 1.0, 1)));

    let bars = bars_of(1e-190, 50);
    assert!(bars.rejects(&hit(0, 1e-180, 60)));
    assert!(bars.rejects(&hit(0, 0.0, 49)));
    assert!(!bars.rejects(&hit(0, 1e-185, 50)));

    // Every best e-value from `BEST_EVALUE_START` on is that one.
    let bars = bars_of(1e12, 50);
    assert!(!bars.rejects(&hit(0, 1e15, 60)));
}

#[test]
fn a_subject_goes_only_when_every_hsp_is_rejected() {
    let bars = bars_of(1e-20, 50);
    let scores_left = |mut hits: Vec<PrelimHit>| -> Vec<i32> {
        bars.drop_rejected(&mut hits);
        hits.iter().map(|h| h.prelim_score).collect()
    };
    assert!(scores_left(vec![hit(0, 1e-9, 30), hit(0, 1e-10, 31)]).is_empty());
    assert_eq!(scores_left(vec![hit(0, 1e-9, 30), hit(1, 1.0, 9)]), [30, 9]);
    assert_eq!(
        scores_left(vec![hit(0, 1e-9, 30), hit(0, 1e-30, 70)]),
        [30, 70]
    );
}

// The hit lists of subjects that wait up to 12 hand-overs after their HSPs were dropped equal
// those of the same subjects with every HSP.
#[test]
fn hit_lists_are_the_same_without_the_rejected_lists() {
    const EVALUES: [f64; 9] = [
        0.0,
        1e-200,
        9e-181,
        1e-180,
        1e-90,
        1e-20,
        3.0,
        2147483647.0,
        1e11,
    ];
    let lists = |collector: &PrelimHitCollector<'_>| -> Vec<_> {
        let one = |list: &PrelimHspList| {
            let hsps: Vec<_> = list
                .hsps
                .iter()
                .map(|h| (h.prelim_score, h.prelim_evalue.to_bits()))
                .collect();
            (list.oid, list.best_evalue.to_bits(), hsps)
        };
        let all = |list: &HitList<PrelimHspList>| {
            (
                list.heapified,
                list.hsplist_array.iter().map(one).collect::<Vec<_>>(),
            )
        };
        collector
            .hit_lists
            .iter()
            .map(|list| list.as_ref().map(all))
            .collect()
    };
    let mut random = Random::xorshift(0x2545_f491_4f6c_dd1d);
    let mut dropped = 0;
    for round in 0..300 {
        // Every other round without the e-values that count as 0, so that its bars are e-values.
        let evalues = &EVALUES[3 * (round % 2)..];
        let num_queries = 1 + random.below(6usize);
        let size = 1 + random.below(4usize);
        let bars = HitListBars::new(num_queries);
        let mut all = PrelimHitCollector::new(num_queries, size, None);
        let mut some = PrelimHitCollector::new(num_queries, size, Some(&bars));
        let mut waiting: VecDeque<(usize, Vec<PrelimHit>)> = VecDeque::new();
        for oid in 0..60 {
            let mut hits: Vec<PrelimHit> = (0..random.below(9u32))
                .map(|_| {
                    let evalue = random.pick(evalues);
                    hit(
                        random.below(num_queries) as u32,
                        evalue,
                        1 + random.below(5i32),
                    )
                })
                .collect();
            all.add(oid, hits.clone());
            let found = hits.len();
            bars.drop_rejected(&mut hits);
            dropped += found - hits.len();
            waiting.push_back((oid, hits));
            while waiting.len() > random.below(13usize) {
                let (oid, hits) = waiting.pop_front().unwrap();
                some.add(oid, hits);
            }
        }
        for (oid, hits) in waiting {
            some.add(oid, hits);
        }
        assert_eq!(lists(&all), lists(&some));
    }
    assert!(dropped > 10_000, "{dropped}");
}
