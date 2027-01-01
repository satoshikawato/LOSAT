use super::*;

/// A preliminary HSP of the box and the seed given, the other fields 0.
fn prelim(q: (i32, i32), s: (usize, usize), seed: (i32, usize)) -> PrelimHit {
    PrelimHit {
        context_idx: 0,
        query_idx: 0,
        query_frame: 1,
        query_context_offset: 0,
        prelim_qs: q.0,
        prelim_qe: q.1,
        prelim_ss: s.0,
        prelim_se: s.1,
        prelim_score: 0,
        seed_qs: seed.0,
        seed_ss: seed.1,
        prelim_evalue: 0.0,
    }
}

/// The span from `adjust_subject_range` itself, called for the seed and both ends of the HSP.
fn span_of_the_kept_ranges(hit: &PrelimHit, query_len: i32, length: usize) -> (usize, usize) {
    let bound = length as i64;
    let (mut from, mut to) = (hit.prelim_ss as i64, hit.prelim_se as i64);
    let mut points = vec![
        (hit.prelim_ss, hit.prelim_qs),
        (hit.prelim_se, hit.prelim_qe),
    ];
    if (hit.seed_ss, hit.seed_qs) != (0, 0) {
        points.push((hit.seed_ss, hit.seed_qs));
        (from, to) = (
            from.min(hit.seed_ss as i64 - 12),
            to.max(hit.seed_ss as i64 + 13),
        );
    }
    for (s, q) in points {
        let (mut s_adjusted, mut kept) = (s as i32, length as i32);
        let shift = adjust_subject_range(&mut s_adjusted, &mut kept, q, query_len);
        for place in [
            s as i64,
            i64::from(shift),
            i64::from(shift) + i64::from(kept),
        ] {
            (from, to) = (from.min(place), to.max(place));
        }
    }
    (from.clamp(0, bound) as usize, to.clamp(0, bound) as usize)
}

// No NCBI counterpart (EXPERIMENT LOSAT_X_BNTBRANGE): `x_trace_read_span` holds the preliminary
// HSP, the letters around its seed, and for every start that `prepare_traceback` can give the
// start and the range that `adjust_subject_range` keeps for it (the aligners read between them),
// for random HSPs, among them HSPs outside their context. A subject below 90,000 letters is read
// whole.
#[test]
fn the_read_span_holds_the_range_of_every_start_of_the_traceback() {
    let mut seed = 0x9E37_79B9_7F4A_7C15u64;
    let mut next = |bound: usize| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % bound as u64) as usize
    };
    let lengths = [1_000usize, 89_999, 90_000, 5_000_000, 250_000_000];
    let mut narrower = 0;
    for case in 0..20_000 {
        let length = lengths[case % lengths.len()];
        let query_len = 1 + next(20_000);
        let mut query_place = || next(query_len + 10_001) as i32 - 5_000;
        let (a, b) = (query_place(), query_place());
        let q = (a.min(b), a.max(b));
        let ss = next(length - 1);
        let se = ss + 1 + next((length - 1 - ss).min(30_000));
        let seeded = next(4) != 0;
        let start = if seeded {
            // Near the box: up to 200 letters before or after it, never the seed (0, 0).
            let s = (ss + next(se - ss + 400)).saturating_sub(200);
            let on_query = q.0 + next((q.1 - q.0) as usize + 401) as i32 - 200;
            (on_query, s.clamp(1, length - 1))
        } else {
            (0, 0)
        };
        let hit = prelim(q, (ss, se), start);
        let query_len = query_len as i32;
        let (from, to) = x_trace_read_span(&hit, query_len, length);
        assert!(from <= to && to <= length, "case {case}");
        let kept = span_of_the_kept_ranges(&hit, query_len, length);
        assert_eq!(
            (from, to),
            kept,
            "case {case}: length {length}, query {query_len}"
        );
        if length < 90_000 {
            assert_eq!((from, to), (0, length), "case {case}");
        } else if (from, to) != (0, length) {
            narrower += 1;
        }
        let holds = |place: i64, what: &str| {
            let place = place.clamp(0, length as i64) as usize;
            assert!(
                (from..=to).contains(&place),
                "case {case}: {what} {place} outside {from}..{to} of {length}, query {query_len}, \
                 HSP {q:?} {ss}..{se}, seed {start:?}"
            );
        };
        holds(ss as i64, "the HSP's start");
        holds(se as i64, "the HSP's end");
        // The starts: a diagonal (a subject and a query place on it) and the subject places on it.
        let starts = if seeded {
            holds(start.1 as i64 - 12, "before the seed");
            holds(start.1 as i64 + 13, "after the seed");
            let s = start.1 as i64;
            vec![((s, start.0), s - 11..=s + 12)]
        } else {
            let span = ss as i64..=se as i64 - 1;
            vec![((ss as i64, q.0), span.clone()), ((se as i64, q.1), span)]
        };
        for ((on_s, on_q), places) in starts {
            // Every start of a seed's 24, some hundred of a long HSP with both of its ends.
            let step = ((places.end() - places.start()) / 100).max(1) as usize;
            let last = *places.end();
            for s in places.step_by(step).chain([last]) {
                if !(0..length as i64).contains(&s) {
                    continue;
                }
                let mut s_adjusted = s as i32;
                let mut kept = length as i32;
                let on_query = (i64::from(on_q) + s - on_s) as i32;
                let shift = adjust_subject_range(&mut s_adjusted, &mut kept, on_query, query_len);
                holds(s, "a start");
                holds(i64::from(shift), "the range's start");
                holds(i64::from(shift) + i64::from(kept), "the range's end");
            }
        }
    }
    assert!(narrower > 5_000, "{narrower} spans below the whole subject");
}

// No NCBI counterpart: where NCBI's `Int4` offsets do not hold the subject's length, or the end of
// a start's range, the read span is the whole subject.
#[test]
fn the_read_span_is_the_whole_subject_past_the_offsets_of_ncbi() {
    let last = i32::MAX as usize;
    let hit = prelim((0, 100), (last - 200, last - 100), (0, 0));
    assert_eq!(x_trace_read_span(&hit, 100, last), (0, last));
    #[cfg(target_pointer_width = "64")]
    {
        let hit = prelim((0, 100), (1_000_000, 1_000_100), (0, 0));
        assert_eq!(x_trace_read_span(&hit, 100, last + 1), (0, last + 1));
        assert_eq!(x_trace_read_span(&hit, 100, last), (997_000, 1_003_100));
    }
}
