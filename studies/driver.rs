// Fixture only. driver.py includes unchanged LOSAT source and small mock cells.
#[derive(Debug, PartialEq)]
struct Event {
    q: i32,
    s: i32,
    last: i32,
    diff: i32,
    pre: u32,
    post: u32,
    action: u8,
}
fn apply(
    q: i32,
    s: i32,
    last: i32,
    diff: i32,
    c: &mut DiagStruct,
    stride: i32,
    offset: i32,
    n: i32,
) -> Event {
    let pre = c.raw_bits();
    let frame = q / stride * stride;
    let action = if (q.wrapping_sub(diff) as u32) < frame as u32 {
        c.set_last_hit(s + offset);
        0 // rejected by context test
    } else {
        let mix = (q as u32).wrapping_mul(1234567) ^ (s as u32).wrapping_mul(56789);
        match mix % 7 {
            0 => 1, // None
            1 | 2 => {
                c.set_last_hit(s + offset);
                2
            }
            _ => {
                let adv = ((mix >> 4) % 87) as i32;
                let s_last_off = (s + 2 + adv).min(n).min(s + frame + stride - 1 - q);
                c.set_flag(1);
                c.set_last_hit(s_last_off - 2 + offset);
                3
            }
        }
    };
    Event {
        q,
        s,
        last,
        diff,
        pre,
        post: c.raw_bits(),
        action,
    }
}
#[derive(Default, Debug)]
struct Count {
    cases: usize,
    hits: usize,
    packed: usize,
    candidates: usize,
    context: usize,
    cross32: usize,
    unchanged: usize,
    no_right: usize,
    right: usize,
    live: usize,
}
fn case(
    seq: &[u8],
    nq: usize,
    len: usize,
    offset: i32,
    tab: &BlastAaLookupTable<Vec<Hit>>,
    count: &mut Count,
    work: &mut Work,
) {
    let stride = len + 1;
    let groups = nq.div_ceil(32);
    let len_ring = (nq * stride + 40).next_power_of_two();
    let mask = (len_ring - 1) as i32;
    let mut mem = vec![DiagStruct::default(); len_ring];
    let mut ring = DiagRing {
        entries: &mut mem,
        mask,
    };
    let mut log = Vec::new();
    let mut starts = vec![0];
    let mut hits = Vec::new();
    for key in 0..32768 {
        let mut decoded = Vec::new();
        fold(tab, key, stride, |p| {
            hits.push(p);
            for j in 0..32 {
                if p.bits & (1 << j) != 0 {
                    decoded.push(p.base as i32 + j * stride as i32)
                }
            }
        });
        assert!(decoded
            .iter()
            .copied()
            .eq(tab.backbone[key].iter().map(|h| h.q())));
        starts.push(hits.len() as u32);
    }
    for (s, w) in seq.windows(3).enumerate() {
        let key = word(w);
        count.packed += (starts[key + 1] - starts[key]) as usize;
        for &Hit(q) in &tab.backbone[key] {
            count.hits += 1;
            let s = s as i32;
            let (c, _) = ring.two_hit_entry(q, s);
            if let Some((last, diff)) = x_test_hit(c, s, offset, 40, 3) {
                let ev = apply(q, s, last, diff, c, stride as i32, offset, seq.len() as i32);
                match ev.action {
                    0 => {
                        count.context += 1;
                        if q / (stride as i32 * 32) != (q - diff) / (stride as i32 * 32) {
                            count.cross32 += 1
                        }
                    }
                    1 => count.unchanged += 1,
                    2 => count.no_right += 1,
                    _ => count.right += 1,
                }
                log.push(ev);
            }
        }
    }
    let mut plan = Plan {
        table: Table {
            starts,
            hits,
            stride,
            groups,
        },
        stats: false,
        v1: true,
        counts: Default::default(),
    };
    let end = seq.len() as i32 - 3;
    let hi = (nq * stride) as i32;
    for v1 in [true, false] {
        plan.v1 = v1;
        let mut pos = 0;
        plan.scan(work, seq, offset, |q, s, last, diff, c| {
            let ev = apply(q, s, last, diff, c, stride as i32, offset, seq.len() as i32);
            assert_eq!(
                Some(&ev),
                log.get(pos),
                "candidate {pos} v1={v1} n={nq} stride={stride}"
            );
            pos += 1;
        });
        assert_eq!(pos, log.len());
        // Reconstruct unexpired cells in the reachable portion of the ring.
        let mut got = vec![None; len_ring];
        for (d, &k) in work.epochs.iter().enumerate() {
            if k < 0 {
                continue;
            }
            for gr in 0..groups {
                let mut seen = 0u32;
                for p in &work.slots[d * groups + gr] {
                    assert_eq!(seen & p.bits, 0);
                    seen |= p.bits;
                    if end + offset - p.state.last_hit() >= 40 {
                        continue;
                    }
                    let mut bits = p.bits;
                    while bits != 0 {
                        let j = (gr * 32 + bits.trailing_zeros() as usize) as i32;
                        bits &= bits - 1;
                        let diag = (j - k) * stride as i32 + d as i32;
                        if diag + end >= 0 && diag + end < hi {
                            let idx = (diag & mask) as usize;
                            assert!(got[idx].replace(p.state.raw_bits()).is_none());
                        }
                    }
                }
            }
        }
        for q in 0..hi {
            let idx = ((q - end) & mask) as usize;
            let refcell = mem[idx];
            let expected = (end + offset - refcell.last_hit() < 40).then_some(refcell.raw_bits());
            if expected.is_some() && !v1 {
                count.live += 1
            }
            assert_eq!(
                got[idx], expected,
                "final q={q} s={end} v1={v1} nq={nq} stride={stride}"
            );
        }
    }
    count.cases += 1;
    count.candidates += log.len();
}
fn next(state: &mut u32) -> usize {
    *state ^= *state << 13;
    *state ^= *state >> 17;
    *state ^= *state << 5;
    *state as usize
}
pub fn check() {
    let mut count = Count::default();
    let mut work = Work::default();
    let mut rand = 0x18292026;
    let mut tab = BlastAaLookupTable {
        backbone: vec![Vec::new(); 32768],
        overflow: (),
    };
    for starts in [&[0usize, 2][..], &[0, 3], &[0, 39], &[0, 40], &[0, 2, 40]] {
        let seq = (1..=45).map(|i| (i % 27 + 1) as u8).collect::<Vec<_>>();
        let mut seq = seq;
        seq[26..].reverse();
        assert_eq!(
            seq.windows(3)
                .map(word)
                .collect::<std::collections::HashSet<_>>()
                .len(),
            43
        );
        for &s in starts {
            tab.backbone[word(&seq[s..])] = (0..65).map(|j| Hit((j * 65 + s) as i32)).collect();
        }
        let before = count.candidates;
        case(&seq, 65, 64, 40, &tab, &mut count, &mut work);
        println!("starts={starts:?} candidates={}", count.candidates - before);
        assert_eq!(
            count.candidates - before,
            if starts == [0, 3] || starts == [0, 39] {
                65
            } else {
                0
            }
        );
        tab.backbone.iter_mut().for_each(Vec::clear);
    }
    for nq in [2, 31, 32, 33, 63, 64, 65, 128] {
        for len in [10, 30, 64, 100, 300] {
            for rep in 0..5 {
                let seq = (0..(len * 2 + 120))
                    .map(|_| 1 + (next(&mut rand) % 3) as u8)
                    .collect::<Vec<_>>();
                for u in 0..len - 2 {
                    for _ in 0..2 {
                        let k = word(&[
                            1 + (next(&mut rand) % 3) as u8,
                            1 + (next(&mut rand) % 3) as u8,
                            1 + (next(&mut rand) % 3) as u8,
                        ]);
                        for j in 0..nq {
                            if rep % 2 == 0 || next(&mut rand) % 5 != 1 {
                                tab.backbone[k].push(Hit((j * (len + 1) + u) as i32));
                            }
                        }
                    }
                }
                if rep == 3 {
                    for cell in &mut tab.backbone {
                        cell.reverse()
                    }
                }
                let offset = [40, 500, 58311, 536870900, 120000000][rep];
                case(&seq, nq, len, offset, &tab, &mut count, &mut work);
                tab.backbone.iter_mut().for_each(Vec::clear);
            }
        }
    }
    println!("v1 and v2 matched x_test_hit in raw lookup order, including callback state and live ring cells. Counts below refer to the reference, once per case.\n{count:?}");
}
