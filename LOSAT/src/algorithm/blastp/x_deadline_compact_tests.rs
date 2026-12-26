// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-606
use super::{cell, update, DiagStruct, Ring, XHit, END, FLAG, W, WORD};
use crate::algorithm::common::diag_entry::x_test_hit;

fn supported() -> bool {
    std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("popcnt")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:87-173
#[test]
fn x_deadline_compact_rebase_only_between_subjects() {
    let mut ring = Ring::default();
    assert_eq!(ring.begin(127, 3), 0);
    ring.words[1] = FLAG | 3;
    ring.words[2] = 40;
    assert_eq!(ring.begin(127, 32_684), 43);
    assert_eq!(ring.next, END);
    assert_eq!(ring.words[1], FLAG | 3);
    assert_eq!(ring.words[2], 40);
    assert_eq!(ring.begin(127, 3), 0);
    assert!(ring.words.iter().all(|&x| x == 0));
    ring.words[1] = FLAG | 3;
    assert_eq!(ring.begin(63, 3), 0);
    assert_eq!(ring.words.len(), 64);
    assert!(ring.words.iter().all(|&x| x == 0));
    assert_eq!(ring.begin(127, 32_727), 0);
    assert_eq!(ring.next, END);
    assert_eq!(ring.begin(127, 32_727), 0);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
#[test]
#[should_panic]
fn x_deadline_compact_reject_overlong() {
    Ring::default().begin(127, 32_728);
}

fn decode(word: u16, base: i32, offset: i32) -> DiagStruct {
    let mut e = DiagStruct::default();
    e.set_flag((word >> 15) as u32);
    let correction = if e.flag() == 0 { W } else { 0 };
    e.set_last_hit(offset + i32::from(word & !FLAG) - base - correction);
    e
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552
#[test]
fn x_deadline_compact_lane_masks_and_edges() {
    if !supported() {
        return;
    }
    for h in [0, 40, 399, END - W - WORD] {
        for bits in 0u32..256 {
            let mut words: [u16; 8] = std::array::from_fn(|i| {
                if bits & (1 << i) != 0 {
                    (h + if i % 2 == 0 { 1 } else { W - WORD }) as u16
                } else {
                    match i {
                        0 => 0,
                        1 => h as u16,
                        2 => (h + W - WORD + 1) as u16,
                        3 => (h + W) as u16,
                        4 => FLAG | h.saturating_sub(1).max(0) as u16,
                        5 => FLAG | h as u16,
                        6 => FLAG | (h + 1) as u16,
                        _ => FLAG | END as u16,
                    }
                }
            });
            let mut reference = words.map(|v| decode(v, 0, 100));
            let mut scalar = 0u32;
            for (i, e) in reference.iter_mut().enumerate() {
                if x_test_hit(e, h, 100, W, WORD).is_some() {
                    scalar |= 1 << i;
                }
            }
            assert_eq!(scalar, bits);
            // SAFETY: CPU checked above, h+W fits and all indices are valid.
            let actual = unsafe { update(&mut words, [0, 1, 2, 3, 4, 5, 6, 7], h) };
            assert_eq!(actual, scalar, "h={h} mask={bits}");
            assert_eq!(words.map(|v| decode(v, 0, 100)), reference);
        }
    }
}

type Call = (i32, i32, i32, i32, u32, u32);

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:566-606
fn callback(
    offset: i32, q: i32, s: i32, last: i32, diff: i32, e: &mut DiagStruct, log: &mut Vec<Call>,
) {
    let before = e.raw_bits();
    match q % 5 {
        0 => {}
        1 | 2 => e.set_last_hit(offset + s),
        _ => {
            e.set_flag(1);
            e.set_last_hit(offset + s + 5);
        }
    }
    log.push((q, s, last, diff, before, e.raw_bits()));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-606
#[allow(clippy::too_many_arguments)]
fn compare<H: XHit>(
    hits: &[H], s: i32, offset: i32, base: i32, ring: &mut Ring,
    scalar: &mut [DiagStruct; 128], touched: &mut [bool; 128], buffer: &mut Vec<i32>,
) -> usize {
    let mut expected = Vec::new();
    for &hit in hits {
        let q = hit.q();
        let coord = ((q - s) & 127) as usize;
        touched[coord] = true;
        let entry = &mut scalar[coord];
        if let Some((last, diff)) = x_test_hit(entry, s, offset, W, WORD) {
            callback(offset, q, s, last, diff, entry, &mut expected);
        }
    }
    let mut actual = Vec::new();
    // SAFETY: CPU checked in the test, distinct coordinates, padded u16 tail.
    let n = unsafe {
        cell(hits, s, &mut ring.words, 127, base, offset,
            &mut |q, pos, last, diff, entry: &mut DiagStruct| {
                callback(offset, q, pos, last, diff, entry, &mut actual)
            }, buffer)
    };
    assert_eq!(n as usize, expected.len(), "base={base} s={s}");
    assert_eq!(actual, expected, "base={base} s={s}");
    for i in 0..128 {
        if touched[i] {
            assert_eq!(
                decode(ring.words[i], base, offset), scalar[i],
                "offset={offset} base={base} s={s} diagonal={i}"
            );
        } else {
            assert!(i32::from(ring.words[i] & !FLAG) <= base);
        }
    }
    actual.len()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-606
#[test]
fn x_deadline_compact_stream() {
    if !supported() {
        return;
    }
    let mut ring = Ring::default();
    let mut buffer = Vec::new();
    let mut candidates = 0;
    for (j, n) in [512usize, 200, 31_935, 285, 32_727, 47].into_iter().enumerate() {
        let offset = if j % 2 == 0 { W } else { (1 << 30) - n as i32 - 81 };
        let base = ring.begin(127, n);
        let mut scalar = [DiagStruct::default(); 128];
        let mut touched = [false; 128];
        // Exercise both ends of the reserved interval, ring revisits, short tails
        // and ordinary global offsets unrelated to the previous thread-local base.
        for s in 0..(n as i32 - 8) {
            if s > 511 && s < n as i32 - 64 {
                continue;
            }
            let count = (s as usize * 7 + 1) % 32;
            let mut hits = [0i32; 40];
            for (i, q) in hits.iter_mut().take(count).enumerate() {
                *q = (s + (i as i32 * 13) % 79) % 83;
            }
            let narrow = hits.map(|q| q as u16);
            if s % 2 == 0 {
                candidates += compare(&hits[..count], s, offset, base, &mut ring,
                    &mut scalar, &mut touched, &mut buffer);
            } else {
                candidates += compare(&narrow[..count], s, offset, base, &mut ring,
                    &mut scalar, &mut touched, &mut buffer);
            }
        }
    }
    assert!(candidates > 100);
}
