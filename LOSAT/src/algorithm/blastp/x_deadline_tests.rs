// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-606
use super::{cell, eligible, update, DiagStruct, XDiagTable, XDiagTest, XHit};
use crate::algorithm::common::diag_entry::x_test_hit;

const SIZE: usize = 128;
const MASK: i32 = (SIZE - 1) as i32;
const W: i32 = 40;
const WORD: i32 = 3;

fn params(diag_offset: i32) -> XDiagTest {
    XDiagTest { diag_offset, window: W, word_size: WORD, prefetch: 16 }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-61
fn state(last: i32, flag: u32) -> DiagStruct {
    let mut entry = DiagStruct::default();
    entry.set_last_hit(last);
    entry.set_flag(flag);
    entry
}

fn encode<const M: u8>(entry: DiagStruct) -> DiagStruct {
    let delta = if M >= 2 && entry.flag() != 0 { W } else { 0 };
    state(entry.last_hit() - delta, entry.flag())
}

fn decoded<const M: u8>(entry: DiagStruct) -> DiagStruct {
    let delta = if M >= 2 && entry.flag() != 0 { W } else { 0 };
    state(entry.last_hit() + delta, entry.flag())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
#[test]
fn x_deadline_limits() {
    for n in [3, 5_000_000] {
        let end = (1 << 30) - n as i32 - 2 * W;
        for offset in [W, i32::MAX / 4, end - 1] {
            assert!(eligible(offset, n, W, WORD));
        }
        for offset in [i32::MIN, -W, 0, W - 1, end, end + 1, i32::MAX] {
            assert!(!eligible(offset, n, W, WORD));
        }
    }
    for n in [0, 1, 2, 5_000_001, usize::MAX] {
        assert!(!eligible(W, n, W, WORD));
    }
    for w in [i32::MIN, -1, 0, WORD, W - 1, W + 1, i32::MAX] {
        assert!(!eligible(W, 400, w, WORD));
    }
    for k in [0, 2, 4, 6] {
        assert!(!eligible(W, 400, W, k));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552
fn one_batch<const M: u8>(offset: i32, s: i32, mut expected: [DiagStruct; 8]) {
    let before = expected;
    let mut actual = expected.map(encode::<M>);
    let mut bits = 0u32;
    for (i, e) in expected.iter_mut().enumerate() {
        if x_test_hit(e, s, offset, W, WORD).is_some() {
            bits |= 1 << i;
        }
    }
    // SAFETY: the caller checked AVX2, all eight coordinates are distinct and in the table.
    let got = unsafe {
        update::<M>(
            [0, 1, 2, 3, 4, 5, 6, 7],
            s,
            &mut XDiagTable::new(&mut actual, 7),
            params(offset),
        )
    };
    let all_write = expected.iter().all(|e| *e == state(offset + s, 0))
        && before.iter().all(|e| e.flag() == 1 || e.last_hit() != offset + s);
    if got == 256 {
        assert!(all_write, "false shortcut M={M} s={s} offset={offset} {before:?}");
        assert_eq!(bits, 0);
    } else {
        assert_eq!(got, bits, "mask M={M} s={s} offset={offset} {before:?}");
        if M == 1 || M == 3 {
            assert!(!all_write, "missed shortcut M={M} s={s} offset={offset} {before:?}");
        }
    }
    for i in 0..8 {
        assert_eq!(
            decoded::<M>(actual[i]), expected[i],
            "M={M} offset={offset} s={s} lane={i} old={:?}", before[i]
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552
fn boundaries<const M: u8>() {
    let limit = (1 << 30) - 5_000_000 - 2 * W - 1;
    for offset in [W, i32::MAX / 4, limit] {
        for s in [0, 40, 4_999_997] {
            let h = offset + s;
            one_batch::<M>(offset, s, [DiagStruct::default(); 8]);
            one_batch::<M>(offset, s, [DiagStruct::clear(W); 8]);
            // One candidate pattern for each possible permutation table entry.
            for bits in 0u32..256 {
                one_batch::<M>(offset, s, std::array::from_fn(|i| {
                    if bits & (1 << i) != 0 {
                        state(h - if i % 2 == 0 { WORD } else { W - 1 }, 0)
                    } else if i % 2 == 0 {
                        state(h - W, 0)
                    } else {
                        state(h, 1)
                    }
                }));
            }
            // Include no-candidate patterns that still require preservation.
            for d in [-2, -1, 0, 1, WORD - 1, WORD, WORD + 1, W - 1, W, W + 1] {
                for flag in [0, 1] {
                    for lane in 0..8 {
                        let mut values = [state(h - W, 0); 8];
                        values[lane] = state(h - d, flag);
                        one_batch::<M>(offset, s, values);
                    }
                }
            }
        }
    }
}

type Call = (i32, i32, i32, i32, u32, u32, i32);

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:566-606
// Model the write-back outcomes independently of the SIMD test. The last field distinguishes
// rejection, an absent extension and a left/right extension with and without a saved HSP.
fn apply(
    offset: i32, q: i32, s: i32, last: i32, diff: i32, e: &mut DiagStruct, calls: &mut Vec<Call>,
) {
    let old = e.raw_bits();
    let action = q % 6;
    match action {
        0 | 2 | 3 => e.set_last_hit(s + offset),
        1 => {}
        _ => {
            e.set_last_hit(s + offset + 7);
            e.set_flag(1);
        }
    }
    calls.push((q, s, last, diff, old, e.raw_bits(), action));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-606
fn check_cell<const M: u8, H: XHit>(
    hits: &[H],
    s: i32,
    offset: i32,
    reference: &mut [DiagStruct; SIZE],
    actual: &mut [DiagStruct; SIZE],
    buffer: &mut Vec<i32>,
) -> Vec<Call> {
    let mut wanted = Vec::new();
    for &hit in hits {
        let q = hit.q();
        let entry = &mut reference[((q - s) & MASK) as usize];
        if let Some((last, diff)) = x_test_hit(entry, s, offset, W, WORD) {
            apply(offset, q, s, last, diff, entry, &mut wanted);
        }
    }
    let mut got = Vec::new();
    // SAFETY: the caller checks AVX2, pads u16 tails and supplies distinct offsets below SIZE.
    let n = unsafe {
        cell::<M, _, _>(
            hits,
            s,
            &mut XDiagTable::new(actual, MASK),
            params(offset),
            &mut |q, pos, last, diff, e: &mut DiagStruct| {
                apply(offset, q, pos, last, diff, e, &mut got)
            },
            buffer,
        )
    };
    assert_eq!(n as usize, wanted.len(), "M={M} offset={offset} s={s}");
    for (i, call) in wanted.iter().enumerate() {
        assert_eq!(got.get(i), Some(call), "M={M} offset={offset} s={s} call={i}");
    }
    assert_eq!(got.len(), wanted.len());
    for i in 0..SIZE {
        assert_eq!(
            decoded::<M>(actual[i]), reference[i],
            "M={M} offset={offset} s={s} diagonal={i} hits={:?}",
            hits.iter().map(|h| h.q()).collect::<Vec<_>>()
        );
    }
    wanted
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-606
fn stream<const M: u8>() {
    let mut buffer = Vec::new();
    let mut visited = [false; 6];
    // Every candidate count and tail size, including two full batches plus a tail. Repeating
    // the same cell one hit at a time checks the decoded ring after every individual hit.
    for n in 0..=31usize {
        let offset = W;
        let s = 50;
        let mut wide = [0i32; 40];
        let mut narrow = [0u16; 40];
        let mut initial = [DiagStruct::clear(W); SIZE];
        for i in 0..n {
            let q = (i as i32 * 11 + 13) % 83;
            wide[i] = q;
            narrow[i] = q as u16;
            initial[((q - s) & MASK) as usize] = state(s + offset - WORD, 0);
        }
        let mut reference = initial;
        let mut actual = initial.map(encode::<M>);
        let calls = check_cell::<M, _>(&wide[..n], s, offset, &mut reference, &mut actual, &mut buffer);
        assert_eq!(calls.len(), n);
        for c in &calls { visited[c.6 as usize] = true; }
        let mut other = initial;
        let mut compressed = initial.map(encode::<M>);
        let calls16 = check_cell::<M, _>(&narrow[..n], s, offset, &mut other, &mut compressed, &mut buffer);
        assert_eq!(calls, calls16);
        assert_eq!(actual, compressed);
        let mut per_hit = initial;
        let mut single = initial.map(encode::<M>);
        for i in 0..n {
            check_cell::<M, _>(&wide[i..i+1], s, offset, &mut per_hit, &mut single, &mut buffer);
        }
        assert_eq!(actual, single);
    }
    assert!(visited.into_iter().all(|x| x));
    // Revisit each diagonal as the subject advances, including the same ring position after
    // 128 letters. Keep the final suppression state across an ordinary subject boundary.
    let mut reference = [DiagStruct::default(); SIZE];
    let mut actual = reference.map(encode::<M>);
    for offset in [W, W + 2048 + W] {
        for s in 0..2048 {
            let n = (s as usize * 13 + 7) % 32;
            let mut hits = [0i32; 32];
            for (i, q) in hits.iter_mut().take(n).enumerate() {
                *q = (s + ((i as i32 * 23) % 79)) % 84;
            }
            check_cell::<M, _>(&hits[..n], s, offset, &mut reference, &mut actual, &mut buffer);
        }
    }
    let mut reference = [DiagStruct::default(); SIZE];
    let mut actual = reference.map(encode::<M>);
    for s in [0, 2, 3, 9, 10, 13, 21, 61, 128, 131] {
        let q = (s % 128) + 1;
        check_cell::<M, _>(&[q], s, W, &mut reference, &mut actual, &mut buffer);
    }
    assert_eq!(decoded::<M>(actual[1]), state(W + 131 + 7, 1));
}

fn run<const M: u8>() {
    if std::is_x86_feature_detected!("avx2") {
        boundaries::<M>();
        stream::<M>();
    }
}

#[test]
fn x_deadline_b() { run::<1>(); }

#[test]
fn x_deadline_c() { run::<2>(); }

#[test]
fn x_deadline_cf() { run::<3>(); }

#[test]
fn x_deadline_d(){run::<4>();}

#[test]
fn x_deadline_vectors_general() {
    if !std::arch::is_x86_feature_detected!("avx2") {return;}
    for word in 2..=7 {
        for window in [word+1, 16, 24, 40, 64, 255, 65536] {
            for offset in [window, (1<<30)-2*window-500] {
                let t=XDiagTest{window,word_size:word,..params(offset)};
                let mut native=[DiagStruct::default();8];
                let mut biased=native;
                let mut expected=native;
                let mut seed=41u32;
                for s in 0..400 {
                    let mut bits=0;
                    for i in 0..8 {
                        if x_test_hit(&mut expected[i],s,offset,window,word).is_some(){bits|=1<<i;}
                    }
                    let coords=[0,1,2,3,4,5,6,7];
                    assert_eq!(unsafe{update::<4>(coords,s,&mut XDiagTable::new(&mut biased,7),t)},bits);
                    assert_eq!(unsafe{update::<6>(coords,s,&mut XDiagTable::new(&mut native,7),t)},bits);
                    for i in 0..8 {
                        assert_eq!(native[i],expected[i]);
                        let flag=biased[i].flag();
                        assert_eq!(state(biased[i].last_hit()+window*flag as i32,flag),expected[i]);
                        seed=seed.wrapping_mul(1664525).wrapping_add(1013904223);
                        if bits & (1<<i)!=0 && seed%3!=0 {
                            let f=(seed>>31)&1;
                            let last=offset+s+f as i32*(seed%47) as i32;
                            expected[i]=state(last,f);
                            native[i]=expected[i];
                            biased[i]=state(last-window*f as i32,f);
                        }
                    }
                }
            }
        }
    }
}
