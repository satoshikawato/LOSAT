// Test-only child of the real xdrop_simd module. No NCBI counterpart: direct, timed
// invocations of its private back ends, failing on any fallback or wrong lane width.
use super::tests::{reference, Problem, Rng};
use super::*;
use std::hint::black_box;
use std::time::Instant;

fn data(rng: &mut Rng, n: usize, len: usize) -> Problem {
    let m = (0..n * n)
        .map(|i| if i / n == i % n { 4 } else { -3 })
        .collect();
    let q: Vec<u8> = (0..len).map(|_| 1 + rng.below(n as u64 - 1) as u8).collect();
    let mut s = Vec::new();
    for (i, &v) in q.iter().enumerate() {
        if i % 173 == 83 {
            s.extend([2, 1, 2]);
        }
        if i % 251 != 50 {
            s.push(if rng.below(8) == 0 { 1 } else { v });
        }
    }
    Problem { q, s, n, m }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:500-727,835-959
// Same direct entry points as the existing scalar differential tests.
fn call<const WIDE: bool>(p: &Problem, x: i32, tb: bool, sc: &mut XdropScratch) -> XdropResult {
    let q = RowSeq::Bytes { data: &p.q, base: -1, step: 1 };
    let s = ColSeq { data: &p.s, base: 0, step: 1, zero_from: p.s.len() };
    let m = Scores::Flat { data: &p.m, n: p.n };
    let (a, b) = (p.q.len(), p.s.len());
    // SAFETY: exercise checks availability once, before any call, including warmup.
    unsafe {
        if WIDE {
            #[cfg(target_arch = "x86_64")]
            { x_avx2::align(&q, &s, &m, a, b, 11, 1, x, tb, tb, true, true, sc) }
            #[cfg(target_arch = "aarch64")]
            { x_neon2::align(&q, &s, &m, a, b, 11, 1, x, tb, tb, sc) }
            #[cfg(target_arch = "wasm32")]
            { unreachable!() }
        } else {
            x_w128::align(&q, &s, &m, a, b, 11, 1, x, tb, tb, sc)
        }
    }
    .expect("direct kernel declined")
}

fn run<const WIDE: bool>(backend: &str, problems: &[Problem]) {
    let mut sc = XdropScratch::new();
    for (bits, x, passes) in [(8, 38, 256u64), (16, 152, 64)] {
        for (mode, tb, nib) in [("score", false, false), ("byte", true, false), ("nibble", true, true)] {
            sc.x_nib = nib;
            let tag = format!("{backend}-{bits}-{mode}");
            let mut cells = 0;
            // Check each result and all edits outside the timed loop.
            for p in problems {
                let m = Scores::Flat { data: &p.m, n: p.n };
                assert_eq!(fits_8bit(&m, 11, 1, x).is_some(), bits == 8);
                let want = reference(p, p.q.len(), p.s.len(), 11, 1, x, tb, false);
                let r = call::<WIDE>(p, x, tb, &mut sc);
                assert_eq!((r.a_offset, r.b_offset, r.score, r.fence_hit, &sc.ops, r.cells),
                           (want.0, want.1, want.2, want.3, &want.4, want.5), "{tag}");
                assert!(r.cells > 0 && (!tb || !sc.ops.is_empty()));
                cells += r.cells;
                println!("CHECK {tag} {} {r:?} {:?}", p.q.len(), sc.ops);
            }
            let mut batch = || {
                for _ in 0..passes {
                    for p in problems {
                        black_box(call::<WIDE>(black_box(p), x, tb, &mut sc));
                        black_box(&sc.ops);
                    }
                }
            };
            batch(); // One full warmup, also for V8.
            let t = Instant::now();
            batch();
            let elapsed = t.elapsed().as_nanos();
            println!("SAMPLE {tag} {} {elapsed}", cells * passes);
        }
    }
}

pub(crate) fn exercise() {
    let mut rng = Rng(0x51aa_a301_4c1b_9d8d);
    let problems = [(16, 383), (28, 1231), (16, 2585), (28, 787)]
        .map(|(n, len)| data(&mut rng, n, len));
    assert!(x_w128::available());
    run::<false>("w128", &problems);
    #[cfg(target_arch = "x86_64")]
    {
        assert!(x_avx2::available(), "AVX2 invocation required");
        run::<true>("avx2", &problems);
    }
    #[cfg(target_arch = "aarch64")]
    run::<true>("neon2", &problems);
}
