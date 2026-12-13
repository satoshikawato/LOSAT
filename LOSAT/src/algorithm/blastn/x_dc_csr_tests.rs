use super::super::{DiscTemplateType, MaskedInterval};
use super::*;

/// A small deterministic generator (xorshift64*).
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// Random BLASTNA queries over few distinct letters (so cells get long chains), with
/// ambiguities and masks.
fn queries(
    rng: &mut Rng,
    n: usize,
    len: usize,
) -> (Vec<Vec<u8>>, Vec<i32>, Vec<Vec<MaskedInterval>>) {
    let mut seqs = Vec::new();
    let mut offsets = Vec::new();
    let mut masks = Vec::new();
    let mut at = 0i32;
    for q in 0..n {
        let l = len / 2 + rng.below(len as u64) as usize;
        let letters = if q % 2 == 0 { 2 } else { 4 };
        let seq: Vec<u8> = (0..l)
            .map(|_| {
                if rng.below(200) == 0 {
                    14 // N, an ambiguity
                } else {
                    rng.below(letters) as u8
                }
            })
            .collect();
        let mut m = Vec::new();
        if q % 3 == 1 && l > 40 {
            let s = rng.below((l - 20) as u64) as usize;
            m.push(MaskedInterval {
                start: s,
                end: s + 15,
            });
        }
        offsets.push(at);
        at += l as i32 + 1;
        seqs.push(seq);
        masks.push(m);
    }
    (seqs, offsets, masks)
}

fn words<'a>(
    seqs: &'a [&'a [u8]],
    offsets: &'a [i32],
    masks: &'a [Vec<MaskedInterval>],
    template_length: usize,
    template_type: DiscTemplateType,
) -> DiscWords<'a> {
    DiscWords {
        queries_blastna: seqs,
        query_offsets: offsets,
        query_masks: masks,
        template_length,
        template_type,
        second_template_type: DiscTemplateType::Contiguous,
        two_templates: false,
    }
}

#[test]
fn the_runs_are_the_chains_with_the_fills_presence_vector_and_counters() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let cases = [
        (DiscTemplateType::T11_16Coding, 16, 22usize, 5usize),
        (DiscTemplateType::T11_18Optimal, 18, 22, 7),
        (DiscTemplateType::T12_21Coding, 21, 24, 8),
    ];
    for (template_type, template_length, log_cells, pv_array_bts) in cases {
        let cells = 1usize << log_cells;
        let pv_len = cells >> pv_array_bts;
        for (n, len) in [(1, 30), (7, 400), (40, 3000)] {
            let (seqs, offsets, masks) = queries(&mut rng, n, len);
            let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
            let w = words(&refs, &offsets, &masks, template_length, template_type);
            let (hashtable, next_pos, fill_pv, fill_helper) =
                chains(&w, cells, pv_len, pv_array_bts);
            let mut pv = vec![0 as PvArrayType; pv_len];
            let mut helper = vec![0u32; cells >> 11];
            let csr = build(
                &w,
                cells,
                &mut pv,
                pv_array_bts,
                &mut helper,
                Vec::new(),
                None,
            );
            // EXPERIMENT (LOSAT_X_CSRQSKEEP): on a kept `qs` of stale values, the same CSR.
            x_assert_same_on_a_kept_qs(
                &csr,
                |x_qs| {
                    let mut pv = vec![0 as PvArrayType; pv_len];
                    let mut helper = vec![0u32; cells >> 11];
                    build(
                        &w,
                        cells,
                        &mut pv,
                        pv_array_bts,
                        &mut helper,
                        Vec::new(),
                        x_qs,
                    )
                },
                &format!("{template_type:?} n {n} len {len}"),
            );
            let longest = disc_longest_chain(&fill_helper, &[], false);
            x_assert_runs_are_the_chains(
                &w,
                &csr,
                false,
                &pv,
                &helper,
                pv_array_bts,
                &hashtable,
                &next_pos,
                &fill_pv,
                &fill_helper,
                longest,
            );
            let chained: usize = (0..cells).map(|c| csr.run(c).len()).sum();
            assert_eq!(chained, csr.words());
            assert!(csr.words() > 0 || n == 1);
        }
    }
}

// EXPERIMENT (LOSAT_X_CSRQSKEEP): CSRs built one after another through one batch loop's keep, as
// the loop's batches build them: each gives its `offsets` and its `qs` back when it is dropped;
// the next build takes the kept `qs` when it has room for its words (the same buffer), else
// allocates its own, with more room; each CSR is the fresh build's. Here the only build with more
// words than the kept `qs` has room for is the last one: the keep is closed once it is built
// (`close_qs`, as the loop does once its last tables are built), so it frees its own `qs` when it
// is dropped, and the keep holds none after `release`. (A kept `qs` that a build with more room
// replaces: `a_kept_qs_goes_to_a_build_it_has_room_for` in `x_mb_lut_keep_tests.rs`.) With the
// switch off (`take_qs` gives `None`) no `qs` is kept.
#[test]
fn csrs_through_the_keep_share_its_qs() {
    use super::super::x_mb_lut_keep::Keep;
    let mut rng = Rng(0x7173_6b65_6570_0001);
    let (template_type, template_length, cells, bts) =
        (DiscTemplateType::T11_16Coding, 16, 1usize << 22, 5);
    let pv_len = cells >> bts;
    let keep = std::sync::Arc::new(Keep::default());
    let on = keep.take_qs().is_some();
    let (mut kept, mut taken): (Option<(*const u32, usize)>, usize) = (None, 0);
    // About 17,000, 6,000 and 37,000 words.
    for (round, (n, len)) in [(6, 3000), (3, 2000), (10, 4000)].into_iter().enumerate() {
        let (seqs, offsets, masks) = queries(&mut rng, n, len);
        let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
        let w = words(&refs, &offsets, &masks, template_length, template_type);
        let mut pv = vec![0 as PvArrayType; pv_len];
        let mut helper = vec![0u32; cells >> 11];
        let fresh = build(&w, cells, &mut pv, bts, &mut helper, Vec::new(), None);
        let (x_offsets, length, dirty) = keep.take_buffer(cells + 1);
        let x_qs = keep.take_qs();
        assert_eq!(x_qs.is_some(), on, "round {round}");
        let mut pv = vec![0 as PvArrayType; pv_len];
        let mut helper = vec![0u32; cells >> 11];
        let csr = build(&w, cells, &mut pv, bts, &mut helper, x_offsets, x_qs)
            .x_kept_with_qs(&keep, (length, dirty));
        assert!(csr.x_same_arrays(&fresh), "round {round}");
        if let Some((ptr, room)) = kept {
            if room >= csr.words() {
                assert_eq!(csr.x_qs_ptr(), ptr, "round {round}: the kept qs taken");
                taken += 1;
            } else {
                assert!(csr.qs.capacity() > room, "round {round}: a qs of its own");
            }
        }
        let (ptr, room) = (csr.x_qs_ptr(), csr.qs.capacity());
        if round == 2 {
            // The loop's last batch: closed once its table is built, the keep takes no `qs` back.
            keep.close_qs();
            drop(csr);
            assert!(
                keep.take_qs().is_none_or(|qs| qs.capacity() == 0),
                "the last CSR freed its own qs"
            );
            continue;
        }
        drop(csr);
        if on {
            let mut back = keep.take_qs().expect("the switch is on");
            assert_eq!(back.as_ptr(), ptr, "round {round}: given back");
            keep.give_back_qs(&mut back);
            kept = Some((ptr, room));
        }
    }
    assert_eq!(
        taken,
        usize::from(on),
        "the second build took the first one's qs"
    );
    assert!(keep.release(), "a table was kept");
    assert!(
        keep.take_qs().is_none_or(|qs| qs.capacity() == 0),
        "released"
    );
}

// EXPERIMENT (LOSAT_X_CSRQSKEEP): a CSR made with `x_kept` (the contiguous builds, `x_bn_csr`)
// gives its `offsets` back to the keep and frees its own `qs`: the keep holds no `qs` after it.
#[test]
fn a_csr_kept_without_its_qs_frees_it() {
    use super::super::x_mb_lut_keep::Keep;
    let mut rng = Rng(0x7173_6b65_6570_0002);
    let (template_type, template_length, cells, bts) =
        (DiscTemplateType::T11_16Coding, 16, 1usize << 22, 5);
    let pv_len = cells >> bts;
    let keep = std::sync::Arc::new(Keep::default());
    let (seqs, offsets, masks) = queries(&mut rng, 3, 2000);
    let refs: Vec<&[u8]> = seqs.iter().map(|s| s.as_slice()).collect();
    let w = words(&refs, &offsets, &masks, template_length, template_type);
    let mut pv = vec![0 as PvArrayType; pv_len];
    let mut helper = vec![0u32; cells >> 11];
    let (x_offsets, length, dirty) = keep.take_buffer(cells + 1);
    let csr =
        build(&w, cells, &mut pv, bts, &mut helper, x_offsets, None).x_kept(&keep, (length, dirty));
    assert!(csr.words() > 0);
    drop(csr);
    assert!(
        keep.take_buffer(cells + 1).0.capacity() > cells,
        "offsets back"
    );
    assert!(
        keep.take_qs().is_none_or(|qs| qs.capacity() == 0),
        "no qs kept"
    );
}

#[test]
fn contains_finds_exactly_the_runs_offsets() {
    let csr = Csr {
        offsets: vec![0, 0, 3, 4, 4],
        x_bits: Vec::new(),
        qs: vec![90, 40, 7, 12],
        x_keep: None,
    };
    for (cell, q, want) in [
        (0, 7, false),
        (1, 90, true),
        (1, 40, true),
        (1, 7, true),
        (1, 41, false),
        (1, 6, false),
        (2, 12, true),
        (2, 7, false),
        (3, 12, false),
    ] {
        assert_eq!(csr.contains(cell, q), want, "{cell} {q}");
    }
}

#[test]
fn the_ring_emits_every_word_once_in_order() {
    let csr = Csr {
        offsets: vec![0, 2, 2, 5],
        x_bits: Vec::new(),
        qs: vec![9, 3, 30, 20, 10],
        x_keep: None,
    };
    for n in [0usize, 1, 15, 16, 17, 31, 32, 33, 100] {
        let mut ring: Ring<'_, (u32, usize)> = Ring::new(&csr);
        let mut out = Vec::new();
        for i in 0..n {
            ring.push((i as u32, i % 3), |w| w.1, &mut |w| out.push(w.0));
        }
        ring.flush(&mut |w| out.push(w.0));
        assert_eq!(out, (0..n as u32).collect::<Vec<_>>());
    }
}

// LOSAT_X_BNCSRPACK: the byte counts of a packed build give each cell its number of words, past
// 255 too, and the presence bits of the non-zero counts and the ranks in cell order, built by
// two owners of 32 blocks each; a single non-zero byte of any value sets its bit only.
#[test]
fn byte_counts_give_the_presence_ranks_and_exact_counts() {
    for k in 0..64 {
        for v in [1u8, 0x7f, 0x80, 0xff] {
            let mut c = [0u8; 64];
            c[k] = v;
            assert_eq!(x_nonzero_bits(&c), 1u64 << k, "byte {k} = {v}");
        }
    }
    assert_eq!(x_nonzero_bits(&[0; 64]), 0);
    assert_eq!(x_nonzero_bits(&[0xff; 64]), u64::MAX);
    let cells = 4096usize;
    let mut cnt = vec![0u8; cells];
    let mut more = HashMap::new();
    let mut want = vec![0u32; cells];
    let mut x = 0x9E37_79B9u32;
    for (cell, w) in want.iter_mut().enumerate() {
        x = x.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        *w = match cell % 9 {
            0 | 4 | 6 => 0,
            1 => 254 + (x >> 16) % 4,
            2 => 1000 + (x >> 16) % 300,
            _ => (x >> 16) % 3,
        };
        for _ in 0..*w {
            // SAFETY: `cell < cells`; one thread.
            unsafe { x_count8(cnt.as_mut_ptr(), &mut more, cell) };
        }
    }
    // LOSAT_X_BNPOPCNT: in each form this CPU runs.
    for pop in XPop::x_forms() {
        let mut bits = vec![0u64; cells >> 5];
        let mut starts = vec![0u32; cells];
        // SAFETY: 64 blocks of 64 cells: `cells` counts, `2 x 64` words, `cells` ranks at most.
        let (present, r) = unsafe {
            let present = x_presence8(bits.as_mut_ptr(), cnt.as_ptr(), 0, 32, pop)
                + x_presence8(bits.as_mut_ptr(), cnt.as_ptr(), 32, 64, pop);
            let (r, singles1) = x_rank_counts8(
                bits.as_mut_ptr(),
                cnt.as_ptr(),
                &more,
                starts.as_mut_ptr(),
                0,
                32,
                0,
            );
            let (r, singles0) = x_rank_counts8(
                bits.as_mut_ptr(),
                cnt.as_ptr(),
                &more,
                starts.as_mut_ptr(),
                32,
                64,
                r,
            );
            assert_eq!(
                singles0 + singles1,
                want.iter().filter(|&&w| w == 1).count()
            );
            (present, r)
        };
        assert_eq!(present, want.iter().filter(|&&w| w > 0).count());
        assert_eq!(r, present);
        let mut rank = 0usize;
        for (cell, &w) in want.iter().enumerate() {
            if w == 0 {
                assert_eq!(x_rank(&bits, cell, pop), None, "cell {cell} {pop:?}");
            } else {
                assert_eq!(x_rank(&bits, cell, pop), Some(rank), "cell {cell} {pop:?}");
                assert_eq!(starts[rank], w, "cell {cell} {pop:?}");
                rank += 1;
            }
        }
    }
}

// LOSAT_X_BNPOPCNT: both forms count the same bits of random and edge words, and rank every
// cell of random presence bits alike (the `popcnt` form where this CPU has it).
#[test]
fn both_counts_give_the_same_ranks() {
    let forms = XPop::x_forms();
    let mut x = 0x2545_F491_4F6C_DD1Du64;
    let mut words = vec![
        0u64,
        1,
        u64::MAX,
        1 << 63,
        u64::MAX >> 1,
        0x5555_5555_5555_5555,
    ];
    for _ in 0..10_000 {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        words.push(x);
        words.push(x & (x >> 3) & (x >> 5));
    }
    for &w in &words {
        for &pop in &forms {
            assert_eq!(pop.ones(w), w.count_ones() as usize, "{w:#x} {pop:?}");
        }
    }
    let mut bits = Vec::new();
    let mut before = 0u64;
    for &w in &words[..2048] {
        bits.push(w);
        bits.push(before);
        before += u64::from(w.count_ones());
    }
    for cell in 0..(bits.len() / 2) * 64 {
        let want = x_rank(&bits, cell, XPop(false));
        for &pop in &forms {
            assert_eq!(x_rank(&bits, cell, pop), want, "cell {cell} {pop:?}");
        }
    }
}

// LOSAT_X_BNCSRPACK: the packed head of the table above (cells 0 and 2 non-empty, then 61 empty
// cells, then cell 64 with one word) gives the same runs, and its ring emits the words of the
// non-empty cells, in order, and no other; a head of one element per cell has no packed reader.
#[test]
fn a_packed_head_gives_the_same_runs_and_the_ring_skips_empty_cells() {
    let bits = vec![0b101u64, 0, 1, 2];
    let csr = Csr {
        offsets: vec![0, 2, 5, 6],
        x_bits: bits,
        qs: vec![9, 3, 30, 20, 10, 77],
        x_keep: None,
    };
    let packed = csr.x_packed().expect("a packed head");
    assert_eq!(packed.run(0), &[9, 3]);
    assert!(packed.run(1).is_empty() && packed.run(63).is_empty());
    assert_eq!(packed.run(2), &[30, 20, 10]);
    assert_eq!(packed.run(64), &[77]);
    assert_eq!(csr.x_run_any(2), &[30, 20, 10]);
    assert!(csr.x_run_any(1).is_empty());
    let cells = [0usize, 1, 2, 64, 5];
    for n in [0usize, 1, 15, 16, 17, 31, 32, 33, 100] {
        let mut ring: XRingPacked<'_, (u32, usize)> = packed.ring();
        let mut out = Vec::new();
        // LOSAT_X_BNRANKONCE: the element handed over with a word is its run's.
        let mut emit = |w: (u32, usize), e: usize| {
            assert_eq!(packed.run_at(e), packed.run(w.1), "word {}", w.0);
            out.push(w.0);
        };
        for i in 0..n {
            XRing::push(&mut ring, (i as u32, cells[i % 5]), |w| w.1, &mut emit);
        }
        XRing::flush(&mut ring, |w| w.1, &mut emit);
        let want: Vec<u32> = (0..n as u32)
            .filter(|&i| !packed.run(cells[i as usize % 5]).is_empty())
            .collect();
        assert_eq!(out, want);
    }
    let dense = Csr {
        offsets: vec![0, 2, 2, 5],
        x_bits: Vec::new(),
        qs: vec![9, 3, 30, 20, 10],
        x_keep: None,
    };
    assert!(dense.x_packed().is_none());
    assert_eq!(dense.x_run_any(2), dense.run(2));
    // LOSAT_X_BNRANKONCE: the ring of a head of one element per cell emits every word, with
    // its cell as the element.
    for n in [0usize, 1, 31, 32, 33, 100] {
        let mut ring = XHead::ring::<(u32, usize)>(&dense);
        let mut out = Vec::new();
        let mut emit = |w: (u32, usize), e: usize| {
            assert_eq!(e, w.1, "word {}", w.0);
            assert_eq!(XHead::run_at(&dense, e), dense.run(w.1), "word {}", w.0);
            out.push(w.0);
        };
        for i in 0..n {
            XRing::push(&mut ring, (i as u32, i % 3), |w| w.1, &mut emit);
        }
        XRing::flush(&mut ring, |w| w.1, &mut emit);
        assert_eq!(out, (0..n as u32).collect::<Vec<_>>());
    }
}

#[test]
fn the_size_rule_takes_a_quarter_of_the_cells() {
    assert!(!wanted(0, 1 << 22));
    assert!(!wanted((1 << 20) - 1, 1 << 22));
    assert!(wanted(1 << 20, 1 << 22));
    assert!(wanted(usize::MAX, 1 << 22));
}

/// Arrives at `bar` (of 2 threads) first and sleeps at once (`SpinBarrier::sleep`, which `wait`
/// takes after its spins and `YIELDING` of yields); returns the generation it waited on.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn arrive_and_sleep(bar: &SpinBarrier) -> usize {
    let g = bar.generation.load(Ordering::Acquire);
    assert_eq!(bar.count.fetch_add(1, Ordering::AcqRel), 0);
    bar.sleep(g);
    g
}

/// Returns once the other thread of `bar` has arrived and sleeps (it counts itself under the
/// lock, so a `wake` from now on finds it waiting).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn until_the_other_sleeps(bar: &SpinBarrier) {
    while bar.count.load(Ordering::SeqCst) != 1 || bar.sleepers.load(Ordering::SeqCst) != 1 {
        std::thread::yield_now();
    }
}

// The barrier's sleep: a waiter asleep wakes when the last thread arrives, pass after pass, and
// the barrier is left as a new one (no sleeper, no arrival).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_sleeping_waiter_wakes_when_the_last_thread_arrives() {
    let bar = SpinBarrier::new(2);
    std::thread::scope(|s| {
        let sleeper = s.spawn(|| {
            for _ in 0..200 {
                let g = arrive_and_sleep(&bar);
                assert_eq!(bar.generation.load(Ordering::Acquire), g.wrapping_add(1));
            }
        });
        for _ in 0..200 {
            until_the_other_sleeps(&bar);
            bar.wait();
        }
        sleeper.join().unwrap();
    });
    assert_eq!(bar.generation.load(Ordering::SeqCst), 200);
    assert_eq!(bar.count.load(Ordering::SeqCst), 0);
    assert_eq!(bar.sleepers.load(Ordering::SeqCst), 0);
    assert!(!bar.poisoned.load(Ordering::SeqCst));
}

// The barrier's sleep: a thread that unwinds holding its `Poison` wakes a waiter asleep, which
// finds the barrier poisoned and the generation unchanged (`wait` then panics).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_sleeping_waiter_wakes_when_a_thread_of_the_build_panics() {
    let bar = SpinBarrier::new(2);
    std::thread::scope(|s| {
        let sleeper = s.spawn(|| arrive_and_sleep(&bar));
        until_the_other_sleeps(&bar);
        let panicked = s
            .spawn(|| {
                let _poison = Poison(&bar);
                panic!("a thread of the build panics");
            })
            .join();
        assert!(panicked.is_err());
        let g = sleeper.join().unwrap();
        assert_eq!(bar.generation.load(Ordering::SeqCst), g);
    });
    assert!(bar.poisoned.load(Ordering::SeqCst));
    assert_eq!(bar.sleepers.load(Ordering::SeqCst), 0);
}

#[test]
fn inline_singletons_keep_the_order_of_spilled_hits_across_ring_wrap() {
    // Six words in four occupied ranks. Three singletons, one collision.
    let csr = Csr {
        offsets: vec![9, SPILL | 1, 77, 99, 6],
        x_bits: vec![0b101, 0, 3, 2],
        qs: vec![3, 30, 20, 10],
        x_keep: None,
    };
    let packed = csr.x_packed().unwrap();
    assert!(packed.inline);
    assert_eq!(csr.words(), 6);
    assert_eq!(packed.run(0), &[9]);
    assert_eq!(packed.run(2), &[30, 20, 10]);
    assert_eq!(packed.run(64), &[77]);
    assert_eq!(packed.run(65), &[99]);
    let mut ring = packed.ring::<usize>();
    let mut got = Vec::new();
    let mut emit = |cell, rank| {
        assert_eq!(packed.run_at(rank), packed.run(cell));
        got.extend_from_slice(packed.run_at(rank));
    };
    for _ in 0..(RING + 1) {
        for cell in [0, 1, 2, 63, 64, 65] {
            ring.push(cell, |c| *c, &mut emit);
        }
    }
    ring.flush(|c| *c, &mut emit);
    assert_eq!(got, [9, 30, 20, 10, 77, 99].repeat(RING + 1));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1406-1418,1482-1623,1978-2041
#[test]
fn ranked_runs_match_every_ordered_pair_at_all_phases_and_tails() {
    let mut rng = Rng(0xed14_2944_190e_b283);
    let subject: Vec<u8> = (0..1300).map(|_| rng.next() as u8).collect();
    for width in [11usize, 12] {
        let word = |pos: usize| {
            (pos..pos + width).fold(0usize, |cell, i| {
                let base = (subject[i / 4] >> (6 - 2 * (i % 4))) & 3;
                (cell << 2) | usize::from(base)
            })
        };
        let mut bits = vec![0u64; 2 * (1usize << (2 * width - 6))];
        for pos in 0..5100 {
            if pos % 5 != 2 {
                let cell = word(pos);
                bits[(cell >> 6) << 1] |= 1u64 << (cell & 63);
            }
        }
        let mut occupied = 0u64;
        for chunk in bits.chunks_exact_mut(2) {
            chunk[1] = occupied;
            occupied += u64::from(chunk[0].count_ones());
        }
        for inline in [false, true] {
            let mut offsets = Vec::new();
            let mut qs = Vec::new();
            let mut words = 0;
            for r in 0..occupied as u32 {
                let first = 3 * r + 3;
                if inline && r % 5 != 0 {
                    offsets.push(first);
                    words += 1;
                    continue;
                }
                if inline {
                    qs.push(3);
                    offsets.push(SPILL | qs.len() as u32);
                } else {
                    offsets.push(qs.len() as u32);
                }
                qs.extend([first, first - 1, first - 2]);
                words += 3;
            }
            offsets.push(words);
            let csr = Csr {
                offsets,
                x_bits: bits.clone(),
                qs,
                x_keep: None,
            };
            let head = csr.x_packed().unwrap();
            assert_eq!(head.inline, inline);
            for len in [
                0usize, 10, 11, 12, 13, 14, 15, 16, 139, 480, 5089, 5090, 5091, 5092,
            ] {
                let packed = &subject[..len.div_ceil(4)];
                for step in [1, 2, 3, 4, 5, 16, 17, 20] {
                    let mut got = Vec::new();
                    head.ranked_runs(packed, len, width, step, |s, run| {
                        assert!(!run.is_empty());
                        got.extend(run.iter().map(|&q| (s, q)));
                    });
                    let mut expected = Vec::new();
                    if len >= width {
                        for pos in (0..=len - width).step_by(step) {
                            expected.extend(head.run(word(pos)).iter().map(|&q| (pos, q)));
                        }
                    }
                    assert_eq!(got, expected, "len {len}, width {width}, step {step}");
                }
            }
        }
    }
}
