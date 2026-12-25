use super::*;
use crate::core::blast_encoding::{
    encode_subject_ncbi2na_packed, iupacna_to_ncbi4na, resolve_ncbi4na_to_ncbi2na,
};
use crate::utils::x_mapped::{X_MAPPED_ALLOCATOR, X_MAPPED_BYTES, X_MAPPED_FROM};

/// `x_unpack_ncbi2na_into` into a new buffer.
fn x_unpack_ncbi2na(packed: &[u8], len: usize) -> Vec<u8> {
    let mut unpacked = Vec::new();
    x_unpack_ncbi2na_into(&mut unpacked, packed, len);
    unpacked
}

/// A subject of `len` random bases: its packed ncbi2na bytes and its bases (0..3), one per byte.
fn x_random_subject(len: usize, mut state: u64) -> (Vec<u8>, Vec<u8>) {
    let codes: Vec<u8> = (0..len)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % 4) as u8
        })
        .collect();
    let text: Vec<u8> = codes.iter().map(|&code| b"ACGT"[code as usize]).collect();
    (encode_subject_ncbi2na_packed(&text), codes)
}

/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_util.h:52-55
/// The one-byte copy of a packed subject (IUPAC letters resolved as the engine packs them)
/// holds the resolved base at every position, and `XPrelimSubject::chunk` returns the bases of
/// the chunk that starts at a multiple of 4 (to the subject's end, or fewer), made once per chunk,
/// with a pool (LOSAT_X_BNMAPPED) and without one.
#[test]
fn x_unpack_ncbi2na_gives_the_resolved_bases() {
    const LETTERS: &[u8] = b"ACGTacgtNRYKMSWBDHVnrykmswbdhv-";
    static POOL: XPool<u8> = XPool::new(|| 64 << 20);
    let mut state = 0x9E37_79B9_7F4A_7C15u64;
    for len in [1usize, 3, 4, 5, 63, 64, 65, 1000] {
        let text: Vec<u8> = (0..len)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                LETTERS[(state % LETTERS.len() as u64) as usize]
            })
            .collect();
        let packed = encode_subject_ncbi2na_packed(&text);
        let codes = resolve_ncbi4na_to_ncbi2na(
            &text
                .iter()
                .map(|&letter| iupacna_to_ncbi4na(letter).unwrap_or(15))
                .collect::<Vec<u8>>(),
        );
        assert_eq!(x_unpack_ncbi2na(&packed, len), codes, "length {len}");
        let subject = XPrelimSubject::new(true, &packed);
        for pool in [None, Some(&POOL)] {
            if len >= 4 {
                let tail = XPrelimChunkCopy::new(pool);
                assert_eq!(
                    subject.chunk(&tail, 4, len - 4).expect("enabled"),
                    &codes[4..]
                );
                let made = subject.chunk(&tail, 4, len - 4).expect("enabled").as_ptr();
                assert_eq!(
                    made,
                    tail.copy.get().expect("made").as_ptr(),
                    "one copy per chunk"
                );
            }
            if len >= 9 {
                let inner = XPrelimChunkCopy::new(pool);
                assert_eq!(subject.chunk(&inner, 4, 5).expect("enabled"), &codes[4..9]);
            }
            let off = XPrelimChunkCopy::new(pool);
            assert!(XPrelimSubject::new(false, &packed)
                .chunk(&off, 0, len)
                .is_none());
        }
    }
}

/// No NCBI counterpart (LOSAT_X_BNMAPPED): the copy of a chunk holds its bases, and only its
/// bases, with the pool and without it, for the lengths around the 1 MiB from which the pool's
/// buffer is mapped (the copy reserves `4 * ceil(len / 4)` bytes, so it crosses at
/// `X_MAPPED_FROM - 3`), at the subject's start and 4 bases into it; with the pool and 64-bit
/// glibc a copy of 1 MiB or more has the mapped capacity, any other has exactly its bytes.
#[test]
fn a_chunk_copy_holds_the_chunk_s_bases_in_both_arms() {
    let lens: Vec<usize> = (0..=9)
        .chain([
            X_MAPPED_FROM - 4,
            X_MAPPED_FROM - 3,
            X_MAPPED_FROM - 1,
            X_MAPPED_FROM,
            X_MAPPED_FROM + 1,
            X_MAPPED_FROM + 3,
        ])
        .collect();
    let (packed, codes) = x_random_subject(X_MAPPED_FROM + 8, 0x0DDB_1A5E_5BAD_5EED);
    static POOL: XPool<u8> = XPool::new(|| 64 << 20);
    let subject = XPrelimSubject::new(true, &packed);
    for &len in &lens {
        let need = len.div_ceil(COMPRESSION_RATIO) * COMPRESSION_RATIO;
        for pool in [None, Some(&POOL)] {
            for chunk_offset in [0usize, 4] {
                let copy = XPrelimChunkCopy::new(pool);
                let got = subject.chunk(&copy, chunk_offset, len).expect("enabled");
                assert!(
                    got == &codes[chunk_offset..chunk_offset + len],
                    "length {len}, offset {chunk_offset}, pooled {}",
                    pool.is_some()
                );
                let capacity = copy.copy.get().expect("made").capacity();
                if pool.is_some() && X_MAPPED_ALLOCATOR && need >= X_MAPPED_FROM {
                    assert!(capacity >= X_MAPPED_BYTES, "length {len}: {capacity}");
                } else {
                    assert_eq!(capacity, need, "length {len}, pooled {}", pool.is_some());
                }
            }
        }
    }
}

/// No NCBI counterpart (LOSAT_X_BNMAPPED): a copy made in an idle buffer of the pool is written
/// whole whatever the buffer held: one that held more bytes than the copy (all 0xFF) and one that
/// held fewer (0xFF in its first 1 MiB, with a mapped capacity); the copy is taken from the pool
/// (at the idle buffer's address, not mapped anew), holds exactly the chunk's bases, and goes
/// back to the pool at that address when it is dropped.
#[test]
fn a_pooled_chunk_copy_overwrites_what_its_buffer_held() {
    let len = X_MAPPED_FROM + X_MAPPED_FROM / 2 + 1;
    let (packed, codes) = x_random_subject(len + 4, 0x5EED_00C0_FFEE_0001);
    let subject = XPrelimSubject::new(true, &packed);
    static LONGER: XPool<u8> = XPool::new(|| 64 << 20);
    static SHORTER: XPool<u8> = XPool::new(|| 64 << 20);
    let mut longer = vec![0xFFu8; 4 << 20];
    let mut shorter = Vec::with_capacity(X_MAPPED_BYTES);
    shorter.resize(X_MAPPED_FROM, 0xFFu8);
    for (pool, stale) in [(&LONGER, &mut longer), (&SHORTER, &mut shorter)] {
        let addr = stale.as_ptr() as usize;
        assert_eq!(pool.give(stale), X_MAPPED_ALLOCATOR);
        let copy = XPrelimChunkCopy::new(Some(pool));
        let got = subject.chunk(&copy, 4, len).expect("enabled");
        assert_eq!(got.len(), len);
        assert!(got == &codes[4..4 + len], "stale bytes left in the copy");
        if X_MAPPED_ALLOCATOR {
            assert_eq!(got.as_ptr() as usize, addr, "taken from the pool");
            assert_eq!(pool.x_idle_count(), 0);
        }
        drop(copy);
        if X_MAPPED_ALLOCATOR {
            assert!(pool.contains_idle(addr), "given back at its address");
            assert_eq!(pool.x_idle_count(), 1);
            assert_eq!(pool.x_lent_count(), 0);
        }
    }
}

/// No NCBI counterpart (LOSAT_X_BNMAPPED): only a copy that was made, of 1 MiB or more, with the
/// pool, goes to the pool when it is dropped (with 64-bit glibc); a copy without the pool, a copy
/// below 1 MiB and a chunk whose calls met no fence give nothing.
#[test]
fn a_chunk_copy_goes_back_only_when_pooled_and_from_1_mib() {
    let len = 2 * X_MAPPED_FROM;
    let (packed, _) = x_random_subject(len, 0xB0B0_CAFE_F00D_0001);
    let subject = XPrelimSubject::new(true, &packed);
    static POOL: XPool<u8> = XPool::new(|| 64 << 20);
    // Without the pool: a `Vec`, freed.
    let plain = XPrelimChunkCopy::new(None);
    subject.chunk(&plain, 0, len).expect("enabled");
    drop(plain);
    assert_eq!(POOL.x_idle_count(), 0);
    // Below 1 MiB (its reserve of `4 * ceil(len / 4)` bytes): not pooled.
    let small = XPrelimChunkCopy::new(Some(&POOL));
    subject
        .chunk(&small, 0, X_MAPPED_FROM - 4)
        .expect("enabled");
    drop(small);
    assert_eq!(POOL.x_idle_count(), 0);
    assert_eq!(POOL.x_lent_count(), 0);
    // No fenced call: no copy, nothing given.
    drop(XPrelimChunkCopy::new(Some(&POOL)));
    assert_eq!(POOL.x_idle_count(), 0);
    // From 1 MiB on (its reserve crosses at `X_MAPPED_FROM - 3` bases): pooled.
    for bases in [X_MAPPED_FROM - 3, len] {
        let pooled = XPrelimChunkCopy::new(Some(&POOL));
        let addr = subject.chunk(&pooled, 0, bases).expect("enabled").as_ptr() as usize;
        drop(pooled);
        assert_eq!(
            POOL.contains_idle(addr),
            X_MAPPED_ALLOCATOR,
            "{bases} bases"
        );
        assert_eq!(POOL.x_idle_count(), usize::from(X_MAPPED_ALLOCATOR));
        assert_eq!(POOL.x_lent_count(), 0);
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:516-520,1651-1684
/// A sequence of score-only calls through `XPrelimSubject::score_only` (windows kept across calls,
/// the copy of the chunk after a fence) gives each call's result on the copy of the subject from
/// the chunk's start to its end and leaves `max_dist` where those calls leave it: hits of a query
/// made of mutated pieces of the subject (alignments within the margins and past them), chunks at
/// offset 0 and inside the subject, hits at the ends of chunks, linear and affine scores, the
/// chunk's copy with a pool (LOSAT_X_BNMAPPED) and without one.
#[test]
fn score_only_on_windows_gives_the_whole_copy_result() {
    const SUBJECT_LEN: usize = 30_000;
    let mut state = 0x2545_F491_4F6C_DD1Du64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let subject: Vec<u8> = (0..SUBJECT_LEN).map(|_| (next() % 4) as u8).collect();
    let text: Vec<u8> = subject.iter().map(|&code| b"ACGT"[code as usize]).collect();
    let packed = encode_subject_ncbi2na_packed(&text);
    // Pieces of the subject, 1-5 % substituted, some with an insertion or a deletion; 12
    // seeds spread over each piece, at the piece's offsets before its indel.
    let mut query = Vec::new();
    let mut seeds = Vec::new();
    for (piece, &(start, len)) in [
        (0usize, 300usize),
        (2_900, 6_000),
        (11_500, 900),
        (11_990, 40),
        (15_000, 2_500),
        (19_900, 200),
        (24_000, 5_999),
        (29_700, 300),
    ]
    .iter()
    .enumerate()
    {
        let q_start = query.len();
        let substitution = 100 / (piece as u64 % 5 + 1);
        let indel_at = if piece % 3 == 1 { len / 2 } else { len };
        for i in 0..len {
            if i == indel_at && piece % 2 == 0 {
                continue;
            }
            if i == indel_at {
                query.push((next() % 4) as u8);
            }
            let base = subject[start + i];
            query.push(if next() % substitution == 0 {
                (base + 1 + (next() % 3) as u8) % 4
            } else {
                base
            });
        }
        query.extend((0..50).map(|_| (next() % 4) as u8));
        let span = indel_at.min(len);
        seeds.extend((0..12).map(|k| (q_start + k * span / 12, start + k * span / 12)));
    }
    let whole = x_unpack_ncbi2na(&packed, SUBJECT_LEN);
    let (mut calls, mut fenced) = (0usize, 0usize);
    for (chunk_offset, subject_len) in [
        (0usize, SUBJECT_LEN),
        (0, 12_000),
        (8_000, 12_000),
        (11_996, 18_004),
    ] {
        static POOL: XPool<u8> = XPool::new(|| 64 << 20);
        for ((reward, penalty, gap_open, gap_extend, x_drop), pool) in
            [(1, -2, 0, 0, 20), (1, -3, 0, 0, 40), (2, -3, 5, 2, 30)]
                .into_iter()
                .flat_map(|scores| [(scores, None), (scores, Some(&POOL))])
        {
            let subject = XPrelimSubject::new(true, &packed);
            let chunk_copy = XPrelimChunkCopy::new(pool);
            let (mut windows, mut copy) = (GreedyAlignScratch::new(), GreedyAlignScratch::new());
            for &(q_off, s_seed) in &seeds {
                if s_seed < chunk_offset || s_seed >= chunk_offset + subject_len {
                    continue;
                }
                let s_off = s_seed - chunk_offset;
                let half = (next() % 400) as usize;
                let hit = (
                    s_off.saturating_sub(half),
                    (s_off + half).min(subject_len - 1),
                );
                let fences = x_fence::x_fence_count();
                let context = ContextQuery {
                    buf: &query,
                    start: 0,
                    len: query.len() as i32,
                };
                let got = subject.score_only(
                    &chunk_copy,
                    chunk_offset,
                    subject_len,
                    hit,
                    context,
                    q_off as i32,
                    s_off,
                    reward,
                    penalty,
                    gap_open,
                    gap_extend,
                    x_drop,
                    &mut windows,
                );
                fenced += usize::from(x_fence::x_fence_count() != fences);
                calls += 1;
                let want = x_greedy_gapped_alignment_score_only(
                    &whole[chunk_offset..],
                    context,
                    subject_len,
                    q_off as i32,
                    s_off,
                    reward,
                    penalty,
                    gap_open,
                    gap_extend,
                    x_drop,
                    &mut copy,
                );
                assert_eq!(
                    got, want,
                    "chunk {chunk_offset}+{subject_len}, scores {reward}/{penalty} \
                         {gap_open}/{gap_extend}, seed ({q_off}, {s_off})"
                );
                assert_eq!(windows.max_dist, copy.max_dist);
            }
            // The copy made on a fence holds the chunk's bases only.
            if let Some(made) = chunk_copy.copy.get() {
                assert_eq!(made, &whole[chunk_offset..chunk_offset + subject_len]);
            }
        }
    }
    assert!(
        fenced * 20 > calls && fenced * 2 < calls,
        "calls {calls}, fenced {fenced}"
    );
}
