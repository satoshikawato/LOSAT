//! Opt-in BLASTP join. NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-616
//! Bits represent original lookup ranks. Never extend a pair directly. Each hit
//! in a component spanning >=3 is either an endpoint or within two of one.
//! Shorter components cannot extend. A live flag still suppresses, an expired
//! flag or a stale first hit yields the same next first hit after a gap >=40.
//! Sentinel and ring alias arguments are those of x_query_blocks.rs.
use super::x_seed_fused::{x_scan_two_hit, x_test_hit};
use crate::algorithm::tblastx::blast_extend::DiagStruct;
use crate::algorithm::tblastx::lookup::{
    BlastAaLookupTable, QueryContext, XCell, XHit, PV_ARRAY_BTS, PV_ARRAY_MASK,
};
use std::{cell::RefCell, sync::OnceLock, time::Instant};
const N: usize = 8000;
const NONE: u16 = 8000;
const AA: [u8; 20] = [
    1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22,
];
fn key(w: usize) -> usize {
    (AA[w / 400] as usize) << 10 | (AA[w / 20 % 20] as usize) << 5 | AA[w % 20] as usize
}
pub(crate) fn mode() -> u8 {
    static M: OnceLock<u8> = OnceLock::new();
    *M.get_or_init(|| match std::env::var("LOSAT_PAIR").as_deref() {
        Ok("a" | "ab") => 1,
        Ok("a2" | "ab2") => 2,
        Ok("a3" | "ab3") => 3,
        Ok("a4" | "ab4") => 4,
        Ok("a5" | "ab5") => 5,
        _ => 0,
    })
}
pub(crate) fn audit() -> bool {
    static A: OnceLock<bool> = OnceLock::new();
    *A.get_or_init(|| std::env::var("LOSAT_PAIR_AUDIT").as_deref() == Ok("1"))
}
pub(crate) fn bytes(default: u64) -> u64 {
    match mode() {
        1 | 2 | 4 => 2 << 20,
        3 | 5 => 4 << 20,
        _ => default,
    }
}
#[derive(Default)]
struct Tile {
    first: usize,
    starts: Vec<(usize, usize)>,
    words: Vec<u16>,
    ptr: Vec<u32>,
    bits: Vec<u64>,
    ready: Option<bool>,
}
thread_local! { static TILE:RefCell<Option<Tile>>=const {RefCell::new(None)}; }
pub(crate) struct Guard;
impl Drop for Guard {
    fn drop(&mut self) {
        TILE.with(|t| *t.borrow_mut() = None);
    }
}
// No nested task in x_db_keep between install and drop.
pub(crate) fn install<'a>(first: usize, subjects: impl Iterator<Item = &'a [u8]>) -> Option<Guard> {
    if mode() == 0 {
        return None;
    }
    let timer = Instant::now();
    let mut map = [255u8; 256];
    for (i, x) in AA.iter().enumerate() {
        map[*x as usize] = i as u8;
    }
    let mut t = Tile {
        first,
        ..Default::default()
    };
    t.words.extend_from_slice(&[NONE; 2]);
    for s in subjects {
        if s.len() > 4_200_000
            || t.words.len() + s.len() + 40 > 6_000_000
            || t.starts.len() >= 100_000
        {
            return None;
        }
        if s.len() < 3 || s.iter().any(|&x| map[x as usize] == 255) {
            t.starts.push((0, 0));
            continue;
        }
        t.starts.push((t.words.len(), s.len() - 2));
        t.words.extend(s.windows(3).map(|w| {
            400 * map[w[0] as usize] as u16
                + 20 * map[w[1] as usize] as u16
                + map[w[2] as usize] as u16
        }));
        t.words.extend_from_slice(&[NONE; 40]);
    }
    if audit() {
        eprintln!("PAIR_A tiles=1 db_ns={}", timer.elapsed().as_nanos());
    }
    TILE.with(|x| *x.borrow_mut() = Some(t));
    Some(Guard)
}
#[inline(always)]
fn mark(t: &mut Tile, j: usize, r: usize) {
    t.bits[t.ptr[j] as usize + (r >> 6)] |= 1u64 << (r & 63);
}
#[inline(always)]
fn halo(req: &[Vec<(u16, u16)>], bloom: &[u64], t: &mut Tile, j: usize, q: usize) {
    let b = t.words[j];
    if b == NONE || q >= req.len() || bloom[q] & (1u64 << (b & 63)) == 0 {
        return;
    }
    let row = &req[q];
    if let Ok(i) = row.binary_search_by_key(&b, |p| p.0) {
        mark(t, j, row[i].1 as usize);
    }
}
// Before any diagonal write, invert actual canonical lookup cells, retaining masks.
fn build<K: XCell>(
    t: &mut Tile,
    l: &BlastAaLookupTable<K>,
    ctx: &[QueryContext],
    span: usize,
) -> bool {
    if l.charsize != 5 || l.word_length != 3 || l.mask as usize != 32767 || span > 65535 {
        return false;
    }
    let measure = audit();
    let prep = Instant::now();
    let mut ends = vec![0usize; span + 40];
    for c in ctx {
        if c.frame_base < 0 || c.frame_base as usize + c.aa_len > span {
            return false;
        }
        let start = c.frame_base as usize;
        let end = (start + c.aa_len).saturating_sub(2);
        if end > start {
            ends[start..end].fill(end);
        }
    }
    let mut rev = vec![Vec::<(u16, u16)>::new(); span + 40];
    let mut bloom = vec![0u64; span + 40];
    let mut counts = vec![0usize; N + 1];
    let mut qtotal = 0usize;
    for w in 0..N {
        let k = key(w);
        if l.pv[k >> PV_ARRAY_BTS] & (1u32 << (k & PV_ARRAY_MASK)) == 0 {
            continue;
        }
        let hits = l.backbone[k].hits(&l.overflow);
        qtotal += hits.len();
        if hits.len() > 65535 || qtotal > 5_000_000 {
            return false;
        }
        counts[w] = hits.len();
        for (r, h) in hits.iter().enumerate() {
            let q = h.q() as usize;
            if q >= span || ends[q] == 0 || rev[q].last().is_some_and(|x| x.0 == w as u16) {
                return false;
            }
            rev[q].push((w as u16, r as u16));
            bloom[q] |= 1u64 << (w & 63);
        }
    }
    let mut loc = vec![Vec::<u32>::new(); N];
    let mut total = 0usize;
    let mut hits = 0u64;
    t.ptr.reserve(t.words.len());
    for (i, &a) in t.words.iter().enumerate() {
        t.ptr.push(total as u32);
        let len = counts[a as usize];
        if len > 0 {
            loc[a as usize].push(i as u32);
        }
        hits += len as u64;
        total += len.div_ceil(64);
        if total > 16_000_000 {
            return false;
        }
    }
    t.bits.resize(total, 0);
    let prep_ns = prep.elapsed().as_nanos();
    let fast = mode() >= 2;
    let (mut posts, mut probes, mut pairs, mut near) = (0u64, 0u64, 0u64, 0u64);
    let (mut fill_ns, mut probe_ns, mut near_ns) = (0u128, 0u128, 0u128);
    // Generation in the high bits, per-distance posting chain in the low bits.
    // Dual join. A4 and A5 store the positions of b on the database side,
    // walking the original inverse query entries exactly once per valid (a,d).
    // The first word and distance are fixed, the lookup key is the second word.
    // The table has one chain per b. All ranks are still from the actual lookup.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:60-99
    let invert = mode() >= 4;
    let mut links = Vec::<u32>::new();
    let mut dh = vec![0u32; N + 1];
    let mut touched = Vec::<u16>::new();
    let mut inspected = 0u64;
    // Time endpoint deduplication on a subset, with a paired empty clock interval.
    // Audit only. All ordinary measurements use the untimed path.
    let (mut mark_ns, mut empty_ns, mut mark_n) = (0u128, 0u128, 0u64);
    let mut heads = vec![0u64; N + 1];
    let mut nodes = vec![(0u32, 0u16, 0u16)];
    for (a, sites) in loc.iter().enumerate() {
        if sites.is_empty() {
            continue;
        }
        let ah = l.backbone[key(a)].hits(&l.overflow);
        for d in 3..40usize {
            let start = measure.then(Instant::now);
            if invert {
                links.resize(sites.len(), 0);
                touched.clear();
                for (i, &pos) in sites.iter().enumerate() {
                    let b = t.words[pos as usize + d];
                    if b == NONE {
                        continue;
                    }
                    let head = &mut dh[b as usize];
                    links[i] = *head;
                    *head = i as u32 + 1;
                    touched.push(b);
                }
                if let Some(x) = start {
                    fill_ns += x.elapsed().as_nanos();
                    posts += touched.len() as u64;
                }
                let check = measure.then(Instant::now);
                for (ra, h) in ah.iter().enumerate() {
                    let q = h.q() as usize;
                    if q + d >= ends[q] {
                        continue;
                    }
                    let row = &rev[q + d];
                    if measure {
                        inspected += row.len() as u64;
                    }
                    for &(b, rb) in row {
                        let mut z = dh[b as usize];
                        while z != 0 {
                            let i = (z - 1) as usize;
                            let j = sites[i] as usize;
                            z = links[i];
                            let tick = (measure && (pairs & 127) == 23).then(Instant::now);
                            mark(t, j, ra);
                            mark(t, j + d, rb as usize);
                            if let Some(timer) = tick {
                                mark_ns += timer.elapsed().as_nanos();
                                empty_ns += Instant::now().elapsed().as_nanos();
                                mark_n += 1;
                            }
                            if measure {
                                pairs += 1;
                            }
                            if fast && (5..=37).contains(&d) {
                                continue;
                            }
                            let sample = measure && (pairs & 127) == 0;
                            let stamp_h = sample.then(Instant::now);
                            if !fast {
                                for (s, p) in [(j, q), (j + d, q + d)] {
                                    for k in [1usize, 2] {
                                        halo(&rev, &bloom, t, s + k, p + k);
                                        if p >= k {
                                            halo(&rev, &bloom, t, s - k, p - k);
                                        }
                                    }
                                }
                                near += 8;
                            } else if d <= 4 {
                                // Other offsets form another pair with the opposite endpoint.
                                halo(&rev, &bloom, t, j + 2, q + 2);
                                near += 1;
                                if d == 3 {
                                    halo(&rev, &bloom, t, j + 1, q + 1);
                                    near += 1;
                                }
                            } else {
                                for k in (40 - d)..=2 {
                                    if q >= k {
                                        halo(&rev, &bloom, t, j - k, q - k);
                                    }
                                    halo(&rev, &bloom, t, j + d + k, q + d + k);
                                    near += 2;
                                }
                            }
                            if let Some(x) = stamp_h {
                                near_ns += x.elapsed().as_nanos();
                            }
                        }
                    }
                }
                for &b in &touched {
                    dh[b as usize] = 0;
                }
                if let Some(x) = check {
                    probe_ns += x.elapsed().as_nanos();
                }
                continue;
            }
            let stamp = ((a * 40 + d) as u64) << 32;
            nodes.truncate(1);
            for (r, h) in ah.iter().enumerate() {
                let q = h.q() as usize;
                if q + d >= ends[q] {
                    continue;
                }
                for &(b, rb) in &rev[q + d] {
                    let head = &mut heads[b as usize];
                    let prev = if *head >= stamp { *head as u32 } else { 0 };
                    *head = stamp | nodes.len() as u64;
                    nodes.push((prev, r as u16, rb));
                }
            }
            // Each second position is distinct, so nodes <= 1 + qtotal.
            if let Some(x) = start {
                fill_ns += x.elapsed().as_nanos();
                posts += nodes.len() as u64 - 1;
            }
            let check = measure.then(Instant::now);
            for &pos in sites {
                let j = pos as usize;
                let b = t.words[j + d];
                if measure {
                    probes += (b != NONE) as u64;
                }
                let head = heads[b as usize];
                if head < stamp {
                    continue;
                }
                let mut id = head as u32;
                while id != 0 {
                    let (link, ra, rb) = nodes[id as usize];
                    id = link;
                    let q = ah[ra as usize].q() as usize;
                    let tick = (measure && (pairs & 127) == 23).then(Instant::now);
                    mark(t, j, ra as usize);
                    mark(t, j + d, rb as usize);
                    if let Some(timer) = tick {
                        mark_ns += timer.elapsed().as_nanos();
                        empty_ns += Instant::now().elapsed().as_nanos();
                        mark_n += 1;
                    }
                    if measure {
                        pairs += 1;
                    }
                    if fast && (5..=37).contains(&d) {
                        continue;
                    }
                    let sample = measure && (pairs & 127) == 0;
                    let stamp_h = sample.then(Instant::now);
                    if !fast {
                        for (s, p) in [(j, q), (j + d, q + d)] {
                            for k in [1usize, 2] {
                                halo(&rev, &bloom, t, s + k, p + k);
                                if p >= k {
                                    halo(&rev, &bloom, t, s - k, p - k);
                                }
                            }
                        }
                        near += 8;
                    } else if d <= 4 {
                        // Other offsets form another pair with the opposite endpoint.
                        halo(&rev, &bloom, t, j + 2, q + 2);
                        near += 1;
                        if d == 3 {
                            halo(&rev, &bloom, t, j + 1, q + 1);
                            near += 1;
                        }
                    } else {
                        for k in (40 - d)..=2 {
                            if q >= k {
                                halo(&rev, &bloom, t, j - k, q - k);
                            }
                            halo(&rev, &bloom, t, j + d + k, q + d + k);
                            near += 2;
                        }
                    }
                    if let Some(x) = stamp_h {
                        near_ns += x.elapsed().as_nanos();
                    }
                }
            }
            if let Some(x) = check {
                probe_ns += x.elapsed().as_nanos();
            }
        }
    }
    if measure {
        eprintln!("PAIR_A built=1 hits={hits} posts={posts} inspected={inspected} probes={probes} pairs={pairs} near={near} bitmap_max={} prep_ns={prep_ns} fill_ns={fill_ns} probe_ns={probe_ns} halo_sample_ns={near_ns} mark_n={mark_n} mark_sample_ns={mark_ns} empty_sample_ns={empty_ns}",total*8);
    }
    true
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn scan<K: XCell, F: FnMut(i32, i32, i32, i32, &mut DiagStruct)>(
    oid: usize,
    ctx: &[QueryContext],
    span: usize,
    whole: bool,
    l: &BlastAaLookupTable<K>,
    s: &[u8],
    n: usize,
    ring: &mut [DiagStruct],
    mask: i32,
    off: i32,
    window: i32,
    word: i32,
    mut candidate: F,
) {
    let m = mode();
    let measure = audit();
    let mut reason = "layout";
    if m != 0
        && whole
        && word == 3
        && window == 40
        && n >= 3
        && off >= 40
        && off as usize + n + 40 < 1 << 30
        && span <= 65535
        && ring.len() >= span + 40
        && ring.len() == mask as usize + 1
    {
        let done = TILE.with(|state| {
            let mut guard = state.borrow_mut();
            let Some(t) = guard.as_mut() else {
                reason = "no_tile";
                return false;
            };
            let Some(&(base, len)) = t.starts.get(oid.wrapping_sub(t.first)) else {
                reason = "oid";
                return false;
            };
            if base == 0 || len != n - 2 {
                reason = "alphabet";
                return false;
            }
            if t.ready.is_none() {
                t.ready = Some(build(t, l, ctx, span));
            }
            if t.ready != Some(true) {
                reason = "limits";
                return false;
            }
            let start = measure.then(Instant::now);
            let (mut kept, mut calls) = (0u64, 0u64);
            let (mut decode_ns, mut diag_ns, mut diag_n, mut empty) = (0u128, 0u128, 0u64, 0u128);
            for j in base..base + len {
                let k = key(t.words[j] as usize);
                if l.pv[k >> PV_ARRAY_BTS] & (1u32 << (k & PV_ARRAY_MASK)) == 0 {
                    continue;
                }
                let hits = l.backbone[k].hits(&l.overflow);
                for lane in 0..hits.len().div_ceil(64) {
                    let mut b = t.bits[t.ptr[j] as usize + lane];
                    while b != 0 {
                        let tick = (measure && (kept & 127) == 31).then(Instant::now);
                        let rank = lane * 64 + b.trailing_zeros() as usize;
                        b &= b - 1;
                        let q = hits[rank].q();
                        let x = (j - base) as i32;
                        let e = &mut ring[((q - x) & mask) as usize];
                        if measure {
                            kept += 1;
                        }
                        if let Some(timer) = tick {
                            decode_ns += timer.elapsed().as_nanos();
                        }
                        let before = tick.map(|_| Instant::now());
                        let pair = x_test_hit(e, x, off, window, word);
                        if let Some(timer) = before {
                            diag_ns += timer.elapsed().as_nanos();
                            empty += Instant::now().elapsed().as_nanos();
                            diag_n += 1;
                        }
                        if let Some((last, d)) = pair {
                            if measure {
                                calls += 1;
                            }
                            candidate(q, x, last, d, e);
                        }
                    }
                }
            }
            if let Some(timer) = start {
                eprintln!(
                    "PAIR_A subjects=1 kept={kept} calls={calls} diag_n={diag_n} decode_sample_ns={decode_ns} diag_sample_ns={diag_ns} blank_sample_ns={empty} replay_ns={}",
                    timer.elapsed().as_nanos()
                );
            }
            true
        });
        if done {
            return;
        }
    }
    if measure && m != 0 {
        eprintln!("PAIR_A fallback=1 {reason}=1");
    }
    x_scan_two_hit(l, s, n, ring, mask, off, window, word, candidate)
}
#[cfg(test)]
#[path = "pair_lab_tests.rs"]
mod tests;
