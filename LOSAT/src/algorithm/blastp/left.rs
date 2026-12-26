//! Experimental BLASTP-only scheduling. The reference result is committed
//! in the input order before returning to the diagonal scanner.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:512-606,804-921,1089-1158
use super::{
    best_of,
    left_walk::{self, Answer, Lane},
    two_hit, walk, BlastpTwoHitUngappedResult as Hit, BlastpUngappedData, OnceLock, XSentQuery,
    XSentSubject,
};
use crate::algorithm::common::diag_entry::DiagStruct;
use std::time::Instant;

#[derive(Clone, Copy, Default)]
pub(crate) struct Config {
    pub mode: u8,
    pub audit: bool,
}
pub(crate) fn config() -> Config {
    static C: OnceLock<Config> = OnceLock::new();
    *C.get_or_init(|| Config {
        mode: match std::env::var("LOSAT_X_LEFT").as_deref() {
            Ok("S") => 1,
            Ok("V1") => 2,
            Ok("V2") => 3,
            _ => 0,
        },
        audit: std::env::var("LOSAT_X_LEFT_AUDIT").as_deref() == Ok("1"),
    })
}
#[derive(Default)]
pub(crate) struct Audit {
    pub events: u64,
    hash: u64,
    result: u64,
    reads: [u64; 2],
    zeros: [u64; 2],
    right: u64,
    saved: u64,
    widths: [u64; 9],
    cells: [u64; 17],
    gap: [u64; 9],
    ll: [u64; 11],
    rl: [u64; 11],
    vector: u64,
    issued: u64,
    used: u64,
    tail: u64,
    pre: u64,
    nonempty: u64,
    ns: [u64; 7],
    sampled: u64,
    measured: u64,
    skipped: u64,
    eq: [u64; 3],
    pub active: bool,
    pub phase: usize,
}
fn mix(v: u64, n: u64) -> u64 {
    v.wrapping_mul(1099511628211) ^ n
}
pub(crate) fn digest(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0u64, |v, b| mix(v, *b as u64))
}
fn bucket(i: i32) -> usize {
    match i {
        0 => 0,
        1..=3 => 1,
        4..=7 => 2,
        8..=11 => 3,
        12..=15 => 4,
        16..=23 => 5,
        24..=31 => 6,
        32..=47 => 7,
        48..=63 => 8,
        64..=127 => 9,
        _ => 10,
    }
}
impl Audit {
    // No NCBI counterpart. These hashes include every event in scan order.
    pub fn record(
        &mut self,
        q: i32,
        s: i32,
        last: i32,
        x: i32,
        cut: i32,
        h: &Hit,
        d: &DiagStruct,
        offset: i32,
    ) {
        self.events += 1;
        for n in [q, s, last, x, cut] {
            self.hash = mix(self.hash, n as u32 as u64)
        }
        let b = &h.ungapped_data;
        for n in [
            b.q_start,
            b.s_start,
            b.length,
            b.score,
            h.right_extend as i32,
            h.s_last_off,
            (b.score >= cut) as i32,
            d.flag() as i32,
            d.last_hit().wrapping_sub(offset),
        ] {
            self.result = mix(self.result, n as u32 as u64)
        }
        self.saved += (b.score >= cut) as u64;
        if (-1..=1).contains(&(b.score - cut)) {
            self.eq[(1 + b.score - cut) as usize] += 1
        }
        self.right += h.right_extend as u64;
    }
    pub fn emit(&self, base: u64, oid: usize, chunk: bool, init: u64, late: u64) {
        eprintln!("LEFT qbase={} oid={} chunk={} events={} hash={} result={} init={} late={} active={} pre={} right={} saved={} reads={:?} zeros={:?} widths={:?} cells={:?} gap={:?} ll={:?} rl={:?} vector={} issued={} used={} tail={} nonempty={} ns={:?} sampled={} measured={} skipped={} nearcut={:?} workerbytes={} auditbytes={}",
        base,oid,chunk as u8,self.events,self.hash,self.result,init,late,self.active as u8,self.pre,self.right,self.saved,self.reads,self.zeros,self.widths,self.cells,self.gap,self.ll,self.rl,self.vector,self.issued,self.used,self.tail,self.nonempty,self.ns,self.sampled,self.measured,self.skipped,self.eq,std::mem::size_of::<Batch>()+std::mem::size_of::<[Answer;8]>(),std::mem::size_of::<Audit>());
    }
}

#[derive(Clone, Copy, Default)]
struct Item {
    q: i32,
    last: i32,
    cut: i32,
    idx: usize,
}
#[derive(Default)]
struct Batch {
    items: [Item; 8],
    lanes: [Lane; 8],
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1104-1122
#[inline(always)]
fn turn(q: &XSentQuery, s: XSentSubject<'_>, a: i32, b: i32, x: i32) -> Lane {
    let mut v = 0;
    let mut best = 0;
    for i in 1..=3 {
        let k = q.padded[a as usize + i] as usize | s.aa_seq[b as usize + i] as usize;
        v += q.keys[k];
        best = best.max(v);
    }
    let d = best_of(best).1 as i32;
    Lane {
        q: a + d,
        s: b + d,
        x,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-863,1137-1158
#[inline(always)]
fn finish(q: &XSentQuery, s: XSentSubject<'_>, p: Lane, a: Answer, last: i32) -> (Hit, i32) {
    let right = a.len >= p.s - (last + 3);
    let (best, len, end) = if right {
        // SAFETY: word and X were checked. p is at most the residue count;
        // adding one in the padded array can only reach the final sentinel.
        unsafe {
            walk::<true, u16>(
                q.keys.as_ptr(),
                q.padded.as_ptr().add(p.q as usize + 1),
                s.aa_seq.as_ptr().add(p.s as usize + 1),
                p.x,
                a.score,
            )
        }
    } else {
        (0, 0, 0)
    };
    (
        Hit {
            ungapped_data: BlastpUngappedData {
                q_start: p.q - a.len,
                s_start: p.s - a.len,
                length: a.len + len as i32,
                score: a.score.max(best),
            },
            right_extend: right,
            s_last_off: p.s + end as i32,
        },
        if right { end as i32 + 1 } else { 0 },
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:560-606,886-921,1089-1158
// Verification uses the original complete function, plus independent prefix
// arithmetic and the existing scalar walk to also compare its stopping point.
fn verify(
    q: &XSentQuery,
    s: XSentSubject<'_>,
    b: i32,
    t: Item,
    p: Lane,
    a: Answer,
    h: &Hit,
    d: &DiagStruct,
    offset: i32,
) {
    let (mut v, mut best, mut n) = (0, 0, 0);
    for i in 1..=3 {
        let idx = q.padded[(t.q + i) as usize] as usize | s.aa_seq[(b + i) as usize] as usize;
        v += ((q.keys[idx] + 1) >> 32) as i32;
        if v > best {
            best = v;
            n = i
        }
    }
    assert_eq!((p.q, p.s), (t.q + n, b + n));
    let mut lanes = [Lane::default(); 8];
    lanes[0] = p;
    // SAFETY: same validated X and offsets as below.
    let exact = unsafe { left_walk::run::<false>(q, s, &lanes, 1) }[0];
    assert_eq!(exact, a);
    let r = unsafe { two_hit(q, s, t.last + 3, b as usize, t.q as usize, p.x) }.unwrap();
    let view = |h: &Hit| {
        let u = &h.ungapped_data;
        (
            u.q_start,
            u.s_start,
            u.length,
            u.score,
            h.s_last_off,
            h.right_extend,
            u.score >= t.cut,
        )
    };
    assert_eq!(view(&r), view(h));
    let mut exp = DiagStruct::default();
    exp.set_flag(r.right_extend as u32);
    exp.set_last_hit(if r.right_extend {
        r.s_last_off - 2 + offset
    } else {
        b + offset
    });
    assert_eq!(d.raw_bits(), exp.raw_bits());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:516-606
// No pending entry survives a callback. Only integer indices are staged.
#[allow(clippy::too_many_arguments)]
#[inline(never)]
pub(crate) fn cell<const CHECK: bool>(
    cfg: Config,
    q: &XSentQuery,
    s: XSentSubject<'_>,
    hits: &[i32],
    b: i32,
    diag: &mut [DiagStruct],
    mask: i32,
    offset: i32,
    gaps: &[u64; 9],
    audit: &mut Audit,
    ctx: impl Fn(i32, i32) -> Option<(i32, i32)>,
    mut save: impl FnMut(i32, i32, &Hit),
) {
    if CHECK {
        audit.pre += hits.len() as u64;
        for (dst, src) in audit.gap.iter_mut().zip(gaps) {
            *dst += *src
        }
        if !hits.is_empty() {
            audit.nonempty += 1
        }
    }
    if hits.is_empty() {
        if CHECK {
            audit.cells[0] += 1
        }
        return;
    }
    let timed = CHECK && (b as usize).wrapping_add(audit.phase) % 32 == 0;
    let mut i = 0;
    let mut valid = 0usize;
    let mut batch = Batch::default();
    while i < hits.len() {
        let tic = timed.then(Instant::now);
        let mut n = 0;
        while i < hits.len() && n < 8 {
            let a = hits[i];
            i += 1;
            let idx = (a.wrapping_sub(b) & mask) as usize;
            let last = diag[idx].last_hit().wrapping_sub(offset);
            let Some((x, cut)) = ctx(a, b.wrapping_sub(last)) else {
                diag[idx].set_last_hit(b + offset);
                continue;
            };
            if a as usize + 3 > q.padded.len() - 2 || b as usize + 3 > s.aa_seq.len() - 2 {
                if CHECK {
                    audit.skipped += 1
                }
                continue;
            }
            debug_assert!((1..=127).contains(&x));
            batch.items[n] = Item {
                q: a,
                last,
                cut,
                idx,
            };
            batch.lanes[n] = turn(q, s, a, b, x);
            n += 1;
        }
        if n == 0 {
            break;
        }
        valid += n;
        // V2 varies just the partial-batch decision; in particular it does
        // not score a future residue to guess how long a lane will last.
        let vec = cfg.mode == 2 || (cfg.mode == 3 && n == 8);
        let start = timed.then(Instant::now);
        // SAFETY: x_left_cells is entered only on AVX2. The 3-letter word
        // fits and X is a checked context X. Each turn is within that word.
        let ans = unsafe {
            if vec {
                left_walk::run::<true>(q, s, &batch.lanes, n)
            } else {
                left_walk::run::<false>(q, s, &batch.lanes, n)
            }
        };
        if let Some(now) = start {
            std::hint::black_box(&ans);
            audit.ns[1] += now.elapsed().as_nanos() as u64;
            audit.ns[0] += now.duration_since(tic.unwrap()).as_nanos() as u64;
            audit.measured += 1;
            audit.sampled += n as u64;
            let empty = Instant::now();
            std::hint::black_box(&batch);
            audit.ns[2] += empty.elapsed().as_nanos() as u64;
        }
        if CHECK {
            audit.widths[n] += 1;
            if vec {
                audit.vector += n as u64;
                audit.issued += 8 * ans[..n].iter().map(|a| a.steps as u64).max().unwrap();
                audit.used += ans[..n].iter().map(|a| a.steps as u64).sum::<u64>();
            } else {
                audit.tail += n as u64
            }
        }
        for j in 0..n {
            let t = batch.items[j];
            let p = batch.lanes[j];
            let a = ans[j];
            let right = timed.then(Instant::now);
            let (h, r) = finish(q, s, p, a, t.last);
            if let Some(now) = right {
                std::hint::black_box(&h);
                audit.ns[3] += now.elapsed().as_nanos() as u64
            }
            let write = timed.then(Instant::now);
            if h.ungapped_data.score >= t.cut {
                save(t.q, b, &h);
            }
            let d = &mut diag[t.idx];
            if h.right_extend {
                d.set_flag(1);
                d.set_last_hit(h.s_last_off - 2 + offset)
            } else {
                d.set_last_hit(b + offset)
            }
            if let Some(now) = write {
                std::hint::black_box(d.raw_bits());
                audit.ns[4] += now.elapsed().as_nanos() as u64
            }
            if CHECK {
                verify(q, s, b, t, p, a, &h, d, offset);
                audit.record(t.q, b, t.last, p.x, t.cut, &h, d, offset);
                audit.ll[bucket(a.steps)] += 1;
                audit.rl[bucket(r)] += 1;
                audit.reads[0] += a.steps as u64;
                audit.reads[1] += r as u64;
                if a.steps > 0 {
                    let z = (p.q + 1 - a.steps) as usize;
                    audit.zeros[0] +=
                        (q.padded[z] == 0 || s.aa_seq[(p.s + 1 - a.steps) as usize] == 0) as u64;
                }
                if r > 0 {
                    audit.zeros[1] += (q.padded[(p.q + r) as usize] == 0
                        || s.aa_seq[(p.s + r) as usize] == 0)
                        as u64
                }
                if timed {
                    let st = Instant::now();
                    let mut sum = 0i64;
                    for k in 0..a.steps {
                        let idx = q.padded[(p.q - k) as usize] as usize
                            | s.aa_seq[(p.s - k) as usize] as usize;
                        sum = sum.wrapping_add(q.keys[idx]);
                    }
                    std::hint::black_box(sum);
                    audit.ns[5] += st.elapsed().as_nanos() as u64;
                    let blank = Instant::now();
                    std::hint::black_box(p);
                    audit.ns[6] += blank.elapsed().as_nanos() as u64;
                }
            }
        }
    }
    if CHECK {
        audit.cells[valid.min(16)] += 1
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921,1089-1158
// One sampled call replaces exactly one existing call. Measure the same
// pointer walk with a neighboring empty interval and retain the exact answer.
#[inline(never)]
pub(crate) fn probe(
    q: &XSentQuery,
    s: XSentSubject<'_>,
    a: i32,
    b: i32,
    last: i32,
    x: i32,
    audit: &mut Audit,
) -> Option<Hit> {
    if a as usize + 3 > q.padded.len() - 2 || b as usize + 3 > s.aa_seq.len() - 2 {
        return None;
    }
    let p = turn(q, s, a, b, x);
    let empty = Instant::now();
    std::hint::black_box((p.q, p.s, x));
    let clock = empty.elapsed().as_nanos() as u64;
    let start = Instant::now();
    let result = if p.q > 0 && p.s > 0 {
        // SAFETY: padded offsets point at the preceding residues and can
        // only decrement as far as the leading sentinel. X was checked.
        let (score, len, stop) = unsafe {
            walk::<false, u16>(
                q.keys.as_ptr(),
                q.padded.as_ptr().add(p.q as usize),
                s.aa_seq.as_ptr().add(p.s as usize),
                x,
                0,
            )
        };
        Answer {
            score,
            len: len as i32,
            steps: stop as i32 + 1,
        }
    } else {
        Answer::default()
    };
    std::hint::black_box(result);
    let ns = start.elapsed().as_nanos() as u64;
    // Avoid counting a descheduled thread as a long extension.
    if ns < 10000 && clock < 10000 {
        audit.ns[1] += ns;
        audit.ns[2] += clock;
        audit.measured += 1;
        audit.sampled += 1;
    } else {
        audit.skipped += 1
    }
    let (out, _) = finish(q, s, p, result, last);
    let expected = unsafe { two_hit(q, s, last + 3, b as usize, a as usize, x) }.unwrap();
    assert_eq!(expected, out);
    Some(out)
}
