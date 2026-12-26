//! Conservative early return for a two-hit extension with no right walk and no saved hit.
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-921,1089-1158

use super::{XSentQuery, XSentSubject};
use crate::algorithm::common::diag_entry::DiagStruct;
use std::cell::Cell;
use std::sync::OnceLock;

#[derive(Clone, Copy)]
pub(crate) struct Config {
    pub(crate) mode: u8,
    pub(crate) audit: bool,
}

// No NCBI counterpart. A research run chooses its arm once per process.
pub(crate) fn config() -> Config {
    static SETTINGS: OnceLock<Config> = OnceLock::new();
    *SETTINGS.get_or_init(|| Config {
        mode: match std::env::var("LOSAT_PAIR").as_deref() {
            Ok("b" | "ab") => 16,
            Ok("b2" | "ab2") => 32,
            Ok("b3" | "ab3" | "ab4" | "ab5") => 3,
            _ => 0,
        },
        audit: std::env::var("LOSAT_PAIR_AUDIT").as_deref() == Ok("1"),
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-921,1089-1158
// Starting at the best prefix end of word 2, the left walk reaches its start with score
// at most the best seen. A gap prefix summing to <= -X forces a stop by its last step.
// This step cannot improve the best (X > 0), even at the end of the gap. All scores so
// far are bounded by the sum of positive entries, which must be strictly below cutoff.
#[inline(always)]
fn probe(
    mode: u8,
    query: &XSentQuery,
    subject: XSentSubject<'_>,
    left: i32,
    s: usize,
    q: usize,
    x: i32,
    cutoff: i32,
) -> (bool, usize) {
    if left < 3
        || s < left as usize
        || s + 3 > subject.aa_seq.len() - 2
        || q + 3 > query.padded.len() - 2
        || x <= 0
    {
        return (false, 0);
    }
    let gap = s - left as usize;
    let n = if mode == 16 { 16 } else { gap.min(32) & !3 };
    if gap < n || n < 4 || q < gap + 3 {
        return (false, 0);
    }
    let qr = &query.padded[q + 1 - n..q + 4];
    let sr = &subject.aa_seq[s + 1 - n..s + 4];
    let at = |i: usize| ((query.keys[qr[i] as usize | sr[i] as usize] + 1) >> 32) as i32;
    let mut sum = 0i32;
    let mut bound = 0i32;
    if mode == 16 {
        for i in 0..16 {
            let t = at(i);
            sum += t;
            bound += t.max(0);
        }
        if sum > -x || bound >= cutoff {
            return (false, 16);
        }
        bound += at(16).max(0) + at(17).max(0) + at(18).max(0);
        return (bound < cutoff, 19);
    }
    // Check four new scores at a time. Defer the word scores until the first
    // successful drop test. If the upper bound already fails it cannot recover.
    for k in (4..=n).step_by(4) {
        for i in n - k..n - k + 4 {
            let t = at(i);
            sum += t;
            bound += t.max(0);
        }
        if bound >= cutoff {
            return (false, k);
        }
        if sum <= -x {
            bound += at(n).max(0) + at(n + 1).max(0) + at(n + 2).max(0);
            return (bound < cutoff, k + 3);
        }
    }
    (false, n)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:588-606,1089-1158
#[inline]
pub(crate) fn reject(
    cfg: Config,
    query: &XSentQuery,
    subject: XSentSubject<'_>,
    left: i32,
    s: usize,
    q: usize,
    x: i32,
    cutoff: i32,
    diag: &mut DiagStruct,
    next: i32,
) -> bool {
    let (skip, reads) = probe(cfg.mode, query, subject, left, s, q, x, cutoff);
    let before = *diag;
    if skip {
        diag.set_last_hit(next);
    }
    if cfg.audit {
        audit(
            query, subject, left, s, q, x, cutoff, before, *diag, next, skip, reads,
        );
    }
    skip
}

#[derive(Default, Clone, Copy)]
struct Counts {
    ext: u64,
    eligible: u64,
    skipped: u64,
    reads: u64,
    saved_walk: u64,
    total_walk: u64,
    checked: u64,
    reused: u64,
    replayed: u64,
    x_min: i32,
    x_max: i32,
    c_min: i32,
    c_max: i32,
}

struct Counter(Cell<Counts>);
thread_local! { static COUNTS: Counter = Counter(Cell::new(Counts::default())); }

impl Drop for Counter {
    fn drop(&mut self) {
        let v = self.0.get();
        if v.ext == 0 {
            return;
        }
        eprintln!("PAIR_B ext={} eligible={} skipped={} reads={} saved_walk={} total_walk={} checked={} x_min={} x_max={} c_min={} c_max={} reused={} replayed={}",
            v.ext, v.eligible, v.skipped, v.reads, v.saved_walk, v.total_walk, v.checked,
            v.x_min, v.x_max, v.c_min, v.c_max, v.reused, v.replayed);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-921,1089-1158
// A bounded scalar walk counts actual residue steps, excluding the sentinel and word scan.
fn walk_steps(
    query: &XSentQuery,
    subject: XSentSubject<'_>,
    left: i32,
    s: usize,
    q: usize,
    x: i32,
) -> (u64, i32, bool) {
    let qr = &query.padded[1..query.padded.len() - 1];
    let sr = &subject.aa_seq[1..subject.aa_seq.len() - 1];
    let score =
        |i: usize, j: usize| ((query.keys[qr[i] as usize | sr[j] as usize] + 1) >> 32) as i32;
    let (mut sum, mut best, mut prefix) = (0, 0, 0);
    for i in 0..3 {
        sum += score(q + i, s + i);
        if sum > best {
            best = sum;
            prefix = i + 1;
        }
    }
    let (a, b) = (q + prefix, s + prefix);
    let (mut sum, mut best, mut len, mut steps) = (0, 0, 0, 0u64);
    for i in 1..=a.min(b) {
        sum += score(a - i, b - i);
        steps += 1;
        if sum > best {
            best = sum;
            len = i;
        }
        if best - sum >= x {
            break;
        }
    }
    let right = len as i64 >= b as i64 - left as i64;
    if right {
        sum = best;
        for i in 0..(qr.len() - a).min(sr.len() - b) {
            sum += score(a + i, b + i);
            steps += 1;
            best = best.max(sum);
            if best - sum >= x || sum <= 0 {
                break;
            }
        }
    }
    (steps, best, right)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:588-606,1089-1158
#[cold]
fn audit(
    query: &XSentQuery,
    subject: XSentSubject<'_>,
    left: i32,
    s: usize,
    q: usize,
    x: i32,
    cutoff: i32,
    before: DiagStruct,
    after: DiagStruct,
    next: i32,
    skip: bool,
    reads: usize,
) {
    let (steps, best, right) = walk_steps(query, subject, left, s, q, x);
    if skip {
        // SAFETY: The sentinel kernel has already validated both buffers and X.
        let hit = unsafe { super::two_hit(query, subject, left, s, q, x) }.expect("valid seed");
        assert_eq!((hit.ungapped_data.score, hit.right_extend), (best, right));
        assert!(!right && best < cutoff);
        let mut expected = before;
        expected.set_last_hit(next);
        assert_eq!(after.raw_bits(), expected.raw_bits());
    }
    COUNTS.with(|counts| {
        let mut v = counts.0.get();
        if v.ext == 0 {
            v.x_min = x;
            v.x_max = x;
            v.c_min = cutoff;
            v.c_max = cutoff;
        }
        v.ext += 1;
        v.eligible += (reads != 0) as u64;
        v.reads += reads as u64;
        v.total_walk += steps;
        if skip {
            v.skipped += 1;
            v.checked += 1;
            v.saved_walk += steps;
        }
        v.x_min = v.x_min.min(x);
        v.x_max = v.x_max.max(x);
        v.c_min = v.c_min.min(cutoff);
        v.c_max = v.c_max.max(cutoff);
        counts.0.set(v);
    });
}

#[cfg(test)]
#[path = "bfilter_tests.rs"]
mod tests;

// No NCBI counterpart. A shared thread pool need not run destructors at process exit.
pub(crate) fn flush() {
    COUNTS.with(|counts| drop(Counter(Cell::new(counts.0.take()))));
}

use super::{BlastpTwoHitUngappedResult, BlastpUngappedData};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:588-606,804-921,1089-1158
// Keep the original walk inline and separate from the non-default arm. SAFETY: caller
// supplies the same checked buffers and X-drop as the sentinel extension.
#[inline(never)]
pub(crate) unsafe fn arm(
    cfg: Config,
    query: &XSentQuery,
    subject: XSentSubject<'_>,
    left: i32,
    s: usize,
    q: usize,
    x: i32,
    cutoff: i32,
    diag: &mut DiagStruct,
    next: i32,
) -> Option<BlastpTwoHitUngappedResult> {
    if cfg.mode != 3 {
        if reject(cfg, query, subject, left, s, q, x, cutoff, diag, next) {
            return None;
        }
        // SAFETY: unchanged inputs.
        return unsafe { super::two_hit(query, subject, left, s, q, x) };
    }
    if left < 3
        || s < left as usize + 16
        || q < 19
        || s + 3 > subject.aa_seq.len() - 2
        || q + 3 > query.padded.len() - 2
    {
        // SAFETY: unchanged inputs.
        let res = unsafe { super::two_hit(query, subject, left, s, q, x) };
        if cfg.audit && res.is_some() {
            audit(
                query, subject, left, s, q, x, cutoff, *diag, *diag, next, false, 0,
            );
        }
        return res;
    }
    let before = *diag;
    let qr = &query.padded[q - 15..q + 4];
    let sr = &subject.aa_seq[s - 15..s + 4];
    let mut k = [0i64; 19];
    for i in 0..19 {
        k[i] = query.keys[qr[i] as usize | sr[i] as usize];
    }
    // Every key is score * 2^32 - 1. The low-bit bias is -16 in the
    // first sum and between -19 and 0 in the positive sum. Thus the signed
    // comparisons below exactly implement <= -X and < C, including ties.
    let drop = i64::from(x) << 32;
    let sum = k[..16].iter().sum::<i64>();
    if sum <= -drop && k.iter().map(|&t| t.max(0)).sum::<i64>() + 19 < (i64::from(cutoff) << 32) {
        diag.set_last_hit(next);
        if cfg.audit {
            audit(
                query, subject, left, s, q, x, cutoff, before, *diag, next, true, 19,
            );
        }
        return None;
    }
    let word = 0i64
        .max(k[16])
        .max(k[16] + k[17])
        .max(k[16] + k[17] + k[18]);
    let prefix = super::best_of(word).1 as usize;
    let (a, b) = (q + prefix, s + prefix);
    let (mut current, mut best, mut reused) = (0i64, 0i64, 3u64);
    'left: {
        // The best prefix of the second word is replayed backwards, then the
        // same 16 gap scores. Start fresh matrix reads only beyond those 16.
        for &t in k[..16 + prefix].iter().rev() {
            current += t;
            reused += 1;
            best = best.max(current);
            if current + drop <= best {
                break 'left;
            }
        }
        for i in 17..=s.min(q) {
            let row = query.padded[q + 1 - i] as usize;
            current += query.keys[row | subject.aa_seq[s + 1 - i] as usize];
            best = best.max(current);
            if current + drop <= best {
                break 'left;
            }
        }
    }
    let (left_score, len) = super::best_of(best);
    let left_d = len as i32;
    let right_extend = left_d >= b as i32 - left;
    let (score, right_d, end) = if right_extend {
        // SAFETY: both starts are within the checked buffers or their final
        // sentinels. The score, word and X have the bounds of two_hit_in.
        unsafe {
            super::walk::<true, u16>(
                query.keys.as_ptr(),
                query.padded.as_ptr().add(a + 1),
                subject.aa_seq.as_ptr().add(b + 1),
                x,
                left_score,
            )
        }
    } else {
        (left_score, 0u32, 0usize)
    };
    let hit = BlastpTwoHitUngappedResult {
        ungapped_data: BlastpUngappedData {
            q_start: a as i32 - left_d,
            s_start: b as i32 - left_d,
            length: left_d + right_d as i32,
            score: left_score.max(score),
        },
        right_extend,
        s_last_off: (b + end) as i32,
    };
    if cfg.audit {
        // SAFETY: unchanged inputs.
        let reference =
            unsafe { super::two_hit(query, subject, left, s, q, x) }.expect("valid seed");
        assert_eq!(signature(&hit), signature(&reference));
        audit(
            query, subject, left, s, q, x, cutoff, before, *diag, next, false, 19,
        );
        COUNTS.with(|counts| {
            let mut v = counts.0.get();
            v.reused += reused;
            v.replayed += 1;
            counts.0.set(v);
        });
    }
    Some(hit)
}

// No NCBI counterpart. All fields of the original extension are checked.
fn signature(r: &BlastpTwoHitUngappedResult) -> (i32, i32, i32, i32, bool, i32) {
    let d = &r.ungapped_data;
    (
        d.q_start,
        d.s_start,
        d.length,
        d.score,
        r.right_extend,
        r.s_last_off,
    )
}
