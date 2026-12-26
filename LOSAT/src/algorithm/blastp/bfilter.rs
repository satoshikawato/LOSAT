//! Conservative early return for a two-hit extension with no right walk and no saved hit.
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-921,1089-1158

use super::{XSentQuery, XSentSubject};
use crate::algorithm::common::diag_entry::DiagStruct;
use std::cell::Cell;
use std::sync::OnceLock;

#[derive(Clone, Copy)]
pub(crate) struct Config {
    pub(crate) mode: u8,
    audit: bool,
}

// No NCBI counterpart. A research run chooses its arm once per process.
pub(crate) fn config() -> Config {
    static SETTINGS: OnceLock<Config> = OnceLock::new();
    *SETTINGS.get_or_init(|| Config {
        mode: match std::env::var("LOSAT_PAIR").as_deref() {
            Ok("b" | "ab") => 16,
            Ok("b2" | "ab2") => 32,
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
    mode: u8, query: &XSentQuery, subject: XSentSubject<'_>, left: i32,
    s: usize, q: usize, x: i32, cutoff: i32,
) -> (bool, usize) {
    if left < 3 || s < left as usize || s + 3 > subject.aa_seq.len() - 2
        || q + 3 > query.padded.len() - 2 || x <= 0 {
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
        for i in n-k..n-k+4 {
            let t = at(i);
            sum += t;
            bound += t.max(0);
        }
        if bound >= cutoff {
            return (false, k);
        }
        if sum <= -x {
            bound += at(n).max(0) + at(n+1).max(0) + at(n+2).max(0);
            return (bound < cutoff, k + 3);
        }
    }
    (false, n)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:588-606,1089-1158
#[inline]
pub(crate) fn reject(
    cfg: Config, query: &XSentQuery, subject: XSentSubject<'_>, left: i32,
    s: usize, q: usize, x: i32, cutoff: i32, diag: &mut DiagStruct, next: i32,
) -> bool {
    let (skip, reads) = probe(cfg.mode, query, subject, left, s, q, x, cutoff);
    let before = *diag;
    if skip {
        diag.set_last_hit(next);
    }
    if cfg.audit {
        audit(query, subject, left, s, q, x, cutoff, before, *diag, next, skip, reads);
    }
    skip
}

#[derive(Default, Clone, Copy)]
struct Counts {
    ext: u64, eligible: u64, skipped: u64, reads: u64, saved_walk: u64, total_walk: u64,
    checked: u64, x_min: i32, x_max: i32, c_min: i32, c_max: i32,
}

struct Counter(Cell<Counts>);
thread_local! { static COUNTS: Counter = Counter(Cell::new(Counts::default())); }

impl Drop for Counter {
    fn drop(&mut self) {
        let v = self.0.get();
        eprintln!("PAIR_B ext={} eligible={} skipped={} reads={} saved_walk={} total_walk={} checked={} x_min={} x_max={} c_min={} c_max={}",
            v.ext, v.eligible, v.skipped, v.reads, v.saved_walk, v.total_walk, v.checked,
            v.x_min, v.x_max, v.c_min, v.c_max);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-921,1089-1158
// A bounded scalar walk counts actual residue steps, excluding the sentinel and word scan.
fn walk_steps(query: &XSentQuery, subject: XSentSubject<'_>, left: i32,
              s: usize, q: usize, x: i32) -> (u64, i32, bool) {
    let qr = &query.padded[1..query.padded.len()-1];
    let sr = &subject.aa_seq[1..subject.aa_seq.len()-1];
    let score = |i: usize, j: usize| ((query.keys[qr[i] as usize | sr[j] as usize] + 1) >> 32) as i32;
    let (mut sum, mut best, mut prefix) = (0, 0, 0);
    for i in 0..3 {
        sum += score(q+i, s+i);
        if sum > best {
            best = sum;
            prefix = i+1;
        }
    }
    let (a, b) = (q+prefix, s+prefix);
    let (mut sum, mut best, mut len, mut steps) = (0, 0, 0, 0u64);
    for i in 1..=a.min(b) {
        sum += score(a-i, b-i);
        steps += 1;
        if sum > best {
            best = sum;
            len = i;
        }
        if best - sum >= x { break; }
    }
    let right = len as i64 >= b as i64 - left as i64;
    if right {
        sum = best;
        for i in 0..(qr.len()-a).min(sr.len()-b) {
            sum += score(a+i, b+i);
            steps += 1;
            best = best.max(sum);
            if best - sum >= x || sum <= 0 { break; }
        }
    }
    (steps, best, right)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:588-606,1089-1158
#[cold]
fn audit(query: &XSentQuery, subject: XSentSubject<'_>, left: i32, s: usize, q: usize,
         x: i32, cutoff: i32, before: DiagStruct, after: DiagStruct,
         next: i32, skip: bool, reads: usize) {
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
