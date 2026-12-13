//! A three-letter lookup occurrence fixes both words of the second hit.
//! Store one byte per occurrence to resume the left walk *after* the word.
//! The subject position, prior diagonal, context boundary, X-drop, cutoffs,
//! and the decision to extend right all remain live search inputs.

use super::*;
use crate::algorithm::common::x_key_walk::{best_of, walk, KeyTable};
use crate::algorithm::tblastx::extension::get_score;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1158
// The rightmost step of the seed walk is chosen by a strict improvement
// over zero. Its reverse walk then visits that prefix from right to left.
// The low half of a key counts steps down, so that a tie keeps the first
// maximum in each of those *different* orders (common/x_key_walk.rs).
#[derive(Default, Clone, Copy, Debug, Eq, PartialEq)]
struct Start {
    current: i64,
    best: i64,
}

impl Start {
    fn of(scores: [i32; 3]) -> Self {
        let mut sum = 0;
        let mut best = 0;
        let mut end = 0;
        for (i, &score) in scores.iter().enumerate() {
            sum += score;
            if sum > best {
                best = sum;
                end = i + 1;
            }
        }
        let mut state = Self::default();
        for &score in scores[..end].iter().rev() {
            state.current += (i64::from(score) << 32) - 1;
            state.best = state.best.max(state.current);
        }
        state
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
// A zero index means the scalar extension. The 4-bit score alphabet covers
// -4..11. Its triples with total >= 2 have 252 distinct reverse states.
// Keep the key table of x_two_hit_fast's sentinel walks, including its
// -128 stopping score. Its remaining scores are the live BLOSUM62 scores.
struct Tables {
    codes: [u8; 4096],
    states: [Start; 256],
    keys: KeyTable,
}

impl Tables {
    fn shared() -> &'static Self {
        static TABLES: OnceLock<Tables> = OnceLock::new();
        TABLES.get_or_init(|| {
            let mut tables = Self {
                codes: [0; 4096],
                states: [Start::default(); 256],
                keys: [0; 1024],
            };
            for (i, key) in tables.keys.iter_mut().enumerate() {
                let score = get_score((i >> 5) as u8, (i & 31) as u8);
                *key = (i64::from(score.max(-128)) << 32) - 1;
            }
            let mut n = 1;
            for (i, code) in tables.codes.iter_mut().enumerate() {
                let i = i as i32;
                let scores = [(i >> 8) - 4, ((i >> 4) & 15) - 4, (i & 15) - 4];
                if scores.iter().sum::<i32>() < 2 {
                    continue;
                }
                let state = Start::of(scores);
                let slot = tables.states[..n].iter().position(|&v| v == state);
                *code = match slot {
                    Some(at) => at as u8,
                    None => {
                        tables.states[n] = state;
                        n += 1;
                        (n - 1) as u8
                    }
                };
            }
            tables
        })
    }

    #[inline]
    fn code(&self, query: &[u8], word: [u8; 3]) -> u8 {
        debug_assert_eq!(query.len(), 3);
        let mut at = 0usize;
        for (&q, s) in query.iter().zip(word) {
            let v = (get_score(q, s) + 4) as usize;
            if v >= 16 {
                return 0;
            }
            at = (at << 4) | v;
        }
        self.codes[at]
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:337-360
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:219-243
// The position array remains the only list of diagonals to visit. Keep
// selectors separate so that non-candidates do not load them. Context
// numbers are relative to the group's first context, not the query file.
pub(super) struct Starts {
    table: &'static Tables,
    codes: Vec<u8>,
    first_ctx: usize,
    contexts: Vec<u8>,
}

impl Starts {
    pub(super) fn build<M: TbxScore>(
        chains: &ShortChains,
        q_min: u32,
        h: &XHitCtx<'_, M>,
    ) -> Option<Self> {
        let first_ctx = h.context_of(q_min);
        let last_ctx = h.context_of(q_min + chains.span as u32);
        u8::try_from(last_ctx.checked_sub(first_ctx)?).ok()?;
        let table = Tables::shared();
        let mut contexts = vec![0u8; chains.span + 1];
        let mut codes = Vec::with_capacity(chains.offsets.len());
        // A word may be scattered only if no two positions alias. Test
        // this once per table; repeated entries keep the ordered scanner.
        let mut seen = vec![u16::MAX; chains.span + 1];
        for (key, &run) in chains.directory.iter().enumerate() {
            if run == 0 {
                continue;
            }
            // A populated key is the exact subject triple, including
            // any ambiguity letter, against each individual query word.
            let word = [(key >> 10) as u8, ((key >> 5) & 31) as u8, (key & 31) as u8];
            if codes.len() != (run & START_MASK) as usize {
                return None;
            }
            for &offset in chains.hits(key) {
                let tag = &mut seen[usize::from(offset)];
                if *tag == key as u16 {
                    return None;
                }
                *tag = key as u16;
                let q = q_min + u32::from(offset);
                let idx = h.context_of(q);
                contexts[usize::from(offset)] = u8::try_from(idx.checked_sub(first_ctx)?).ok()?;
                let ctx = h.contexts.get(idx)?;
                let start = q.checked_sub(ctx.frame_base as u32)? as usize + 1;
                if start + 3 >= ctx.aa_seq.len() {
                    return None;
                }
                codes.push(table.code(&ctx.aa_seq[start..start + 3], word));
            }
        }
        if codes.len() != chains.offsets.len() {
            return None;
        }
        Some(Self {
            table,
            codes,
            first_ctx,
            contexts,
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
// Continue just before the second hit. A selected prefix ends in a
// strictly positive score, and at most two -4 steps follow it in reverse.
// Thus no selected prefix can have stopped for the supported X-drops.
// SAFETY: qp and sp point to the residues immediately before the word in
// zero-terminated buffers accepted for the sentinel walks, including the
// sentinel itself for a word starting at zero. X-drop is in 9..=127.
#[inline(always)]
unsafe fn finish_left(
    keys: &KeyTable,
    qp: *const u8,
    sp: *const u8,
    start: Start,
    dropoff: i32,
) -> (i32, u32) {
    let mut key = start.current;
    let mut best = start.best;
    let drop = i64::from(dropoff) << 32;
    let mut i = 0;
    loop {
        for _ in 0..2 {
            // SAFETY: the first zero makes the score fall by 128 and
            // stops this walk before the next read. Each code is <32.
            let step = unsafe {
                let row = usize::from(*qp.sub(i)) << 5;
                let col = usize::from(*sp.sub(i));
                *keys.get_unchecked(row | col)
            };
            key += step;
            best = best.max(key);
            if key + drop <= best {
                return best_of(best);
            }
            i += 1;
        }
    }
}

impl Starts {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-606
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1158
    // Called on an unmarked, non-overlapping hit inside the window. The
    // precomputed state replaces only the initial word and its reverse
    // prefix. The first hit changes the test for continuing to the right.
    #[allow(clippy::too_many_arguments)]
    #[inline(never)]
    fn candidate<M: TbxScore, S: XInitSink>(
        &self,
        old: u16,
        at: usize,
        offset: u16,
        q_min: u32,
        s: u32,
        h: &XHitCtx<'_, M>,
        sink: &mut S,
    ) -> u16 {
        let q = q_min + u32::from(offset);
        let idx = self.first_ctx + usize::from(self.contexts[usize::from(offset)]);
        let ctx = &h.contexts[idx];
        let reset = s + h.window as u32;
        let diff = reset - u32::from(old);
        if q.wrapping_sub(diff) < ctx.frame_base as u32 {
            return reset as u16;
        }
        let x_drop = h.x_dropoff_per_context[idx];
        let code = self.codes[at];
        if code == 0 || !(9..=127).contains(&x_drop) {
            return extend_short::<S, M, 3>(old, q, s, h, sink);
        }
        let state = self.table.states[usize::from(code)];
        let d = state.current.wrapping_neg() as u32;
        let local = (q - ctx.frame_base as u32) as usize;
        let sp = h.subject_sent.as_ptr();
        let qp = ctx.aa_seq.as_ptr();
        // SAFETY: only full sentinel units reach this path. The build
        // checked every query word; the scan enumerates whole subject
        // words. The buffers include a leading sentinel, so these are
        // the positions *before* the first residue of the word.
        let (left_score, left) = unsafe {
            finish_left(
                &self.table.keys,
                qp.add(local),
                sp.add(s as usize),
                state,
                x_drop,
            )
        };
        let right = left >= diff + d - 3;
        let (score, len, next) = if right {
            // SAFETY: d is the end of a prefix of 0..=3 residues.
            // The right walk can start on the trailing sentinel.
            // Subject length + window is <32768, so the score fits.
            let (best, len, end) = unsafe {
                walk::<true, u8>(
                    self.table.keys.as_ptr(),
                    qp.add(1 + local + d as usize),
                    sp.add(1 + (s + d) as usize),
                    x_drop,
                    left_score,
                )
            };
            // The flag clears at s_last_off - (wordsize - 1). A stop
            // before position two clears immediately, as in short_state.
            let stop = (s + d + end as u32).saturating_sub(2);
            (best, len, SHORT_FLAG | stop as u16)
        } else {
            (left_score, 0, reset as u16)
        };
        if score >= h.cutoff_scores[idx] {
            sink.push(InitHSP {
                q_start_absolute: (q + d - left) as i32,
                q_end_absolute: (q + d + len) as i32,
                s_start: (s + d - left) as i32,
                s_end: (s + d + len) as i32,
                q_seed_absolute: q as i32,
                s_seed: s as i32,
                score,
                ctx_idx: idx,
                s_f_idx: h.s_f_idx,
                q_idx: ctx.q_idx,
                s_idx: h.s_idx as u32,
                q_frame: ctx.frame,
                s_frame: h.s_frame,
                q_orig_len: ctx.orig_len,
                s_orig_len: h.s_len,
            });
        }
        next
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-552
// Four independent diagonals in the four 16-bit fields of a u64. Let L
// be the low 15 bits, either the previous hit + window or the reset
// position of a marked cell. Keep the old cell when L > s. Candidates
// are unmarked and also satisfy L <= s + window - 3. Both subtractions
// have a guard bit in each minuend, with subtrahends below 32768. Thus
// no borrow crosses a field. Each selected bit times 65535 produces a
// disjoint full-lane mask. Empty and marked cells follow the same rule.
const ONES: u64 = 0x0001_0001_0001_0001;
const FLAGS: u64 = ONES << 15;

#[derive(Clone, Copy)]
struct Sweep {
    first: u64,
    last: u64,
    reset: u64,
}

impl Sweep {
    #[inline(always)]
    fn new(s: u32, window: u32) -> Self {
        let reset = u64::from(s + window) * ONES;
        Self {
            first: u64::from(s + 1) * ONES,
            last: (reset - 3 * ONES) | FLAGS,
            reset,
        }
    }

    #[inline(always)]
    fn update(self, raw: u64) -> (u64, u64) {
        let low = raw & !FLAGS;
        let keep = ((low | FLAGS) - self.first) & FLAGS;
        let candidates = keep & (self.last - low) & !raw;
        let selected = (keep >> 15) * 65535;
        (self.reset ^ ((self.reset ^ raw) & selected), candidates)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-518
    // SAFETY: all four offsets are in diag and distinct. Each word has
    // a common s, so distinct offsets mean distinct unmasked diagonals.
    #[inline(always)]
    unsafe fn scatter(self, diag: &mut [u16], offsets: &[u16; 4]) -> u64 {
        let [a, b, c, d] = offsets.map(usize::from);
        // SAFETY: the caller checks all offsets before beginning a scan.
        let raw = unsafe {
            u64::from(*diag.get_unchecked(a))
                | (u64::from(*diag.get_unchecked(b)) << 16)
                | (u64::from(*diag.get_unchecked(c)) << 32)
                | (u64::from(*diag.get_unchecked(d)) << 48)
        };
        let (next, candidates) = self.update(raw);
        // SAFETY: same four checked positions. A candidate keeps its
        // old value for the full two-hit check in the ordered drain.
        unsafe {
            *diag.get_unchecked_mut(a) = next as u16;
            *diag.get_unchecked_mut(b) = (next >> 16) as u16;
            *diag.get_unchecked_mut(c) = (next >> 32) as u16;
            *diag.get_unchecked_mut(d) = (next >> 48) as u16;
        }
        candidates
    }
}

impl Starts {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-130
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-606
    // Every candidate reads and writes only its own cell. Drain in
    // increasing lane order and finish before the next subject word.
    // The X-drop extensions and HSP pushes are in original scan order.
    #[inline(never)]
    pub(super) fn scan<M: TbxScore, S: XInitSink>(
        &self,
        chains: &ShortChains,
        q_min: u32,
        h: &XHitCtx<'_, M>,
        diag: &mut [u16],
        sink: &mut S,
    ) {
        assert!(diag.len() >= chains.span + h.subject.len());
        let window = h.window as u32;
        for (s, word) in h.subject.windows(3).enumerate() {
            let key =
                (usize::from(word[0]) << 10) | (usize::from(word[1]) << 5) | usize::from(word[2]);
            let run = chains.directory[key];
            let first = (run & START_MASK) as usize;
            let count = (run >> START_BITS) as usize;
            let (quads, tail) = chains.offsets[first..first + count].as_chunks::<4>();
            let shifted = &mut diag[h.subject.len() - 1 - s..];
            let s = s as u32;
            let sweep = Sweep::new(s, window);
            for (k, quad) in quads.iter().enumerate() {
                // SAFETY: the group checked all offsets <= span, we
                // have at least span + 1 entries after the shift, and
                // Starts::build checked uniqueness within each chain.
                let mut pending = unsafe { sweep.scatter(shifted, quad) };
                while pending != 0 {
                    let lane = (pending.trailing_zeros() >> 4) as usize;
                    pending &= pending - 1;
                    let offset = quad[lane];
                    let cell = &mut shifted[usize::from(offset)];
                    let at = first + 4 * k + lane;
                    *cell = self.candidate(*cell, at, offset, q_min, s, h, sink);
                }
            }
            for (at, &offset) in (first + 4 * quads.len()..).zip(tail) {
                let cell = &mut shifted[usize::from(offset)];
                if flat_step(cell, s, window) {
                    *cell = self.candidate(*cell, at, offset, q_min, s, h, sink);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-552
    // Every state occurs in each of the four fields. Permute the other
    // fields so a borrow into the next lane will change its result.
    #[test]
    fn four_cells_match_the_ordered_state_machine() {
        for (s, window) in [(0, 4), (19, 40), (113, 200), (30000, 2767), (2, 32765)] {
            let sweep = Sweep::new(s, window);
            for i in 0..=u16::MAX {
                let mut cells = [i, !i, i.rotate_left(9), i.wrapping_mul(173)];
                let mut scalar = cells;
                let mut mask = 0;
                for (lane, at) in [3, 1, 0, 2].into_iter().enumerate() {
                    if flat_step(&mut scalar[at], s, window) {
                        mask |= 1u64 << (16 * lane + 15);
                    }
                }
                // SAFETY: the four distinct indices cover the array.
                let got = unsafe { sweep.scatter(&mut cells, &[3, 1, 0, 2]) };
                assert_eq!(got, mask);
                assert_eq!(cells, scalar);
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1158
    // Compute both maxima directly, including ties, for all score triples.
    #[test]
    fn all_word_starts_match_direct_forward_then_reverse() {
        let tables = Tables::shared();
        assert_eq!(tables.codes.iter().copied().max(), Some(252));
        for (i, &code) in tables.codes.iter().enumerate() {
            let i = i as i32;
            let values = [(i >> 8) - 4, ((i >> 4) & 15) - 4, (i & 15) - 4];
            let [a, b, c] = values;
            if a + b + c < 2 {
                assert_eq!(code, 0);
                continue;
            }
            let prefixes = [0, a, a + b, a + b + c];
            let maximum = *prefixes.iter().max().unwrap();
            let end = prefixes.iter().position(|&v| v == maximum).unwrap();
            let first = *prefixes[..=end].iter().min().unwrap();
            let start = prefixes[..=end].iter().rposition(|&v| v == first).unwrap();
            let stored = tables.states[usize::from(code)];
            assert_eq!(best_of(stored.current), (maximum, end as u32));
            assert_eq!(best_of(stored.best), (maximum - first, (end - start) as u32));
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
    // Compare continuation with complete left walks, using different
    // sentinel positions in the two buffers and mixed X-drop values.
    #[test]
    fn resuming_after_the_seed_preserves_left_score_and_length() {
        let tables = Tables::shared();
        let mut rng = 918273u32;
        let mut residue = || {
            rng = rng.wrapping_mul(1664525).wrapping_add(1013904223);
            ((rng >> 8) % 27 + 1) as u8
        };
        let mut tested = 0;
        for i in 0..4096 {
            let mut q = vec![0u8; 4 + i % 36];
            let mut s = vec![0u8; 4 + (i * 17) % 47];
            for c in q[1..].iter_mut().chain(&mut s[1..]) {
                *c = residue();
            }
            let a = q.len() - 3;
            let b = s.len() - 3;
            if i % 2 == 0 {
                s[b..].copy_from_slice(&q[a..]);
            }
            let word = [s[b], s[b + 1], s[b + 2]];
            let code = tables.code(&q[a..], word);
            if code == 0 {
                continue;
            }
            tested += 1;
            let state = tables.states[usize::from(code)];
            let d = best_of(state.current).1 as usize;
            for dropoff in [9, 15, 16, 32, 127] {
                // SAFETY: both arrays have a leading zero, all bytes
                // are <32, and the tested walks move to the left.
                let (reference, got) = unsafe {
                    let qp = q.as_ptr().add(a - 1);
                    let sp = s.as_ptr().add(b - 1);
                    let ptr = tables.keys.as_ptr();
                    let r = walk::<false, u8>(ptr, qp.add(d), sp.add(d), dropoff, 0);
                    let next = finish_left(&tables.keys, qp, sp, state, dropoff);
                    ((r.0, r.1), next)
                };
                assert_eq!(reference, got);
            }
        }
        assert!(tested > 1000);
    }
}
