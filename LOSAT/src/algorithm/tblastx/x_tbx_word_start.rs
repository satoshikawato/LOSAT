//! A three-letter lookup occurrence fixes both words of the second hit.
//! Pack the relative position, context and reverse-prefix state together.
//! Only a candidate decodes the two selectors from the current record.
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
// Each occurrence fits one 32-bit load. The query offset is relative
// to q_min and the context number to the group's first context. No
// additional lookup by query offset or occurrence index is needed.
#[derive(Clone, Copy)]
#[repr(transparent)]
struct Entry(u32);

impl Entry {
    #[inline(always)]
    fn new(offset: u16, context: u8, code: u8) -> Self {
        let selectors = (u32::from(context) << 16) | (u32::from(code) << 24);
        Self(selectors | u32::from(offset))
    }

    #[inline(always)]
    fn offset(self) -> u16 {
        self.0 as u16
    }

    #[inline(always)]
    fn context(self) -> u8 {
        (self.0 >> 16) as u8
    }

    #[inline(always)]
    fn code(self) -> u8 {
        (self.0 >> 24) as u8
    }
}

pub(super) struct Starts {
    table: &'static Tables,
    entries: Vec<Entry>,
    first_ctx: usize,
    q_min: u32,
}

impl Starts {
    pub(super) fn new<M: TbxScore>(
        group: &XGroup,
        h: &XHitCtx<'_, M>,
        count: usize,
    ) -> Option<Self> {
        let first_ctx = h.context_of(group.q_min);
        let last_ctx = h.context_of(group.q_max);
        u8::try_from(last_ctx.checked_sub(first_ctx)?).ok()?;
        Some(Self {
            table: Tables::shared(),
            entries: Vec::with_capacity(count),
            first_ctx,
            q_min: group.q_min,
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:337-360
    // Append in lookup order, including repeated positions. A populated
    // key fixes the three subject codes against this individual position.
    pub(super) fn push<M: TbxScore>(
        &mut self,
        h: &XHitCtx<'_, M>,
        key: usize,
        q: u32,
        offset: u16,
    ) -> Option<()> {
        let idx = h.context_of(q);
        let rel = u8::try_from(idx.checked_sub(self.first_ctx)?).ok()?;
        let ctx = h.contexts.get(idx)?;
        let start = q.checked_sub(ctx.frame_base as u32)? as usize + 1;
        if start + 3 >= ctx.aa_seq.len() {
            return None;
        }
        let word = [(key >> 10) as u8, ((key >> 5) & 31) as u8, (key & 31) as u8];
        let code = self.table.code(&ctx.aa_seq[start..start + 3], word);
        self.entries.push(Entry::new(offset, rel, code));
        Some(())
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
    #[inline(never)]
    fn candidate<M: TbxScore, S: XInitSink>(
        &self,
        old: u16,
        entry: Entry,
        s: u32,
        h: &XHitCtx<'_, M>,
        sink: &mut S,
    ) -> u16 {
        let q = self.q_min + u32::from(entry.offset());
        let idx = self.first_ctx + usize::from(entry.context());
        let ctx = &h.contexts[idx];
        let reset = s + h.window as u32;
        let diff = reset - u32::from(old);
        if q.wrapping_sub(diff) < ctx.frame_base as u32 {
            return reset as u16;
        }
        let x_drop = h.x_dropoff_per_context[idx];
        let code = entry.code();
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
// Advance each diagonal exactly once in chain order. flat_step updates
// expired cells and leaves a candidate in its prior state. Resolve it
// before the next record even if both refer to the same position.
//
// SAFETY: the entries have been checked against the query span and
// diag includes that span plus at least one cell after the shift.
#[inline(always)]
unsafe fn visit(
    entries: &[Entry],
    diag: &mut [u16],
    s: u32,
    window: u32,
    mut resolve: impl FnMut(u16, Entry) -> u16,
) {
    for &entry in entries {
        // SAFETY: offset <= the checked span < diag.len().
        let cell = unsafe { diag.get_unchecked_mut(usize::from(entry.offset())) };
        if flat_step(cell, s, window) {
            *cell = resolve(*cell, entry);
        }
    }
}

impl Starts {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-130
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-606
    #[inline(never)]
    pub(super) fn scan<M: TbxScore, S: XInitSink>(
        &self,
        chains: &ShortChains,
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
            let entries = &self.entries[first..first + count];
            let shifted = &mut diag[h.subject.len() - 1 - s..];
            let s = s as u32;
            // SAFETY: ShortChains::build checked every offset <= span;
            // the assertion above leaves at least span + 1 cells.
            unsafe {
                visit(entries, shifted, s, window, |old, entry| {
                    self.candidate(old, entry, s, h, sink)
                });
            }
        }
    }
}

#[cfg(test)]
#[path = "x_tbx_word_start_tests.rs"]
mod tests;
