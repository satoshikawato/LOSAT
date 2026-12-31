//! EXPERIMENT (LOSAT_X_MBFLANK, in the strict set: on unless it is `0`): a test of a lookup hit's
//! neighbouring letters before its run of query offsets is read.
//!
//! A pair of offsets goes on only where query and subject match over `word_length` letters around
//! the lookup word (the word extension: to the left first, what is missing to the right). Those
//! letters hold the lookup word and at least ceil((word_length - lut_word_length) / 2) letters on
//! one of its sides; the test takes `half` of them, that many up to 8 (`MAX_HALF`; megablast: 8 of
//! 16). So a subject word whose `half` letters to the left are beside no equal lookup word of the
//! query, nor its `half` letters to the right, has only pairs that the extension drops without a
//! trace, and its run need not be read. A query of 5.5 Mb hits a filled cell of the 4^12 at half the
//! steps over a database; the extension keeps 1 in 550 of those hits on a volume of
//! ref_prok_rep_genomes and 1 in 12 on one of core_nt.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1093-1140
//! (`s_BlastNaExtend`: `continue` for a pair whose left and right matches do not reach
//! `word_length`; nothing is written for it)
//!
//! That extension compares the query's own letters, so an ambiguous one matches nothing. The one of
//! NCBI's small-query table reads it as a base (`extension::SmallNaWord`); the table that stands for
//! that one lists its words in reading order and never has a packed head, so it has no marks.
//!
//! The table (`XFlanks`) has one 64-bit element per 4 positions of the word loop (2 bytes a
//! position). The lookup word chooses the element; the word with the letters of each side chooses
//! three of its bits. A bit set by another word lets a hit through that the extension then drops, as
//! it does without the test; no pair that the extension keeps is lost. A hit in the first `half`
//! letters or the last bytes of a subject goes through untested, and a run with diagnostics tests
//! none (they show the hits that the extension drops).

use super::x_mb_lookup_par::Words;
use super::{build_unmasked_ranges, BLAST2NA_MASK};
use crate::utils::x_hint::{prefetch, X_HINT};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::OnceLock;

/// No NCBI counterpart: reads LOSAT_X_MBFLANK once. It drops earlier the pairs that the word
/// extension drops and changes no value NCBI computes.
pub(crate) fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| {
        // (only the tile scan reads the marks)
        crate::utils::xswitch::on("LOSAT_X_MBFLANK")
            && crate::utils::xswitch::on("LOSAT_X_BNSCANTILE")
    })
}

/// No NCBI counterpart: bits of the table per position of the word loop.
const BITS_PER_POSITION: usize = 16;
/// No NCBI counterpart: the most letters of a side that are tested: with the longest lookup word
/// (12) and the first letter's place in its byte, both sides are in one eight-byte read.
const MAX_HALF: usize = 8;
/// No NCBI counterpart: the word starts that one job of a build on the pool marks.
const JOB: usize = 1 << 16;
/// No NCBI counterpart: the words between the prefetch of an element and its marks (`mark`).
const WAIT: usize = if X_HINT { 32 } else { 1 };
/// No NCBI counterpart: the multipliers of the hashes of `element` and `side_bits`.
const MULTIPLIER: u64 = 0x9E37_79B9_7F4A_7C15;
const SIDE_MULTIPLIER: u64 = 0xD6E8_FEB8_6659_FD93;

/// No NCBI counterpart: the marks of the query's lookup words with their neighbours (module
/// comment).
pub(crate) struct XFlanks {
    marks: Vec<u64>,
    half: u32,
    lut: u32,
}

/// No NCBI counterpart: the three bits of a lookup word with the letters of one side (`side`: 0
/// left, 1 right). At two bytes a position about 11 % of the hits of a 5.5 Mb query beside other
/// letters find all three set on a side (two bits: 14 %). (`SIDE_MULTIPLIER`: with `MULTIPLIER` the
/// words of one element would differ in their side's letters only.)
#[inline(always)]
fn side_bits(letters: u64, side: u64) -> u64 {
    let h = (letters << 1 | side).wrapping_mul(SIDE_MULTIPLIER);
    1u64 << (h >> 58) | 1u64 << (h >> 52 & 63) | 1u64 << (h >> 46 & 63)
}

/// No NCBI counterpart: the element of `len` that the lookup word `cell` chooses.
#[inline(always)]
fn element(cell: u64, len: usize) -> usize {
    (((cell.wrapping_mul(MULTIPLIER) >> 32) * len as u64) >> 32) as usize
}

impl XFlanks {
    /// No NCBI counterpart: the marks of the words of `each_word`'s loop (`x_bn_csr.rs`: the same
    /// ranges), or `None` when the word is no longer than the lookup word. `positions`: the positions
    /// of that loop. On the search pool when this thread runs in one.
    pub(super) fn build(words: &Words<'_>, positions: usize) -> Option<Self> {
        if words.word_length <= words.lut_word_length {
            return None;
        }
        let half = (words.word_length - words.lut_word_length)
            .div_ceil(2)
            .min(MAX_HALF);
        // (`element` takes a length below 2^32: 1.7e10 positions)
        let len = positions
            .saturating_mul(BITS_PER_POSITION)
            .div_ceil(64)
            .clamp(1, u32::MAX as usize);
        // (zeroed pages, as `vec![0u64; len]`; the marks of a build on the pool are set by all of
        // its threads)
        let mut marks = vec![0u64; len];
        let shared = as_atomic(&mut marks);
        // the runs of word starts of the word loop: (query, first start, end)
        let mut jobs = Vec::new();
        for (q, seq) in words.queries_blastna.iter().enumerate() {
            let masks = words.query_masks.get(q).map_or(&[][..], |m| m.as_slice());
            for (start, end) in build_unmasked_ranges(seq.len(), masks) {
                if end.saturating_sub(start) < words.word_length {
                    continue;
                }
                let starts_end = end + 1 - words.lut_word_length;
                let firsts = (start..starts_end).step_by(JOB);
                jobs.extend(firsts.map(|a| (q, a, (a + JOB).min(starts_end))));
            }
        }
        let lut = words.lut_word_length;
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        if super::x_mb_lookup_par::pool_threads().is_some() {
            use rayon::prelude::*;
            jobs.par_iter().for_each(|&(q, a, b)| {
                mark(words.queries_blastna[q], a, b, lut, half, shared, |e, m| {
                    e.fetch_or(m, Ordering::Relaxed);
                });
            });
            return Some(Self::of(marks, half, lut));
        }
        for &(q, a, b) in &jobs {
            mark(words.queries_blastna[q], a, b, lut, half, shared, |e, m| {
                // (one thread: no locked instruction)
                e.store(e.load(Ordering::Relaxed) | m, Ordering::Relaxed);
            });
        }
        Some(Self::of(marks, half, lut))
    }

    /// No NCBI counterpart: the finished table.
    fn of(marks: Vec<u64>, half: usize, lut: usize) -> Self {
        Self {
            marks,
            half: half as u32,
            lut: lut as u32,
        }
    }

    /// No NCBI counterpart: the word at `pos` with the letters of both sides, for `has`, its element
    /// brought in; `None` where the letters or the read leave the subject's bytes. (A right side that
    /// leaves the scan range is no match of the extension; the left side then has the letters.)
    #[inline(always)]
    pub(crate) fn look(&self, packed: &[u8], pos: usize) -> Option<XLook> {
        let (half, lut) = (self.half as usize, self.lut as usize);
        let first = pos.checked_sub(half)?;
        let &eight = packed.get(first / 4..)?.first_chunk::<8>()?;
        let wide = u64::from_be_bytes(eight) << (2 * (first % 4)) >> (64 - 2 * (lut + 2 * half));
        let cell = wide >> (2 * half) & ((1 << (2 * lut)) - 1);
        let at = element(cell, self.marks.len());
        prefetch(self.marks.as_ptr().wrapping_add(at));
        Some(XLook { at, wide })
    }

    /// No NCBI counterpart: whether the query may have the word with the same letters on one of its
    /// sides.
    #[inline(always)]
    pub(crate) fn has(&self, look: XLook) -> bool {
        let left = side_bits(look.wide >> (2 * self.half), 0);
        let right = side_bits(look.wide & ((1 << (2 * (self.lut + self.half))) - 1), 1);
        let marks = self.marks[look.at];
        (marks & left == left) | (marks & right == right)
    }

    /// No NCBI counterpart (tests only): the table's elements.
    #[cfg(test)]
    pub(super) fn marks(&self) -> &[u64] {
        &self.marks
    }
}

/// No NCBI counterpart: a subject word on its way through the test (`XFlanks::look`).
#[derive(Clone, Copy)]
pub(crate) struct XLook {
    at: usize,
    wide: u64,
}

/// No NCBI counterpart: the marks as the threads of a build set them.
fn as_atomic(marks: &mut [u64]) -> &[AtomicU64] {
    // SAFETY: `AtomicU64` has the size of `u64` and, on the targets that have it, an alignment that
    // the vector's allocation is checked for here; the exclusive borrow lasts as long as the result.
    let (head, all, tail) = unsafe { marks.align_to_mut::<AtomicU64>() };
    assert!(head.is_empty() && tail.is_empty());
    all
}

/// No NCBI counterpart: calls `set(element, bits)` once for each lookup word of `seq` that starts in
/// `a..b` and has a side, with the bits of both: a side whose `half` letters are in the sequence and none
/// of them ambiguous (others match no subject letters). The elements lie anywhere in the
/// table: each is asked for `WAIT` words before it is set.
#[inline(always)]
fn mark(
    seq: &[u8],
    a: usize,
    b: usize,
    lut: usize,
    half: usize,
    marks: &[AtomicU64],
    set: impl Fn(&AtomicU64, u64),
) {
    let n = lut + half;
    let all = (1u64 << (2 * n)) - 1;
    let (mut code, mut run) = (0u64, 0usize);
    // the left bits of the last words, by start, until their right letters are read
    let mut lefts = [0u64; MAX_HALF];
    // (no bits: a place not yet taken, and nothing to set: the threads of a build would share its line)
    let mut waiting = [(0usize, 0u64); WAIT];
    let mut next = 0;
    for i in a.saturating_sub(half)..b - 1 + n {
        // (a place past the end ends the run, as an ambiguous letter does)
        let base = seq.get(i).copied().unwrap_or(BLAST2NA_MASK);
        code = (code << 2 | u64::from(base & 3)) & all;
        run = if base & BLAST2NA_MASK == 0 {
            run + 1
        } else {
            0
        };
        let full = run >= n;
        // the last `n` letters: the word that starts at `i + 1 - n` and its right side ...
        if i + 1 >= a + n {
            let right = if full { side_bits(code, 1) } else { 0 };
            let bits = lefts[(i + 1 - n) % MAX_HALF] | right;
            if bits != 0 {
                let at = element(code >> (2 * half), marks.len());
                prefetch(marks.as_ptr().wrapping_add(at));
                let (at, bits) = std::mem::replace(&mut waiting[next % waiting.len()], (at, bits));
                if bits != 0 {
                    set(&marks[at], bits);
                }
                next += 1;
            }
        }
        // ... and a left side and the word that starts at `i + 1 - lut`
        if i + 1 >= a + lut {
            lefts[(i + 1 - lut) % MAX_HALF] = if full { side_bits(code, 0) } else { 0 };
        }
    }
    for (at, bits) in waiting {
        if bits != 0 {
            set(&marks[at], bits);
        }
    }
}

#[cfg(test)]
#[path = "x_mb_flank_tests.rs"]
mod tests;
