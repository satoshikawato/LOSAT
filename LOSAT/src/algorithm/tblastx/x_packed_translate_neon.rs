//! The 128-bit loops of `x_packed_translate.rs` (`LOSAT_X_TBNXLATE128`) on aarch64: 64
//! codons a step.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:584-596
//! NCBI's fast loop reads three bytes for four codons, and so does each lane here: `ld3` puts the
//! first, second and third byte of 16 such groups in three registers, three shifts give the residue
//! indexes of the four codons, `tbl` reads a table of 64 residues with one instruction, and `st4`
//! writes the four codons of each group side by side. As in the loops for x86-64 and wasm32, a step
//! starts at a codon whose first base is the first of a byte (codon `phase` is the first one), and
//! the reads and the tables are those of the word loop.

use super::{x_packed_codon, XCodonTables};
use core::arch::aarch64::*;

/// EXPERIMENT (LOSAT_X_TBNXLATE128): the residues of a phase's codons, codon `j` at `plus[j]`
/// with `PLUS` (forward table) and at `minus[codons - 1 - j]` with `MINUS` (reverse table), for the
/// groups of 64 codons from codon `phase` and the `phase` codons before them. Returns `64 *` the
/// groups (every codon below it is written; so are the `phase` codons after it).
///
/// # Safety
/// `plus` with `PLUS` and `minus` with `MINUS` have `codons` writable bytes.
#[inline(always)]
unsafe fn groups<const PLUS: bool, const MINUS: bool>(
    packed: &[u8],
    phase: usize,
    codons: usize,
    tables: &XCodonTables,
    plus: *mut u8,
    minus: *mut u8,
) -> usize {
    const BACKWARD: [u8; 16] = [15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0];
    let by_codons = codons.saturating_sub(phase) / 64;
    let by_bytes = packed.len().saturating_sub(phase) / 48;
    let steps = by_codons.min(by_bytes);
    if steps == 0 {
        return 0;
    }
    // SAFETY (the block): step `s` reads `packed[phase + 48 * s ..+ 48]` and the 64-byte tables and
    // writes `plus[j ..+ 64]` and `minus[codons - j - 64 ..+ 64]` for `j = phase + 64 * s` (`j + 64
    // <= codons`, their length). The codons `0..phase` are written after a step, so `phase < codons`,
    // at `plus[j]` and `minus[codons - 1 - j]`. NEON is a baseline feature of the target.
    unsafe {
        let forward = vld1q_u8_x4(tables.forward.as_ptr());
        let reverse = vld1q_u8_x4(tables.reverse.as_ptr());
        let backward = vld1q_u8(BACKWARD.as_ptr());
        let six = vdupq_n_u8(63);
        for step in 0..steps {
            let j = phase + 64 * step;
            let uint8x16x3_t(b0, b1, b2) = vld3q_u8(packed.as_ptr().add(phase + 48 * step));
            // the 24 bits of a lane's three bytes, six at a time from the highest
            let c0 = vshrq_n_u8::<2>(b0);
            let c1 = vandq_u8(vsliq_n_u8::<4>(vshrq_n_u8::<4>(b1), b0), six);
            let c2 = vandq_u8(vsliq_n_u8::<2>(vshrq_n_u8::<6>(b2), b1), six);
            let c3 = vandq_u8(b2, six);
            if PLUS {
                let residues = uint8x16x4_t(
                    vqtbl4q_u8(forward, c0),
                    vqtbl4q_u8(forward, c1),
                    vqtbl4q_u8(forward, c2),
                    vqtbl4q_u8(forward, c3),
                );
                vst4q_u8(plus.add(j), residues);
            }
            if MINUS {
                let look = |c| vqtbl1q_u8(vqtbl4q_u8(reverse, c), backward);
                let residues = uint8x16x4_t(look(c3), look(c2), look(c1), look(c0));
                vst4q_u8(minus.add(codons - j - 64), residues);
            }
        }
        for j in 0..phase {
            let codon = x_packed_codon(packed, phase + 3 * j);
            if PLUS {
                *plus.add(j) = tables.forward[codon];
            }
            if MINUS {
                *minus.add(codons - 1 - j) = tables.reverse[codon];
            }
        }
    }
    64 * steps
}

/// EXPERIMENT (LOSAT_X_TBNXLATE128): `x_phase_residues` for the codons [`groups`] reads; returns
/// their number without the last `phase`.
///
/// # Safety
/// None beyond the target's baseline (`unsafe` as the loop of the other targets).
pub(crate) unsafe fn x_phase_residues_w128(
    packed: &[u8],
    phase: usize,
    codons: usize,
    tables: &XCodonTables,
    plus: &mut [u8],
    minus: &mut [u8],
) -> usize {
    assert!(phase < 3 && plus.len() == codons && minus.len() == codons);
    let (plus, minus) = (plus.as_mut_ptr(), minus.as_mut_ptr());
    // SAFETY: both slices have `codons` bytes.
    unsafe { groups::<true, true>(packed, phase, codons, tables, plus, minus) }
}

/// EXPERIMENT (LOSAT_X_TBNXLATE128): `x_phase_one` for the codons [`groups`] reads; returns their
/// number without the last `phase`.
///
/// # Safety
/// None beyond the target's baseline (`unsafe` as the loop of the other targets).
pub(crate) unsafe fn x_phase_one_w128<const MINUS: bool>(
    packed: &[u8],
    phase: usize,
    codons: usize,
    tables: &XCodonTables,
    out: &mut [u8],
) -> usize {
    assert!(phase < 3 && out.len() == codons);
    let out = out.as_mut_ptr();
    // SAFETY: `out` has `codons` bytes; only the strand of `MINUS` is written.
    unsafe {
        if MINUS {
            groups::<false, true>(packed, phase, codons, tables, core::ptr::null_mut(), out)
        } else {
            groups::<true, false>(packed, phase, codons, tables, out, core::ptr::null_mut())
        }
    }
}
