//! Block scan of the standard amino-acid lookup table's presence vector.
//! Candidate positions and indices stay in subject order. Each caller
//! decides how many hits fit in its output or extension buffer.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127

use super::{PV_ARRAY_BTS, PV_ARRAY_MASK};
use std::mem::MaybeUninit;

/// Subject words looked at before their hits are copied.
pub(crate) const X_BLOCK: usize = 256;

/// The mask of a table of word size 3 and 5-bit letters.
const X_MASK_W3C5: usize = (1 << 15) - 1;

/// `x_candidates::<3, 5>` for the mask `X_MASK_W3C5`, as a
/// counted loop over the new letters with the candidate's position kept shifted: the same
/// rolling index (`ComputeTableIndexIncremental`), presence test and candidates.
#[inline(always)]
fn x_candidates_w3c5(
    subject: &[u8],
    pv: *const u32,
    block: (usize, usize),
    index: &mut usize,
    cand: &mut [MaybeUninit<u64>; X_BLOCK],
) -> usize {
    debug_assert!(block.0 <= block.1 && block.1 - block.0 < X_BLOCK && block.1 + 2 < subject.len());
    let words = block.1 - block.0 + 1;
    // SAFETY: the new letter of the word at `s` is `subject[s + 2]`, read for `s <= s_last`
    // as NCBI's loop reads it.
    let letters = unsafe { subject.as_ptr().add(block.0 + 2) };
    let out = cand.as_mut_ptr().cast::<u64>();
    let mut ix = *index;
    let mut n = 0usize;
    let mut position = (block.0 as u64) << 32;
    for k in 0..words {
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:121-127
        // SAFETY: as above.
        let new_char = unsafe { *letters.add(k) } as usize;
        ix = ((ix << 5) | new_char) & X_MASK_W3C5;
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57 (PV_TEST)
        // SAFETY: `ix` is masked to the backbone space the presence vector covers.
        let bit = (unsafe { *pv.add(ix >> PV_ARRAY_BTS) } >> (ix & PV_ARRAY_MASK)) & 1;
        // SAFETY: `n <= k < X_BLOCK`.
        unsafe { out.add(n).write(position | ix as u64) };
        n += bit as usize;
        position += 1 << 32;
    }
    *index = ix;
    n
}

/// Writes the candidates of the words `block.0 ..= block.1`
/// (`position << 32 | index`, the list's length advanced by the presence bit) and returns how
/// many; `index` is the rolling index of the word before `block.0` and becomes that of
/// `block.1`. `table` = (word size, letter width, mask); `pv` is the table's presence vector.
/// The words read are those of NCBI's loop over the same positions (`subject[s + word size - 1]`
/// for every `s` of the block), which the caller's subject must hold.
#[inline(always)]
pub(crate) fn x_block_candidates(
    subject: &[u8],
    pv: *const u32,
    table: (usize, usize, usize),
    block: (usize, usize),
    index: &mut usize,
    cand: &mut [MaybeUninit<u64>; X_BLOCK],
) -> usize {
    // tblastn's and blastx's table (word size 3, 5-bit letters) with the shifts and the mask as
    // constants.
    if table.0 == 3 && table.1 == 5 && table.2 == X_MASK_W3C5 {
        x_candidates_w3c5(subject, pv, block, index, cand)
    } else if table.0 == 3 && table.1 == 5 {
        x_candidates::<3, 5>(subject, pv, table, block, index, cand)
    } else {
        x_candidates::<0, 0>(subject, pv, table, block, index, cand)
    }
}

/// [`x_block_candidates`] for one table shape. `WORD` and
/// `CHARSIZE` are the table's word size and letter width when known at compile time, 0 to read
/// them from `table` (word size, letter width, mask).
#[inline(always)]
fn x_candidates<const WORD: usize, const CHARSIZE: usize>(
    subject: &[u8],
    pv: *const u32,
    table: (usize, usize, usize),
    block: (usize, usize),
    index: &mut usize,
    cand: &mut [MaybeUninit<u64>; X_BLOCK],
) -> usize {
    let word_length = if WORD != 0 { WORD } else { table.0 };
    let charsize = if CHARSIZE != 0 { CHARSIZE } else { table.1 };
    let mask = table.2;
    let mut ix = *index;
    let mut n = 0usize;
    for s in block.0..=block.1 {
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:121-127
        // SAFETY: `s <= s_last`, the positions NCBI's loop reads.
        let new_char = unsafe { *subject.get_unchecked(s + word_length - 1) } as usize;
        ix = ((ix << charsize) | new_char) & mask;
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57 (PV_TEST)
        // SAFETY: `ix` is masked to the backbone space the presence vector covers.
        let bit = (unsafe { *pv.add(ix >> PV_ARRAY_BTS) } >> (ix & PV_ARRAY_MASK)) & 1;
        // SAFETY: `n <= s - block.0 < X_BLOCK`.
        unsafe {
            cand.get_unchecked_mut(n)
                .write(((s as u64) << 32) | ix as u64);
        }
        n += bit as usize;
    }
    *index = ix;
    n
}
