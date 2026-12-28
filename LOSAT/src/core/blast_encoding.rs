//! BLAST Sequence Encoding
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c
//!            c++/src/algo/blast/core/blast_util.c
//!
//! This module provides the nucleotide encodings of NCBI BLAST that the engines use:
//! - IUPAC letters to BLASTNA codes (`encode_iupac_to_blastna`,
//!   `encode_iupac_to_blastna_into`) and to ncbi4na codes (`iupacna_to_ncbi4na`)
//! - resolution of an ambiguous ncbi4na letter with NCBI's `CRandom` (`utils::random_gen::NcbiRandom`,
//!   `resolve_ncbi4na_base`)
//! - the 2-bit packed subject (ncbi2na) built in one pass (`encode_subject_ncbi2na_packed`)
//!
//! Test-only (`#[cfg(test)]`): `resolve_ncbi4na_to_ncbi2na`, the two-pass form that is
//! the oracle of `encode_subject_ncbi2na_packed`.
//!
//! # Encoding Scheme (NCBI BLAST compatible)
//! - A = 0b00 (0)
//! - C = 0b01 (1)
//! - G = 0b10 (2)
//! - T/U = 0b11 (3)
//!
//! # Packing Order
//! 4 nucleotides are packed into each byte, most significant bits first:
//! - Base 0: bits 6-7 (shift 6)
//! - Base 1: bits 4-5 (shift 4)
//! - Base 2: bits 2-3 (shift 2)
//! - Base 3: bits 0-1 (shift 0)

use crate::utils::random_gen::NcbiRandom;

/// Compression ratio: 4 nucleotides per byte
pub const COMPRESSION_RATIO: usize = 4;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:85-93
const IUPACNA_TO_BLASTNA: [u8; 128] = [
    15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15,
    15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15,
    15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 0, 10, 1, 11, 15, 15, 2,
    12, 15, 15, 7, 15, 6, 14, 15, 15, 15, 4, 9, 3, 15, 13, 8, 15, 5, 15, 15, 15, 15, 15, 15, 15,
    15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15,
    15, 15, 15, 15, 15, 15, 15,
];

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:85-93
const IUPACNA_TO_BLASTNA_FULL: [u8; 256] = {
    let mut table = [15u8; 256];
    let mut i = 0usize;
    while i < 128 {
        table[i] = IUPACNA_TO_BLASTNA[i];
        i += 1;
    }
    let mut c = b'a';
    while c <= b'z' {
        table[c as usize] = table[(c - 32) as usize];
        c += 1;
    }
    table
};

// No NCBI counterpart: every code written by the encoders below is one of the 16 BLASTNA codes
// (`utils/x_xdrop_ntso.rs` looks a query letter up in tables of 16 scores without a test).
const _: () = {
    let mut i = 0usize;
    while i < 256 {
        assert!(IUPACNA_TO_BLASTNA_FULL[i] < 16);
        i += 1;
    }
};

/// Encode an ASCII sequence to BLASTNA (IUPAC) codes (one base per byte).
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:85-93
pub fn encode_iupac_to_blastna(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &base in seq {
        out.push(IUPACNA_TO_BLASTNA_FULL[base as usize]);
    }
    out
}

/// `encode_iupac_to_blastna` into a caller-owned slice (`out.len() == seq.len()`), so the
/// search writes a context straight into its query buffer.
pub fn encode_iupac_to_blastna_into(seq: &[u8], out: &mut [u8]) {
    assert_eq!(seq.len(), out.len());
    for (slot, &base) in out.iter_mut().zip(seq) {
        *slot = IUPACNA_TO_BLASTNA_FULL[base as usize];
    }
}

/// The ncbi4na value of an IUPAC nucleotide letter, either case (bit 0 A, 1 C, 2 G, 3 T;
/// a gap is 0 and `N` 15), or `None` for another byte.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:424-425
pub fn iupacna_to_ncbi4na(letter: u8) -> Option<u8> {
    Some(match letter.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        b'M' => 3,
        b'R' => 5,
        b'S' => 6,
        b'V' => 7,
        b'W' => 9,
        b'Y' => 10,
        b'H' => 11,
        b'K' => 12,
        b'D' => 13,
        b'B' => 14,
        b'N' => 15,
        b'-' => 0,
        _ => return None,
    })
}

/// The ncbi2na codes (0 A, 1 C, 2 G, 3 T) of an ncbi4na sequence, as NCBI makes the
/// compressed subject that the preliminary search reads: each ambiguous letter becomes a
/// compatible base drawn from `CRandom` seeded with the length of the sequence.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:427-474
#[cfg(test)]
pub fn resolve_ncbi4na_to_ncbi2na(ncbi4na: &[u8]) -> Vec<u8> {
    let mut random = NcbiRandom::new(ncbi4na.len() as u32);
    ncbi4na
        .iter()
        .map(|&mask| resolve_ncbi4na_base(mask, &mut random))
        .collect()
}

/// The ncbi2na code of one ncbi4na code, an ambiguous one drawn from `random` (the next base
/// of `resolve_ncbi4na_to_ncbi2na`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:427-474 (above)
#[inline]
pub(crate) fn resolve_ncbi4na_base(mask: u8, random: &mut NcbiRandom) -> u8 {
    resolve_ncbi4na_with(mask, || random.get_rand())
}

/// `resolve_ncbi4na_base` with its draw from `CRandom` given by `draw`, which is called once for
/// an ambiguous code (any but 1, 2, 4 and 8) and not at all for the others. Of the draw only its
/// value `& 0x3` (codes 0 and 15) and `% count_ones` (2 or 3 bits) are read, so a draw and its
/// value `% 12` give the same base (12 is a multiple of 4, 3 and 2). TBLASTX resolves a record's
/// ambiguous letters on several threads from its draws taken in letter order beforehand
/// (`tblastx/subjects.rs`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:427-474 (above)
#[inline]
pub(crate) fn resolve_ncbi4na_with(mask: u8, draw: impl FnOnce() -> u32) -> u8 {
    match mask {
        1 => 0,
        2 => 1,
        4 => 2,
        8 => 3,
        0 | 15 => (draw() & 0x3) as u8,
        _ => {
            let mut pick = draw() % mask.count_ones();
            (0..4u8)
                .filter(|bit| mask & (1 << bit) != 0)
                .find(|_| {
                    let found = pick == 0;
                    pick = pick.wrapping_sub(1);
                    found
                })
                .unwrap_or(0)
        }
    }
}

/// The value of `UNAMBIGUOUS_NCBI2NA` for a byte that is not an unambiguous letter (the
/// one bit that no ncbi2na code has).
const AMBIGUOUS_LETTER: u8 = 4;

/// The ncbi2na code of each byte that is `A`, `C`, `G` or `T` in either case, and
/// `AMBIGUOUS_LETTER` for every other byte (`encode_subject_ncbi2na_packed`).
const UNAMBIGUOUS_NCBI2NA: [u8; 256] = {
    let mut table = [AMBIGUOUS_LETTER; 256];
    table[b'A' as usize] = 0;
    table[b'a' as usize] = 0;
    table[b'C' as usize] = 1;
    table[b'c' as usize] = 1;
    table[b'G' as usize] = 2;
    table[b'g' as usize] = 2;
    table[b'T' as usize] = 3;
    table[b't' as usize] = 3;
    table
};

/// A subject in packed ncbi2na (4 bases per byte, the remainder count in the last byte),
/// with its ambiguous letters resolved as NCBI resolves them (`resolve_ncbi4na_to_ncbi2na`).
/// The letters have been checked (IUPAC); another byte is read as `N`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:515-520
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1167-1194
///
/// The letters are read once: `A`, `C`, `G` and `T` through a table, the others as
/// `resolve_ncbi4na_to_ncbi2na` resolves their ncbi4na values, in order, from a `CRandom`
/// seeded with the length and made at the first of them (the generator is not drawn from
/// for unambiguous letters, so a subject without one needs none).
pub fn encode_subject_ncbi2na_packed(seq: &[u8]) -> Vec<u8> {
    let mut packed = Vec::with_capacity(subject_ncbi2na_packed_len(seq.len()));
    append_subject_ncbi2na_packed(seq, &mut packed);
    packed
}

/// The number of bytes of `length` letters in packed ncbi2na: one for every four letters and the
/// last one, which holds the remainder count; none without letters.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1167-1194
pub(crate) const fn subject_ncbi2na_packed_len(length: usize) -> usize {
    if length == 0 {
        0
    } else {
        length / COMPRESSION_RATIO + 1
    }
}

/// The letters that one call of `pack_groups` packs, a multiple of `COMPRESSION_RATIO`: few enough
/// that a chromosome is hundreds of calls, and enough that a call costs nothing beside its loop.
const PACK_BLOCK: usize = 1 << 16;

/// Appends `encode_subject_ncbi2na_packed` of `seq` to `packed`: as many bytes as
/// `subject_ncbi2na_packed_len` gives. `packed` is not reallocated if it has the room.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1167-1194
pub(crate) fn append_subject_ncbi2na_packed(seq: &[u8], packed: &mut Vec<u8>) {
    if seq.is_empty() {
        return;
    }
    let mut random: Option<NcbiRandom> = None;
    let (groups, remainder) = seq.split_at(seq.len() - seq.len() % COMPRESSION_RATIO);
    for letters in groups.chunks(PACK_BLOCK) {
        pack_groups(letters, seq.len(), &mut random, packed);
    }
    let mut last = remainder.len() as u8;
    for (index, &letter) in remainder.iter().enumerate() {
        last |= subject_ncbi2na_code(letter, seq.len(), &mut random) << (6 - 2 * index);
    }
    packed.push(last);
}

// No NCBI counterpart for the attribute: on wasm32 (LOSAT Web) a block of letters stays a call of
// its own. V8 switches a function from its baseline code (Liftoff) to its optimized code
// (TurboFan) only at a later call, never inside a running one, and in the baseline code every
// round of a loop writes the function's tier-up budget, one counter for all threads
// (`NativeModule::tiering_budgets_`). Threads that each packed a chromosome in one call wrote that
// counter to the end of it, and could be slower together than one thread alone. Other targets keep
// the compiler's choice.
/// Appends the packed bytes of `letters`, whole groups of four of a subject of `length` letters.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1167-1194
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn pack_groups(
    letters: &[u8],
    length: usize,
    random: &mut Option<NcbiRandom>,
    packed: &mut Vec<u8>,
) {
    packed.extend(letters.chunks_exact(COMPRESSION_RATIO).map(|group| {
        let first = UNAMBIGUOUS_NCBI2NA[group[0] as usize];
        let second = UNAMBIGUOUS_NCBI2NA[group[1] as usize];
        let third = UNAMBIGUOUS_NCBI2NA[group[2] as usize];
        let fourth = UNAMBIGUOUS_NCBI2NA[group[3] as usize];
        if (first | second | third | fourth) & AMBIGUOUS_LETTER == 0 {
            return (first << 6) | (second << 4) | (third << 2) | fourth;
        }
        pack_ambiguous_group(group, length, random)
    }));
}

/// The packed byte of `group`, four letters of a subject of `length` letters of which at least one
/// is ambiguous: the letters in order. It stays out of the loop of `pack_groups`, whose values then
/// fit in the registers of x86-64. Making the generator draws nothing from it.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1167-1194
#[inline(never)]
fn pack_ambiguous_group(group: &[u8], length: usize, random: &mut Option<NcbiRandom>) -> u8 {
    let random = random.get_or_insert_with(|| NcbiRandom::new(length as u32));
    group.iter().fold(0, |byte, &letter| {
        let mut code = UNAMBIGUOUS_NCBI2NA[letter as usize];
        if code == AMBIGUOUS_LETTER {
            code = resolve_ncbi4na_base(iupacna_to_ncbi4na(letter).unwrap_or(15), random);
        }
        (byte << 2) | code
    })
}

/// The ncbi2na code of the next letter of a subject of `length` letters; `random` is the
/// subject's generator, made at its first ambiguous letter.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:515-520
fn subject_ncbi2na_code(letter: u8, length: usize, random: &mut Option<NcbiRandom>) -> u8 {
    let code = UNAMBIGUOUS_NCBI2NA[letter as usize];
    if code != AMBIGUOUS_LETTER {
        return code;
    }
    let mask = iupacna_to_ncbi4na(letter).unwrap_or(15);
    let random = random.get_or_insert_with(|| NcbiRandom::new(length as u32));
    resolve_ncbi4na_base(mask, random)
}

#[cfg(test)]
#[path = "blast_encoding_tests.rs"]
mod tests;
