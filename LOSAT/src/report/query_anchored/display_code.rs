//! The display's translation of a nucleotide row (NCBI's `CAlnVec::TranslateNAToAA` with the
//! display table of `CGen_code_table`): the residue of each codon of 4-bit IUPAC codes, D/N, E/Q
//! and I/L merged, shared by the query-anchored reports, the tabular Seq-align counts and the
//! translated programs' pairwise rows.

use crate::utils::genetic_code::GeneticCode;

/// The 4-bit IUPAC code of a nucleotide as the display's translation table reads it
/// (`A` 1, `C` 2, `G` 4, `T` 8, ambiguity letters their union, `U` as `T`, `X` as `N`);
/// another byte is a gap (0), which translates to `X`.
///
/// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:94,97-112
#[cfg(test)]
fn display_base(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'U' => 8,
        b'X' => 15,
        upper => b"-ACMGRSVTWYHKDBN"
            .iter()
            .position(|&code| code == upper)
            .map_or(0, |code| code as u8),
    }
}

// No NCBI counterpart (the arrangement): `display_base` of every byte, on the plus strand and
// complemented for the minus strand (the bits reversed, as in `display_residue_scan`), for the
// display table (`display_table`). NCBI's `sm_BaseToIdx` (above) is the plus-strand table.
const fn display_base_table(minus: bool) -> [u8; 256] {
    let codes = b"-ACMGRSVTWYHKDBN";
    let mut table = [0u8; 256];
    let mut byte = 0;
    while byte < 256 {
        let upper = (byte as u8).to_ascii_uppercase();
        let mut mask = 0;
        if upper == b'U' {
            mask = 8;
        } else if upper == b'X' {
            mask = 15;
        } else {
            let mut code = 0;
            while code < codes.len() {
                if codes[code] == upper {
                    mask = code as u8;
                    break;
                }
                code += 1;
            }
        }
        if minus {
            mask = ((mask & 1) << 3) | ((mask & 2) << 1) | ((mask & 4) >> 1) | ((mask & 8) >> 3);
        }
        table[byte] = mask;
        byte += 1;
    }
    table
}

const DISPLAY_BASE_PLUS: [u8; 256] = display_base_table(false);
const DISPLAY_BASE_MINUS: [u8; 256] = display_base_table(true);

// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:94-112
// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:145-148
// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:170-209

// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:155-160
// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:228-231
pub(crate) fn display_codon(masks: [u8; 3], code: &crate::utils::genetic_code::GeneticCode) -> u8 {
    let expansions = [(1, 2), (2, 1), (4, 3), (8, 0)];
    let mut aa = 0;
    for (x, i) in expansions {
        if masks[0] & x == 0 {
            continue;
        }
        for (y, j) in expansions {
            if masks[1] & y == 0 {
                continue;
            }
            for (z, k) in expansions {
                if masks[2] & z == 0 {
                    continue;
                }
                let ch = code.table[16 * i + 4 * j + k];
                if aa == 0 {
                    aa = ch;
                } else if aa != ch {
                    aa = match (aa, ch) {
                        (b'B' | b'D' | b'N', b'D' | b'N') => b'B',
                        (b'Z' | b'E' | b'Q', b'E' | b'Q') => b'Z',
                        (b'J' | b'I' | b'L', b'I' | b'L') => b'J',
                        _ => b'X',
                    };
                }
            }
        }
    }
    if aa == 0 {
        b'X'
    } else {
        aa
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:155-160,228-231 (cited at
// `display_codon` above): NCBI's display reads the residue of a codon's state from a
// table (`m_AminoAcid`) that it fills once per code; `alnvec.cpp:911-918` (at
// `display_residue`) steps the state by the three bases.
/// The display's residue of each codon of 4-bit codes, at `(first << 8) | (second << 4) |
/// third`: `display_codon` of the 4,096 codons of `code`, made at the first use of the code and
/// kept for the process (`GeneticCode::display_slot`).
fn display_table(code: &GeneticCode) -> &'static [u8; 4096] {
    code.display_slot().get_or_init(|| {
        Box::new(std::array::from_fn(|codon| {
            let masks = [
                (codon >> 8) as u8,
                ((codon >> 4) & 15) as u8,
                (codon & 15) as u8,
            ];
            display_codon(masks, code)
        }))
    })
}

/// A genetic code as the display translates with it (`display_residue`): the code's table
/// (`display_table`; graduated 2026-10-27, the switch was `LOSAT_X_DISPTABLE`), looked up once for
/// many residues.
#[derive(Clone, Copy)]
pub(crate) struct DisplayCode {
    table: &'static [u8; 4096],
}

impl DisplayCode {
    pub(crate) fn new(code: &GeneticCode) -> Self {
        Self {
            table: display_table(code),
        }
    }

    /// `display_residue` with this code.
    pub(crate) fn residue(&self, sequence: &[u8], frame: i8, offset: usize) -> u8 {
        let table = self.table;
        let first = 3 * offset + frame.unsigned_abs() as usize - 1;
        let base = |i: usize| -> usize {
            if frame > 0 {
                DISPLAY_BASE_PLUS[sequence[first + i] as usize] as usize
            } else {
                DISPLAY_BASE_MINUS[sequence[sequence.len() - first - i - 1] as usize] as usize
            }
        };
        table[(base(0) << 8) | (base(1) << 4) | base(2)]
    }

    /// `CAlnVec::TranslateNAToAA` of the codons of `nucleotides` (IUPAC letters, whole codons), or
    /// of their reverse complement's when `minus` (the letters of a minus-strand row,
    /// `CAlnVec::GetSeqString`): `residue` of each codon of frame +1 or -1, the codons read in
    /// order, from the start or from the end, without `residue`'s offset arithmetic (the
    /// query-anchored reports, `report::query_anchored`, and the rows of a found Bioseq,
    /// `found_rows_into`). A slice that is not whole codons leaves its last letters on the plus
    /// strand and its first on the minus strand, as `residue` does.
    pub(crate) fn translate(&self, nucleotides: &[u8], minus: bool, out: &mut Vec<u8>) {
        let table = self.table;
        // `residue`'s codon of `first`, `second`, `third`, read on the strand of `bases`.
        let codon = |bases: &[u8; 256], first: u8, second: u8, third: u8| -> u8 {
            let base = |letter: u8| bases[letter as usize] as usize;
            table[(base(first) << 8) | (base(second) << 4) | base(third)]
        };
        if minus {
            out.extend(
                nucleotides
                    .rchunks_exact(3)
                    .map(|c| codon(&DISPLAY_BASE_MINUS, c[2], c[1], c[0])),
            );
        } else {
            out.extend(
                nucleotides
                    .chunks_exact(3)
                    .map(|c| codon(&DISPLAY_BASE_PLUS, c[0], c[1], c[2])),
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:292-302
// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:292-302
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:116-121
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:911-918
/// The displayed residue of codon `offset` of `frame` (+1..+3, -1..-3) of `sequence`: the
/// codon's bases read on the frame's strand (the IUPAC complement on the minus strand) and
/// translated with the display's table (`display_codon`, which merges D/N, E/Q and I/L).
#[cfg(test)]
pub(crate) fn display_residue(sequence: &[u8], frame: i8, offset: usize, code: &GeneticCode) -> u8 {
    DisplayCode::new(code).residue(sequence, frame, offset)
}

/// `display_residue` without the display table (what the display did before `LOSAT_X_DISPTABLE`
/// graduated): each base's code found in the IUPAC letters and the codon translated by
/// `display_codon`; the reference of the unit test of the table.
#[cfg(test)]
fn display_residue_scan(sequence: &[u8], frame: i8, offset: usize, code: &GeneticCode) -> u8 {
    let first = 3 * offset + frame.unsigned_abs() as usize - 1;
    let masks = std::array::from_fn(|i| {
        if frame > 0 {
            display_base(sequence[first + i])
        } else {
            // The complement reverses the bits of the 4-bit code (A <-> T, C <-> G).
            let mask = display_base(sequence[sequence.len() - first - i - 1]);
            ((mask & 1) << 3) | ((mask & 2) << 1) | ((mask & 4) >> 1) | ((mask & 8) >> 3)
        }
    });
    display_codon(masks, code)
}

#[cfg(test)]
#[path = "display_code_tests.rs"]
mod tests;
