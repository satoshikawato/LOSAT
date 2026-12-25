//! Sequence representation and manipulation utilities
//!
//! This module provides efficient sequence representations for BLAST operations,
//! including the 2-bit packed nucleotide format used by NCBI BLAST.

pub mod packed_letters;
pub mod packed_subject;
pub(crate) mod stdaa_letters;
pub(crate) mod title;

// NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:3295-3317
/// The sequence lines of `CFastaOstream::x_WriteSequence`: lines of `width` letters, the
/// last one shorter, each ended by a line feed (none for no letters): blastdbcmd's FASTA
/// (`blastdbcmd::fasta`). `out` grows once, by the letters and their line feeds.
pub(crate) fn write_fasta_lines(letters: &[u8], width: u32, out: &mut Vec<u8>) {
    let mut lines = FastaLines::new(width);
    out.reserve(letters.len() + letters.len().div_ceil(lines.width));
    lines.write(letters, out);
    lines.end(out);
}

/// The lines of [`write_fasta_lines`] written as the letters come, a part at a time: the
/// queries and subjects of a search strategy (`report::archive::read::queries`), which go on to
/// a file a block at a time.
pub(crate) struct FastaLines {
    width: usize,
    /// The letters of the line being written.
    column: usize,
}

impl FastaLines {
    pub(crate) fn new(width: u32) -> Self {
        Self {
            width: width.max(1) as usize,
            column: 0,
        }
    }

    /// The next `letters` of the sequence, a line feed after each full line.
    pub(crate) fn write(&mut self, mut letters: &[u8], out: &mut Vec<u8>) {
        while !letters.is_empty() {
            let taken = (self.width - self.column).min(letters.len());
            out.extend_from_slice(&letters[..taken]);
            letters = &letters[taken..];
            self.column += taken;
            if self.column == self.width {
                out.push(b'\n');
                self.column = 0;
            }
        }
    }

    /// The end of the sequence: the line feed of a last line that is not full.
    pub(crate) fn end(self, out: &mut Vec<u8>) {
        if self.column > 0 {
            out.push(b'\n');
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:80-103
const NCBI4NA_TO_IUPACNA: [u8; 16] = [
    b'-', b'A', b'C', b'M', b'G', b'R', b'S', b'V', b'T', b'W', b'Y', b'H', b'K', b'D', b'B', b'N',
];
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:95-103
const IUPACNA_TO_NCBI4NA: [u8; 128] = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 1, 14, 2, 13, 0, 0, 4, 11, 0, 0, 12, 0, 3, 15, 0, 0, 0, 5, 6, 8, 0, 7, 9, 0, 10, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0,
];
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:812-819
const NCBI4NA_REV_COMP: [u8; 16] = [0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15];

/// Generate the reverse complement of a DNA sequence in IUPACNA.
/// Uses NCBI4NA bitmask mapping to preserve ambiguous base complements.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:977,989
/// NCBI takes both strands, in NCBI4NA, from sequence data that has no letter case
/// (the reader records lowercase as masks), so a lowercase input letter is the same
/// base as its uppercase form. `IUPACNA_TO_NCBI4NA` maps only uppercase letters, so
/// the letter is uppercased first; the result is uppercase.
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement_letter(b)).collect()
}

/// `reverse_complement` of `seq` in place (the same letters; for buffers that are reused).
pub fn reverse_complement_in_place(seq: &mut [u8]) {
    seq.reverse();
    for letter in seq {
        *letter = complement_letter(*letter);
    }
}

/// The complement of one letter, as `reverse_complement` writes it.
#[inline]
fn complement_letter(b: u8) -> u8 {
    let b = b.to_ascii_uppercase();
    let idx = if b < 128 {
        IUPACNA_TO_NCBI4NA[b as usize]
    } else {
        0
    };
    let rc = NCBI4NA_REV_COMP[idx as usize];
    NCBI4NA_TO_IUPACNA[rc as usize]
}

#[cfg(test)]
#[path = "tests.rs"]
mod tests;
