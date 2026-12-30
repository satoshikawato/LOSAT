//! Protein sequence encoding helpers for BLASTP

use crate::algorithm::common::masks::combine_masks;
use crate::algorithm::common::masks::lowercase_runs;
use crate::algorithm::tblastx::translation::{OwnedFrame, QueryFrame};
use crate::utils::matrix::{aa_char_to_ncbistdaa, ncbistdaa};
use crate::utils::seg::{SegMasker, SegParams};

/// Encoded protein sequence in NCBISTDAA with leading and trailing sentinels.
#[derive(Debug, Clone)]
pub struct EncodedProtein {
    pub aa_seq: Vec<u8>,
    pub aa_len: usize,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:115-121
const ASCII: [char; 28] = [
    '-', 'A', 'B', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 'M', 'N', 'P', 'Q', 'R', 'S', 'T',
    'V', 'W', 'X', 'Y', 'Z', 'U', '*', 'O', 'J',
];

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:115-121
pub fn ncbistdaa_to_ascii(residue: u8) -> char {
    ASCII.get(residue as usize).copied().unwrap_or('X')
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:112-127
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:110-121
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:894-899
// The search and its statistics read pyrrolysine (O) as X; the reports show the input.
pub fn encode_protein_sequence(seq: &[u8]) -> EncodedProtein {
    encode_protein_marked(seq).0
}

/// The mark in `CODES` of a letter that its residue does not give back.
const OTHER: u8 = 0x80;

/// The residue that the search reads for each byte, marked (`OTHER`) where `ncbistdaa_to_ascii`
/// does not give the letter back.
const CODES: [u8; 256] = {
    let mut codes = [0; 256];
    let mut byte = 0;
    while byte < 256 {
        let upper = (byte as u8).to_ascii_uppercase();
        codes[byte] = if upper == b'O' {
            aa_char_to_ncbistdaa(b'X') | OTHER
        } else {
            let residue = aa_char_to_ncbistdaa(upper);
            if ASCII[residue as usize] as u32 == upper as u32 {
                residue
            } else {
                residue | OTHER
            }
        };
        byte += 1;
    }
    codes
};

/// `encode_protein_sequence`, and whether a letter is one that its residue does not give back: O,
/// or a byte that is no protein letter.
pub(crate) fn encode_protein_marked(seq: &[u8]) -> (EncodedProtein, bool) {
    let mut marks = 0;
    let mut aa_seq = Vec::with_capacity(seq.len() + 2);
    aa_seq.push(0);
    aa_seq.extend(seq.iter().map(|&letter| {
        let code = CODES[usize::from(letter)];
        marks |= code;
        code & !OTHER
    }));
    aa_seq.push(0);
    let encoded = EncodedProtein {
        aa_seq,
        aa_len: seq.len(),
    };
    (encoded, marks & OTHER != 0)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:382-385
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1381-1382
//
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:72-77,83-84
pub fn encode_protein_query_frame_with_seg(seq: &[u8], seg: Option<&SegParams>) -> QueryFrame {
    encode_query_frame::<false>(seq, seg, false).into()
}

/// As `encode_protein_query_frame_with_seg`, and with LOSAT_TIMING the encoding and the SEG are
/// added to the common line's `encode` and `seg` (utils/xtiming.rs). For the drivers' query
/// preparation on the calling thread only, not for per-subject work.
pub fn encode_protein_query_frame_with_seg_timed(
    seq: &[u8],
    seg: Option<&SegParams>,
) -> QueryFrame {
    encode_query_frame::<false>(seq, seg, true).into()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:621-624
/// The query frame of a BLASTP search with `-soft_masking true` (`mask_at_hash`): as
/// `encode_protein_query_frame_with_seg` (`_timed` with `timed`), the SEG intervals kept in
/// `seg_masks` for the lookup table and the reports, but the letters left as they are (no X, no
/// `aa_seq_nomask`), so the extensions, the Karlin blocks and the composition read the query.
pub fn encode_protein_query_frame_soft_masked(
    seq: &[u8],
    seg: Option<&SegParams>,
    timed: bool,
) -> QueryFrame {
    encode_query_frame::<true>(seq, seg, timed).into()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1239-1256
/// The query frame of a BLASTP search with `-lcase_masking`: its SEG intervals (none without
/// `-seg`) and its lower-case runs in `seg_masks`, combined as NCBI combines them. Without `soft`
/// the frame keeps an unmasked copy and its masked letters become X. Cold and out of line (no NCBI
/// counterpart: code placement only), so that the callers keep the default path's code.
#[cold]
#[inline(never)]
pub fn encode_protein_query_frame_lcase(
    seq: &[u8],
    seg: Option<&SegParams>,
    soft: bool,
    timed: bool,
) -> QueryFrame {
    let mut frame = encode_query_frame::<true>(seq, seg, timed);
    // SEG's intervals first, as `BlastSeqLocAppend` of `lcase_mask_slp` to `filter_out`: the sort
    // of `BlastSeqLocCombine` compares only the left ends, and a one-letter run on the first letter
    // of a SEG interval is merged only in this order (the results' masks).
    let mut masks: Vec<(i32, i32)> = frame
        .seg_masks
        .iter()
        .map(|&(start, end)| (start as i32, end as i32 - 1))
        .collect();
    masks.extend(lowercase_runs(seq));
    frame.seg_masks = combine_masks(masks)
        .into_iter()
        .map(|(from, to)| (from as usize, to as usize + 1))
        .collect();
    if !soft && !frame.seg_masks.is_empty() {
        frame.aa_seq_nomask = Some(frame.aa_seq.clone());
        for &(start, end) in &frame.seg_masks {
            // Past the leading sentinel.
            frame.aa_seq[1 + start..1 + end].fill(ncbistdaa::X);
        }
    }
    frame.into()
}

// `MASK_AT_HASH` is a const parameter so that the default (hard) instance and its callers keep the
// code they had before `-soft_masking` (one instance per value).
fn encode_query_frame<const MASK_AT_HASH: bool>(
    seq: &[u8],
    seg: Option<&SegParams>,
    timed: bool,
) -> OwnedFrame {
    // Diagnostic (LOSAT_TIMING): the encoding for the common line (utils/xtiming.rs). No NCBI
    // counterpart.
    let t_encode = if timed {
        crate::utils::xtiming::clock()
    } else {
        None
    };
    let encoded = encode_protein_sequence(seq);
    let mut aa_seq = encoded.aa_seq;
    let mut aa_seq_nomask = None;
    let mut seg_masks = Vec::new();
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::Encode, t_encode);

    if let Some(params) = seg {
        // Diagnostic (LOSAT_TIMING): the query's SEG for the common line (utils/xtiming.rs). No
        // NCBI counterpart.
        let t_seg = if timed {
            crate::utils::xtiming::clock()
        } else {
            None
        };
        let masker = SegMasker::with_params(params);
        let intervals = masker.mask_sequence(&aa_seq[1..aa_seq.len() - 1]);
        if MASK_AT_HASH {
            // `BlastSetUp_MaskQuery` is not called: the intervals only keep words out of the
            // lookup table (`BLAST_ComplementMaskLocations`).
            seg_masks.extend(
                intervals
                    .iter()
                    .map(|interval| (interval.start, interval.end)),
            );
        } else if !intervals.is_empty() {
            aa_seq_nomask = Some(aa_seq.clone());
            for interval in &intervals {
                seg_masks.push((interval.start, interval.end));
                for pos in interval.start..interval.end {
                    aa_seq[pos + 1] = ncbistdaa::X;
                }
            }
        }
        crate::utils::xtiming::add(crate::utils::xtiming::Phase::Seg, t_seg);
    }

    OwnedFrame {
        frame: 0,
        aa_seq,
        aa_seq_nomask,
        aa_len: encoded.aa_len,
        orig_len: encoded.aa_len,
        seg_masks,
    }
}

#[cfg(test)]
#[path = "encoding_tests.rs"]
mod tests;
