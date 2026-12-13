//! Amino-acid query frames and protein sequence encoding.

use crate::algorithm::common::masks::combine_masks;
use crate::algorithm::common::masks::lowercase_runs;
use crate::utils::matrix::{aa_char_to_ncbistdaa, ncbistdaa};
use crate::utils::seg::{SegMasker, SegParams};

/// A query frame containing translated sequence and metadata
#[derive(Debug, Clone)]
pub struct QueryFrame {
    /// Frame number: 1..3 for forward, -1..-3 for reverse
    pub frame: i8,
    /// Translated amino acid sequence with NCBI-style sentinel bytes.
    ///
    /// Layout: [SENTINEL_BYTE, aa_0, aa_1, ..., aa_n-1, SENTINEL_BYTE]
    /// - `aa_seq[0]` = SENTINEL_BYTE (0) - NCBI NULLB
    /// - `aa_seq[1..len-1]` = actual amino acids (encoded in NCBISTDAA 1-27)
    /// - `aa_seq[len-1]` = SENTINEL_BYTE (0) - NCBI NULLB
    ///
    /// When accessing amino acid at logical position i, use `aa_seq[i + 1]`.
    /// When reporting coordinates, subtract 1 from the raw position.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:438-453
    /// The first and the last letter of each translated frame are the `NULLB` sentinel.
    pub aa_seq: Vec<u8>,
    /// Unmasked amino acid sequence (NCBI `sequence_nomask` semantics), including sentinels.
    ///
    /// NCBI BLAST preserves a copy of the unmasked query sequence buffer, then overwrites
    /// masked residues in the working sequence with X.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1381-1382
    pub aa_seq_nomask: Option<Vec<u8>>,
    /// Number of actual amino acids (excluding sentinels)
    pub aa_len: usize,
    /// Original DNA sequence length
    pub orig_len: usize,
    /// SEG-masked AA intervals (logical positions, frame-specific)
    /// Seeds should not be generated from these positions
    pub seg_masks: Vec<(usize, usize)>,
}

/// Encoded protein sequence in NCBISTDAA with leading and trailing sentinels.
#[derive(Debug, Clone)]
pub struct EncodedProtein {
    pub aa_seq: Vec<u8>,
    pub aa_len: usize,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:115-121
pub fn ncbistdaa_to_ascii(residue: u8) -> char {
    const TABLE: [char; 28] = [
        '-', 'A', 'B', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 'M', 'N', 'P', 'Q', 'R', 'S',
        'T', 'V', 'W', 'X', 'Y', 'Z', 'U', '*', 'O', 'J',
    ];
    TABLE.get(residue as usize).copied().unwrap_or('X')
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:112-127
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:110-121
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:894-899
// The search and its statistics read pyrrolysine (O) as X; the reports show the input.
pub fn encode_protein_sequence(seq: &[u8]) -> EncodedProtein {
    let mut aa_seq = Vec::with_capacity(seq.len() + 2);
    aa_seq.push(0);
    for &residue in seq {
        let residue = match residue.to_ascii_uppercase() {
            b'O' => b'X',
            upper => upper,
        };
        aa_seq.push(aa_char_to_ncbistdaa(residue));
    }
    aa_seq.push(0);
    EncodedProtein {
        aa_seq,
        aa_len: seq.len(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:382-385
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1381-1382
//
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:72-77,83-84
pub fn encode_protein_query_frame_with_seg(seq: &[u8], seg: Option<&SegParams>) -> QueryFrame {
    encode_query_frame::<false>(seq, seg, false)
}

/// As `encode_protein_query_frame_with_seg`, and with LOSAT_TIMING the encoding and the SEG are
/// added to the common line's `encode` and `seg` (utils/xtiming.rs). For the drivers' query
/// preparation on the calling thread only, not for per-subject work.
pub fn encode_protein_query_frame_with_seg_timed(
    seq: &[u8],
    seg: Option<&SegParams>,
) -> QueryFrame {
    encode_query_frame::<false>(seq, seg, true)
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
    encode_query_frame::<true>(seq, seg, timed)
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
    frame
}

// `MASK_AT_HASH` is a const parameter so that the default (hard) instance and its callers keep the
// code they had before `-soft_masking` (one instance per value).
fn encode_query_frame<const MASK_AT_HASH: bool>(
    seq: &[u8],
    seg: Option<&SegParams>,
    timed: bool,
) -> QueryFrame {
    // Diagnostic (LOSAT_TIMING): the encoding for the common line (utils/xtiming.rs). No NCBI
    // counterpart.
    let t_encode = if timed {
        crate::utils::xtiming::clock()
    } else {
        None
    };
    let encoded = encode_protein_sequence(seq);
    let mut aa_seq = encoded.aa_seq.clone();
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

    QueryFrame {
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
