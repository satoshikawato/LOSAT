//! Conservative endpoint index for one-word PHI patterns. A cached tag is
//! the last three letters at an endpoint, padded on the left for the first two.
use crate::algorithm::phi_search::pattern::PhiPattern;
use crate::seqdb::word_index::Words;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/pattern.c:104-141
pub(super) fn fill(letters: &[u8], out: &mut Words) -> bool {
    let mut last = 0xff_ffff;
    for &letter in letters {
        if letter as usize >= crate::core::blast_util::BLASTAA_SIZE {
            return false;
        }
        last = ((last << 8) | u64::from(letter)) & 0xff_ffff;
        out.push(last);
        if out.failed() {
            return false;
        }
    }
    true
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/pattern.c:104-141
// Initialise with *all* earlier prefixes possible. The OR, shift and AND
// preserve set inclusion. Each real hit must therefore survive, including
// overlapping matches and variants beginning inside the window. This never
// changes which occurrence the original finder reports for a retained OID.
pub(super) fn possible(pattern: &PhiPattern, tag: u64) -> bool {
    let mask = pattern.match_mask as u32;
    let start = (mask << 1) | 1;
    let mut active = u32::MAX;
    for shift in [16, 8, 0] {
        let letter = ((tag >> shift) & 0xff) as usize;
        if letter == 0xff {
            active = 0;
            continue;
        }
        let Some(&positions) = pattern.which_positions.get(letter) else {
            return true;
        };
        active = ((active << 1) | start) & positions as u32;
    }
    active & mask != 0
}

#[cfg(test)]
#[path = "phi_word_index_tests.rs"]
mod tests;
