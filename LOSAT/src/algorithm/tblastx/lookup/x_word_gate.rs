//! Query-independent subject words, tested against the actual batch lookup table.
//! No neighbourhood, PSSM or mask is regenerated here. Only a clear presence
//! bit can rule out the word. A folded presence vector may keep extra words.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-99,269-345
use super::compressed::x_clut_direct::{
    XBxCompressedLookup, XCompressedLookup, XFlatCompressedLookup, XQueryOffset,
};
use super::compressed::{
    build_compressed_translation, build_scaled_compress_table, compressed_lookup_parameters,
    compute_compressed_index_u8, BlastCompressedAaLookupTable,
};
use super::{compute_mask, BlastAaLookupTable, XCell, PV_ARRAY_BTS, PV_ARRAY_MASK};
use crate::algorithm::tblastx::translation::QueryFrame;
use crate::seqdb::word_index::WordIndex;
use crate::utils::matrix::BLASTAA_SIZE;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57
#[derive(Clone, Copy)]
pub(crate) struct Gate<'a> {
    width: usize,
    alphabet: usize,
    scaled: Option<&'a [i32; 256]>,
    pv: &'a [u32],
    shift: usize,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:91-108
impl<'a> Gate<'a> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-99
    pub(crate) fn aa<C: XCell>(t: &'a BlastAaLookupTable<C>) -> Option<Self> {
        let width = usize::try_from(t.word_length).ok()?;
        if !(2..=4).contains(&width)
            || t.charsize != 5
            || t.alphabet_size != BLASTAA_SIZE as i32
            || t.mask as usize != compute_mask(width, 5)
            || t.pv.len() <= (t.mask as usize >> PV_ARRAY_BTS)
        {
            return None;
        }
        Some(Self {
            width,
            alphabet: 0,
            scaled: None,
            pv: &t.pv,
            shift: PV_ARRAY_BTS,
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1289-1347
    fn compressed_table(
        word_length: i32,
        alphabet: i32,
        reciprocal: i32,
        scaled: &'a [i32; 256],
        pv: &'a [u32],
        shift: i32,
    ) -> Option<Self> {
        let width = usize::try_from(word_length).ok()?;
        let alphabet = usize::try_from(alphabet).ok()?;
        let shift = usize::try_from(shift).ok()?;
        if compressed_lookup_parameters(width)? != (alphabet, reciprocal)
            || !(PV_ARRAY_BTS..usize::BITS as usize).contains(&shift)
            || pv.len() <= ((alphabet.pow(width as u32) - 1) >> shift)
        {
            return None;
        }
        // A different symbol mapping must never reuse a previous table's keys.
        let mapping = build_compressed_translation(alphabet)?;
        if scaled[..BLASTAA_SIZE] != build_scaled_compress_table(&mapping, alphabet, width) {
            return None;
        }
        Some(Self {
            width,
            alphabet,
            scaled: Some(scaled),
            pv,
            shift,
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:254-278
    pub(crate) fn flat<H: XQueryOffset>(t: &'a XFlatCompressedLookup<H>) -> Option<Self> {
        Self::compressed_table(
            t.word_length,
            t.compressed_alphabet_size,
            t.reciprocal_alphabet_size,
            &t.scaled_compress_table_u8,
            &t.pv,
            t.pv_array_bts,
        )
    }

    pub(crate) fn reference(t: &'a BlastCompressedAaLookupTable) -> Option<Self> {
        Self::compressed_table(
            t.word_length,
            t.compressed_alphabet_size,
            t.reciprocal_alphabet_size,
            &t.scaled_compress_table_u8,
            &t.pv,
            t.pv_array_bts,
        )
    }

    pub(crate) fn compressed(t: &'a XCompressedLookup) -> Option<Self> {
        match t {
            XCompressedLookup::Reference(table) => Self::reference(table),
            XCompressedLookup::Flat(table) => Self::flat(table),
        }
    }

    pub(crate) fn bx(t: &'a XBxCompressedLookup) -> Option<Self> {
        match t {
            XBxCompressedLookup::Reference(table) => Self::reference(table),
            XBxCompressedLookup::Flat(table) => Self::flat(table),
            XBxCompressedLookup::Wide(table) => Self::flat(table),
        }
    }

    pub(crate) fn width(self) -> usize {
        self.width
    }

    pub(crate) fn scheme(self) -> u64 {
        self.alphabet as u64
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-99,269-345
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_aalookup.h:304-325
    // A short subject can trigger the two-hit clamp. An out-of-alphabet byte can
    // contribute high bits outside the current window. Force both to the scanner.
    pub(crate) fn keys<'b>(self, residues: &'b [u8]) -> impl Iterator<Item = u64> + 'b
    where
        'a: 'b,
    {
        let width = self.width;
        let alphabet = self.alphabet;
        let scaled: Option<&'b [i32; 256]> = self.scaled;
        let short = (residues.len() < width).then_some(u64::MAX);
        short.into_iter().chain(residues.windows(width).filter_map(move |word| {
            if word.iter().any(|&aa| aa as usize >= BLASTAA_SIZE) {
                return Some(u64::MAX);
            }
            if let Some(mapping) = scaled {
                let (index, skip) = compute_compressed_index_u8(width, word, alphabet, mapping);
                (skip == 0).then_some(index as u64)
            } else {
                Some(word.iter().fold(0u64, |index, &aa| (index << 5) | u64::from(aa)))
            }
        }))
    }

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57
    pub(crate) fn accepts(self, key: u64) -> bool {
        let Ok(index) = usize::try_from(key) else {
            return true;
        };
        self.pv
            .get(index >> self.shift)
            .is_none_or(|bits| bits & (1u32 << (index & PV_ARRAY_MASK)) != 0)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775,804-812
    // Memoise the unmasked preliminary translations of this search's packed
    // sequence, never the ambiguity-restored frames used by the final pass.
    // Record only complete sets without internal chunk boundaries or lean plans.
    pub(crate) fn record_frames(
        self,
        index: &WordIndex,
        oid: u32,
        scheme: [u64; 4],
        frames: &[QueryFrame],
    ) {
        index.record(oid, scheme, |words| {
            if frames.len() != 6 {
                return false;
            }
            let mut seen = 0u8;
            for frame in frames {
                let bit = match frame.frame {
                    1..=3 => frame.frame - 1,
                    -3..=-1 => 2 - frame.frame,
                    _ => return false,
                };
                if frame.aa_len < self.width
                    || frame.aa_len > crate::core::subject_split::MAX_DBSEQ_LEN
                    || frame.aa_seq.len() != frame.aa_len + 2
                    || !frame.seg_masks.is_empty()
                {
                    return false;
                }
                seen |= 1u8 << bit;
                for key in self.keys(&frame.aa_seq[1..=frame.aa_len]) {
                    words.push(key);
                    if words.failed() {
                        return false;
                    }
                }
            }
            seen == 0b11_1111
        });
    }
}

#[cfg(test)]
#[path = "x_word_gate_tests.rs"]
mod tests;
