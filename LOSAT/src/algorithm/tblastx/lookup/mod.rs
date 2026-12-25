//! Lookup table construction for TBLASTX - EXACT NCBI BLAST port
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c
//!            c++/include/algo/blast/core/blast_aalookup.h
//!
//! # Module Structure
//!
//! - `backbone` - Backbone lookup table (BackboneCell, BlastAaLookupTable, build_ncbi_lookup)
//! - `compressed` - compressed amino-acid lookup primitives for `blastp-fast`

mod backbone;
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_aalookup.h:186-267
pub mod compressed;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-99,269-345
#[cfg(feature = "experimental-db-skip")]
pub(crate) mod x_word_gate;

// Re-export public types and functions
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) use backbone::x_prepare_blosum62_lookup_query_in_pool;
// The complement of a protein context's masks (blastp's query preparation; tblastn's PSSM table).
pub(crate) use backbone::build_lookup_segments_for_context;
// TBLASTN's query set setup on the batch's pool (`tblastn/stage_d_pipeline.rs`); no NCBI
// counterpart for the re-export itself.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) use backbone::x_lookup_contexts_for_profile_in_pool;
// EXPERIMENT (LOSAT_X_BPLKPFLAT): the lookup query with the contexts' Karlin blocks left to the
// caller (`blastp/x_query_blocks.rs`); no NCBI counterpart for the re-export itself.
#[cfg(test)]
pub use backbone::build_ncbi_lookup;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) use backbone::XBlosum62LookupQuery;
pub use backbone::{
    BackboneCell, BackboneCell16, BlastAaLookupTable, XCell, XHit, AA_HITS_PER_CELL,
};
// LOSAT_X_TBNLUTLEAN: the summary line `main` prints at exit (re-exported by `tblastn`). No NCBI
// counterpart: it prints counters and changes no value NCBI computes.
pub use backbone::x_tbn_lut_print_summary;
pub(crate) use backbone::{
    build_ncbi_lookup_for_profile, ideal_karlin_params_of, matrix_score_bounds,
    prepare_blosum62_lookup_query_for_word_size, prepare_matrix_lookup_query_for_word_size,
    x_compressed_contexts_for_profile, x_lookup_contexts_for_profile, x_lookup_query_for_profile,
    x_lookup_table_for_profile, x_lookup_table_for_profile_in,
};

use crate::stats::KarlinParams;
use crate::utils::matrix::BLASTAA_SIZE;

/// NCBI BLAST parameters for protein lookup indexing.
///
/// We use the NCBI-style bit-shift + mask indexing scheme from:
/// - `blast_lookup.h`: `ComputeTableIndex` / `ComputeTableIndexIncremental`
/// - `blast_aalookup.c`: `BlastAaLookupTableNew`
///
/// NCBI uses BLASTAA_SIZE = 28 for all amino acid lookup operations.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:115-118 (NCBISTDAA alphabet includes stop codon)
pub const LOOKUP_WORD_LENGTH: usize = 3;
pub const LOOKUP_ALPHABET_SIZE: usize = BLASTAA_SIZE; // 28 (NCBI standard)

// Presence Vector - NCBI style (PV_ARRAY_TYPE = Uint4, 32-bit).
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:41-44
pub(crate) const PV_ARRAY_BTS: usize = 5;
pub(crate) const PV_ARRAY_MASK: usize = 31;

#[inline(always)]
pub(crate) fn ilog2(mut x: usize) -> usize {
    let mut r = 0usize;
    while x > 1 {
        x >>= 1;
        r += 1;
    }
    r
}

#[inline(always)]
pub(crate) fn compute_backbone_size(
    word_length: usize,
    alphabet_size: usize,
    charsize: usize,
) -> usize {
    // Pack the maximum residue code into each of `word_length` slots of width `charsize`, then add 1.
    let mut backbone_size: usize = 0;
    for i in 0..word_length {
        backbone_size |= (alphabet_size - 1) << (i * charsize);
    }
    backbone_size + 1
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:327-329 (NCBI's
// `(backbone_size >> PV_ARRAY_BTS) + 1` entries)
// No NCBI counterpart for the entries past NCBI's: NCBI reads the entry of a word without a check
// (blast_lookup.h:55-57), and a letter code above 27 puts its high bits into the word's index.
/// The presence-vector entries of a lookup table of `backbone_size` cells whose word indices are
/// masked by `mask`: NCBI's `(backbone_size >> PV_ARRAY_BTS) + 1`, or one entry per 32 words the
/// mask allows where that is more, so the reference scans read the entry of every masked word
/// without a check (`blast_aascan.rs`, `XScanCells`). Every builder of a `BlastAaLookupTable`
/// sizes its presence vector here. No bit past NCBI's entries is ever set, and no word of letters
/// below 28 reads them.
#[inline]
pub(crate) fn x_pv_words(backbone_size: usize, mask: usize) -> usize {
    x_pv_ncbi_words(backbone_size).max((mask >> PV_ARRAY_BTS) + 1)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:327-329
/// NCBI's presence-vector entries of a table of `backbone_size` cells,
/// `(backbone_size >> PV_ARRAY_BTS) + 1`: every bit a builder sets lies in them. The builders set
/// their bits through these entries and the readers of the whole vector read only these, so the
/// entries `x_pv_words` adds past them cost neither a bounds check nor a read.
#[inline]
pub(crate) fn x_pv_ncbi_words(backbone_size: usize) -> usize {
    (backbone_size >> PV_ARRAY_BTS) + 1
}

#[cfg(test)]
#[inline(always)]
pub(crate) fn encode_kmer_3(aa0: usize, aa1: usize, aa2: usize, charsize: usize) -> usize {
    (aa0 << (2 * charsize)) | (aa1 << charsize) | aa2
}

#[inline(always)]
pub(crate) fn compute_mask(word_length: usize, charsize: usize) -> usize {
    (1usize << (word_length * charsize)) - 1
}

/// Test if a k-mer index is set in the presence vector
#[cfg(test)]
#[inline(always)]
pub fn pv_test(pv: &[u32], index: usize) -> bool {
    // NCBI `PV_TEST` macro: test the bit for `index` in the presence vector `pv`.
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57
    (pv[index >> PV_ARRAY_BTS] & (1u32 << (index & PV_ARRAY_MASK))) != 0
}

#[inline(always)]
pub(crate) fn pv_set(pv: &mut [u32], index: usize) {
    // NCBI `PV_SET` macro: set the bit for `index` in the presence vector `pv`.
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:49-50
    pv[index >> PV_ARRAY_BTS] |= 1u32 << (index & PV_ARRAY_MASK);
}

/// Query context - stores per-frame information for a query
#[derive(Clone)]
pub struct QueryContext {
    pub q_idx: u32,
    pub frame: i8,
    pub aa_seq: Vec<u8>,
    pub aa_seq_nomask: Option<Vec<u8>>,
    pub aa_len: usize,
    pub orig_len: usize,
    pub frame_base: i32,
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_query_info.h:60-73
    pub is_valid: bool,
    /// NCBI: `kbp[context]` - Karlin parameters for this context
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c line 750-752, 866-867
    pub karlin_params: KarlinParams,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:206-215
/// The queries whose words a lookup table holds: every query of its lookup query, or those of the
/// ranges `Of` (query indices, `QueryContext::q_idx`, in order and disjoint). NCBI builds no table
/// for a query batch that it splits into chunks, each of which builds its own, so a BLASTP call
/// leaves the words of such a batch's queries out of its table (`blastp::blast_engine`'s
/// `CallTableWords`, the one producer of the ranges).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum TableWords<'a> {
    All,
    Of(&'a [std::ops::Range<usize>]),
}

impl TableWords<'_> {
    /// Keeps the lookup segments `locations` (inclusive offsets of the lookup query, in the order
    /// of `contexts`, each inside its context) of the contexts whose query's words the table holds.
    pub(crate) fn keep_segments(self, locations: &mut Vec<(i32, i32)>, contexts: &[QueryContext]) {
        let TableWords::Of(queries) = self else {
            return;
        };
        let (mut context, mut range) = (0usize, 0usize);
        locations.retain(|&(left, _)| {
            while contexts
                .get(context + 1)
                .is_some_and(|next| next.frame_base <= left)
            {
                context += 1;
            }
            let query = contexts[context].q_idx as usize;
            while queries.get(range).is_some_and(|kept| kept.end <= query) {
                range += 1;
            }
            queries.get(range).is_some_and(|kept| kept.start <= query)
        });
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:446-453
pub(crate) use backbone::{build_ncbi_lookup_from_prepared, build_ncbi_lookup_from_prepared_of};
// BLASTP's table built in place (lookup/x_lut_direct.rs); no NCBI counterpart for the re-export
// itself.
pub(crate) use backbone::{
    x_bp_build_ncbi_lookup, x_bp_build_ncbi_lookup_as, x_bp_build_wide_lookup,
};
// EXPERIMENT (LOSAT_X_BPLKPAHEAD): exact blastp's table built ahead of its block
// (lookup/x_lut_direct.rs `XAaSpares`); no NCBI counterpart for the re-export itself.
pub(crate) use backbone::{XAaSpares, XBpLookup};
// The comparison of two tables (lookup/x_lut_direct.rs), for blastp's unit tests with
// `parallel` threads (blast_engine/x_lookup_ahead.rs).
#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) use backbone::{x_assert_same_table_as, x_same_table};
// The BLASTX table's vectors given back for the next build (LOSAT_X_BXPOOLN1:
// by searches of two threads or more; x_lut_direct.rs), and the table of either width a BLASTX
// build returns.
pub(crate) use backbone::{
    x_bx_pooled_for, x_give_back_pooled, x_give_back_pooled16, x_hits_per_cell_hundredths, XBxTable,
};
// The mapped backbone and overflow of a dropped table of 4-letter words, kept for the next build
// of those tables (BLASTX and BLASTP; x_pair_lut_wide.rs).
pub(crate) use x_pair_lut::x_pair_lut_wide::x_wide_give_back;

// EXPERIMENT (LOSAT_X_TBXLUT): TBLASTX's full table built in place
// (lookup/x_lut_direct.rs); no NCBI counterpart for the re-export itself.
pub(crate) use backbone::{x_tbx_build_ncbi_lookup, x_tbxlut_reach_stub};

// EXPERIMENT (PAIRLUT): the direct builder of the TBLASTX unit
// path's group tables (lookup/x_pair_lut.rs); no NCBI counterpart for the re-export itself.
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:454-456
pub(crate) use backbone::x_pair_lut;
// The reference builder's table of a BLASTX lookup query, for blastx::seed's tests (item SC9 of line
// NP, a test of threaded builds); no NCBI counterpart for the re-export itself.
#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) use backbone::x_reference_table_from_prepared;

#[cfg(test)]
mod lookup_tests;
