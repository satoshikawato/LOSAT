//! Blank values of the structs that many unit tests build: every number 0, every flag false, every
//! option `None`. A test writes the fields it is about and takes the others from here
//! (`..Hit::blank()`), so a new field of the struct is written here and not in every test.
//!
//! No NCBI counterpart: test plumbing. Product code names every field.

use crate::algorithm::blastn::hsp::BlastnHsp;
use crate::algorithm::blastp::gapalign::BlastpPreliminaryHsp;
use crate::algorithm::blastp::hsp::BlastpHsp;
use crate::common::Hit;

impl Hit {
    pub(crate) fn blank() -> Self {
        Self {
            identity: 0.0,
            length: 0,
            mismatch: 0,
            gapopen: 0,
            q_start: 0,
            q_end: 0,
            s_start: 0,
            s_end: 0,
            e_value: 0.0,
            bit_score: 0.0,
            num_ident: 0,
            query_frame: 0,
            query_length: 0,
            q_idx: 0,
            s_idx: 0,
            raw_score: 0,
            sort_query_offset: 0,
            sort_query_end: 0,
            sort_subject_offset: 0,
            sort_subject_end: 0,
            has_sort_offsets: false,
            gap_info: None,
            num_positives: 0,
        }
    }
}

impl BlastpPreliminaryHsp {
    pub(crate) fn blank() -> Self {
        Self {
            query_start: 0,
            query_end: 0,
            subject_start: 0,
            subject_end: 0,
            gapped_query_start: 0,
            gapped_subject_start: 0,
            raw_score: 0,
            query_context: 0,
            query_frame: 0,
            subject_frame: 0,
            query_length: 0,
            q_idx: 0,
            s_idx: 0,
        }
    }
}

impl BlastpHsp {
    /// One alignment (`num` is 1) without a place or a score.
    pub(crate) fn blank() -> Self {
        Self {
            identity: 0.0,
            length: 0,
            mismatch: 0,
            gapopen: 0,
            q_start: 0,
            q_end: 0,
            s_start: 0,
            s_end: 0,
            gapped_q_start: 0,
            gapped_s_start: 0,
            e_value: 0.0,
            bit_score: 0.0,
            num_ident: 0,
            query_context: 0,
            query_frame: 0,
            subject_frame: 0,
            query_length: 0,
            q_idx: 0,
            s_idx: 0,
            raw_score: 0,
            gap_info: None,
            num_positives: 0,
            comp_adjustment_method: 0,
            seqalign_ends_from_ops: false,
            engine_uncounted: false,
            num: 1,
        }
    }
}

impl BlastnHsp {
    pub(crate) fn blank() -> Self {
        Self {
            identity: 0.0,
            length: 0,
            mismatch: 0,
            gapopen: 0,
            q_start: 0,
            q_end: 0,
            s_start: 0,
            s_end: 0,
            e_value: 0.0,
            bit_score: 0.0,
            num_ident: 0,
            query_frame: 0,
            query_length: 0,
            q_idx: 0,
            s_idx: 0,
            raw_score: 0,
            internal_q_offset_0: 0,
            internal_q_end_0: 0,
            internal_s_offset_0: 0,
            internal_s_end_0: 0,
            internal_query_context_offset: 0,
            gap_info: None,
            num_positives: 0,
        }
    }
}
