use super::{get_num_identities_and_positives_ungapped, reevaluate_ungapped_hit_ncbi_translated};

#[test]
fn an_offset_near_usize_max_is_refused() {
    let seq = [1u8; 40];
    // `q_off + hsp_len` wraps to 1; 16 letters take the AVX2 loop where it is detected.
    for len in [2, 16] {
        let q_off = usize::MAX - len + 2;
        assert_eq!(
            reevaluate_ungapped_hit_ncbi_translated(&seq, &seq, q_off, 0, len, 0),
            None
        );
        assert_eq!(
            reevaluate_ungapped_hit_ncbi_translated(&seq, &seq, 0, usize::MAX, len, 0),
            None
        );
        assert_eq!(
            get_num_identities_and_positives_ungapped(&seq, &seq, usize::MAX, 0, len),
            None
        );
    }
    assert_eq!(
        reevaluate_ungapped_hit_ncbi_translated(&seq, &seq, 0, 0, 41, 0),
        None
    );
    assert!(get_num_identities_and_positives_ungapped(&seq, &seq, 24, 24, 16).is_some());
}

#[test]
fn out_of_alphabet_residues_above_31_match_scalar_without_oob_gather() {
    use super::reevaluate_ungapped_hit_ncbi_translated_scalar;
    use crate::algorithm::tblastx::scoring::Blosum62Score;

    let mut q = vec![1u8; 36];
    let mut s = vec![1u8; 36];
    for (idx, &bad) in [28u8, 31, 32, 64, 127, 255].iter().enumerate() {
        q[3 + idx * 5] = bad;
        s[4 + idx * 5] = bad.wrapping_add(1);
    }
    for len in [8, 16, 25, 36] {
        let got = reevaluate_ungapped_hit_ncbi_translated(&q, &s, 0, 0, len, 1);
        let want =
            reevaluate_ungapped_hit_ncbi_translated_scalar(Blosum62Score, &q, &s, 0, 0, len, 1);
        assert_eq!(got, want, "len={len}");
    }
}
