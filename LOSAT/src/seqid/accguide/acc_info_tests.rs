use super::*;

/// `sc_AccInfoMap`'s `find` of `name`, compared without case.
fn find_acc_info(name: &str) -> Option<u32> {
    ACC_INFO_NAMES
        .iter()
        .find(|(known, _)| known.eq_ignore_ascii_case(name))
        .map(|&(_, value)| value)
}

#[test]
fn the_names_are_in_order_and_the_values_are_ncbi_s() {
    assert!(ACC_INFO_NAMES.windows(2).all(|pair| pair[0].0 < pair[1].0));
    // Values of the enumerators (NCBI_ACC of Seq_id.hpp).
    assert_eq!(find_acc_info("gb_prot"), Some(0x4000_0005));
    assert_eq!(find_acc_info("REFSEQ_PROT_PREDICTED"), Some(0x6000_000a));
    assert_eq!(find_acc_info("refseq_chromosome"), Some(0x8000_850a));
    assert_eq!(find_acc_info("gb_wgsvm_nuc"), Some(0x8900_8305));
    assert_eq!(find_acc_info("pdb"), Some(15));
    assert_eq!(find_acc_info("unknown"), Some(UNKNOWN));
    assert_eq!(find_acc_info("no_such_type"), None);
}
