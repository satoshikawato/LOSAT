//! The SAM output format of a BLAST archive (`print_object`): the lengths of its references.
//! The records themselves are `report::sam`'s (`SamDocument::query_aligns`, its tests), and
//! the archives' rows of `tests/blast_formatter` (`of17_*`) run the whole object.

use super::*;

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:183-186, :208-221
// `GetBioseqLength` is a `TSeqPos`: every length below 4294967295 is written as it is; a Bioseq
// declaring 4294967295 letters, whose length NCBI takes from its sequence map where its scope
// made one, is refused by name.
#[test]
fn a_reference_length_is_a_32_bit_unsigned_length() {
    for length in [0, 1, i64::from(i32::MAX), 1 << 31, i64::from(u32::MAX) - 1] {
        assert_eq!(reference_length(length).ok(), u32::try_from(length).ok());
    }
    for length in [i64::from(u32::MAX), 1 << 32, -1] {
        let error = reference_length(length).unwrap_err();
        assert_eq!(
            error.to_string(),
            "the SAM output format (17) of a BLAST archive with a Bioseq declaring 4294967295 \
             letters is not supported by LOSAT's BLAST_FORMATTER"
        );
    }
}
