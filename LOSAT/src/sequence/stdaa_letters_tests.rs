use super::*;

#[test]
fn protein_tables_follow_ncbi() {
    assert_eq!(
        protein_fasta_letters(&[0, 1, 21, 24, 25, 26, 27]),
        b"-AXU*OJ"
    );
    assert_eq!(
        protein_string_letters(&[0, 1, 21, 24, 25, 26, 27]),
        [255, b'A', b'X', b'U', 255, b'O', b'J']
    );
    for code in [28, 31, 32, 100, 201, 255] {
        assert_eq!(protein_fasta_letters(&[code]), [255], "{code}");
        assert_eq!(protein_string_letters(&[code]), [255], "{code}");
    }
}

// The letters of residues between two sentinels (a read of `SeqDb::x_read_protein_exact`) are
// those of `protein_fasta_letters`, written over them in the same buffer.
#[test]
fn letters_between_sentinels_are_written_in_place() {
    let residues = [0u8, 1, 21, 24, 25, 26, 27, 28, 255];
    let mut bytes = vec![30u8];
    bytes.extend_from_slice(&residues);
    bytes.push(30);
    let (addr, capacity) = (bytes.as_ptr() as usize, bytes.capacity());
    x_protein_fasta_letters_between(&mut bytes, residues.len());
    assert_eq!(bytes, protein_fasta_letters(&residues));
    assert_eq!(
        (bytes.as_ptr() as usize, bytes.capacity()),
        (addr, capacity)
    );
    let mut empty = vec![0u8, 0];
    x_protein_fasta_letters_between(&mut empty, 0);
    assert!(empty.is_empty());
}
