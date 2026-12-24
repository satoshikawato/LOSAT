use super::*;

// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:94-112: the display reads the
// IUPAC letters of both cases, U as T and X as N; another byte is a gap.
#[test]
fn display_bases_follow_the_translation_table() {
    assert_eq!(display_base(b'a'), 1);
    assert_eq!(display_base(b'T'), 8);
    assert_eq!(display_base(b'u'), 8);
    assert_eq!(display_base(b'X'), 15);
    assert_eq!(display_base(b'n'), 15);
    assert_eq!(display_base(b'R'), 5);
    assert_eq!(display_base(b'*'), 0);
}

// The display table (graduated `LOSAT_X_DISPTABLE`) holds the scan's answers: each byte's code
// on both strands, each codon of 4-bit codes of each genetic code, and so each residue of a row.
#[test]
fn display_table_gives_the_residues_of_the_scan() {
    let reversed =
        |mask: u8| ((mask & 1) << 3) | ((mask & 2) << 1) | ((mask & 4) >> 1) | ((mask & 8) >> 3);
    for byte in 0..=255u8 {
        assert_eq!(DISPLAY_BASE_PLUS[byte as usize], display_base(byte));
        assert_eq!(
            DISPLAY_BASE_MINUS[byte as usize],
            reversed(display_base(byte))
        );
    }
    let letters = b"ACGTUNXRYMKSWBDHVacgtunxry-*";
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let sequence: Vec<u8> = (0..61)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            letters[(state % letters.len() as u64) as usize]
        })
        .collect();
    let mut codes = 0;
    for id in 0..=255u8 {
        let Ok(code) = GeneticCode::try_from_id(id) else {
            continue;
        };
        codes += 1;
        let table = display_table(&code);
        for (codon, &residue) in table.iter().enumerate() {
            let masks = [
                (codon >> 8) as u8,
                ((codon >> 4) & 15) as u8,
                (codon & 15) as u8,
            ];
            assert_eq!(residue, display_codon(masks, &code));
        }
        let display = DisplayCode { table };
        for frame in [1i8, 2, 3, -1, -2, -3] {
            for offset in 0..(sequence.len() + 1 - frame.unsigned_abs() as usize) / 3 {
                assert_eq!(
                    display.residue(&sequence, frame, offset),
                    display_residue_scan(&sequence, frame, offset, &code),
                    "code {id} frame {frame} offset {offset}"
                );
            }
        }
        // `translate` reads the codons of frame +1 or -1 in order, as `residue` reads each
        // (61 letters: not whole codons).
        for (minus, frame) in [(false, 1i8), (true, -1)] {
            let mut row = Vec::new();
            display.translate(&sequence, minus, &mut row);
            let each: Vec<u8> = (0..sequence.len() / 3)
                .map(|offset| display.residue(&sequence, frame, offset))
                .collect();
            assert_eq!(row, each, "code {id} frame {frame}");
        }
    }
    assert!(codes > 20);
}

// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:191-207 merges D/N to B, E/Q
// to Z and I/L to J; the minus strand is the IUPAC complement in reverse.
#[test]
fn displayed_residues_merge_ambiguous_codons_on_both_strands() {
    let code = GeneticCode::from_id(1);
    assert_eq!(display_residue(b"GCN", 1, 0, &code), b'A');
    assert_eq!(display_residue(b"RAY", 1, 0, &code), b'B');
    assert_eq!(display_residue(b"SAR", 1, 0, &code), b'Z');
    assert_eq!(display_residue(b"MTA", 1, 0, &code), b'J');
    assert_eq!(display_residue(b"NNN", 1, 0, &code), b'X');
    assert_eq!(display_residue(b"TAR", 1, 0, &code), b'*');
    // Frame -1 of ATG reads CAT; frame +2 of AATGC reads ATG.
    assert_eq!(display_residue(b"ATG", -1, 0, &code), b'H');
    assert_eq!(display_residue(b"AATGC", 2, 0, &code), b'M');
    // The complement of RTY is RAY.
    assert_eq!(display_residue(b"RTY", -1, 0, &code), b'B');
}
