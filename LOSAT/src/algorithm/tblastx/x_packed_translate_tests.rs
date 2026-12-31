use super::*;
use crate::algorithm::tblastx::translation::generate_frames;

/// Every genetic code of `-query_gencode` and `-db_gencode`.
fn every_code() -> Vec<GeneticCode> {
    let codes: Vec<GeneticCode> = (0..=u8::MAX)
        .filter_map(|id| GeneticCode::try_from_id(id).ok())
        .collect();
    assert_eq!(codes.len(), 27);
    codes
}

/// `count` bytes that depend on `seed` only.
fn bytes(count: usize, seed: u64) -> Vec<u8> {
    let mut state = seed;
    (0..count)
        .map(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) as u8
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:999-1002,1022-1037
// The two tables of every genetic code against this loop over the genetic-code string
// (`GeneticCode::table`, in ncbieaa), and against frames 1 and -1 of the reference path's
// `generate_frames` on the codon as letters.
#[test]
fn x_codon_tables_are_ncbis_translation_tables_for_every_genetic_code() {
    let mapping = [2usize, 1, 3, 0];
    for code in every_code() {
        let db_gencode = code.id();
        let tables = x_code_tables(&code);
        let mut forward = [0u8; 64];
        let mut reverse = [0u8; 64];
        for index1 in 0..4usize {
            for index2 in 0..4usize {
                for index3 in 0..4usize {
                    let (bp1, bp2, bp3) = (3 - index1, 3 - index2, 3 - index3);
                    let codon = (mapping[bp1] << 4) + (mapping[bp2] << 2) + mapping[bp3];
                    reverse[(index3 << 4) + (index2 << 2) + index1] =
                        aa_char_to_ncbistdaa(code.table[codon]);
                    let codon = (mapping[index1] << 4) + (mapping[index2] << 2) + mapping[index3];
                    forward[(index1 << 4) + (index2 << 2) + index3] =
                        aa_char_to_ncbistdaa(code.table[codon]);
                }
            }
        }
        assert_eq!(tables.forward, forward, "genetic code {db_gencode}");
        assert_eq!(tables.reverse, reverse, "genetic code {db_gencode}");
        for index in 0..64usize {
            let codon = [
                b"ACGT"[index >> 4],
                b"ACGT"[(index >> 2) & 3],
                b"ACGT"[index & 3],
            ];
            let frames = generate_frames(&codon, &code);
            assert_eq!(frames.len(), 2);
            assert_eq!(
                (frames[0].frame, frames[0].aa_seq[1]),
                (1, tables.forward[index]),
                "genetic code {db_gencode}, codon {index}"
            );
            assert_eq!(
                (frames[1].frame, frames[1].aa_seq[1]),
                (-1, tables.reverse[index]),
                "genetic code {db_gencode}, codon {index}"
            );
        }
    }
    assert_eq!(
        x_codon_tables(0).err().map(|error| error.to_string()),
        GeneticCode::try_from_id(0).err()
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:521-553
// The word loop, the loop of this CPU (`x_vector_loop`) and each vector loop the CPU has give, from
// any byte of a sequence on, for every phase and any number of codons up to its end, the residue of
// each codon read on its own (`x_packed_codon`), on both strands at once and one strand at a time,
// and write no byte outside their slices. The bytes end with the last codon or go on after it.
#[test]
fn every_loop_gives_the_residues_of_the_codons_from_any_byte() {
    const UNTOUCHED: u8 = 0xA5;
    type Loop = (
        &'static str,
        fn(&[u8], usize, usize, &XCodonTables, &mut [u8], &mut [u8]) -> usize,
        [fn(&[u8], usize, usize, &XCodonTables, &mut [u8]) -> usize; 2],
    );
    let by_switch: [Loop; 2] = [
        (
            "words",
            |p, f, n, t, plus, minus| x_phase_residues(p, f, n, t, plus, minus, false),
            [
                |p, f, n, t, out| x_phase_one::<false>(p, f, n, t, out, false),
                |p, f, n, t, out| x_phase_one::<true>(p, f, n, t, out, false),
            ],
        ),
        (
            "chosen",
            |p, f, n, t, plus, minus| x_phase_residues(p, f, n, t, plus, minus, true),
            [
                |p, f, n, t, out| x_phase_one::<false>(p, f, n, t, out, true),
                |p, f, n, t, out| x_phase_one::<true>(p, f, n, t, out, true),
            ],
        ),
    ];
    let mut loops: Vec<Loop> = Vec::new();
    loops.extend(by_switch);
    // The vector loops alone: they return the codons they wrote.
    #[cfg(target_arch = "x86_64")]
    if x_avx2_available() {
        // SAFETY (the three): the CPU has AVX2.
        loops.push((
            "avx2",
            |p, f, n, t, plus, minus| unsafe { x_phase_residues_avx2(p, f, n, t, plus, minus) },
            [
                |p, f, n, t, out| unsafe { x_phase_one_avx2::<false>(p, f, n, t, out) },
                |p, f, n, t, out| unsafe { x_phase_one_avx2::<true>(p, f, n, t, out) },
            ],
        ));
    }
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "wasm32", target_feature = "simd128"),
        target_arch = "aarch64"
    ))]
    {
        #[cfg(target_arch = "x86_64")]
        let runs = std::arch::is_x86_feature_detected!("ssse3")
            && std::arch::is_x86_feature_detected!("sse4.1");
        #[cfg(not(target_arch = "x86_64"))]
        let runs = true;
        if runs {
            // SAFETY (the three): on x86-64 the CPU has SSSE3 and SSE4.1.
            loops.push((
                "w128",
                |p, f, n, t, plus, minus| unsafe { x_phase_residues_w128(p, f, n, t, plus, minus) },
                [
                    |p, f, n, t, out| unsafe { x_phase_one_w128::<false>(p, f, n, t, out) },
                    |p, f, n, t, out| unsafe { x_phase_one_w128::<true>(p, f, n, t, out) },
                ],
            ));
        }
    }
    let all = bytes(4_000, 7);
    let mut by_vector = vec![0usize; loops.len()];
    for id in [1, 4, 11] {
        let tables = x_codon_tables(id).unwrap();
        for first in [0usize, 1, 2, 3, 6, 48] {
            for codons in (1..=140).chain([1_000, 4_999]) {
                for phase in 0..3usize {
                    let end = first + (phase + 3 * codons).div_ceil(4);
                    for after in [0, 40] {
                        let packed = &all[first..end + after];
                        let index = |j: usize| x_packed_codon(packed, phase + 3 * j);
                        for (l, (name, both, one)) in loops.iter().enumerate() {
                            let what = format!(
                                "{name}: code {id}, byte {first}, {codons} codons, phase {phase}, {after} more"
                            );
                            let alone = l >= 2;
                            let mut made = [(); 4].map(|()| vec![UNTOUCHED; codons + 2]);
                            let [plus, minus, plus1, minus1] = &mut made;
                            let done = [
                                both(
                                    packed,
                                    phase,
                                    codons,
                                    tables,
                                    &mut plus[1..=codons],
                                    &mut minus[1..=codons],
                                ),
                                one[0](packed, phase, codons, tables, &mut plus1[1..=codons]),
                                one[1](packed, phase, codons, tables, &mut minus1[1..=codons]),
                            ];
                            assert_eq!(done, [done[0]; 3], "{what}");
                            by_vector[l] += done[0];
                            let written = if alone { done[0] } else { codons };
                            for j in 0..written {
                                let (f, r) = (tables.forward[index(j)], tables.reverse[index(j)]);
                                assert_eq!(
                                    [
                                        made[0][1 + j],
                                        made[1][codons - j],
                                        made[2][1 + j],
                                        made[3][codons - j]
                                    ],
                                    [f, r, f, r],
                                    "codon {j}, {what}"
                                );
                            }
                            for out in &made {
                                assert_eq!(
                                    [out[0], out[codons + 1]],
                                    [UNTOUCHED; 2],
                                    "outside the slice, {what}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }
    assert_eq!(by_vector[0], 0, "the word loop is no vector loop");
    assert!(
        by_vector[2..].iter().all(|&codons| codons > 100_000),
        "{by_vector:?}"
    );
}
