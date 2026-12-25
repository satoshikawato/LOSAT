use super::{visit_runs, BlockRange, Run};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1432
// LOSAT scheduling test, no NCBI test analogue. The volume's first local OID and the run's
// ordinal are deliberately different. Exhaust every pattern of hits and misses across a block.
#[test]
fn word_index_protein_runs_replay_local_and_database_offsets() {
    let range = BlockRange {
        volume: 4,
        first: 51,
        end: 59,
        first_ordinal: 11,
    };
    let lengths = [0, 1, 63, 8, 10, 20, 100, 3];
    for mask in 0u32..256 {
        let skip = (0..8).map(|i| mask & (1 << i) != 0).collect::<Vec<_>>();
        let mut seen = Vec::new();
        let mut reads = 0usize;
        visit_runs(range, &skip, &lengths, |run| {
            match run {
                Run::Read(block) => {
                    assert_eq!(block.volume, range.volume);
                    assert_eq!(block.first - 51, block.first_ordinal - 11);
                    reads += 1;
                    for ordinal in block.first_ordinal..block.end_ordinal() {
                        seen.push((ordinal, false));
                    }
                }
                Run::Empty(first, sizes) => {
                    for (i, length) in sizes.iter().enumerate() {
                        assert_eq!(*length, lengths[(first - 11) as usize + i]);
                        seen.push((first + i as u32, true));
                    }
                }
            }
            Ok(())
        })
        .unwrap();
        assert_eq!(seen, (11u32..19).zip(skip.iter().copied()).collect::<Vec<_>>());
        assert_eq!(reads, skip.chunk_by(|a, b| a == b).filter(|g| !g[0]).count());
    }
}
