use super::Grid;
use crate::utils::x_block::{x_words, XBlock};

/// Every cell of a grid gives its own HSPs, and every key without a cell none, for tables of few
/// and of many cells, neighbouring keys (as the walk asks for them) and keys of negative halves.
#[test]
fn a_cell_gives_its_hsps_and_an_absent_one_none() {
    for cells in [0usize, 1, 2, 3, 7, 8, 9, 100, 1000] {
        // Cells (q, s) around 0, two apart, so that each has absent neighbours.
        let side = (cells as f64).sqrt().ceil() as i32;
        let key = |q: i32, s: i32| (u64::from(q as u32) << 32) | u64::from(s as u32);
        let mut keys: Vec<u64> = (0..cells as i32)
            .map(|k| key(2 * (k / side - side / 2), 2 * (k % side - side / 2)))
            .collect();
        keys.sort_unstable();
        // Cell k holds k % 3 + 1 HSPs.
        let mut starts = vec![0u32];
        for k in 0..cells as u32 {
            starts.push(starts[k as usize] + k % 3 + 1);
        }
        let items: Vec<u32> = (0..starts[cells]).map(|i| i * 5).collect();
        let mut block = XBlock::new(x_words::<u32>(Grid::slots(cells)));
        // Longer arrays, as `link_group` gives them.
        let (mut long_keys, mut long_starts) = (keys.clone(), starts.clone());
        long_keys.extend([u64::MAX; 3]);
        long_starts.extend([0; 3]);
        let grid = Grid::new(&long_keys, &long_starts, &items, cells, &mut block.room());
        for (k, &at) in keys.iter().enumerate() {
            let hsps = starts[k] as usize..starts[k + 1] as usize;
            assert_eq!(grid.cell(at), &items[hsps], "cell {k} of {cells}");
        }
        for q in -side - 1..=side + 1 {
            for s in -side - 1..=side + 1 {
                if keys.binary_search(&key(q, s)).is_err() {
                    assert!(
                        grid.cell(key(q, s)).is_empty(),
                        "absent ({q}, {s}) of {cells}"
                    );
                }
            }
        }
        assert!(grid.cell(u64::MAX - 1).is_empty());
    }
}
