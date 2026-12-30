use super::{LinkKey, MaxTree};
use crate::utils::x_block::XBlock;

/// After every update, every inner node of a tree of `n` leaves is the maximum of its children
/// and the root the maximum of the leaves, for sizes that are powers of two and others.
fn every_node_is_the_maximum_of_its_children<K: LinkKey + std::fmt::Debug>() {
    for n in 1..=33usize {
        let mut block = XBlock::new(MaxTree::<K>::words(n));
        let mut tree = MaxTree::<K>::new(n, &mut block.room());
        let mut leaves = vec![[K::default(); 2]; n];
        let mut state = n as u64;
        for step in 0..6 * n {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            // The first round writes the leaves in list order, as the first pass does.
            let i = if step < n {
                step
            } else {
                (state >> 33) as usize % n
            };
            let key = |bits: u64| match bits % 5 {
                0 => K::default(),
                value => K::new(value as i64 - 3, i),
            };
            let v = [key(state >> 40), key(state >> 50)];
            leaves[i] = v;
            tree.set(i, v);
            assert_eq!(tree.leaf(i), v);
            for c in 0..2 {
                for pos in 1..n {
                    let children = tree.nodes[2 * pos][c].max(tree.nodes[2 * pos + 1][c]);
                    assert_eq!(tree.nodes[pos][c], children, "n {n} step {step} node {pos}");
                }
                assert_eq!(
                    Some(tree.root()[c]),
                    leaves.iter().map(|leaf| leaf[c]).max()
                );
            }
        }
    }
}

#[test]
fn the_tree_holds_the_maxima_for_every_size() {
    every_node_is_the_maximum_of_its_children::<u64>();
    every_node_is_the_maximum_of_its_children::<u128>();
}
