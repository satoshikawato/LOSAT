use super::{LinkKey, MaxTree};

/// The maximum of each channel over all entries.
fn plain<K: LinkKey>(entries: &[[K; 2]]) -> [K; 2] {
    let of = |c: usize| entries.iter().map(|e| e[c]).max().unwrap_or_default();
    [of(0), of(1)]
}

/// Random writes and removals over `n` entries, by the walk of each target: after each of them
/// node 1 is the maximum of all entries and every leaf holds its entry. The nodes come from a
/// buffer with stale values.
fn check<K: LinkKey + std::fmt::Debug>(n: usize) {
    let stale = || vec![[K::new(1 << 30, 5); 2]; 3 * n + 7];
    let mut both = MaxTree::<K>::x_with_nodes(stale(), n, n);
    let mut by_channel = MaxTree::<K>::x_with_nodes(stale(), n, n);
    assert_eq!(both.nodes.len(), 2 * n.max(1), "n = {n}");
    assert_eq!(both.root(), [K::default(); 2], "n = {n}: no entry yet");
    let mut entries = vec![[K::default(); 2]; n];
    let mut x = 0x9E37_79B9_7F4A_7C15 ^ n as u64;
    let mut next = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    // Every entry once, in list order (the first pass), then random ones; the last writes remove
    // every entry, as the rounds do.
    for step in 0..6 * n {
        let i = if step < n {
            step
        } else if step >= 5 * n {
            step - 5 * n
        } else {
            next() as usize % n
        };
        // Few values, so that ties by value and unchanged parents are common.
        let mut key = || K::new((next() % 9) as i64 - 4, i);
        let entry = match (step >= 5 * n, next_kind(step)) {
            (true, _) | (_, 0) => [K::default(); 2],
            (_, 1) => [key(), entries[i][1]],
            _ => [key(), key()],
        };
        entries[i] = entry;
        both.set(i, entry);
        let leaf = by_channel.cap + i;
        by_channel.nodes[leaf] = entry;
        by_channel.x_up_by_channel(leaf);
        assert_eq!(both.leaf(i), entry, "n = {n}, step {step}");
        assert_eq!(both.root(), plain(&entries), "n = {n}, step {step}");
        assert_eq!(
            by_channel.nodes, both.nodes,
            "n = {n}, step {step}: the walks"
        );
    }
    assert_eq!(both.root(), [K::default(); 2], "n = {n}: all removed");
}

/// 0 removes both channels, 1 writes one, else both.
fn next_kind(step: usize) -> usize {
    step * 7 % 5
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:604-623
// The tree replaces that loop's maxima: node 1 must be the maximum of all entries for any number of
// entries, powers of two or not.
/// The root is the plain maximum for 0, 1, 2, 3 entries and for 2^k and 2^k +- 1.
#[test]
fn the_root_is_the_maximum_of_all_entries_for_any_number_of_entries() {
    let around = [4usize, 8, 16, 32, 64, 128].into_iter();
    let sizes = [0, 1, 2, 3]
        .into_iter()
        .chain(around.flat_map(|p| [p - 1, p, p + 1]))
        .chain([100]);
    for n in sizes {
        check::<u64>(n);
        check::<u128>(n);
    }
}
