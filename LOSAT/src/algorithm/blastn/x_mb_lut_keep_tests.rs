use super::super::x_mb_lookup_par::tests::{random_case, Lcg};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use super::super::x_mb_narrow;
use super::super::{build_mb_lookup, MbLookupTable};
use super::*;

/// The room of the kept table (0 when none is kept).
fn kept(keep: &Keep) -> usize {
    keep.kept.lock().unwrap().capacity()
}

/// EXPERIMENT (LOSAT_X_CSRQSKEEP): the capacity of the kept `qs` (0 when none is kept).
fn kept_qs(keep: &Keep) -> usize {
    keep.qs.lock().unwrap().qs.capacity()
}

/// The build's table (its first cells) and the other arrays and fields equal the fresh
/// build's (both of 3-byte elements, LOSAT_X_MB24, or both not).
fn assert_same(
    built: &MbLookupTable,
    fresh: &MbLookupTable,
    cells: usize,
    next_pos_len: usize,
    what: &str,
) {
    assert_eq!(built.x_narrow.is_some(), fresh.x_narrow.is_some(), "{what}");
    let (built_heads, built_next) = built.x_wide(cells, next_pos_len);
    let (fresh_heads, fresh_next) = fresh.x_wide(cells, next_pos_len);
    assert!(built_heads == fresh_heads, "{what}: hashtable");
    assert!(built_next == fresh_next, "{what}: next_pos");
    assert!(built.pv_array == fresh.pv_array, "{what}: pv_array");
    assert_eq!(built.pv_array_bts, fresh.pv_array_bts, "{what}");
    assert_eq!(built.longest_chain, fresh.longest_chain, "{what}");
}

/// `table` with its first `len` elements, to see what lies past a build's cells.
fn with_len(mut table: Vec<u32>, len: usize) -> Vec<u32> {
    assert!(len <= table.capacity());
    // SAFETY: in the capacity, and the callers gave the keep a table with these elements written.
    unsafe { table.set_len(len) };
    table
}

// A keep takes back the table with the most room, gives its start out to builds of no more cells,
// each cell 0 whatever earlier builds left there, writes nothing past the build's cells, and frees
// the table for a longer build, which takes a fresh zeroed one (the keep's growth: nothing is
// copied), with room for a CSR's `offsets`.
#[test]
fn the_keep_holds_the_longest_table_and_gives_it_out_zeroed() {
    let keep = Keep::default();
    let (table, from_keep) = keep.take(8, false);
    assert!(!from_keep, "nothing kept");
    assert_eq!(table, vec![0; 8]);
    let filled = vec![7; 8];
    let ptr = filled.as_ptr();
    keep.give_back(filled);
    keep.give_back(vec![5; 4]);
    assert_eq!(kept(&keep), 8, "a shorter table is freed");
    let (mut table, from_keep) = keep.take(4, false);
    assert!(from_keep, "a shorter build takes the kept table");
    assert_eq!((table.as_ptr(), table.capacity()), (ptr, 8));
    assert_eq!(table, [0; 4], "the build's cells are 0");
    assert_eq!(kept(&keep), 0);
    table = with_len(table, 8);
    assert_eq!(table, [0, 0, 0, 0, 7, 7, 7, 7], "the rest is not written");
    table.truncate(4);
    table[..2].fill(3);
    keep.give_back(table);
    let (table, from_keep) = keep.take(8, false);
    assert!(
        from_keep,
        "the room counts, not the length of the last build"
    );
    assert_eq!((table.as_ptr(), table), (ptr, vec![0; 8]));
    keep.give_back(vec![9; 8]);
    let (table, from_keep) = keep.take(16, false);
    assert!(!from_keep, "a longer build allocates");
    assert_eq!(table, vec![0; 16]);
    assert!(table.capacity() >= 18, "room for a CSR's offsets");
    assert_eq!(kept(&keep), 0, "the shorter kept table is freed first");
    keep.give_back(vec![9; 1 << 20]);
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();
        // More than one job of the zeroing (`ZERO_CHUNK`), the last one shorter.
        let cells = 3 * ZERO_CHUNK + 5;
        let (table, from_keep) = pool.install(|| keep.take(cells, true));
        assert!(from_keep);
        assert_eq!(table.len(), cells);
        assert!(table.iter().all(|&cell| cell == 0), "zeroed on the pool");
        let table = with_len(table, 1 << 20);
        let rest = &table[cells..];
        assert!(
            !rest.is_empty() && rest.iter().all(|&cell| cell == 9),
            "the rest is not written on the pool"
        );
    }
}

// After the loop's last preliminary stage the keep frees its table (`release`); a release
// of an empty keep frees nothing, and a later build allocates its table as the first build.
#[test]
fn a_release_frees_the_kept_table() {
    let keep = Keep::default();
    assert!(!keep.release(), "nothing kept");
    let (table, from_keep) = keep.take(8, false);
    assert!(!from_keep);
    keep.give_back(table);
    assert!(kept(&keep) >= 8);
    assert!(keep.release(), "the kept table is freed");
    assert_eq!(kept(&keep), 0);
    let (table, from_keep) = keep.take(8, false);
    assert!(!from_keep, "a fresh table after a release");
    assert_eq!(table, vec![0; 8]);
}

// A CSR build takes the kept table as the buffer of its `offsets` when it has room for the build's
// elements; with nothing kept, or less room (freed first: nothing is copied), it gets a fresh one
// with the room asked for. A build that writes fewer elements than the room (a packed head) gives
// the whole room back, and a chains build after it finds every cell 0.
#[test]
fn a_csr_build_takes_the_kept_table_where_it_has_room() {
    let keep = Keep::default();
    let fresh = keep.take_buffer(4);
    assert!(
        fresh.is_empty() && fresh.capacity() >= 4,
        "nothing kept: a fresh buffer"
    );
    let table = vec![3u32; 8];
    let ptr = table.as_ptr();
    keep.give_back(table);
    let table = keep.take_buffer(8);
    assert_eq!(table.as_ptr(), ptr, "room for the build: the kept table");
    assert!(table.is_empty(), "without its old values");
    let mut offsets = super::super::x_dc_csr::x_offsets_buffer(table, 4);
    assert_eq!(offsets.as_ptr(), ptr, "the kept allocation");
    offsets.extend([1, 2, 0, 4]);
    keep.give_back(offsets);
    assert_eq!(kept(&keep), 8, "given back with its room");
    let (table, from_keep) = keep.take(8, false);
    assert!(from_keep);
    assert_eq!((table.as_ptr(), &table[..]), (ptr, &[0u32; 8][..]));
    keep.give_back(table);
    let table = keep.take_buffer(9);
    assert!(
        table.is_empty() && table.capacity() >= 9,
        "less room: a fresh buffer"
    );
    assert_eq!(kept(&keep), 0, "the kept table is freed first");
}

// EXPERIMENT (LOSAT_X_CSRQSKEEP): the keep holds the given-back `qs` with the most room (one with
// less stays with its CSR, which frees it); a CSR build takes it, emptied, when its capacity holds
// the build's elements, and otherwise frees it and allocates; the loop's first build finds none.
#[test]
fn a_kept_qs_goes_to_a_build_it_has_room_for() {
    let keep = Keep::default();
    let first = qs_buffer(keep.take_qs_when(true), 100);
    assert!(
        first.is_empty() && first.capacity() >= 100,
        "none kept: a fresh qs"
    );
    let mut qs = vec![7u32; 100];
    keep.give_back_qs_when(&mut qs, true);
    assert_eq!((qs.capacity(), kept_qs(&keep)), (0, 100), "taken back");
    let mut less = vec![5u32; 10];
    keep.give_back_qs_when(&mut less, true);
    assert_eq!(
        (less.len(), kept_qs(&keep)),
        (10, 100),
        "less room: left to its CSR"
    );
    let mut more = vec![9u32; 200];
    let ptr = more.as_ptr();
    keep.give_back_qs_when(&mut more, true);
    assert_eq!(
        (more.capacity(), kept_qs(&keep)),
        (0, 200),
        "more room: kept instead"
    );
    let mut taken = qs_buffer(keep.take_qs_when(true), 200);
    assert_eq!(
        (taken.as_ptr(), taken.len(), kept_qs(&keep)),
        (ptr, 0, 0),
        "room for the build: the kept qs, emptied"
    );
    taken.resize(150, 3);
    keep.give_back_qs_when(&mut taken, true);
    let fresh = qs_buffer(keep.take_qs_when(true), 201);
    assert!(
        fresh.is_empty() && fresh.capacity() >= 201,
        "too small: a fresh qs"
    );
    assert_eq!(kept_qs(&keep), 0, "the kept qs freed");
}

// EXPERIMENT (LOSAT_X_CSRQSKEEP): a release frees the kept table alone. The loop closes the keep
// to `qs` once its last tables are built (`close_qs`), before their scan and the release, so it
// holds no `qs` by then; one kept anyway stays until the keep is closed (or dropped). No part of
// this reads LOSAT_X_CSRQSKEEP.
#[test]
fn a_release_frees_the_table_and_leaves_the_qs_to_the_close() {
    let keep = Keep::default();
    keep.give_back(vec![1; 8]);
    let mut qs = vec![2u32; 64];
    keep.give_back_qs_when(&mut qs, true);
    assert_eq!((kept(&keep), kept_qs(&keep)), (8, 64));
    assert!(keep.release());
    assert_eq!(
        (kept(&keep), kept_qs(&keep)),
        (0, 64),
        "the table freed, the qs left"
    );
    keep.close_qs_when(true);
    assert_eq!(kept_qs(&keep), 0, "the qs freed by the close");
    let after = qs_buffer(keep.take_qs_when(true), 64);
    assert!(after.is_empty() && after.capacity() >= 64);
}

// EXPERIMENT (LOSAT_X_CSRQSKEEP): closing the keep once the loop's last tables are built
// (`close_qs`) frees the kept `qs` (which a last table of chains did not take), and the last CSR's
// `qs` stays with the CSR, which frees it with its table as before the switch; the kept table is
// left to `release`.
#[test]
fn a_closed_keep_frees_its_qs_and_takes_none_back() {
    let keep = Keep::default();
    keep.give_back(vec![1; 8]);
    let mut qs = vec![2u32; 64];
    keep.give_back_qs_when(&mut qs, true);
    keep.close_qs_when(true);
    assert_eq!((kept(&keep), kept_qs(&keep)), (8, 0), "the kept qs freed");
    let mut last = vec![5u32; 128];
    let ptr = last.as_ptr();
    keep.give_back_qs_when(&mut last, true);
    assert_eq!(
        (last.as_ptr(), last.len(), kept_qs(&keep)),
        (ptr, 128, 0),
        "the last CSR keeps its own qs"
    );
    assert!(keep.release());
    assert_eq!((kept(&keep), kept_qs(&keep)), (0, 0));
}

// EXPERIMENT (LOSAT_X_CSRQSKEEP=0): a build gets no kept `qs` (`None`: it allocates its own, as
// before the switch), and a dropped CSR's `qs` stays with the CSR, which frees it.
#[test]
fn with_the_qs_switch_off_no_qs_is_kept() {
    let keep = Keep::default();
    assert!(keep.take_qs_when(false).is_none());
    let mut qs = vec![4u32; 32];
    let ptr = qs.as_ptr();
    keep.give_back_qs_when(&mut qs, false);
    assert_eq!((qs.as_ptr(), qs.len(), kept_qs(&keep)), (ptr, 32, 0));
    let own = qs_buffer(None, 32);
    assert!(own.is_empty() && own.capacity() >= 32);
    keep.close_qs_when(false);
    assert!(!keep.qs.lock().unwrap().closed, "closing does nothing");
}

// LOSAT_X_MBCSR: the batches of a search can take either side of its size rule at 4^12 cells, so
// a chains build can follow a CSR build on one keep; it is the fresh build.
#[test]
fn chains_after_a_csr_of_4_12_cells_are_the_fresh_build() {
    let mut rng = Lcg(0x6b65_6571);
    let keep = Arc::new(Keep::default());
    let (queries, offsets, masks, word_length, _) = random_case(&mut rng);
    let word_length = word_length.max(12);
    let refs: Vec<&[u8]> = queries.iter().map(Vec::as_slice).collect();
    let build = |keep: Option<&Arc<Keep>>, letters: Option<u64>| {
        build_mb_lookup(
            &refs,
            &offsets,
            word_length,
            12,
            &masks,
            None,
            0,
            1_000_000,
            false,
            keep,
            keep.is_some(),
            letters,
        )
    };
    drop(build(Some(&keep), None));
    let csr = build(Some(&keep), Some(u64::MAX));
    assert_eq!(
        csr.x_csr.is_some(),
        super::super::x_bn_csr::x_will_pack(false) && super::super::x_bn_csr::x_mb12_on()
    );
    drop(csr);
    let fresh = build(None, None);
    let built = build(Some(&keep), None);
    let next_pos_len = queries
        .iter()
        .zip(&offsets)
        .map(|(q, &o)| o.max(0) as usize + q.len())
        .max()
        .unwrap_or(0)
        + 1;
    assert_same(&built, &fresh, 1 << 24, next_pos_len, "chains after a CSR");
}

// The chains of 1 MiB or more, of a contiguous and of a discontiguous table, have the capacity that
// glibc maps whatever it freed before (`x_mapped_zeros`), on a fresh table and on a kept one.
#[test]
fn long_chains_have_the_mapped_capacity() {
    let mut rng = Lcg(0x6b65_6572);
    let query: Vec<u8> = (0..400_000).map(|_| rng.below(4) as u8).collect();
    let check = |chains: &Vec<u32>, what: &str| {
        assert!(chains.len() >= query.len(), "{what}");
        assert_eq!(
            chains.capacity(),
            crate::utils::x_mapped::x_mapped_capacity(chains.len(), 4),
            "{what}"
        );
    };
    let keep = Arc::new(Keep::default());
    for batch in 0..2 {
        // Reading order: 4-byte chains (LOSAT_X_MB24's are the newest-first tables').
        let built = build_mb_lookup(
            &[&query],
            &[0],
            12,
            12,
            &[Vec::new()],
            None,
            0,
            1_000_000,
            true,
            Some(&keep),
            true,
            None,
        );
        check(&built.next_pos, &format!("contiguous, batch {batch}"));
    }
    let built = super::super::build_disc_mb_lookup(
        &[&query],
        &[0],
        11,
        18,
        super::super::DiscWordType::TwoTemplates,
        &[Vec::new()],
        query.len(),
    );
    check(&built.mb_lookup.next_pos, "discontiguous");
    let disc = built.disc().expect("discontiguous table");
    check(&disc.next_pos2, "the second template");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:1262
// Random queries (ambiguity codes, masks, both cell orders) of tables of 4^4 to 4^12 cells in
// a row through one keep, one after another and on pools of 2 and 5 threads (the pool fill
// with `Kept::Resident` or, on a fresh table, `Kept::Later`; the prefault round has its own
// tests, `x_mb_lookup_once_tests.rs`): every build equals the same build on a fresh table, every
// build of no more cells than the kept table has room for takes it (filled by earlier builds). With
// LOSAT_X_MB24 the newest-first tables of 4^12 cells take the words of their 3-byte heads, fewer
// than 4^12. With LOSAT_X_BNCSRPACK a newest-first table of 4^8 to 4^11 cells is CSR at any size,
// so those tables are built in reading order here, which keeps their chains (the switch off builds
// them newest first too).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn builds_on_a_kept_table_are_the_fresh_builds() {
    const LUTS: [usize; 8] = [11, 8, 11, 11, 4, 12, 9, 12];
    let mut rng = Lcg(0x6b65_6570);
    for threads in [1usize, 2, 5] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| {
            let keep = Arc::new(Keep::default());
            let (mut reused, mut reused_written) = (0, 0);
            for case in 0..LUTS.len() * 2 {
                let (queries, offsets, masks, word_length, _) = random_case(&mut rng);
                let lut = LUTS[case % LUTS.len()];
                let word_length = word_length.max(lut);
                let refs: Vec<&[u8]> = queries.iter().map(Vec::as_slice).collect();
                let ascending = case % 3 == 1
                    || (super::super::x_bn_csr::x_will_pack(false) && (8..=11).contains(&lut));
                let fresh = build_mb_lookup(
                    &refs,
                    &offsets,
                    word_length,
                    lut,
                    &masks,
                    None,
                    0,
                    1_000_000,
                    ascending,
                    None,
                    false,
                    None,
                );
                let next_pos_len = queries
                    .iter()
                    .zip(&offsets)
                    .map(|(q, &o)| o.max(0) as usize + q.len())
                    .max()
                    .unwrap_or(0)
                    + 1;
                let cells = if fresh.x_narrow.is_some() {
                    x_mb_narrow::words_for(1 << (2 * lut))
                } else {
                    1 << (2 * lut)
                };
                let (room, ptr, written) = {
                    let table = keep.kept.lock().unwrap();
                    let start = &table[..table.len().min(cells)];
                    (
                        table.capacity(),
                        table.as_ptr(),
                        start.iter().any(|&c| c != 0),
                    )
                };
                let built = build_mb_lookup(
                    &refs,
                    &offsets,
                    word_length,
                    lut,
                    &masks,
                    None,
                    0,
                    1_000_000,
                    ascending,
                    Some(&keep),
                    true,
                    None,
                );
                assert_eq!(kept(&keep), 0, "case {case}: taken, or freed");
                assert_eq!(built.x_table().len(), cells, "case {case}");
                if room >= cells {
                    assert_eq!(built.x_table().as_ptr(), ptr, "case {case}: kept");
                    reused += 1;
                    reused_written += usize::from(written);
                }
                assert_same(
                    &built,
                    &fresh,
                    1 << (2 * lut),
                    next_pos_len,
                    &format!("case {case} lut {lut} threads {threads}"),
                );
                drop(built);
                let expected = if room >= cells { room } else { cells + 2 };
                assert_eq!(kept(&keep), expected, "case {case}: given back");
            }
            // Every build but the first (4^11) and the first 4^12, which is longer than the
            // kept table: 14 of 16. With LOSAT_X_MB24 the first 4^12 (case 5) is a 3-byte
            // table, shorter than a 4-byte one, so the next 4^12 (case 7, ascending: 4-byte)
            // is longer than the kept table too: 13.
            let expected = if x_mb_narrow::on() { 13 } else { 14 };
            assert_eq!(
                reused, expected,
                "threads {threads}: builds on a kept table"
            );
            assert!(
                reused_written >= 7,
                "threads {threads}: {reused_written} filled tables kept"
            );
        });
    }
}
