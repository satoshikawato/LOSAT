//! EXPERIMENT (LOSAT_X_TBXQSLICE): the scan of a unit of the unit path
//! (x_pair_par.rs) in slices of its query group, each slice with its own lookup table, all of them
//! on the unit's one diagonal table. A child module of x_pair_par.rs.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:500-516
//! A unit scans its subject chunk once, and at each subject position `s` the lookup gives the hits
//! of every query offset of the group, so the cells it touches, `q - s`, lie anywhere in the
//! table (the group's span plus the chunk, 4 bytes a cell). Where the group is a long query frame
//! (Sakai, 1.83 M letters a frame) one table is about 7 MB: it fits the L3 at one thread, but not
//! 8 or 16 of them, and the units' cycles grow by 39 % (8 threads) and 82 % (16 threads) for the
//! same instructions (v4 line A, llc-sakai-20261018/DESIGN_qslice.md §1). Here such a group is
//! cut into slices of consecutive query offsets, one lookup table each (the group's table with
//! every chain filtered to the slice), and the unit scans its chunk once per slice, in slice order,
//! on the same table, which is not cleared between slices. While slice j `[a, b)` is scanned, the
//! cells touched at subject position `s` are `[a - s, b - s)`: a window of the slice's width that
//! moves one cell per subject position. With slices of at most the switch's letters (built-in
//! `X_QSLICE_LETTERS`) the window fits the core's L2.
//!
//! # Why the result is that of `scan_unit`
//!
//! Following the items of x_pair_par.rs's proof:
//! 1. A hit's decision reads and writes only its own cell, and depends on the earlier hits of that
//!    cell (item 1). The extension reads only the two sequences and the matrix.
//! 2. Same hits, same order on each cell. A slice's chain is the group's chain filtered to the
//!    slice, order kept, so the slices' scans emit exactly the group's hits, each once (a hit
//!    (q, s) comes from the slice that holds q). The hits of one cell (diagonal d) are (q, q - d)
//!    with distinct s; those from slice j have s in `[a_j - d, b_j - d)`, below every s of slice
//!    j + 1, and each slice's scan emits its hits in ascending s. So each cell sees its hits in
//!    ascending s, the order of `scan_unit`. Only hits of different cells change their order.
//! 3. Same start. The table is set up once per unit, as `scan_unit` sets it up (the group's bounds,
//!    hence the same `lo` and width); every cell acts as a fresh one at first (`XScratch::table`),
//!    and by 2 it then takes the same updates. What the unit leaves in the table is what
//!    `scan_unit` leaves, cell for cell.
//! 4. Same list after the chunk's sort. The unit saves the same init HSPs (1-3), each where
//!    `scan_unit` saves it relative to the other init HSPs of its cell; init HSPs of different
//!    cells may change order. The chunk's list is concatenated in unit order and sorted with the
//!    stable `score_compare_match` (LOSAT_X_TBXKMERGE: each unit's list sorted alone, then merged
//!    with the same comparator, x_kmerge.rs); records the comparator calls equal share `s_start`
//!    and the absolute `q_start`, so they lie on one cell of one unit, in the same relative order.
//!    The stable sorts therefore return `scan_unit`'s sorted lists element for element.
//! 5. The tables. `XPairLutQuery::x_build_group` builds a table from any list of lookup locations
//!    (x_pair_lut.rs, items 1-5: the full chains filtered to the offsets of the words of those
//!    locations, order kept). A slice's locations are the group's, each cut at the slice bounds by
//!    word start (`x_slice_locations`): a word lies in one location of the list and starts in one
//!    slice, and whether a word is added depends only on its own letters
//!    (`blast_lookup_index_query_exact_matches`), so the slice's exact backbone is the group's
//!    filtered to the slice, order kept, and so is its table. Where the reference builder runs
//!    (`build_groups`), the slices are its filter at the slice bounds (`build_tables`). The stub's
//!    `longest_chain` sums each cell over a partition of the entries, the slices as well as the
//!    groups. Each slice's scan sizes its offset array from its own table, as NCBI sizes it from
//!    the table it scans (lookup_wrap.c:264-266); where a scan call ends does not matter (item 2 of
//!    x_pair_par.rs).
//!
//! # The rule
//!
//! `LOSAT_X_TBXQSLICE` is a value switch. Unset (or `=1`), a group is cut into slices of at most
//! `X_QSLICE_LETTERS` letters where its query offsets (its contexts' extent, sentinels included)
//! span more letters and reach the target's bound (`X_BUILT_IN`):
//! - x86-64 (`X_RULE_X86_64`): the span times the search's threads is at least 6 Mi letters. There
//!   the diagonal tables of all threads at once (4 bytes a cell) crowd the L3; below it the whole
//!   group's scan (with LOSAT_X_TBXPREFETCH where the table is large) is as fast or faster (Sakai
//!   at one thread: the slices x1.015).
//! - aarch64 (`X_RULE_AARCH64`): the span alone is at least 640 Ki letters (one query of about
//!   2 Mb), whatever the threads. On Neoverse N2 and V3 the slices gain at one thread as they do
//!   at four (Sakai x0.78-0.86 and x0.73-0.81), so the bound is where one group's table no longer
//!   suits one core; frames of 0.3 M letters gained on N2 and lost 2-4 % on V3.
//! - other targets (WebAssembly): not measured, never cut.
//!
//! No batch is cut whose units may need a masked table (LOSAT_X_TBXUNITMASK), which the slices
//! cannot use: a band batch (`x_band`) with a subject chunk longer than the reference table
//! (`x_unmasked_fits`; a 2 Mb query against one sequence of more than 12.6 Mb) keeps its groups and
//! their masked tables.
//!
//! `=N` (2 to `X_QSLICE_MAX_LETTERS`) cuts, on x86-64 and aarch64, every group of more
//! than N letters into slices of at most N, whatever the threads (tuning and tests; with at most
//! `X_QSLICE_MAX_SLICES` slices a group, wider where N is small). A group is cut into the fewest
//! equal slices (`X_QSLICE_MAX_SLICES` at most; `x_partition`); the cut does not depend on the
//! subjects. A batch in which no group is cut runs as before (`scan_unit`, whose machine code does
//! not change); in a batch with a cut group every group's units take this path (a group that is not
//! cut is one slice). The groups of a search whose slice table would not fit beside the slice's
//! window are never cut (`x_slices_fit`: words of 4 letters, whose backbone alone exceeds the window;
//! cut at 8 to 32 threads on two 0.6 Mb genomes, they took 4-9 % more time and 80-240 MiB more
//! memory). The size of a slice changes no output.
//! The probes of LOSAT_TIMING / LOSAT_X_STATS (x_unit_probe.rs) need the group's table: with them
//! nothing is cut.
//!
//! Interactions, read by the window (the widest slice's span of entries) in place of the group:
//! LOSAT_X_TBXPREFETCH prefetches where the window reaches its size, and LOSAT_X_TBXEXTBATCH holds
//! the extensions back where the window reaches its span (both rules unchanged otherwise). The
//! pending marks of LOSAT_X_TBXEXTBATCH stay valid across slices (a mark is resolved before the
//! next hit on its cell is tested, from whichever slice); the batch is flushed at the end of the
//! unit.

#[cfg(test)]
use super::x_kmerge::XUnitSort;
use super::x_tbx_extbatch::{self, XPendBatch, BATCH};
use super::*;

/// The most letters of a slice when the switch is not given a number (128 Ki: a window of
/// 512 KiB, which fits the core's L2 with the slice's backbone).
const X_QSLICE_LETTERS: usize = 1 << 17;
/// The largest number the switch takes; a value outside 2..=X_QSLICE_MAX_LETTERS other than `0`,
/// or a non-numeric one, gives the built-in rule (`xswitch::value`).
const X_QSLICE_MAX_LETTERS: usize = 1 << 30;
/// The most slices of one group: each slice table has its own backbone (about 460 KB), so a small
/// value of the switch on a long group widens the slices instead.
const X_QSLICE_MAX_SLICES: u64 = 64;

/// The switch's rule: the most letters of a slice, and the least span, and the least span times
/// threads, of a group that is cut (0 and 0: every group longer than a slice).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct XSliceRule {
    letters: usize,
    min_span: u64,
    min_span_threads: u64,
}

// No NCBI counterpart: the rule's arithmetic (module doc).
impl XSliceRule {
    /// The least span of a group that is cut in a search of `threads` threads.
    fn min_len(&self, threads: usize) -> u64 {
        self.min_span
            .max(self.min_span_threads.div_ceil(threads.max(1) as u64))
    }
}

/// The built-in rule on x86-64: 6 Mi letters are 24 MiB of diagonal tables at once (on the
/// workstation 4.3 M lost 0.5 % and 7.3 M gained 28 %).
const X_RULE_X86_64: XSliceRule = XSliceRule {
    letters: X_QSLICE_LETTERS,
    min_span: 0,
    min_span_threads: 6 << 20,
};
/// The built-in rule on aarch64: 640 Ki letters are 2.5 MiB of one unit's diagonal table (one
/// thread, frames of 0.7 M letters: x0.87-0.90 on Neoverse N2, x0.92 on V3; of 0.3 M: x0.92-0.99
/// and x1.02).
const X_RULE_AARCH64: XSliceRule = XSliceRule {
    letters: X_QSLICE_LETTERS,
    min_span: 640 << 10,
    min_span_threads: 0,
};
/// The target's built-in rule; `None` where no group is ever cut.
const X_BUILT_IN: Option<XSliceRule> = if cfg!(target_arch = "x86_64") {
    Some(X_RULE_X86_64)
} else if cfg!(target_arch = "aarch64") {
    Some(X_RULE_AARCH64)
} else {
    None
};

// No NCBI counterpart: which scan the units of the unit path use (scheduling only). Read once per
// process, as the other modes of x_pair_par.rs.
/// LOSAT_X_TBXQSLICE: a strict-set value switch (`utils/xswitch.rs`). `None` when it is off (`0`)
/// and on targets without a built-in rule; the built-in rule (`X_BUILT_IN`)
/// when it is not given a number (the built-in passed to `xswitch::value` is 0, outside the range);
/// otherwise slices of at most the number given, on every group.
fn slice_rule() -> Option<XSliceRule> {
    static RULE: OnceLock<Option<XSliceRule>> = OnceLock::new();
    *RULE.get_or_init(|| {
        let built_in = X_BUILT_IN?;
        match crate::utils::xswitch::value("LOSAT_X_TBXQSLICE", 2..=X_QSLICE_MAX_LETTERS, 0)? {
            0 => Some(built_in),
            letters => Some(XSliceRule {
                letters,
                min_span: 0,
                min_span_threads: 0,
            }),
        }
    })
}

// No NCBI counterpart: a term of the rule (module doc; SC10b PR-3). A slice has a lookup table of its
// own, so a cut group repeats the table's backbone once per slice, and the slice width
// (`X_QSLICE_LETTERS`) was chosen so that the slice's window fits the core's L2 with the slice's
// backbone. That holds for words of 2 and 3 letters (892 and 28,540 cells, 14 KB and 457 KB); a
// backbone of 4-letter words has 913,276 cells (14.6 MB; 2-4 MB compacted), larger than the window
// itself, so its slices would bring no locality and multiply the tables.
/// Whether the groups of a batch of `word_length`-letter words may be cut: a slice table's backbone
/// (16-byte cells, `compute_backbone_size`) is no larger than the slice's window
/// (`X_QSLICE_LETTERS` diagonal cells, `DiagStruct`).
#[inline(always)]
pub(super) const fn x_slices_fit(word_length: usize) -> bool {
    use crate::algorithm::tblastx::lookup::LOOKUP_ALPHABET_SIZE;
    let charsize = LOOKUP_ALPHABET_SIZE.ilog2() as usize + 1;
    if word_length * charsize >= usize::BITS as usize {
        return false;
    }
    // compute_backbone_size (blast_aalookup.c:238-240), as a constant expression.
    let mut cells = 0usize;
    let mut i = 0usize;
    while i < word_length {
        cells |= (LOOKUP_ALPHABET_SIZE - 1) << (i * charsize);
        i += 1;
    }
    cells += 1;
    cells * std::mem::size_of::<BackboneCell>()
        <= X_QSLICE_LETTERS * std::mem::size_of::<DiagStruct>()
}

// No NCBI counterpart: the rule of the switch for one batch (module doc). The groups are those of
// `group_starts`; group g holds the query offsets from its first context's `frame_base` to the
// next group's (the last group: to the end of its last context). `threads` are the search pool's;
// `unmasked`: the units may keep unmasked tables (`x_unmasked_fits`), else nothing is cut.
/// For each group, the first query offset of each of its slices (the group's own first offset
/// first), or None when no group is cut: the switch is off, a probe runs, or no group passes the
/// rule.
pub(super) fn partition(
    contexts: &[QueryContext],
    starts: &[usize],
    threads: usize,
    unmasked: bool,
) -> Option<Vec<Vec<i32>>> {
    let rule = slice_rule()?;
    if x_unit_probe::mode() != 0 {
        return None;
    }
    let parts = x_cuts(rule, contexts, starts, threads, unmasked);
    crate::utils::xreach::x_reach!("LOSAT_X_TBXQSLICE", parts.is_some());
    parts
}

// No NCBI counterpart: the rule alone (module doc), without the conditions of `partition` that
// depend on diagnostics (the probes), for LOSAT_X_TBXUNITMASK
// (x_pair_par.rs module doc), whose choices must not change with them.
/// Whether the switch's rule cuts a group of `contexts` (first contexts `starts`) at `threads`
/// threads, whatever the diagnostics switches say.
pub(super) fn rule_cuts(
    contexts: &[QueryContext],
    starts: &[usize],
    threads: usize,
    unmasked: bool,
) -> bool {
    slice_rule().is_some_and(|rule| x_cuts(rule, contexts, starts, threads, unmasked).is_some())
}

// No NCBI counterpart: the rule for one batch (module doc), the one statement of `partition` and
// `rule_cuts`.
/// The slices `rule` cuts a batch's groups into, or None when it cuts no group.
fn x_cuts(
    rule: XSliceRule,
    contexts: &[QueryContext],
    starts: &[usize],
    threads: usize,
    unmasked: bool,
) -> Option<Vec<Vec<i32>>> {
    let spans = x_group_spans(contexts, starts);
    unmasked
        .then(|| x_partition(&spans, rule.letters, rule.min_len(threads)))
        .flatten()
}

// No NCBI counterpart: the rule's input (module doc).
/// The query offsets `[a, b)` of each group (`group_starts`'s first contexts `starts`).
pub(super) fn x_group_spans(contexts: &[QueryContext], starts: &[usize]) -> Vec<(i32, i32)> {
    let end = contexts
        .last()
        .map(|c| c.frame_base + c.aa_len as i32)
        .unwrap_or(0);
    starts
        .iter()
        .enumerate()
        .map(|(g, &c)| {
            let b = starts
                .get(g + 1)
                .map(|&next| contexts[next].frame_base)
                .unwrap_or(end);
            (contexts[c].frame_base, b)
        })
        .collect()
}

// No NCBI counterpart: the rule's arithmetic (module doc).
/// `partition` for groups of query offsets `spans` and slices of at most `width` letters: a group
/// of `len > width` letters and at least `min_len` is cut into `k = ceil(len / width)` slices (at
/// most `X_QSLICE_MAX_SLICES`) starting at `a + floor(j len / k)`, j = 0..k; None when no group is
/// cut.
fn x_partition(spans: &[(i32, i32)], width: usize, min_len: u64) -> Option<Vec<Vec<i32>>> {
    let mut cut = false;
    let parts = spans
        .iter()
        .map(|&(a, b)| {
            let len = (i64::from(b) - i64::from(a)).max(0) as u64;
            let k = if len >= min_len {
                len.div_ceil(width.max(1) as u64)
                    .clamp(1, X_QSLICE_MAX_SLICES)
            } else {
                1
            };
            cut |= k > 1;
            (0..k).map(|j| a + (j * len / k) as i32).collect()
        })
        .collect();
    cut.then_some(parts)
}

/// One group of a batch with a cut group: its slices, in query order, each an `XGroup` (the slice's
/// table, and its entries' bounds), and the bounds of the group's entries, those of its whole
/// table.
pub(super) struct XSliced {
    q_min: u32,
    q_max: u32,
    /// The largest span of a slice's entries (`x_unit_span`), the window the rules read.
    window: usize,
    slices: Vec<XGroup>,
}

// No NCBI counterpart: the bounds of a cut group's tables (scheduling and the rules only).
impl XSliced {
    /// Whether the group has lookup entries (`longest_chain > 0` of its whole table).
    pub(super) fn has_entries(&self) -> bool {
        self.slices.iter().any(|s| s.lookup.longest_chain > 0)
    }

    /// The group's span, `x_unit_span` of its whole table.
    fn span(&self) -> usize {
        (self.q_max - self.q_min) as usize
    }

    /// The window: the largest span of a slice's entries.
    fn window(&self) -> usize {
        self.window
    }

    /// The group's slice tables, in slice order.
    pub(super) fn slices(&self) -> &[XGroup] {
        &self.slices
    }

    /// The group's slice tables, in slice order, to make their presence bytes
    /// (`XPairPar::prepare`, LOSAT_X_TBXSCANBYTE).
    pub(super) fn slices_mut(&mut self) -> &mut [XGroup] {
        &mut self.slices
    }
}

// No NCBI counterpart: the stub's `longest_chain` reads every table (module doc, item 5).
/// The tables of every slice of every group, in order (the stub's partition of the entries).
pub(super) fn tables(sliced: &[XSliced]) -> impl Iterator<Item = &BlastAaLookupTable> {
    sliced
        .iter()
        .flat_map(|g| g.slices.iter().map(|s| &s.lookup))
}

// No NCBI counterpart: the slice tables arranged by group (scheduling only).
/// The groups of `parts` from their slice `tables`, in (group, slice) order. A group's bounds are
/// those of its slices with entries (0 and 0 without any, as for a whole table without entries).
fn x_assemble(parts: &[Vec<i32>], tables: Vec<XGroup>) -> Vec<XSliced> {
    let mut tables = tables.into_iter();
    let sliced: Vec<XSliced> = parts
        .iter()
        .map(|p| {
            let slices: Vec<XGroup> = tables.by_ref().take(p.len()).collect();
            assert_eq!(
                slices.len(),
                p.len(),
                "LOSAT_X_TBXQSLICE: a table per slice"
            );
            let full = || slices.iter().filter(|s| s.lookup.longest_chain > 0);
            XSliced {
                q_min: full().map(|s| s.q_min).min().unwrap_or(0),
                q_max: full().map(|s| s.q_max).max().unwrap_or(0),
                window: full().map(x_unit_span).max().unwrap_or(0),
                slices,
            }
        })
        .collect();
    assert!(
        tables.next().is_none(),
        "LOSAT_X_TBXQSLICE: a slice per table"
    );
    sliced
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_lookup.c:105-115
// A location [from, to] adds the words that start at from..=to - word_length + 1 and hold no
// invalid letter (module doc, item 5). Each location is cut at the slice starts by word start: the
// piece of slice j is [max(from, a_j), min(last word start, b_j - 1) + word_length - 1], which adds
// exactly the location's words that start in the slice; locations without a word and empty pieces
// are left out (the indexer skips them).
/// The lookup locations of each slice of a group whose locations are `locations` (list order) and
/// whose slices start at `parts`: every location cut at the slice bounds by word start.
fn x_slice_locations(
    locations: &[(i32, i32)],
    parts: &[i32],
    word_length: i32,
) -> Vec<Vec<(i32, i32)>> {
    let mut out: Vec<Vec<(i32, i32)>> = vec![Vec::new(); parts.len()];
    for &(from, to) in locations {
        let last_start = to - (word_length - 1);
        for (j, pieces) in out.iter_mut().enumerate() {
            let first = if j == 0 { from } else { from.max(parts[j]) };
            let last = match parts.get(j + 1) {
                Some(&next) => last_start.min(next - 1),
                None => last_start,
            };
            if first <= last {
                pieces.push((first, last + (word_length - 1)));
            }
        }
    }
    out
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:454-456
// The slices' tables at the lookup build site (PAIRLUT), each by `x_build_group` from the
// slice's locations (module doc, item 5), on the calling thread or the pool as the groups are.
/// The groups of `starts` cut at `parts`, built directly from the query. None when a lookup
/// location does not lie inside one group (the reference builder must run).
pub(super) fn lut_direct_sliced(
    q: &XPairLutQuery,
    starts: &[usize],
    parts: &[Vec<i32>],
    pool: &crate::utils::threading::SearchPool<'_>,
    on_pool: bool,
) -> Option<Vec<XSliced>> {
    let locations = q.x_group_locations(starts)?;
    // The word length of the tables (`-word_size`, as `x_build_group` reads it).
    let word_length = q.word_length() as i32;
    let pieces: Vec<Vec<(i32, i32)>> = locations
        .iter()
        .zip(parts)
        .flat_map(|(group_locations, p)| x_slice_locations(group_locations, p, word_length))
        .collect();
    Some(x_assemble(
        parts,
        lut_direct_tables(q, &pieces, pool, on_pool),
    ))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:337-343
// Where the reference builder made the batch's table: the slices are its chains filtered at the
// slice bounds, as `build_groups` filters them at the group bounds (`build_tables`).
/// The groups cut at `parts`, filtered out of the batch's full table.
pub(super) fn build_sliced(lookup: &BlastAaLookupTable, parts: &[Vec<i32>]) -> Vec<XSliced> {
    let bounds: Vec<i32> = parts.iter().flatten().copied().collect();
    x_assemble(parts, build_tables(lookup, &bounds))
}

// No NCBI counterpart: the unit tests' comparison (x_pair_par.rs) of the slices built directly
// with those filtered out of the reference builder's table.
/// Asserts that both builders cut the same groups into the same slices with the same tables.
#[cfg(test)]
pub(super) fn lut_shadow_compare(direct: Option<&[XSliced]>, reference: Option<&[XSliced]>) {
    use crate::algorithm::tblastx::lookup::x_pair_lut::x_assert_same_group;
    match (direct, reference) {
        (None, None) => {}
        (Some(direct), Some(reference)) => {
            assert_eq!(
                direct.len(),
                reference.len(),
                "number of cut groups differs (direct vs reference)"
            );
            let mut t = 0usize;
            for (g, (a, b)) in direct.iter().zip(reference).enumerate() {
                assert_eq!(
                    (a.q_min, a.q_max, a.slices.len()),
                    (b.q_min, b.q_max, b.slices.len()),
                    "group {g}: bounds or slices differ (direct vs reference)"
                );
                // `t` numbers the slice tables of the batch ("group" in the messages).
                for (x, y) in a.slices.iter().zip(&b.slices) {
                    x_assert_same_group(
                        t,
                        &x.lookup,
                        (x.q_min, x.q_max),
                        &y.lookup,
                        (y.q_min, y.q_max),
                    );
                    t += 1;
                }
            }
        }
        _ => panic!("one builder cut the groups and the other did not"),
    }
}

impl<M: TbxScore> XPairPar<M> {
    // EXPERIMENT (LOSAT_X_TBXQSLICE): `run_subject_unit_fns` for a batch with a cut group. The rules
    // of LOSAT_X_TBXPREFETCH and LOSAT_X_TBXEXTBATCH read each unit's window (module doc). No NCBI
    // counterpart: dispatch only.
    /// The units of one subject of a batch with a cut group (`sliced`), run.
    pub(super) fn run_subject_unit_fns_sliced(
        &self,
        sliced: &[XSliced],
        units: &[XUnit],
        inp: &XSubject<'_>,
        pool: &crate::utils::threading::SearchPool<'_>,
        taker: &mut XTaker,
    ) -> XUnitOutputs {
        let windows = || units.iter().map(|unit| sliced[unit.g].window());
        let prefetch = x_prefetch_units(
            tbx_prefetch_min_kib(),
            windows().map(|w| w * std::mem::size_of::<DiagStruct>()),
        );
        let batched = x_tbx_extbatch::active(inp.window, inp.wordsize, windows());
        match (batched, prefetch) {
            (false, false) => self.run_units_sliced::<false, false>(units, inp, pool, taker),
            (false, true) => self.run_units_sliced::<false, true>(units, inp, pool, taker),
            (true, false) => self.run_units_sliced::<true, false>(units, inp, pool, taker),
            (true, true) => self.run_units_sliced::<true, true>(units, inp, pool, taker),
        }
    }

    // No NCBI counterpart: dispatch only.
    /// `run_units` with the sliced unit functions: batched extensions (`B`) and the prefetch
    /// (`PF`), today's lists or the compact records (LOSAT_X_SEEDCOMPACT).
    fn run_units_sliced<const B: bool, const PF: bool>(
        &self,
        units: &[XUnit],
        inp: &XSubject<'_>,
        pool: &crate::utils::threading::SearchPool<'_>,
        taker: &mut XTaker,
    ) -> XUnitOutputs {
        let sort = x_kmerge::on();
        if seed_compact() {
            XUnitOutputs::Compact(self.run_units(
                units,
                inp,
                pool,
                taker,
                Self::run_unit_compact_sliced::<B, PF>,
                sort,
            ))
        } else {
            XUnitOutputs::Full(self.run_units(
                units,
                inp,
                pool,
                taker,
                Self::run_unit_sliced::<B, PF>,
                sort,
            ))
        }
    }

    // No NCBI counterpart: the unit's group (scheduling only).
    /// The group of `unit` in a batch with a cut group.
    fn x_sliced(&self, unit: &XUnit) -> &XSliced {
        &self
            .sliced
            .as_ref()
            .expect("LOSAT_X_TBXQSLICE: a sliced unit of a batch without slices")[unit.g]
    }

    // EXPERIMENT (LOSAT_X_TBXQSLICE): `run_unit` in slices.
    /// The saved init HSPs of one unit.
    #[inline(never)]
    fn run_unit_sliced<const B: bool, const PF: bool>(
        &self,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
    ) -> Vec<InitHSP> {
        let mut init_hsps: Vec<InitHSP> = Vec::new();
        // EXPERIMENT (LOSAT_X_TBXHITBF): the scan in slices or its branch-free hit loop
        // (x_tbx_hitbf.rs).
        self.scan_unit_sliced_or_bf::<_, B, PF>(
            self.x_sliced(unit),
            unit,
            inp,
            scratch,
            &mut init_hsps,
        );
        init_hsps
    }

    // EXPERIMENT (LOSAT_X_TBXQSLICE): `run_unit_compact` in slices; LOSAT_X_SEEDUNMAP acts as there
    // (`x_records_for` on the group's span, `x_unit_copy`).
    /// The saved init HSPs of one unit as compact records.
    #[inline(never)]
    fn run_unit_compact_sliced<const B: bool, const PF: bool>(
        &self,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
    ) -> Vec<XUnitHsp> {
        let mut records = std::mem::take(&mut scratch.records);
        records.clear();
        let mapped = x_records_for(self.x_sliced(unit).span(), unit, scratch, &mut records);
        self.scan_unit_sliced_or_bf::<_, B, PF>(
            self.x_sliced(unit),
            unit,
            inp,
            scratch,
            &mut records,
        );
        let exact = x_unit_copy(&records, mapped, std::mem::take(&mut scratch.list));
        scratch.records = records;
        exact
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:494-516
    // The scan loop of `scan_unit` (the reference's, `scan_chunk_plain` with
    // `word_finder::scan_next_hits`, on one unit) once per slice with the slice's table,
    // in slice order, on the unit's one table (module doc, items 1-3), with `x_hit`, or with
    // `x_hit_batched` of LOSAT_X_TBXEXTBATCH (`B`; the batch flushed at the end of the unit), and
    // LOSAT_X_TBXPREFETCH's hint (`PF`) as in `scan_unit`.
    /// Scans one unit of the cut batch's group `group` in slices and saves its init HSPs into
    /// `init_hsps`.
    #[inline(always)]
    pub(super) fn scan_unit_sliced<S: XInitSink, const B: bool, const PF: bool>(
        &self,
        group: &XSliced,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
        init_hsps: &mut S,
    ) {
        self.scan_unit_sliced_hits::<S, B, PF, false, false, 0>(
            group, unit, inp, scratch, init_hsps,
        );
    }

    // EXPERIMENT (LOSAT_X_TBXHITBF, x_tbx_hitbf.rs): with `BF` the hits of a batch go through
    // `x_hits_bf`, which takes the too-far and overlap outcomes without a branch and hands the
    // others to `x_hit` (or `x_hit_batched` with `B`); without it this is the loop before the
    // switch. `BF` runs only where `x_tbx_hitbf::fits` holds.
    /// `scan_unit_sliced`, with `BF` the branch-free hit loop of LOSAT_X_TBXHITBF and with `SENT` (a
    /// word length, 0: none) the extensions of `TbxScore::sent_two_hit_of` (LOSAT_X_TBXUNGAPSENT).
    #[inline(always)]
    pub(super) fn scan_unit_sliced_hits<
        S: XInitSink,
        const B: bool,
        const PF: bool,
        const BF: bool,
        const STEP: bool,
        const SENT: usize,
    >(
        &self,
        group: &XSliced,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
        init_hsps: &mut S,
    ) {
        // LOSAT_X_TBXUNGAPSENT: as in `scan_unit_cells`.
        let sent = SENT != 0;
        assert!(!sent || self.x_unit_sent(unit, inp));
        let wordsize = inp.wordsize;
        let window = inp.window;
        let s_frame = &inp.s_frames_preliminary[unit.f];
        let subject_full = &s_frame.aa_seq;
        let subject_all = &subject_full[1..subject_full.len() - 1];
        let chunk = unit.chunk;
        let chunk_end = chunk.offset.saturating_add(chunk.length);
        let subject = &subject_all[chunk.offset..chunk_end];
        if subject.len() < wordsize as usize {
            return;
        }

        // The unit's table, as `scan_unit` sets it up from the whole group's bounds (module doc,
        // item 3); LOSAT_X_SEEDUNMAP as there.
        let span = group.span();
        let width = span + chunk.length;
        let mapped = x_unit_mapped(scratch.unmap, span, chunk.length);
        let diag_offset = scratch.table(width, chunk.length, window, mapped);

        let h = XHitCtx {
            diag_offset,
            window,
            wordsize,
            // `get_context_idx` reads only the batch's context bounds (`frame_bases`,
            // `num_contexts`), which every slice table carries.
            lookup: &group.slices[0].lookup,
            ctx_of: &self.ctx_of,
            contexts: inp.contexts,
            cutoff_scores: inp.cutoff_scores,
            x_dropoff_per_context: inp.x_dropoff_per_context,
            subject,
            subject_sent: if sent { subject_full } else { &[] },
            sent_keys: self.x_unit_keys(sent),
            s_f_idx: unit.f,
            s_frame: s_frame.frame,
            s_idx: inp.s_idx,
            s_len: inp.s_len,
            sc: self.sc,
            query_batch: inp.query_batch(),
        };
        // The unit's lowest diagonal, as in `scan_unit_cells`.
        let lo = h.x_unit_lo(group.q_min);
        let mut b = XPendBatch::new(BATCH);

        let ranges = XUnitRanges::new(inp, unit.f, &chunk);
        for slice in &group.slices {
            let sub = &slice.lookup;
            if sub.longest_chain <= 0 {
                continue;
            }
            // NCBI sizes the offset array from the table it scans (c++/src/algo/blast/core/lookup_wrap.c:264-266).
            let offset_array_size: i32 = OFFSET_ARRAY_SIZE + sub.longest_chain;
            // EXPERIMENT (LOSAT_X_TBXHITBF): with `BF` and `PF`, X_PREFETCH_AHEAD entries more, as
            // in `scan_unit_hits`.
            let offset_pairs_len =
                crate::algorithm::tblastx::x_scan_bf::x_offset_pairs_len(offset_array_size)
                    + if BF && PF { X_PREFETCH_AHEAD } else { 0 };
            if scratch.offset_pairs.len() < offset_pairs_len {
                scratch
                    .offset_pairs
                    .resize(offset_pairs_len, OffsetPair::default());
            }
            // Every slice scans the chunk from its start.
            let mut ranges = ranges;
            while let Some(range) = ranges.next_range() {
                let seq_ranges = [range];
                // Initialize `scan_range` to range index 0, start offset, and last word position.
                let mut scan_range: [i32; 3] = [0, range.0, range.1 - wordsize];
                // Scan batches until the current subject offset advances past the end bound.
                while scan_range[1] <= scan_range[2] {
                    let prev_scan_left = scan_range[1];
                    // Scan the next batch of subject word hits via `scansub` into `offset_pairs`.
                    let hits = slice.scan(
                        subject,
                        &seq_ranges,
                        &mut scratch.offset_pairs[..],
                        offset_array_size,
                        &mut scan_range,
                        h.bias(),
                    );
                    if hits == 0 && scan_range[1] == prev_scan_left {
                        // The reference's safety guard (`word_finder::scan_next_hits`).
                        break;
                    }
                    let diag_ptr = scratch.diag.as_mut_ptr();
                    let offset_pairs_ptr = scratch.offset_pairs.as_ptr();
                    // EXPERIMENT (LOSAT_X_TBXHITBF): the loop below, with the too-far and overlap
                    // outcomes taken without a branch (x_tbx_hitbf.rs).
                    if BF {
                        // SAFETY: hits <= offset_array_size, and with `PF` the X_PREFETCH_AHEAD
                        // entries after them are in offset_pairs too (sized above); every cell is
                        // below width <= scratch.diag.len() as below; `fits` holds (the caller's
                        // rule); every candidate's cell is a cell of this unit's table.
                        unsafe {
                            x_tbx_hitbf::x_hits_bf::<_, PF, STEP>(
                                diag_ptr,
                                offset_pairs_ptr,
                                hits as usize,
                                XUnmasked { lo },
                                width,
                                window,
                                wordsize,
                                |cell, query_offset, subject_offset| {
                                    if B {
                                        x_tbx_extbatch::x_hit_batched::<S, _, SENT>(
                                            diag_ptr,
                                            cell,
                                            query_offset,
                                            subject_offset,
                                            &h,
                                            &mut b,
                                            init_hsps,
                                        );
                                    } else {
                                        x_hit::<S, XNoProbe, _, SENT>(
                                            &mut *diag_ptr.add(cell),
                                            query_offset,
                                            subject_offset,
                                            &h,
                                            init_hsps,
                                            &mut XNoProbe,
                                        );
                                    }
                                },
                            )
                        };
                        continue;
                    }
                    // Process each hit returned in this batch in scan order.
                    for i in 0..hits as usize {
                        if PF && i + X_PREFETCH_AHEAD < hits as usize {
                            // SAFETY: as in `scan_unit`.
                            unsafe {
                                let ahead = &*offset_pairs_ptr.add(i + X_PREFETCH_AHEAD);
                                let cell =
                                    ahead.q_off.wrapping_sub(ahead.s_off).wrapping_sub(lo) as usize;
                                crate::utils::x_hint::prefetch(diag_ptr.wrapping_add(cell));
                            }
                        }
                        // SAFETY: i < hits <= offset_array_size <= offset_pairs.len().
                        let pair = unsafe { &*offset_pairs_ptr.add(i) };
                        let query_offset = pair.q_off;
                        let subject_offset = pair.s_off;
                        // Map the hit diagonal (`query_offset` minus `subject_offset`) into the unit table.
                        // Unit cell: the raw diagonal minus the unit's lowest one (no mask).
                        let diag_coord =
                            query_offset.wrapping_sub(subject_offset).wrapping_sub(lo) as usize;
                        debug_assert!(diag_coord < width, "unit diagonal outside its table");
                        if B {
                            // SAFETY: the slice's entries lie between the group's q_min and q_max
                            // and subject_offset - bias < s_len, so diag_coord < width <=
                            // scratch.diag.len(); every candidate's cell is such a cell.
                            unsafe {
                                x_tbx_extbatch::x_hit_batched::<S, _, SENT>(
                                    diag_ptr,
                                    diag_coord,
                                    query_offset,
                                    subject_offset,
                                    &h,
                                    &mut b,
                                    init_hsps,
                                )
                            };
                        } else {
                            // SAFETY: as above.
                            let diag_entry = unsafe { &mut *diag_ptr.add(diag_coord) };
                            x_hit::<S, XNoProbe, _, SENT>(
                                diag_entry,
                                query_offset,
                                subject_offset,
                                &h,
                                init_hsps,
                                &mut XNoProbe,
                            );
                        }
                    }
                }
            }
        }
        if B && b.pending() > 0 {
            // SAFETY: the candidates' cells are cells of this unit's table.
            unsafe {
                x_tbx_extbatch::flush::<S, _, SENT>(
                    &mut b,
                    scratch.diag.as_mut_ptr(),
                    &h,
                    init_hsps,
                )
            };
        }
    }
}

#[cfg(test)]
#[path = "x_tbx_qslice_tests.rs"]
mod tests;
