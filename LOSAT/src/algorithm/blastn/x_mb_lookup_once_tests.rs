use super::super::x_disc_lookup_par::{nonzero_pages, PAGE_BYTES};
use super::super::x_mb_lookup_par::tests::{random_case, repeat_case, Lcg};
use super::super::{build_two_stage_lookup, MaskedInterval};
use super::*;
use std::collections::BTreeSet;
use std::ops::Range;

/// The tables of one fill.
#[derive(Debug, PartialEq, Eq)]
struct Built {
    hashtable: Vec<u32>,
    next_pos: Vec<u32>,
    pv_array: Vec<PvArrayType>,
    helper_array: Vec<u32>,
}

/// One case: the queries, their offsets and masks, `word_length`, `lut_word_length` and
/// `ascending_cells`.
struct Case {
    queries: Vec<Vec<u8>>,
    offsets: Vec<i32>,
    masks: Vec<Vec<MaskedInterval>>,
    word_length: usize,
    lut: usize,
    ascending: bool,
}

impl Case {
    fn random(rng: &mut Lcg, ascending: bool) -> Self {
        let (queries, offsets, masks, word_length, lut) = random_case(rng);
        Self {
            queries,
            offsets,
            masks,
            word_length,
            lut,
            ascending,
        }
    }

    fn one(query: Vec<u8>, word_length: usize, lut: usize, ascending: bool) -> Self {
        Self {
            queries: vec![query],
            offsets: vec![0],
            masks: vec![Vec::new()],
            word_length,
            lut,
            ascending,
        }
    }

    /// Queries of `lut` letters, one word each (12 stream positions at `lut` 12), newest first: word
    /// `i` writes the `i`th of `cells`.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn of_cells(cells: impl Iterator<Item = usize>, lut: usize) -> Self {
        let queries: Vec<Vec<u8>> = cells
            .map(|cell| {
                (0..lut)
                    .rev()
                    .map(|i| ((cell >> (2 * i)) & 3) as u8)
                    .collect()
            })
            .collect();
        Self {
            offsets: (0..queries.len()).map(|i| (i * (lut + 1)) as i32).collect(),
            masks: queries.iter().map(|_| Vec::new()).collect(),
            queries,
            word_length: lut,
            lut,
            ascending: false,
        }
    }

    fn refs(&self) -> Vec<&[u8]> {
        self.queries.iter().map(Vec::as_slice).collect()
    }

    fn words<'a>(&'a self, refs: &'a [&'a [u8]]) -> Words<'a> {
        Words {
            queries_blastna: refs,
            query_offsets: &self.offsets,
            query_masks: &self.masks,
            word_length: self.word_length,
            lut_word_length: self.lut,
            kmer_mask: (1u64 << (2 * self.lut)) - 1,
            ascending_cells: self.ascending,
        }
    }

    /// `build_two_stage_lookup`'s table (the loop), with its counters (from 0) recomputed by
    /// the loop's statements in one part of `x_mb_lookup_par`'s fill (the tables there are
    /// checked against the loop) and its `pv_array_bts`.
    fn reference(&self, approx: usize) -> (Built, usize, usize) {
        let refs = self.refs();
        let r = build_two_stage_lookup(
            &refs,
            &self.offsets,
            self.word_length,
            self.lut,
            &self.masks,
            None,
            0,
            approx,
            self.ascending,
        );
        let mb = &r.mb_lookup;
        // (a table laid out as CSR, LOSAT_X_BNCSR, gives its chains back as the fill's arrays)
        let next_pos_len = self
            .queries
            .iter()
            .zip(&self.offsets)
            .map(|(seq, &off)| off.max(0) as usize + seq.len())
            .max()
            .unwrap_or(0)
            + 1;
        let (hashtable, next_pos) = r.x_chain_arrays(next_pos_len);
        let helper = self.helper_of(hashtable.len(), mb.pv_array.len(), mb.pv_array_bts);
        (
            Built {
                hashtable,
                next_pos,
                pv_array: mb.pv_array.clone(),
                helper_array: helper,
            },
            mb.pv_array_bts,
            mb.longest_chain,
        )
    }

    /// The loop's counters: the fill of `x_mb_lookup_par` in one part, which applies
    /// the loop's statements in reading order.
    fn helper_of(&self, cells: usize, pv_len: usize, bts: usize) -> Vec<u32> {
        let refs = self.refs();
        let words = self.words(&refs);
        let mut hashtable = vec![0u32; cells];
        let mut next_pos = vec![0u32; self.next_len()];
        let mut pv_array = vec![0 as PvArrayType; pv_len];
        let mut helper_array = vec![0u32; (cells >> 11).max(1)];
        super::super::x_mb_lookup_par::tests::fill_old(
            1,
            &words,
            Tables {
                hashtable: &mut hashtable,
                next_pos: &mut next_pos,
                pv_array: &mut pv_array,
                pv_array_bts: bts,
                helper_array: &mut helper_array,
                x_h24: false,
            },
        );
        helper_array
    }

    fn next_len(&self) -> usize {
        self.queries
            .iter()
            .zip(&self.offsets)
            .map(|(q, &o)| o.max(0) as usize + q.len())
            .max()
            .unwrap_or(0)
            + 1
    }

    /// The read-once fill, from start values `helper0` / `pv0`, with the prefault round
    /// (LOSAT_X_MBLUTPREFAULT), which `check_prefault` checks.
    fn once(
        &self,
        shape: (usize, usize),
        parts: usize,
        in_pool: bool,
        chunk: usize,
        helper0: &[u32],
        pv0: &[PvArrayType],
    ) -> (Built, OnceStats) {
        let (b, stats) = self.once_mode(shape, parts, in_pool, chunk, helper0, pv0, true, true);
        check_prefault(&b.hashtable, None, &stats, self.positions(), true);
        (b, stats)
    }

    /// `once` with LOSAT_X_MBLUTPREFAULT (`prefault`) and LOSAT_X_MBONCEBAR (`bar`) given,
    /// unchecked.
    #[allow(clippy::too_many_arguments)]
    fn once_mode(
        &self,
        shape: (usize, usize),
        parts: usize,
        in_pool: bool,
        chunk: usize,
        helper0: &[u32],
        pv0: &[PvArrayType],
        prefault: bool,
        bar: bool,
    ) -> (Built, OnceStats) {
        self.once_kept(
            shape, parts, in_pool, chunk, helper0, pv0, prefault, false, bar,
        )
    }

    /// `once_mode` with `fill_chunked`'s `kept_later` given (`Kept::Later`: no advice).
    #[allow(clippy::too_many_arguments)]
    fn once_kept(
        &self,
        shape: (usize, usize),
        parts: usize,
        in_pool: bool,
        chunk: usize,
        helper0: &[u32],
        pv0: &[PvArrayType],
        prefault: bool,
        kept_later: bool,
        bar: bool,
    ) -> (Built, OnceStats) {
        let (cells, bts) = shape;
        let refs = self.refs();
        let words = self.words(&refs);
        let mut b = Built {
            hashtable: vec![0u32; cells],
            next_pos: vec![0u32; self.next_len()],
            pv_array: pv0.to_vec(),
            helper_array: helper0.to_vec(),
        };
        let stats = fill_chunked(
            parts,
            &words,
            None,
            Tables {
                hashtable: &mut b.hashtable,
                next_pos: &mut b.next_pos,
                pv_array: &mut b.pv_array,
                pv_array_bts: bts,
                helper_array: &mut b.helper_array,
                x_h24: false,
            },
            in_pool,
            false,
            chunk,
            prefault,
            kept_later,
            bar,
        );
        (b, stats)
    }

    /// LOSAT_X_MB24: the read-once fill from zero start values into 3-byte elements of `cells`
    /// cells (newest first), with LOSAT_X_MBLUTPREFAULT (`prefault`) and LOSAT_X_MBONCEBAR (`bar`)
    /// given and the round checked on the words of the heads (`check_prefault`, whose counts it
    /// returns); the tables widened.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    #[allow(clippy::too_many_arguments)]
    fn once_h24(
        &self,
        reference: &Built,
        bts: usize,
        parts: usize,
        in_pool: bool,
        chunk: usize,
        prefault: bool,
        bar: bool,
    ) -> (Built, OnceStats, (usize, usize, usize)) {
        use super::super::x_mb_narrow::{widen, words_for};
        assert!(!self.ascending);
        let cells = reference.hashtable.len();
        let refs = self.refs();
        let words = self.words(&refs);
        let mut hashtable = vec![0u32; words_for(cells)];
        let mut next_pos = vec![0u32; words_for(self.next_len())];
        let mut b = Built {
            hashtable: Vec::new(),
            next_pos: Vec::new(),
            pv_array: vec![0 as PvArrayType; reference.pv_array.len()],
            helper_array: vec![0u32; reference.helper_array.len()],
        };
        let stats = fill_chunked(
            parts,
            &words,
            None,
            Tables {
                hashtable: &mut hashtable,
                next_pos: &mut next_pos,
                pv_array: &mut b.pv_array,
                pv_array_bts: bts,
                helper_array: &mut b.helper_array,
                x_h24: true,
            },
            in_pool,
            false,
            chunk,
            prefault,
            false,
            bar,
        );
        let pages = check_prefault(&hashtable, Some(cells), &stats, self.positions(), prefault);
        b.hashtable = widen(&hashtable, cells);
        b.next_pos = widen(&next_pos, self.next_len());
        (b, stats, pages)
    }

    /// The read-once fill from zero start values, with the prefault round and `kept_later`, into
    /// a table at page `at.0` of a 2 MiB region, element `at.1` of that page (`table_at`); the
    /// tables are `reference`'s. Returns the block, the table's place in it and the stats.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn once_at(
        &self,
        (reference, bts, chain): (&Built, usize, usize),
        at: (usize, usize),
        parts: usize,
        in_pool: bool,
        chunk: usize,
        kept_later: bool,
    ) -> (Vec<u32>, Range<usize>, OnceStats) {
        let refs = self.refs();
        let words = self.words(&refs);
        let (mut block, place) = table_at(reference.hashtable.len(), at.0, at.1);
        let mut b = Built {
            hashtable: Vec::new(),
            next_pos: vec![0u32; self.next_len()],
            pv_array: vec![0 as PvArrayType; reference.pv_array.len()],
            helper_array: vec![0u32; reference.helper_array.len()],
        };
        let stats = fill_chunked(
            parts,
            &words,
            None,
            Tables {
                hashtable: &mut block[place.clone()],
                next_pos: &mut b.next_pos,
                pv_array: &mut b.pv_array,
                pv_array_bts: bts,
                helper_array: &mut b.helper_array,
                x_h24: false,
            },
            in_pool,
            false,
            chunk,
            true,
            kept_later,
            true,
        );
        b.hashtable = block[place.clone()].to_vec();
        let what =
            format!("at {at:?} parts {parts} in_pool {in_pool} chunk {chunk} later {kept_later}");
        assert_built(reference, chain, &b, &what);
        (block, place, stats)
    }

    /// The read-once fill from zero start values.
    fn once0(
        &self,
        reference: &Built,
        bts: usize,
        parts: usize,
        in_pool: bool,
        chunk: usize,
    ) -> (Built, OnceStats) {
        self.once(
            (reference.hashtable.len(), bts),
            parts,
            in_pool,
            chunk,
            &vec![0u32; reference.helper_array.len()],
            &vec![0 as PvArrayType; reference.pv_array.len()],
        )
    }

    /// `reference` with the database word counts of `limit_lookup` (`counts`, limit `max`), whose
    /// words over the limit `build_two_stage_lookup`'s loop leaves out; its counters are not
    /// returned by the build, so they come from its chains (`chains`). Also the number of words
    /// in the table.
    fn reference_counted(
        &self,
        approx: usize,
        counts: &[u8],
        max: u8,
    ) -> (Built, usize, usize, usize) {
        let refs = self.refs();
        let r = build_two_stage_lookup(
            &refs,
            &self.offsets,
            self.word_length,
            self.lut,
            &self.masks,
            Some(counts),
            max,
            approx,
            self.ascending,
        );
        let mb = &r.mb_lookup;
        let (hashtable, next_pos) = r.x_chain_arrays(self.next_len());
        let (helper, words) = chains(&hashtable, &next_pos);
        (
            Built {
                hashtable,
                next_pos,
                pv_array: mb.pv_array.clone(),
                helper_array: helper,
            },
            mb.pv_array_bts,
            mb.longest_chain,
            words,
        )
    }

    /// The read-once fill from zero start values with the database word counts `counts`, with
    /// the prefault round and the broadcast (on a pool), the round checked (`check_prefault`).
    fn once_counted(
        &self,
        reference: &Built,
        bts: usize,
        parts: usize,
        in_pool: bool,
        chunk: usize,
        counts: WordCounts<'_>,
    ) -> (Built, OnceStats) {
        let refs = self.refs();
        let words = self.words(&refs);
        let mut b = Built {
            hashtable: vec![0u32; reference.hashtable.len()],
            next_pos: vec![0u32; self.next_len()],
            pv_array: vec![0 as PvArrayType; reference.pv_array.len()],
            helper_array: vec![0u32; reference.helper_array.len()],
        };
        let stats = fill_chunked(
            parts,
            &words,
            Some(counts),
            Tables {
                hashtable: &mut b.hashtable,
                next_pos: &mut b.next_pos,
                pv_array: &mut b.pv_array,
                pv_array_bts: bts,
                helper_array: &mut b.helper_array,
                x_h24: false,
            },
            in_pool,
            false,
            chunk,
            true,
            false,
            true,
        );
        check_prefault(&b.hashtable, None, &stats, self.positions(), true);
        (b, stats)
    }

    /// The number of stream positions (the loop's reads).
    fn positions(&self) -> usize {
        let refs = self.refs();
        segments(&self.words(&refs)).1
    }
}

/// The prefault round of a fill of `v` (`hashtable` as filled in place; with `cells3`, the words of
/// that many 3-byte cells of LOSAT_X_MB24) of `positions` stream positions with
/// LOSAT_X_MBLUTPREFAULT `prefault`, from its log of writes (`OnceStats::touch_log`) and of advice
/// (`OnceStats::advised`), by address in pages of `PAGE_BYTES` and regions of 512, each judged on
/// the pages of `v` in it (the regions at `v`'s ends too).
///
/// - Each write put 0 over 0 in an element of `hashtable`, each page once, and only on a page the
///   finished fill wrote (`nonzero_pages`, or for 3-byte cells `x_mb_narrow::written_pages`: a
///   cell's last byte may be 0 on a page of its own).
/// - The round ran once where the switch is on, the fill has a position and `v` holds a whole
///   region (2 MiB by address), and nowhere else.
/// - Where the marks took every chunk, the round touched exactly the pages the fill wrote. Where
///   they stopped sooner, it touched half of the pages or more of every region whole inside `v`
///   (a region at `v`'s ends may be below the half on the marks so far).
/// - The advised ranges are whole pages inside `v`, rising, no two adjacent (coalesced). Where the
///   round advises (`advice_reaches`) they are the pages whole inside `v` of the regions in which
///   it touched a page, but fewer than half of them. So a region whole inside `v` is advised where
///   the whole fill writes it below the half: the marks' early stop changes nothing there.
///   Elsewhere nothing is advised. On Linux with glibc, where the kernel has transparent huge
///   pages, the first advised page is in a mapping with the `nh` flag.
///
/// Returns the pages touched in the regions within `v` touched whole, in the regions at its ends
/// touched whole and in the regions touched in part.
fn check_prefault(
    v: &[u32],
    cells3: Option<usize>,
    stats: &OnceStats,
    positions: usize,
    prefault: bool,
) -> (usize, usize, usize) {
    check_prefault_later(v, cells3, stats, positions, prefault, None)
}

/// `check_prefault`; with `later`, of a fill whose table a later build may take (`fill_chunked`'s
/// `kept_later`, `Kept::Later`): nothing is advised, and in a region marked below the half the
/// round touched the pages (by address) of `later` instead: the first chunk's where the gate holds,
/// else none.
fn check_prefault_later(
    v: &[u32],
    cells3: Option<usize>,
    stats: &OnceStats,
    positions: usize,
    prefault: bool,
    later: Option<&BTreeSet<usize>>,
) -> (usize, usize, usize) {
    let written = match cells3 {
        Some(cells) => super::super::x_mb_narrow::written_pages(v, cells),
        None => nonzero_pages(v),
    };
    let address = v.as_ptr() as usize;
    let end = address + 4 * v.len();
    let (b, e) = (address / PAGE_BYTES, end.div_ceil(PAGE_BYTES));
    let whole = address.div_ceil(PAGE_BYTES)..end / PAGE_BYTES;
    let round = prefault && positions > 0 && b.div_ceil(512) < e / 512;
    assert_eq!(stats.prefault_rounds, usize::from(round), "{stats:?}");
    assert_eq!(stats.touches, stats.touch_log.len());
    let marked_chunks = stats.marked_chunks;
    if round {
        assert!((1..=stats.chunks).contains(&marked_chunks), "{stats:?}");
    } else {
        assert_eq!((stats.touches, marked_chunks), (0, 0), "no round");
    }
    for t in &stats.touch_log {
        assert!(
            t.array == HASHTABLE && t.before == 0 && t.after == 0 && t.index < v.len(),
            "the prefault wrote {} over {} at element {} of array {}",
            t.after,
            t.before,
            t.index,
            t.array
        );
    }
    let touched = touched_pages(v, stats);
    assert_eq!(touched.len(), stats.touches, "a page touched twice");
    if let Some(page) = touched.difference(&written).next() {
        panic!("page {page} touched, not written");
    }
    let advise = round && later.is_none() && advice_reaches(v.len());
    let mut advised = BTreeSet::new();
    let mut last = None;
    for &(start, bytes) in &stats.advised {
        assert!(advise, "advised {start:#x} +{bytes} without the advice");
        assert!(
            start.is_multiple_of(PAGE_BYTES) && bytes.is_multiple_of(PAGE_BYTES) && bytes > 0,
            "advised {start:#x} +{bytes}"
        );
        let (p0, p1) = (start / PAGE_BYTES, (start + bytes) / PAGE_BYTES);
        assert!(
            whole.start <= p0 && p1 <= whole.end,
            "advised pages {p0}..{p1} outside the table's whole pages {whole:?}"
        );
        assert!(
            last.is_none_or(|last| last < p0),
            "advised ranges not rising or not coalesced: {:?}",
            stats.advised
        );
        last = Some(p1);
        advised.extend(p0..p1);
    }
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    if let Some(&(start, _)) = stats.advised.first() {
        if std::path::Path::new("/sys/kernel/mm/transparent_hugepage").exists() {
            assert!(
                crate::utils::x_mapped::x_vm_flags_at(start)
                    .iter()
                    .any(|flag| flag == "nh"),
                "no nh flag at {start:#x}"
            );
        }
    }
    let all_marks = marked_chunks == stats.chunks;
    let (mut full, mut ends, mut part) = (0usize, 0usize, 0usize);
    let mut expected = BTreeSet::new();
    for r in (b >> 9)..e.div_ceil(512) {
        let region = (r << 9).max(b)..((r + 1) << 9).min(e);
        let inside = r << 9 >= b && (r + 1) << 9 <= e;
        let of = |pages: &BTreeSet<usize>| -> BTreeSet<usize> {
            pages.range(region.clone()).copied().collect()
        };
        let here = of(&touched);
        let half = at_half(&touched, &region);
        if round && all_marks {
            let want = match later {
                Some(first) if !at_half(&written, &region) => of(first),
                _ => of(&written),
            };
            assert_eq!(here, want, "region {r}: touched / expected");
        } else if round && !half {
            assert!(!inside, "region {r}: the marks stopped below the half");
            if let Some(first) = later {
                assert_eq!(here, of(first), "region {r}: touched / the first chunk's");
            }
        }
        // (With the advice the round touches every marked page.)
        if advise && !half && !here.is_empty() {
            let inner = region.start.max(whole.start)..region.end.min(whole.end);
            assert!(!inner.is_empty(), "region {r}: no advice reaches it");
            expected.extend(inner);
        }
        if here.len() < region.len() {
            part += here.len();
        } else if inside {
            full += here.len();
        } else {
            ends += here.len();
        }
    }
    assert_eq!(
        advised, expected,
        "advised / the regions marked below the half"
    );
    let regions: BTreeSet<usize> = advised.iter().map(|page| page >> 9).collect();
    assert_eq!(stats.advised_regions, regions.len(), "the advised count");
    (full, ends, part)
}

/// The pages (by address) of `v` that the prefault round of a fill wrote (`OnceStats::touch_log`).
fn touched_pages(v: &[u32], stats: &OnceStats) -> BTreeSet<usize> {
    let address = v.as_ptr() as usize;
    let log = stats.touch_log.iter();
    log.map(|t| (address + 4 * t.index) / PAGE_BYTES).collect()
}

/// The regions of 512 pages (by address) of a table of `pages` pages whose first page is the
/// address's page `base`, each as the table's pages in it: `each_region`, page by page.
fn regions_by_hand(pages: usize, base: usize) -> Vec<Range<usize>> {
    let mut regions: Vec<Range<usize>> = Vec::new();
    for page in 0..pages {
        match regions.last_mut() {
            Some(last) if !(base + page).is_multiple_of(512) => last.end = page + 1,
            _ => regions.push(page..page + 1),
        }
    }
    regions
}

/// The whole ones of `regions_by_hand`: all 512 pages are the table's.
fn whole_regions(regions: &[Range<usize>]) -> Vec<Range<usize>> {
    let whole = regions.iter().filter(|region| region.len() == 512);
    whole.cloned().collect()
}

/// Whether `marks` holds half of the pages `region` or more: `marked_share`'s test.
fn at_half(marks: &BTreeSet<usize>, region: &Range<usize>) -> bool {
    2 * marks.range(region.clone()).count() >= region.len()
}

/// `later_pages` by its rule: of a region at the half its marks, of the others the first chunk's
/// where the gate holds, else none.
fn later_by_hand(
    marks: &BTreeSet<usize>,
    first: &BTreeSet<usize>,
    gate: bool,
    regions: &[Range<usize>],
) -> BTreeSet<usize> {
    let mut pages = BTreeSet::new();
    for region in regions {
        if at_half(marks, region) {
            pages.extend(marks.range(region.clone()));
        } else if gate {
            pages.extend(first.range(region.clone()));
        }
    }
    pages
}

/// A row of marks: one bit per page of `pages`, those of `marks` set.
fn row_of(marks: &BTreeSet<usize>, pages: usize) -> Vec<u64> {
    let mut row = vec![0u64; pages.div_ceil(64)];
    for &page in marks {
        assert!(page < pages);
        row[page >> 6] |= 1u64 << (page & 63);
    }
    row
}

/// The pages set in a row of marks.
fn pages_in(row: &[u64]) -> BTreeSet<usize> {
    (0..64 * row.len())
        .filter(|page| row[page >> 6] & (1u64 << (page & 63)) != 0)
        .collect()
}

/// A zeroed table of `len` elements that starts at element `offset` of page `page` (0 to 511) of a
/// 2 MiB region, whatever address the allocator gives: the block and the table's place in it.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn table_at(len: usize, page: usize, offset: usize) -> (Vec<u32>, Range<usize>) {
    const REGION: usize = 512 * PAGE_BYTES;
    let block = vec![0u32; len + 2 * REGION / 4];
    let region = (REGION - block.as_ptr() as usize % REGION) % REGION / 4;
    let start = region + page * (PAGE_BYTES / 4) + offset;
    (block, start..start + len)
}

/// A tandem repeat of `len` letters: copies of one random unit of `unit` letters, each with
/// `changes` letters set at random.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn tandem_repeat(
    rng: &mut Lcg,
    unit: usize,
    changes: impl Fn(&mut Lcg) -> u64,
    len: usize,
) -> Vec<u8> {
    let first: Vec<u8> = (0..unit).map(|_| rng.below(4) as u8).collect();
    let mut q = Vec::with_capacity(len + unit);
    while q.len() < len {
        let mut copy = first.clone();
        for _ in 0..changes(rng) {
            copy[rng.below(unit as u64) as usize] = rng.below(4) as u8;
        }
        q.extend_from_slice(&copy);
    }
    q.truncate(len);
    q
}

/// A tandem repeat of a 60 bp unit, 0 to 2 letters of each copy changed. Its few distinct words
/// leave most pages of a 4^11 or 4^12 table unwritten, so the fill writes no 2 MiB region in full.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn unit_repeat(rng: &mut Lcg, len: usize) -> Vec<u8> {
    tandem_repeat(rng, 60, |rng| rng.below(3), len)
}

/// The counters of `build_mb_lookup` from its chains (`hashtable` heads, `next_pos` links to 0):
/// a word applied to a cell that holds one already adds 1 to the counter of the cell's block of
/// 2,048 (`helper_array`, blast_nalookup.c:1067-1083), so a chain of `n` words adds `n - 1`. Also
/// the number of words in the chains.
fn chains(hashtable: &[u32], next_pos: &[u32]) -> (Vec<u32>, usize) {
    let mut helper = vec![0u32; (hashtable.len() >> 11).max(1)];
    let mut words = 0usize;
    for (cell, &head) in hashtable.iter().enumerate() {
        let mut n = 0u32;
        let mut at = head;
        while at != 0 {
            n += 1;
            at = next_pos[at as usize];
        }
        if n > 0 {
            helper[cell >> 11] += n - 1;
        }
        words += n as usize;
    }
    (helper, words)
}

/// Random database word counts for a table of `cells` cells: two 4-bit counts to a byte (as
/// `db_word_count_exceeds` reads them), for the first `cells / 2` cells only with `half` (the
/// words of the other cells are past the counts and kept, as there).
fn random_counts(rng: &mut Lcg, cells: usize, half: bool) -> Vec<u8> {
    let len = if half { cells / 4 } else { cells.div_ceil(2) };
    (0..len).map(|_| rng.below(256) as u8).collect()
}

fn longest(helper: &[u32]) -> usize {
    helper.iter().fold(2usize, |m, &v| m.max(v as usize))
}

fn assert_built(reference: &Built, chain: usize, b: &Built, what: &str) {
    assert_eq!(b.hashtable, reference.hashtable, "{what}: hashtable");
    assert_eq!(b.next_pos, reference.next_pos, "{what}: next_pos");
    assert_eq!(b.pv_array, reference.pv_array, "{what}: pv_array");
    assert_eq!(
        b.helper_array, reference.helper_array,
        "{what}: helper_array"
    );
    assert_eq!(longest(&b.helper_array), chain, "{what}: longest_chain");
}

// Random cases (ambiguity codes, masks, repeats, `lut_word_length` 4 / 8 / 9 / 11 / 12,
// `word_length` above it, 1-3 queries, both `ascending_cells`), off the pool with 1..8 parts
// and chunks of 1 (small cases), 7, 1000 positions and the default: every element of the four
// arrays and the longest chain equal the loop's. The sub-ranges are in reading order, the
// chunks are `ceil(positions / chunk)`.
#[test]
fn once_fill_builds_the_loops_tables() {
    let mut rng = Lcg(0x0ECE_5EED);
    let mut multi_chunk = 0;
    for case in 0..40 {
        let c = Case::random(&mut rng, case % 2 == 1);
        let (reference, bts, chain) = c.reference(1_000_000);
        assert_eq!(longest(&reference.helper_array), chain, "case {case}");
        let positions = c.positions();
        for parts in 1..=8usize {
            for chunk in [1usize, 7, 1000, CHUNK_POSITIONS] {
                if chunk == 1 && (positions > 3000 || parts > 3) {
                    continue;
                }
                let (b, stats) = c.once0(&reference, bts, parts, false, chunk);
                let what = format!("case {case} parts {parts} chunk {chunk}");
                assert_built(&reference, chain, &b, &what);
                assert_eq!(stats.chunks, positions.div_ceil(chunk), "{what}");
                if positions > 0 {
                    assert_eq!(
                        stats.arena_lines,
                        Shape::new(chunk.min(positions), parts.clamp(1, 255)).lines(),
                        "{what}"
                    );
                }
                assert_eq!(stats.subranges, stats.subranges_in_order, "{what}");
                multi_chunk += usize::from(stats.chunks >= 2 && stats.subranges > 0);
            }
        }
    }
    assert!(multi_chunk > 100, "{multi_chunk}");
}

// The database word counts of `limit_lookup` (`WordCounts`): random cases (ambiguity codes,
// masks, repeats, `lut_word_length` 4 to 12, both `ascending_cells`) off the pool with 1, 2, 3, 4
// and 16 parts and chunks of 7, 1000 positions and the default, with random 4-bit counts and a
// limit of 8 (about half the words left out) over every cell and over the first half of the cells
// only: every element of the four arrays and the longest chain equal the loop's with the same
// counts (`reference_counted`), the prefault round touches only pages that the kept words write
// (`check_prefault`), and words were left out and kept. Without
// counts the counters from the chains (`chains`) are the loop's (`helper_of`), so the counted
// reference's are too.
#[test]
fn once_fill_with_word_counts_builds_the_loops_tables() {
    let mut rng = Lcg(0x0C0_17ED);
    let (mut left_out, mut kept) = (0usize, 0usize);
    for case in 0..24 {
        let c = Case::random(&mut rng, case % 2 == 1);
        let (plain, _, _) = c.reference(1_000_000);
        let (helper, all) = chains(&plain.hashtable, &plain.next_pos);
        assert_eq!(
            helper, plain.helper_array,
            "case {case}: the counters from the chains"
        );
        let cells = plain.hashtable.len();
        for half in [false, true] {
            let counts = random_counts(&mut rng, cells, half);
            let (reference, bts, chain, words) = c.reference_counted(1_000_000, &counts, 8);
            assert_eq!(
                longest(&reference.helper_array),
                chain,
                "case {case} half {half}"
            );
            assert!(words <= all, "case {case} half {half}: {words} > {all}");
            left_out += all - words;
            kept += words;
            let counts = WordCounts {
                counts: &counts,
                max: 8,
            };
            for parts in [1usize, 2, 3, 4, 16] {
                for chunk in [7usize, 1000, CHUNK_POSITIONS] {
                    let (b, _) = c.once_counted(&reference, bts, parts, false, chunk, counts);
                    let what = format!("case {case} half {half} parts {parts} chunk {chunk}");
                    assert_built(&reference, chain, &b, &what);
                }
            }
        }
    }
    assert!(left_out > 1_000 && kept > 1_000, "{left_out} {kept}");
}

// The database word counts on pools of 2, 3, 4 and 16 threads (the broadcast of
// LOSAT_X_MBONCEBAR and the prefault round): random letters and long repeats at
// `lut_word_length` 11 (both `ascending_cells`) and 12, counts over every cell and over the first
// half of the cells, chunks of 4,096, 70,000 positions and the default: every element of the four
// arrays and the longest chain equal the loop's with the same counts; words were left out and
// kept, and the broadcast ran.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn once_fill_with_word_counts_on_pools_builds_the_loops_tables() {
    let mut rng = Lcg(0x0C0_17EE);
    let random = |rng: &mut Lcg, len: usize| (0..len).map(|_| rng.below(4) as u8).collect();
    let mut cases = Vec::new();
    for (lut, asc) in [(11usize, false), (11, true), (12, false)] {
        cases.push(Case::one(random(&mut rng, 150_000), lut + 4, lut, asc));
        cases.push(Case::one(repeat_case(&mut rng, 40_000), lut + 4, lut, asc));
    }
    let (mut left_out, mut kept, mut broadcasts) = (0usize, 0usize, 0usize);
    for (i, c) in cases.iter().enumerate() {
        let (plain, _, _) = c.reference(1_000_000);
        let (_, all) = chains(&plain.hashtable, &plain.next_pos);
        let cells = plain.hashtable.len();
        for half in [false, true] {
            let counts = random_counts(&mut rng, cells, half);
            let (reference, bts, chain, words) = c.reference_counted(1_000_000, &counts, 8);
            assert!(words <= all, "case {i} half {half}: {words} > {all}");
            left_out += all - words;
            kept += words;
            let counts = WordCounts {
                counts: &counts,
                max: 8,
            };
            for threads in [2usize, 3, 4, 16] {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .unwrap();
                for chunk in [4_096usize, 70_000, CHUNK_POSITIONS] {
                    let what = format!("case {i} half {half} pool {threads} chunk {chunk}");
                    let (b, stats) = pool
                        .install(|| c.once_counted(&reference, bts, threads, true, chunk, counts));
                    assert_built(&reference, chain, &b, &what);
                    broadcasts += usize::from(stats.broadcast);
                }
            }
        }
    }
    assert!(left_out > 10_000 && kept > 10_000, "{left_out} {kept}");
    assert!(broadcasts > 0);
}

// Edge cases: ranges shorter than `word_length` (skipped as the loop does), queries shorter
// than `lut_word_length`, all-N queries, no words at all, a word ending exactly at a span or
// chunk boundary after an ambiguity, and queries placed at offsets with gaps.
#[test]
fn short_ranges_short_queries_and_no_words() {
    let n = |len: usize| vec![14u8; len];
    let acgt = |len: usize, seed: u64| {
        let mut rng = Lcg(seed);
        (0..len).map(|_| rng.below(4) as u8).collect::<Vec<u8>>()
    };
    let mut cases = vec![
        // all N
        Case::one(n(500), 12, 8, false),
        // shorter than lut
        Case::one(acgt(6, 1), 8, 8, true),
        // empty
        Case::one(Vec::new(), 12, 8, false),
    ];
    // ranges shorter than word_length between masks; one N every 9 bases
    let q = acgt(2000, 2);
    let mut masks = Vec::new();
    for start in (0..2000).step_by(40) {
        masks.push(MaskedInterval {
            start: start + 15 + (start % 7),
            end: start + 40,
        });
    }
    cases.push(Case {
        queries: vec![q.clone(), acgt(5, 3), n(30), q.clone()],
        offsets: vec![0, 2001, 2010, 2100],
        masks: vec![masks.clone(), Vec::new(), Vec::new(), Vec::new()],
        word_length: 16,
        lut: 11,
        ascending: false,
    });
    let mut q9 = acgt(3000, 4);
    for i in (0..3000).step_by(9) {
        q9[i] = 14;
    }
    cases.push(Case::one(q9, 8, 8, true));
    cases.push(Case {
        queries: vec![q.clone(), q],
        offsets: vec![0, 2001],
        masks: vec![masks.clone(), masks],
        word_length: 12,
        lut: 12,
        ascending: true,
    });
    // Queries of exactly `lut_word_length` letters (one word each, with `word_length` equal to
    // it) and one letter shorter (no word), at `lut_word_length` 8 and 12, both orders; with
    // other queries around them so the word's offset is not the first.
    let first_exact = cases.len();
    for (lut, asc, seed) in [
        (8usize, false, 5u64),
        (12, true, 6),
        (12, false, 7),
        (8, true, 8),
    ] {
        cases.push(Case {
            queries: vec![
                acgt(lut, seed),
                acgt(lut - 1, seed + 10),
                acgt(lut, seed + 20),
            ],
            offsets: vec![0, lut as i32 + 1, 2 * lut as i32 + 1],
            masks: vec![Vec::new(), Vec::new(), Vec::new()],
            word_length: lut,
            lut,
            ascending: asc,
        });
    }
    for (i, c) in cases.iter().enumerate() {
        let (reference, bts, chain) = c.reference(30_000);
        if i >= first_exact {
            // The two queries of `lut_word_length` letters have one word each (offsets 1 and
            // `2 lut + 2`), the one between them none.
            let mut heads: Vec<u32> = reference
                .hashtable
                .iter()
                .chain(&reference.next_pos)
                .copied()
                .filter(|&v| v != 0)
                .collect();
            heads.sort_unstable();
            let lut = c.lut as u32;
            assert_eq!(heads.len(), 2, "edge {i}: {heads:?}");
            assert!(
                heads.contains(&1) && heads.contains(&(2 * lut + 2)),
                "edge {i}: {heads:?}"
            );
        }
        for parts in [1usize, 2, 3, 5, 8] {
            for chunk in [1usize, 2, 7, 64, CHUNK_POSITIONS] {
                let (b, _) = c.once0(&reference, bts, parts, false, chunk);
                assert_built(
                    &reference,
                    chain,
                    &b,
                    &format!("edge {i} parts {parts} chunk {chunk}"),
                );
            }
        }
    }
}

// On real pools of 2, 3, 5, 16 and 64 threads (the fill inside the pool, as in a search):
// random cases and long unmasked repeats at `lut_word_length` 11 and 12 (many words per cell,
// counters that grow, presence-vector words shared between blocks), default chunks and chunks
// of 1000 positions; at least two owners' copies held values.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn once_fill_on_pools_builds_the_loops_tables() {
    let mut rng = Lcg(0x00C0_FFEE_0001);
    let mut cases = Vec::new();
    for case in 0..6 {
        cases.push(Case::random(&mut rng, case % 2 == 0));
    }
    for (lut, asc) in [(11usize, false), (12, true), (12, false)] {
        cases.push(Case::one(repeat_case(&mut rng, 40_000), lut + 5, lut, asc));
    }
    for (i, c) in cases.iter().enumerate() {
        let (reference, bts, chain) = c.reference(1_000_000);
        for threads in [2usize, 3, 5, 16, 64] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            for chunk in [1000usize, CHUNK_POSITIONS] {
                let (b, stats) = pool.install(|| c.once0(&reference, bts, threads, true, chunk));
                let what = format!("case {i} pool {threads} chunk {chunk}");
                assert_built(&reference, chain, &b, &what);
                assert!(
                    stats.broadcast,
                    "{what}: LOSAT_X_MBONCEBAR on a pool of the parts"
                );
                assert_eq!(stats.subranges, stats.subranges_in_order, "{what}");
                if i >= 6 && threads >= 3 {
                    assert!(stats.owners_with_values >= 2, "{what}: {stats:?}");
                }
            }
        }
    }
}

// Many parts: 64 / 254 / 255 / 256 / 300 off the pool (the last two clamp to 255) and 255 on
// a 64-thread pool, at `lut_word_length` 8 (32 blocks: most owners have none), 11 and 12.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn once_fill_with_many_parts_builds_the_loops_tables() {
    let mut rng = Lcg(0x0255_0255);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(64)
        .build()
        .unwrap();
    for (lut, asc, approx) in [
        (8usize, true, 30_000usize),
        (11, false, 1_000_000),
        (12, true, 400_000),
    ] {
        let c = Case::one(repeat_case(&mut rng, 25_000), lut + 4, lut, asc);
        let (reference, bts, chain) = c.reference(approx);
        for parts in [64usize, 254, 255, 256, 300] {
            let (b, _) = c.once0(&reference, bts, parts, false, CHUNK_POSITIONS);
            assert_built(&reference, chain, &b, &format!("lut {lut} parts {parts}"));
        }
        for chunk in [999usize, CHUNK_POSITIONS] {
            let (b, stats) = pool.install(|| c.once0(&reference, bts, 255, true, chunk));
            let what = format!("lut {lut} pool 64 parts 255 chunk {chunk}");
            assert_built(&reference, chain, &b, &what);
            assert!(
                !stats.broadcast,
                "{what}: the scopes on a pool of other size"
            );
        }
    }
}

// From start values other than 0 (production starts at 0): counters at u32::MAX - k and
// others, presence-vector words with bits set; the flush's `saturating_add` and OR give the
// loop's saturating increments and kept bits (the loop's values: `x_mb_lookup_par`'s
// fill in one part from the same start values).
#[test]
fn once_flush_matches_the_loop_from_any_start() {
    let mut rng = Lcg(0x5A7_0F1D_0002);
    for (lut, asc) in [(8usize, false), (11, true), (12, false)] {
        let c = Case::one(repeat_case(&mut rng, 30_000), lut + 4, lut, asc);
        let (reference, bts, _) = c.reference(30_000);
        let helper_len = reference.helper_array.len();
        let helper0: Vec<u32> = (0..helper_len)
            .map(|h| match h % 4 {
                0 => u32::MAX,
                1 => u32::MAX - (h as u32 % 7),
                2 => 0,
                _ => (h as u32).wrapping_mul(2_654_435_761),
            })
            .collect();
        let pv0: Vec<PvArrayType> = (0..reference.pv_array.len())
            .map(|w| {
                if w % 3 == 0 {
                    (w as u32).wrapping_mul(40_503)
                } else {
                    0
                }
            })
            .collect();
        let saturated = (0..helper_len)
            .filter(|&h| {
                helper0[h] != u32::MAX
                    && helper0[h].checked_add(reference.helper_array[h]).is_none()
            })
            .count();
        if lut >= 11 {
            assert!(saturated > 0, "lut {lut}: no counter saturates");
        }
        let expect_helper: Vec<u32> = (0..helper_len)
            .map(|h| helper0[h].saturating_add(reference.helper_array[h]))
            .collect();
        let expect_pv: Vec<PvArrayType> = (0..reference.pv_array.len())
            .map(|w| pv0[w] | reference.pv_array[w])
            .collect();
        for parts in [2usize, 3, 5, 16] {
            let (b, _) = c.once(
                (reference.hashtable.len(), bts),
                parts,
                false,
                CHUNK_POSITIONS,
                &helper0,
                &pv0,
            );
            let what = format!("lut {lut} parts {parts}");
            assert_eq!(b.helper_array, expect_helper, "{what}");
            assert_eq!(b.pv_array, expect_pv, "{what}");
            assert_eq!(b.hashtable, reference.hashtable, "{what}");
            assert_eq!(b.next_pos, reference.next_pos, "{what}");
        }
    }
}

// `next_pos` chain order: for megablast a cell's chain lists its offsets newest first, for
// `ascending_cells` in reading order; and the longest chain of a long repeat (counters in the
// thousands) is the loop's.
#[test]
fn chain_order_and_longest_chain() {
    // One 8-mer repeated: "ACGTACGT" period 4, so every 8-mer start at 4k is the same cell.
    let q: Vec<u8> = (0..4000).map(|i| [0u8, 1, 2, 3][i % 4]).collect();
    for asc in [false, true] {
        let c = Case::one(q.clone(), 8, 8, asc);
        let (reference, bts, chain) = c.reference(30_000);
        assert!(chain > 900, "{chain}");
        let (b, _) = c.once0(&reference, bts, 4, false, 100);
        assert_built(&reference, chain, &b, &format!("asc {asc}"));
        // The chain of the cell of the first word (offset 1): walk it.
        let cell = b.hashtable.iter().position(|&v| v != 0).unwrap();
        let mut walk = Vec::new();
        let mut at = b.hashtable[cell];
        while at != 0 {
            walk.push(at);
            at = b.next_pos[at as usize];
        }
        assert!(walk.len() > 900);
        if asc {
            assert!(walk.windows(2).all(|w| w[0] < w[1]), "ascending");
        } else {
            assert!(walk.windows(2).all(|w| w[0] > w[1]), "newest first");
        }
    }
}

// LOSAT_X_MBLUTPREFAULT on pools of 2, 5 and 16 threads and off the pool: long repeats, a 60 bp
// tandem repeat (`unit_repeat`) and random letters at `lut_word_length` 8, 11 and 12, both
// `ascending_cells`, chunks of 4,096 and 70,000 positions and the default: the tables are the
// loop's with the round and without it, the round touches the pages `check_prefault` says and none
// without the switch; some rounds touched thousands of pages of regions touched whole (random
// letters in one chunk write every page of most regions), some fills ran no round (a 4^8 table
// holds no whole region) and some rounds touched only pages of regions written in part (the tandem
// repeat writes no region in full).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn prefault_touches_the_written_pages_and_changes_no_table() {
    let mut rng = Lcg(0x9F_A017_0003);
    let random = |rng: &mut Lcg, len: usize| (0..len).map(|_| rng.below(4) as u8).collect();
    let mut cases = Vec::new();
    for (lut, asc) in [(8usize, false), (11, true), (12, false), (12, true)] {
        cases.push((Case::one(random(&mut rng, 150_000), lut + 4, lut, asc), lut));
        cases.push((
            Case::one(repeat_case(&mut rng, 40_000), lut + 4, lut, asc),
            lut,
        ));
        cases.push((
            Case::one(unit_repeat(&mut rng, 40_000), lut + 4, lut, asc),
            lut,
        ));
    }
    let (mut most, mut skipped, mut in_part) = (0usize, 0usize, 0usize);
    for (i, (c, lut)) in cases.iter().enumerate() {
        let (reference, bts, chain) = c.reference(if *lut == 8 { 30_000 } else { 1_000_000 });
        let positions = c.positions();
        let shape = (reference.hashtable.len(), bts);
        let zeros = (
            vec![0u32; reference.helper_array.len()],
            vec![0 as PvArrayType; reference.pv_array.len()],
        );
        for threads in [1usize, 2, 5, 16] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            for chunk in [4_096usize, 70_000, CHUNK_POSITIONS] {
                let what = format!("case {i} lut {lut} pool {threads} chunk {chunk}");
                for prefault in [true, false] {
                    let (b, stats) = pool.install(|| {
                        c.once_mode(
                            shape,
                            threads,
                            threads > 1,
                            chunk,
                            &zeros.0,
                            &zeros.1,
                            prefault,
                            true,
                        )
                    });
                    assert_built(&reference, chain, &b, &format!("{what} {prefault}"));
                    let (full, ends, part) =
                        check_prefault(&b.hashtable, None, &stats, positions, prefault);
                    if prefault {
                        most = most.max(full);
                        skipped += usize::from(stats.prefault_rounds == 0);
                        in_part +=
                            usize::from(stats.prefault_rounds == 1 && full + ends == 0 && part > 0);
                    }
                }
            }
        }
    }
    assert!(most > 4_000, "{most}");
    assert!(skipped > 0 && in_part > 0, "{skipped} {in_part}");
}

// LOSAT_X_MB24: the read-once fill into 3-byte elements, newest first: random cases (`lut_word_length`
// 4 to 12) off the pool with 1..8 parts and chunks of 7, 1000 positions and the default, then
// long repeats and random letters at 11 and 12 on pools of 2, 5 and 16 threads (with
// LOSAT_X_MBLUTPREFAULT and without): every element of the four arrays and the longest chain
// equal the loop's, and the round touches the pages `check_prefault` says, on the words of the
// heads: thousands of pages of regions touched whole for random letters in one chunk, only pages of
// regions written in part for the long repeats at 12 (whose words leave pages of every region
// unwritten).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn once_fill_of_3_byte_cells_builds_the_loops_tables() {
    let mut rng = Lcg(0x0003_B17E);
    for case in 0..24 {
        let c = Case::random(&mut rng, false);
        let (reference, bts, chain) = c.reference(1_000_000);
        for parts in 1..=8usize {
            for chunk in [7usize, 1000, CHUNK_POSITIONS] {
                let (b, stats, _) = c.once_h24(&reference, bts, parts, false, chunk, true, true);
                let what = format!("case {case} parts {parts} chunk {chunk}");
                assert_built(&reference, chain, &b, &what);
                assert_eq!(stats.subranges, stats.subranges_in_order, "{what}");
            }
        }
    }
    let random = |rng: &mut Lcg, len: usize| (0..len).map(|_| rng.below(4) as u8).collect();
    let mut cases = Vec::new();
    for lut in [11usize, 12] {
        cases.push(Case::one(random(&mut rng, 150_000), lut + 4, lut, false));
        cases.push(Case::one(
            repeat_case(&mut rng, 40_000),
            lut + 4,
            lut,
            false,
        ));
    }
    let (mut most, mut in_part) = (0usize, 0usize);
    for (i, c) in cases.iter().enumerate() {
        let (reference, bts, chain) = c.reference(1_000_000);
        for threads in [2usize, 5, 16] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            for chunk in [4_096usize, 70_000, CHUNK_POSITIONS] {
                for prefault in [true, false] {
                    let what = format!("case {i} pool {threads} chunk {chunk} {prefault}");
                    let (b, stats, (full, ends, part)) = pool.install(|| {
                        c.once_h24(&reference, bts, threads, true, chunk, prefault, true)
                    });
                    assert_built(&reference, chain, &b, &what);
                    if prefault {
                        most = most.max(full);
                        in_part +=
                            usize::from(stats.prefault_rounds == 1 && full + ends == 0 && part > 0);
                    }
                    if threads >= 5 && c.positions() >= 40_000 {
                        assert!(stats.owners_with_values >= 2, "{what}: {stats:?}");
                    }
                }
            }
        }
    }
    assert!(most > 4_000, "{most}");
    assert!(in_part > 0);
}

// LOSAT_X_MBLUTPREFAULT with `hashtable` at the start of a 2 MiB region, 4 elements (glibc's mapped
// blocks) into its second page and 1,023 elements (a first page of one element) into page 300
// (`table_at`), at `lut_word_length` 11 and 12, for random letters and a 60 bp tandem repeat
// (`unit_repeat`), on pools of 2, 5 and 16 threads in chunks of 70,000 positions: the tables are the
// loop's, every fill runs the round, and it touches and advises what `check_prefault` says, by
// address, whatever the offset (the 16 MiB table of 11 is below `advice_reaches`). For random
// letters at 11 the first chunk marks every page (some 17 words a page; at offset 1,023 the first
// page holds one cell, which it leaves), so every region within the table is touched whole, and so
// is the region at the table's start where it reaches before the table. The repeat fills no region
// within the table.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn prefault_pages_do_not_depend_on_the_tables_offset() {
    let mut rng = Lcg(0x9F_A017_0004);
    let pools: Vec<_> = [2usize, 5, 16]
        .into_iter()
        .map(|threads| {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            (threads, pool)
        })
        .collect();
    let mut fills = 0usize;
    for lut in [11usize, 12] {
        let q: Vec<u8> = (0..200_000).map(|_| rng.below(4) as u8).collect();
        for (repeat, q) in [(false, q), (true, unit_repeat(&mut rng, 40_000))] {
            let c = Case::one(q, lut + 4, lut, false);
            let (reference, bts, chain) = c.reference(1_000_000);
            let positions = c.positions();
            for (threads, pool) in &pools {
                // The pages of the regions within the table of 4^11 cells, and those of the region
                // at its start where the first chunk marks them all.
                for (at, inside, head) in [
                    ((0usize, 0usize), 8 * 512, 0usize),
                    ((1, 4), 7 * 512, 511),
                    ((300, 1023), 7 * 512, 0),
                ] {
                    let (block, place, stats) = pool.install(|| {
                        c.once_at((&reference, bts, chain), at, *threads, true, 70_000, false)
                    });
                    let what = format!("lut {lut} repeat {repeat} pool {threads} at {at:?}");
                    let (full, ends, part) =
                        check_prefault(&block[place], None, &stats, positions, true);
                    assert_eq!(stats.prefault_rounds, 1, "{what}");
                    if repeat {
                        assert!(full == 0 && part > 0, "{what}: {full} {part}");
                    } else if lut == 11 {
                        assert_eq!(full, inside, "{what}");
                        assert!(ends >= head, "{what}: {ends}");
                    }
                    fills += 1;
                }
            }
        }
    }
    assert_eq!(fills, 36);
}

// LOSAT_X_MBLUTPREFAULT's marks stop once every region whole inside the table is at the half, and
// the round then does in those regions what the marks of the whole fill would have it do. The rule is
// worked out by hand from the words of the query (`regions_by_hand`, `whole_regions`, `at_half`,
// `later_by_hand`), for tables at four places in a 2 MiB region (`table_at`; the second ends in a
// region of one page of 4 cells, which no word here writes): random letters that write every page in
// the first chunk (`lut_word_length` 11) or three quarters of them (12), a 2 kb tandem repeat whose
// changed copies reach the half after some chunks, and a 60 bp one that never does. The advice
// (`select_advice`) from the marks at the stop is that from every chunk's in the whole regions; the
// region at the table's start is advised once on the marks so far though the whole fill brings it to
// the half (random letters at 12, 5 of its 12 pages marked at the stop). The fill, on a pool of 5
// threads (the broadcast) and with 5 parts off the pool (the scopes), builds the loop's tables, marks
// as many chunks, touches the marks at the stop and advises the ranges they give (where
// `advice_reaches`); a table for a later build (`kept_later`) is touched as `later_by_hand` says and
// not advised.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn prefault_marks_stop_once_every_whole_region_is_at_the_half() {
    let mut rng = Lcg(0x9F_A017_0005);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(5)
        .build()
        .unwrap();
    let random: Vec<u8> = (0..150_000).map(|_| rng.below(4) as u8).collect();
    let repeat = tandem_repeat(&mut rng, 2_000, |_| 60, 200_000);
    let unit = unit_repeat(&mut rng, 40_000);
    // The cases that stop after the first chunk with pages left for the later ones, after some
    // chunks, and with every chunk marked.
    let (mut first_only, mut some, mut every) = (0usize, 0usize, 0usize);
    // The tables whose end regions the marks at the stop advise otherwise than every chunk's.
    let mut ends = 0usize;
    for (name, q, lut, chunk) in [
        ("random", random.clone(), 11usize, 70_000usize),
        ("random", random, 12, 24_000),
        ("2 kb repeat", repeat, 12, 20_000),
        ("60 bp repeat", unit, 12, 8_192),
    ] {
        // The cell of the word that ends at each position.
        let word = |end: usize| {
            let letters = &q[(end + 1).checked_sub(lut)?..=end];
            Some(
                letters
                    .iter()
                    .fold(0usize, |cell, &c| (cell << 2) | c as usize),
            )
        };
        let c = Case::one(q.clone(), lut + 4, lut, false);
        let (reference, bts, chain) = c.reference(1_000_000);
        let (positions, cells) = (c.positions(), reference.hashtable.len());
        assert_eq!(positions, q.len());
        let chunks = positions.div_ceil(chunk);
        for (page, offset) in [(0usize, 0usize), (0, 4), (100, 4), (500, 1023)] {
            let what = format!("{name} lut {lut} page {page} offset {offset}");
            let pages = pages_of(offset, cells);
            let regions = regions_by_hand(pages, page);
            let inside = whole_regions(&regions);
            let of_chunk = |k: usize| -> BTreeSet<usize> {
                (k * chunk..positions.min((k + 1) * chunk))
                    .filter_map(word)
                    .map(|cell| (offset + cell) >> PAGE_ELEMS_SHIFT)
                    .collect()
            };
            let first = of_chunk(0);
            let (mut marks, mut stop) = (first.clone(), 1usize);
            while stop < chunks && !inside.iter().all(|region| at_half(&marks, region)) {
                marks.extend(of_chunk(stop));
                stop += 1;
            }
            let whole: BTreeSet<usize> = (0..chunks).flat_map(of_chunk).collect();
            first_only += usize::from(stop == 1 && marks.len() < whole.len());
            some += usize::from(1 < stop && stop < chunks);
            every += usize::from(stop == chunks);
            let advice = |marks: &BTreeSet<usize>, base: usize| {
                select_advice(&row_of(marks, pages), offset, cells, base)
            };
            // Of the marks, those in the whole regions.
            let within = |marks: &BTreeSet<usize>| -> BTreeSet<usize> {
                let kept = inside.iter().flat_map(|region| marks.range(region.clone()));
                kept.copied().collect()
            };
            assert_eq!(
                advice(&within(&marks), page),
                advice(&within(&whole), page),
                "{what}"
            );
            ends += usize::from(advice(&marks, page) != advice(&whole, page));
            // Dev's gate: 8 positions of the first chunk per 1,024 elements.
            let gate = chunk >= 8 * (cells >> 10);
            let later = later_by_hand(&marks, &first, gate, &regions);
            for (in_pool, kept_later) in
                [(true, false), (false, false), (true, true), (false, true)]
            {
                let what = format!("{what} in_pool {in_pool} kept_later {kept_later}");
                let (block, place, stats) = pool.install(|| {
                    c.once_at(
                        (&reference, bts, chain),
                        (page, offset),
                        5,
                        in_pool,
                        chunk,
                        kept_later,
                    )
                });
                let table = &block[place];
                let base = table.as_ptr() as usize / PAGE_BYTES;
                assert_eq!(stats.broadcast, in_pool, "{what}");
                assert_eq!(stats.marked_chunks, stop, "{what}");
                let touched = touched_pages(table, &stats);
                let want = if kept_later { &later } else { &marks };
                assert!(
                    touched
                        .iter()
                        .map(|page| page - base)
                        .eq(want.iter().copied()),
                    "{what}: {} pages touched, not the {} expected",
                    touched.len(),
                    want.len()
                );
                let ranges = if !kept_later && advice_reaches(cells) {
                    advice(&marks, base)
                } else {
                    Vec::new()
                };
                assert_eq!(stats.advised, ranges, "{what}");
            }
        }
    }
    assert!(
        first_only > 0 && some > 0 && every > 0 && ends > 0,
        "{first_only} {some} {every} {ends}"
    );
}

// LOSAT_X_MBLUTPREFAULT on a table that a later build may take (`Kept::Later`): the words write
// 300, 100, 200 and none of each 512 pages of a 4^12 table in turn, the even pages in the first
// chunk (of 2 and of 4 threads) and the odd ones after it. A region at the half (300 pages) is
// touched on all its pages; one below it as before #2290: on the first chunk's pages at 4 threads,
// whose first chunk passes `prefault_gate`, and not at all at 2 threads, whose does not. Nothing is
// advised. A table that no build takes is touched on every page written, and the regions of 100 and
// 200 pages are advised (where `advice_reaches`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_table_for_a_later_build_is_touched_below_the_half_as_before() {
    let share = [300usize, 100, 200, 0];
    let (early, late): (Vec<usize>, Vec<usize>) = (0..1usize << 14)
        .filter(|page| page % 512 < share[page / 512 % 4])
        .partition(|page| page.is_multiple_of(2));
    // A word takes 12 stream positions (`Case::of_cells`).
    let first_words = chunk_positions(4) / 12;
    assert!(early.len() < chunk_positions(2) / 12);
    let pages = early.iter().cycle().take(first_words).chain(&late);
    let c = Case::of_cells(pages.map(|page| (page << PAGE_ELEMS_SHIFT) + 512), 12);
    let (reference, bts, chain) = c.reference(1_000_000);
    let positions = c.positions();
    for (threads, gate) in [(2usize, false), (4, true)] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let chunk = chunk_positions(threads);
        assert_eq!(prefault_gate(chunk, reference.hashtable.len()), gate);
        for at in [(0usize, 0usize), (100, 4)] {
            for (in_pool, kept_later) in
                [(true, false), (false, false), (true, true), (false, true)]
            {
                let what = format!("{threads} threads {at:?} in_pool {in_pool} {kept_later}");
                let (block, place, stats) = pool.install(|| {
                    c.once_at(
                        (&reference, bts, chain),
                        at,
                        threads,
                        in_pool,
                        chunk,
                        kept_later,
                    )
                });
                let table = &block[place];
                let base = table.as_ptr() as usize / PAGE_BYTES;
                let first: BTreeSet<usize> = early
                    .iter()
                    .filter(|_| gate)
                    .map(|page| base + page)
                    .collect();
                let later = kept_later.then_some(&first);
                check_prefault_later(table, None, &stats, positions, true, later);
                assert_eq!(stats.broadcast, in_pool, "{what}");
                assert_eq!(stats.marked_chunks, stats.chunks, "{what}");
                // The table has 8 regions of each share.
                let touches = match (kept_later, gate) {
                    (false, _) => 8 * (300 + 100 + 200),
                    (true, true) => 8 * (300 + 50 + 100),
                    (true, false) => 8 * 300,
                };
                assert_eq!(stats.touches, touches, "{what}");
                let advised = if !kept_later && advice_reaches(table.len()) {
                    2 * 8
                } else {
                    0
                };
                assert_eq!(stats.advised_regions, advised, "{what}");
            }
        }
    }
}

// LOSAT_X_MBLUTPREFAULT's advice in whole fills: random letters at `lut_word_length` 12 (4^12
// cells of 4 bytes, 16,384 pages) in one chunk, 8,000 positions (about 0.49 words a page, so about
// 39 % of each region's pages written) and 24,000 (1.46 a page, about 77 %), on a pool of 5
// threads (the broadcast) and with 5 parts off the pool (the scopes): the tables are the loop's,
// `check_prefault` holds (no region within the table written in full), and where the round
// advises (`advice_reaches`) every region within the table is advised at 39 % and none at 77 %. A
// table the keep may give a later build (`kept_later`, `Kept::Later`) is not advised at either; at
// 77 % its regions are touched on every page written, at 39 % not at all (the chunk is below
// `prefault_gate`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn prefault_advises_the_regions_written_below_half() {
    let mut rng = Lcg(0x9F_A017_0006);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(5)
        .build()
        .unwrap();
    let none = BTreeSet::new();
    for (len, below) in [(8_000usize, true), (24_000, false)] {
        let q: Vec<u8> = (0..len).map(|_| rng.below(4) as u8).collect();
        let c = Case::one(q, 16, 12, false);
        let (reference, bts, chain) = c.reference(1_000_000);
        let positions = c.positions();
        let shape = (reference.hashtable.len(), bts);
        let zeros = (
            vec![0u32; reference.helper_array.len()],
            vec![0 as PvArrayType; reference.pv_array.len()],
        );
        for (in_pool, kept_later) in [(true, false), (false, false), (true, true), (false, true)] {
            let what = format!("{len} letters in_pool {in_pool} kept_later {kept_later}");
            let (b, stats) = pool.install(|| {
                c.once_kept(
                    shape,
                    5,
                    in_pool,
                    CHUNK_POSITIONS,
                    &zeros.0,
                    &zeros.1,
                    true,
                    kept_later,
                    true,
                )
            });
            assert_built(&reference, chain, &b, &what);
            assert_eq!(stats.marked_chunks, stats.chunks, "{what}");
            let later = kept_later.then_some(&none);
            let (full, _, _) =
                check_prefault_later(&b.hashtable, None, &stats, positions, true, later);
            assert_eq!(full, 0, "{what}");
            let address = b.hashtable.as_ptr() as usize;
            let (b0, e) = (
                address / PAGE_BYTES,
                (address + 4 * b.hashtable.len()).div_ceil(PAGE_BYTES),
            );
            let touched = touched_pages(&b.hashtable, &stats);
            let advised: BTreeSet<usize> = stats
                .advised
                .iter()
                .flat_map(|&(start, bytes)| start / PAGE_BYTES..(start + bytes) / PAGE_BYTES)
                .collect();
            let advise = advice_reaches(b.hashtable.len());
            let regions = b0.div_ceil(512)..e / 512;
            assert!(regions.len() >= 31, "{what}: {regions:?}");
            for r in regions {
                let region = r << 9..(r + 1) << 9;
                assert_eq!(
                    advised.range(region.clone()).next().is_some(),
                    advise && below && !kept_later,
                    "{what}: region {r} advised"
                );
                assert_eq!(
                    touched.range(region).next().is_some(),
                    !(below && kept_later),
                    "{what}: region {r} touched"
                );
            }
        }
    }
}

// The gate of the touches below the half in a table for a later build (`prefault_gate`): 8
// positions of the first chunk per 1,024 words of the table. A table of 4^12 cells needs 98,304
// positions with 3-byte cells and 131,072 with 4-byte ones, the first chunk (`chunk_positions`) of
// 3 and of 4 threads.
#[test]
fn prefault_gate_needs_eight_positions_a_page() {
    let cells = 1usize << 24;
    for (words, least, threads) in [
        (
            super::super::x_mb_narrow::words_for(cells),
            98_304usize,
            3usize,
        ),
        (cells, 131_072, 4),
    ] {
        assert!(prefault_gate(least, words), "{words}");
        assert!(!prefault_gate(least - 1, words), "{words}");
        for parts in 1..=16usize {
            assert_eq!(
                prefault_gate(chunk_positions(parts), words),
                parts >= threads,
                "{words} words, {parts} threads"
            );
        }
    }
    // A table smaller than a page counts as one page.
    assert!(prefault_gate(8, 100) && !prefault_gate(7, 100));
}

// The round's test of a region and the pages of a table for a later build (`every_region_at_half`,
// `later_pages`), on marks built by hand. A table of 2,600 pages on a 2 MiB boundary: 256 of the
// pages 0..512 marked (half: all kept), 255 of 512..1,024 (below: the first chunk's 10), none of
// 1,024..1,536, 64 of 1,536..2,048 (all the first chunk's), all of 2,048..2,560, and 19 of the 40
// pages of the region at the end (below: the first chunk's 5), then 20 (half). Then random marks,
// of a share from none to all in each region, for tables at several places: as `at_half` (of the
// regions whole inside the table, `whole_regions`) and `later_by_hand` say. The stop test
// (`every_region_at_half`) does not count the region at the table's end: it holds with no page of it
// marked, also where that region is one page (a table of 2,049 pages).
#[test]
fn later_pages_keeps_the_first_chunks_pages_below_the_half() {
    let set = |ranges: &[Range<usize>]| -> BTreeSet<usize> {
        ranges.iter().flat_map(Range::clone).collect()
    };
    let (len, base) = (2_600usize << PAGE_ELEMS_SHIFT, 512 * 1000);
    let later = |marks: &BTreeSet<usize>, first: &BTreeSet<usize>, gate: bool| {
        let (marks, first) = (row_of(marks, 2_600), row_of(first, 2_600));
        pages_in(&later_pages(&marks, &first, gate, 0, len, base))
    };
    let first = set(&[0..10, 512..522, 1536..1600, 2048..2060, 2560..2565]);
    let marks = set(&[0..256, 512..767, 1536..1600, 2048..2560, 2560..2579]);
    assert_eq!(
        later(&marks, &first, true),
        set(&[0..256, 512..522, 1536..1600, 2048..2560, 2560..2565])
    );
    assert_eq!(later(&marks, &first, false), set(&[0..256, 2048..2560]));
    let marks = set(&[0..256, 512..767, 1536..1600, 2048..2560, 2560..2580]);
    assert_eq!(later(&marks, &first, false), set(&[0..256, 2048..2580]));
    let halves = set(&[
        0..256,
        700..956,
        1024..1280,
        1792..2048,
        2048..2304,
        2580..2600,
    ]);
    assert!(every_region_at_half(&row_of(&halves, 2_600), 2_600, base));
    let mut marks = halves.clone();
    marks.retain(|&page| page < 2560);
    assert!(every_region_at_half(&row_of(&marks, 2_600), 2_600, base));
    // A lone last page, not marked.
    marks.retain(|&page| page < 2048);
    assert!(every_region_at_half(&row_of(&marks, 2_049), 2_049, base));
    for page in [0usize, 700, 1024, 1792, 2048] {
        let mut marks = halves.clone();
        marks.remove(&page);
        assert!(
            !every_region_at_half(&row_of(&marks, 2_600), 2_600, base),
            "without page {page}"
        );
    }

    let mut rng = Lcg(0x9F_A017_0007);
    for (page, offset, len) in [
        (0usize, 0usize, 2_600usize << 10),
        (0, 4, 2_048 << 10),
        (100, 4, (1_026 << 10) - 14),
        (511, 1023, 700 << 10),
    ] {
        let (base, pages) = (512 * 1000 + page, pages_of(offset, len));
        let regions = regions_by_hand(pages, base);
        let inside = whole_regions(&regions);
        for round in 0..40 {
            let (mut marks, mut first) = (BTreeSet::new(), BTreeSet::new());
            for region in &regions {
                // Of 8: the pages marked, and of them those the first chunk marks.
                let (marked, early) = (rng.below(9), rng.below(9));
                for page in region.clone() {
                    if rng.below(8) < marked {
                        marks.insert(page);
                        if rng.below(8) < early {
                            first.insert(page);
                        }
                    }
                }
            }
            let what = format!("page {page} offset {offset} len {len} round {round}");
            let (row, first_row) = (row_of(&marks, pages), row_of(&first, pages));
            assert_eq!(
                every_region_at_half(&row, pages, base),
                inside.iter().all(|region| at_half(&marks, region)),
                "{what}"
            );
            for gate in [true, false] {
                let got = pages_in(&later_pages(&row, &first_row, gate, offset, len, base));
                let want = later_by_hand(&marks, &first, gate, &regions);
                assert_eq!(got, want, "{what} gate {gate}");
            }
        }
    }
}

// LOSAT_X_MBLUTPREFAULT's advice (`select_advice`) on marks built by hand, each region judged on
// the table's own pages in it (the regions at its ends too): advised where fewer than half of them
// are marked and at least one. A table on a 2 MiB boundary (offset 0) of 2,600 pages: regions
// 0..512 and 2,048..2,560 marked in full are not advised; pages 600 and 700 of 512..1,024 and
// 1,100 of 1,024..1,536 mark their two regions below half, advised as one range (adjacent);
// 1,536..2,048 holds no mark and is not advised; page 2,599 marks the end region 2,560..2,600
// (which reaches beyond the table) below half, and its 40 pages are advised, and with all 40
// marked it is not advised. The same table with 256 pages of 512..1,024 marked (half: not
// advised), 255 of 1,024..1,536 (just below: advised) and 20 of the end region's 40 (half of its
// own pages, though far below half of 512: not advised), then with 19 of the 40 (advised). A table
// 16 bytes into a page (offset 4) whose first page is the last of a region: its page 0 and its
// last page 1,025 (neither whole inside the table) are each the table's only page in an end
// region, which their mark fills, so neither is advised; 1..513 marked in full is not advised,
// and page 600 marks 513..1,025 below half, advised whole. A table at offset 4 whose first region
// holds its pages 0..12 (page 0 not whole inside it) and whose last, 524..1,026, holds 502 (page
// 1,025 not whole inside it), 12..524 marked in full: 5 of the 12 marked are advised (pages
// 1..12), 6 are not, and 251 of the 502 are not, 250 are (pages 524..1,025). A table of three
// pages in one region (offset 4, its first and last not whole inside it): one marked page is below
// half, and its middle page is advised; two are not. A table of two pages: one marked page is
// half, not advised. With no mark, or every page marked, nothing is advised.
#[test]
fn select_advice_advises_the_regions_marked_below_half() {
    let at =
        |base: usize, page: usize, pages: usize| ((base + page) * PAGE_BYTES, pages * PAGE_BYTES);
    let base = 512 * 1000;
    let marks = || (0..512usize).chain([600, 700, 1100]).chain(2048..2560);
    check_select_advice(
        0,
        2600 * 1024,
        base,
        marks().chain([2599]).collect(),
        vec![at(base, 512, 1024), at(base, 2560, 40)],
    );
    check_select_advice(
        0,
        2600 * 1024,
        base,
        marks().chain(2560..2600).collect(),
        vec![at(base, 512, 1024)],
    );
    let halves = |end: usize| {
        (0..512usize)
            .chain(512..512 + 256)
            .chain(1024..1024 + 255)
            .chain(2048..2560 + end)
            .collect::<BTreeSet<usize>>()
    };
    check_select_advice(0, 2600 * 1024, base, halves(20), vec![at(base, 1024, 512)]);
    check_select_advice(
        0,
        2600 * 1024,
        base,
        halves(19),
        vec![at(base, 1024, 512), at(base, 2560, 40)],
    );
    let base = 512 * 1000 + 511;
    check_select_advice(
        4,
        1026 * 1024 - 14,
        base,
        [0].into_iter().chain(1..513).chain([600, 1025]).collect(),
        vec![at(base, 513, 512)],
    );
    let base = 512 * 1000 + 500;
    let ends = |head: usize, tail: usize| {
        (0..head)
            .chain(12..524)
            .chain(524..524 + tail)
            .collect::<BTreeSet<usize>>()
    };
    check_select_advice(
        4,
        1026 * 1024 - 14,
        base,
        ends(5, 251),
        vec![at(base, 1, 11)],
    );
    check_select_advice(
        4,
        1026 * 1024 - 14,
        base,
        ends(6, 250),
        vec![at(base, 524, 501)],
    );
    let base = 512 * 1000;
    check_select_advice(4, 2148, base, BTreeSet::from([0]), vec![at(base, 1, 1)]);
    check_select_advice(4, 2148, base, BTreeSet::from([0, 2]), Vec::new());
    check_select_advice(4, 1124, base, BTreeSet::from([0]), Vec::new());
}

/// `select_advice` on a table of `len` elements from page offset `offset` whose first page is the
/// address's page `base`, marked on the pages `marks`: it returns `ranges`; with no mark, and with
/// every page marked, it returns none.
fn check_select_advice(
    offset: usize,
    len: usize,
    base: usize,
    marks: BTreeSet<usize>,
    ranges: Vec<(usize, usize)>,
) {
    let pages = pages_of(offset, len);
    let what = format!("offset {offset} len {len} base {base}");
    let got = select_advice(&row_of(&marks, pages), offset, len, base);
    assert_eq!(got, ranges, "{what}");
    let none = select_advice(&row_of(&BTreeSet::new(), pages), offset, len, base);
    assert!(none.is_empty(), "{what}: no mark: {none:?}");
    let every: BTreeSet<usize> = (0..pages).collect();
    let every = select_advice(&row_of(&every, pages), offset, len, base);
    assert!(every.is_empty(), "{what}: every page marked: {every:?}");
}

// The arena: each reader's region and row on lines of their own, the regions within
// `2 x (chunk + 8 P)` entries and the rows `P x ceil((P + 1) / 16)` lines; 8.0 MiB at 16 and 64
// parts with the default chunks.
#[test]
fn arena_regions_and_rows_have_lines_of_their_own() {
    for parts in (1usize..=17).chain([31, 64, 128, 255]) {
        for chunk in [1usize, 7, 1000, CHUNK_POSITIONS] {
            let shape = Shape::new(chunk, parts);
            assert!(
                shape.half >= chunk.div_ceil(parts),
                "P {parts} chunk {chunk}"
            );
            assert_eq!(shape.half % LINE_ENTRIES, 0);
            assert_eq!(shape.region_lines * LINE_ENTRIES, 2 * shape.half);
            assert!(shape.row_lines * LINE_WORDS > parts);
            assert!(
                parts * 2 * shape.half <= 2 * (chunk + 8 * parts),
                "P {parts} chunk {chunk}"
            );
            let mut lines: Vec<Line> = Vec::with_capacity(shape.lines());
            let arena = SharedArena {
                base: lines.spare_capacity_mut().as_mut_ptr() as *mut Line,
                shape,
            };
            let base = arena.base as usize;
            assert_eq!(base % 64, 0);
            let end = base + shape.lines() * 64;
            let mut spans = Vec::new();
            for a in 0..parts {
                let s = arena.scratch(a) as usize;
                let t = arena.sorted(a) as usize;
                let r = arena.row(a) as usize;
                assert_eq!(s % 64, 0);
                assert_eq!(t, s + shape.half * ENTRY_BYTES);
                assert_eq!(r % 64, 0);
                spans.push((s, s + shape.region_lines * 64));
                spans.push((r, r + shape.row_lines * 64));
            }
            spans.sort();
            for w in spans.windows(2) {
                assert!(w[0].1 <= w[1].0, "P {parts} chunk {chunk}: overlap");
            }
            assert!(spans.last().unwrap().1 <= end);
        }
    }
    for parts in [16usize, 64] {
        let bytes = Shape::new(CHUNK_POSITIONS, parts).lines() * 64;
        assert!(bytes <= (8 << 20) + 64 * 1024, "P {parts}: {bytes}");
    }
    assert!(Shape::new(CHUNK_POSITIONS, 255).lines() * 64 <= (8 << 20) + 400 * 1024);
    // The chunk follows the workers up to 2^19 positions: about P x 0.5 MiB of arena.
    assert_eq!(chunk_positions(0), 1 << 15);
    assert_eq!(chunk_positions(1), 1 << 15);
    assert_eq!(chunk_positions(4), 1 << 17);
    assert_eq!(chunk_positions(5), 5 << 15);
    assert_eq!(chunk_positions(16), CHUNK_POSITIONS);
    assert_eq!(chunk_positions(64), CHUNK_POSITIONS);
    assert_eq!(chunk_positions(usize::MAX), CHUNK_POSITIONS);
    for parts in [2usize, 4, 5, 8, 16] {
        let bytes = Shape::new(chunk_positions(parts), parts).lines() * 64;
        assert!(bytes <= parts * (1 << 19) + 64 * 1024, "P {parts}: {bytes}");
    }
}

// EXPERIMENT (LOSAT_X_BNCSR): the CSR built on a pool, in chunks of any size and with owners
// without cells (more threads than blocks), is the serial build's (`x_bn_csr::serial`: every
// run, the presence vector and the counters) and lists the loop's chains, newest first and in
// reading order; `csr` builds on the pool there and on this thread off it.
//
// Every pool reads every case at every chunk size, one-position chunks included (the repeat
// cells of `x_with_repeats` in every even round), and the pool of 40 threads gets a round at
// chunks of 5,000 positions with the repeat cells.
// Cost: each chunk takes about four passes of the pool's `SpinBarrier`; a pool of more threads
// than CPUs (8 and 40 threads on a CI runner's 3 or 4) waits at every pass for threads that are
// not running, to which its waiters leave the CPUs once they have spun and yielded for a short
// while (`x_dc_csr::SPINS`, `x_dc_csr::YIELDING`) and sleep.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn csr_on_a_pool_is_the_serial_build() {
    use super::super::x_bn_csr::tests::{chains, pv_params, random_case, x_with_repeats};
    use super::super::x_bn_csr::{serial, x_assert_runs_are_the_chains};
    let mut rng = Lcg(0xB4C5_0003);
    for threads in [2usize, 3, 8, 40] {
        crate::utils::threading::with_search_pool(threads, "blastn", |_pool| {
            let rounds = if threads == 40 { 3 } else { 8 };
            for round in 0..rounds {
                // lut 8 has 32 blocks of 2,048 cells: 40 threads leave owners without cells
                // one table of LOSAT_X_MBCSR's 4^12 cells, newest first, with repeats
                let lut = if threads == 40 {
                    8
                } else if threads == 3 && round == 0 {
                    12
                } else {
                    [8usize, 9, 10, 11][round % 4]
                };
                // both orders for every lut and every chunk size
                let ascending = (round + round / 4) % 2 == 1;
                let chunk = if lut == 12 {
                    chunk_positions(threads)
                } else if threads == 40 && round == 2 {
                    // owners without cells with the repeat cells (lut 8, descending: the
                    // packed head and its map of the words past 255), in a few chunks
                    assert!(lut == 8 && !ascending, "round 2 at 40 threads is packed");
                    5000
                } else {
                    [1usize, 97, 5000, chunk_positions(threads)][(round / 2) % 4]
                };
                let mut case = random_case(&mut rng, 2 + round, 2_000 + 900 * round);
                if round % 2 == 0 {
                    // cells of more words than a byte of LOSAT_X_BNCSRPACK's counts holds
                    x_with_repeats(&mut case, lut);
                }
                let refs = case.refs();
                let words = case.words(&refs, lut + rng.below(4) as usize, lut, ascending);
                let cells = 1usize << (2 * lut);
                let (pv_len, bts) = pv_params(&case, lut);
                let what = format!("threads {threads} round {round} lut {lut} chunk {chunk}");
                let mut pv = vec![0 as PvArrayType; pv_len];
                let mut helper = vec![0u32; cells >> 11];
                let csr = csr_on_pool(
                    threads,
                    &words,
                    cells,
                    &mut pv,
                    bts,
                    &mut helper,
                    chunk,
                    Vec::new(),
                );
                let mut pv1 = vec![0 as PvArrayType; pv_len];
                let mut helper1 = vec![0u32; cells >> 11];
                let one = serial(&words, cells, &mut pv1, bts, &mut helper1, Vec::new());
                assert_eq!(csr.words(), one.words(), "{what}");
                for cell in 0..cells {
                    assert_eq!(
                        csr.x_run_any(cell),
                        one.x_run_any(cell),
                        "{what} cell {cell}"
                    );
                }
                assert!(pv == pv1 && helper == helper1, "{what}");
                let (hashtable, next_pos, fill_pv, fill_helper) =
                    chains(&case, &words, cells, pv_len, bts);
                x_assert_runs_are_the_chains(
                    &csr,
                    &pv,
                    &helper,
                    &hashtable,
                    &next_pos,
                    &fill_pv,
                    &fill_helper,
                    &what,
                );
            }
            let case = random_case(&mut rng, 2, 3_000);
            let refs = case.refs();
            let words = case.words(&refs, 12, 11, false);
            let (pv_len, bts) = pv_params(&case, 11);
            let mut pv = vec![0 as PvArrayType; pv_len];
            let mut helper = vec![0u32; (1 << 22) >> 11];
            let (_, on_pool) = csr(
                threads,
                &words,
                1 << 22,
                &mut pv,
                bts,
                &mut helper,
                Vec::new(),
            );
            assert!(on_pool, "threads {threads}");
            Ok(())
        })
        .unwrap();
    }
    let case = random_case(&mut rng, 2, 3_000);
    let refs = case.refs();
    let words = case.words(&refs, 12, 11, false);
    let (pv_len, bts) = pv_params(&case, 11);
    let mut pv = vec![0 as PvArrayType; pv_len];
    let mut helper = vec![0u32; (1 << 22) >> 11];
    let (_, on_pool) = csr(4, &words, 1 << 22, &mut pv, bts, &mut helper, Vec::new());
    assert!(!on_pool, "off a pool");
}

// LOSAT_X_MBONCEBAR: on pools of 2, 3, 4 and 16 threads the fill as one broadcast and as the
// scopes (`=0`) both give the loop's tables word for word (`reference`): random cases in both
// orders (`ascending_cells`), long repeats (many words per cell), all-N queries (chunks whose spans
// hold no word) and no position at all; chunks of 1 position (small cases, small pools), 7 (words
// across chunk ends), 1000 and the default (one chunk); with and without the prefault round
// (`check_prefault`, for the broadcast's round too). The broadcast ran exactly where the switch is
// on and the fill has a position.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn broadcast_and_scopes_build_the_loops_tables() {
    let mut rng = Lcg(0x0BCA_57BA);
    let mut cases = Vec::new();
    for case in 0..8 {
        cases.push(Case::random(&mut rng, case % 2 == 1));
    }
    cases.push(Case::one(vec![14u8; 500], 12, 8, false));
    cases.push(Case::one(Vec::new(), 12, 8, true));
    for (lut, asc) in [(11usize, false), (12, true)] {
        cases.push(Case::one(repeat_case(&mut rng, 20_000), lut + 5, lut, asc));
    }
    let pools: Vec<_> = [2usize, 3, 4, 16]
        .into_iter()
        .map(|threads| {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            (threads, pool)
        })
        .collect();
    let (mut multi_chunk, mut rounds) = (0usize, 0usize);
    for (i, c) in cases.iter().enumerate() {
        let (reference, bts, chain) = c.reference(1_000_000);
        let positions = c.positions();
        let shape = (reference.hashtable.len(), bts);
        let zeros = (
            vec![0u32; reference.helper_array.len()],
            vec![0 as PvArrayType; reference.pv_array.len()],
        );
        for (threads, pool) in &pools {
            for chunk in [1usize, 7, 1000, CHUNK_POSITIONS] {
                if chunk == 1 && (positions > 3000 || *threads > 4) {
                    continue;
                }
                for prefault in [true, false] {
                    for bar in [true, false] {
                        let what =
                            format!("case {i} pool {threads} chunk {chunk} {prefault} bar {bar}");
                        let (b, stats) = pool.install(|| {
                            c.once_mode(
                                shape, *threads, true, chunk, &zeros.0, &zeros.1, prefault, bar,
                            )
                        });
                        assert_built(&reference, chain, &b, &what);
                        assert_eq!(stats.broadcast, bar && positions > 0, "{what}");
                        assert_eq!(stats.chunks, positions.div_ceil(chunk), "{what}");
                        assert_eq!(stats.subranges, stats.subranges_in_order, "{what}");
                        check_prefault(&b.hashtable, None, &stats, positions, prefault);
                        multi_chunk += usize::from(bar && stats.chunks >= 2);
                        rounds += usize::from(bar && stats.prefault_rounds > 0);
                    }
                }
            }
        }
    }
    assert!(multi_chunk > 100, "{multi_chunk}");
    assert!(rounds > 0, "no broadcast ran the prefault round");
}

// LOSAT_X_MBONCEBAR with LOSAT_X_MB24 (3-byte cells, whose prefault round writes whole words that
// may hold another owner's cell: the barrier after the round orders it before phase B): on pools
// of 2, 5 and 16 threads the broadcast and the scopes give the loop's tables, with and without the
// round (`once_h24` checks it).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn broadcast_fill_of_3_byte_cells_builds_the_loops_tables() {
    let mut rng = Lcg(0x0BCA_5724);
    let random = |rng: &mut Lcg, len: usize| (0..len).map(|_| rng.below(4) as u8).collect();
    let cases = [
        Case::one(random(&mut rng, 150_000), 16, 12, false),
        Case::one(repeat_case(&mut rng, 40_000), 15, 11, false),
    ];
    let mut rounds = 0usize;
    for (i, c) in cases.iter().enumerate() {
        let (reference, bts, chain) = c.reference(1_000_000);
        for threads in [2usize, 5, 16] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            for chunk in [4_096usize, 70_000, CHUNK_POSITIONS] {
                for prefault in [true, false] {
                    for bar in [true, false] {
                        let what =
                            format!("case {i} pool {threads} chunk {chunk} {prefault} bar {bar}");
                        let (b, stats, _) = pool.install(|| {
                            c.once_h24(&reference, bts, threads, true, chunk, prefault, bar)
                        });
                        assert_built(&reference, chain, &b, &what);
                        assert_eq!(stats.broadcast, bar, "{what}");
                        rounds += usize::from(bar && stats.prefault_rounds > 0);
                    }
                }
            }
        }
    }
    assert!(rounds > 0, "no broadcast ran the prefault round");
}

// A job queued on the pool before the broadcast fill (a search queues none there) ends, and the
// fill still gives the loop's tables: a pool thread takes its broadcast job once the job it runs
// has ended, or while it waits in a join.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_job_queued_on_the_pool_lets_the_broadcast_fill_end() {
    use std::sync::atomic::AtomicBool;
    let mut rng = Lcg(0x0BCA_0B0B);
    let c = Case::one(repeat_case(&mut rng, 20_000), 16, 11, false);
    let (reference, bts, chain) = c.reference(1_000_000);
    let zeros = (
        vec![0u32; reference.helper_array.len()],
        vec![0 as PvArrayType; reference.pv_array.len()],
    );
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    for chunk in [1000usize, CHUNK_POSITIONS] {
        let done = AtomicBool::new(false);
        let (b, stats) = pool.install(|| {
            rayon::scope(|s| {
                s.spawn(|_| {
                    std::thread::sleep(std::time::Duration::from_millis(30));
                    done.store(true, Ordering::SeqCst);
                });
                let shape = (reference.hashtable.len(), bts);
                c.once_mode(shape, 4, true, chunk, &zeros.0, &zeros.1, true, true)
            })
        });
        assert!(done.load(Ordering::SeqCst), "chunk {chunk}");
        assert!(stats.broadcast, "chunk {chunk}");
        assert_built(&reference, chain, &b, &format!("queued job, chunk {chunk}"));
    }
}

// `barrier_broadcast`: runs only on a worker of a pool of exactly `parts` threads (`on_pool_of`);
// without a panic every job passes every barrier; a job that panics before the first barrier,
// between two or after the last makes the call panic on the caller, and no job waits for ever
// (the barrier is poisoned); the pool stays usable after it.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads"),
    panic = "unwind"
))]
#[test]
fn a_panic_in_a_broadcast_job_surfaces_and_parks_no_job() {
    use super::super::x_dc_csr::{barrier_broadcast, on_pool_of};
    use std::sync::atomic::AtomicUsize;
    const ROUNDS: usize = 5;
    assert!(!on_pool_of(4), "off a pool");
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    pool.install(|| {
        assert!(on_pool_of(4));
        assert!(!on_pool_of(3) && !on_pool_of(5) && !on_pool_of(1));
    });
    let all_pass = |pool: &rayon::ThreadPool| {
        let passed = AtomicUsize::new(0);
        pool.install(|| {
            barrier_broadcast(4, |_, bar| {
                for _ in 0..ROUNDS {
                    bar.wait();
                    passed.fetch_add(1, Ordering::Relaxed);
                }
            })
        });
        assert_eq!(passed.load(Ordering::Relaxed), 4 * ROUNDS);
    };
    all_pass(&pool);
    for at in 0..=ROUNDS {
        let got = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            pool.install(|| {
                barrier_broadcast(4, |i, bar| {
                    for round in 0..ROUNDS {
                        if i == 1 && round == at {
                            panic!("job 1 before barrier {at}");
                        }
                        bar.wait();
                    }
                    if i == 1 && at == ROUNDS {
                        panic!("job 1 after the last barrier");
                    }
                })
            })
        }));
        assert!(got.is_err(), "panic at {at}");
        all_pass(&pool);
    }
}
