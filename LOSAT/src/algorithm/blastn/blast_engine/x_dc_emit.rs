//! EXPERIMENT (LOSAT_X_DCEMITHOIST, a strict-set switch since 2026-11-26): the strips scan of a
//! discontiguous table (`scan_strip_disc_from`) in blocks of words, one pair loop for every form of
//! the table (`Cells`: the chains of one or of two templates, or the CSR of LOSAT_X_DCCSR).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1406-1418
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1428-1444,1456-1469
//! (a word's presence test, then the walk of its first template's chain and of its second's)
//!
//! `words_in_blocks` gets the words in groups, those that end in one byte of the subject
//! (`disc_scan_groups`), and makes one test per group: does any of its words have a presence bit? A
//! group with one is written into a buffer without a further branch (each word's bit moves the
//! buffer's end). For every `BLOCK` words `block` runs three short loops: prefetch the words' cells;
//! read the cells, drop the empty ones and prefetch their pairs; walk the pairs and append their
//! seeds. So on x86-64 a cell and its first pairs are on their way to the cache before they are read
//! (`prefetch` does nothing on other targets), and the scan makes one call per block instead of one
//! per word.
//!
//! Same seeds as the reference path (`=0`: a call of `seed_of_pair` per pair), in the same order:
//! - The buffer keeps the scan's order: at each place the first template's word, then the second's
//!   (its cell carries the mark `SECOND`), then the next place; and `Cells::each` walks a cell's
//!   pairs in the chain's order. A piece's cut (LOSAT_X_SEEDPIECE) stops at the first pair the list
//!   has no room for and resumes at that pair; the words left in the buffer are scanned again.
//! - No pair fails `seed_of_pair`'s bounds test, so none is made here (`pair`, `scan`).
//! - A discontiguous word has no word extension (`word_length == lut_word_length`, the template's
//!   length), so the seed is the pair itself.
//! - The seed's context stays 0: the folds look it up where they read it (`seed_context`), which is
//!   for few of the seeds.

use super::super::{Cut, Inputs, Resume, Seed, SeedOut, SeedRun, StripJob};
use crate::algorithm::blastn::disc_lookup::{disc_scan_groups, DISC_WORDS};
use crate::algorithm::blastn::lookup::x_dc_csr::prefetch;
use crate::algorithm::blastn::lookup::DiscTemplates;

/// No NCBI counterpart (scheduling only): how many words with hits go through `block` at once. A
/// constant for every table and input: enough words to prefetch ahead of their use, few enough to
/// keep the buffers on the stack and in the first cache.
pub(super) const BLOCK: usize = 64;
/// The buffers have twice `BLOCK` places, a power of two, so that the mask on an index drops its
/// bounds check. A buffer holds at most `BLOCK + 7` words: a group of words adds eight at most (four
/// places, two templates), and a buffer with `BLOCK` words goes to `block` before the next group.
const MASK: usize = 2 * BLOCK - 1;
const _: () = assert!(BLOCK.is_power_of_two() && BLOCK >= 8);

/// A buffer of a strip, made where the strip first needs it. Out of line: once per strip at most.
#[cold]
#[inline(never)]
fn buffer<T: Copy + Default>() -> [T; MASK + 1] {
    [T::default(); MASK + 1]
}

/// The second template's mark in a word's cell (a cell is below 4^12).
const SECOND: u32 = 1 << 31;

/// No NCBI counterpart (the layout of the table only): the cells of a discontiguous table. `Head` is
/// a place among a cell's pairs: where they start, or where a piece stopped.
trait Cells: Copy {
    type Head: Copy + Default;
    /// Prefetches the cell.
    fn ahead(self, cell: u32);
    /// The cell's first pair, and whether it has one (cells, and both templates, share presence bits).
    fn head(self, cell: u32) -> (Self::Head, bool);
    /// Prefetches the pairs from `h` on.
    fn ahead_pairs(self, h: Self::Head);
    /// Hands `f` the pairs from `h` on, each with its place and its query offset (1-based), until it
    /// returns `false`.
    fn each(self, h: Self::Head, f: impl FnMut(Self::Head, u32) -> bool);
    /// The place in `cell`, whose first pair is `h`, where a piece goes on (`Resume::skip` and
    /// `node`).
    fn resume(self, cell: u32, h: Self::Head, skip: u32, node: u32) -> Self::Head;
    /// The `Resume` of a piece that stops before the pair at `h` of the word at `s`.
    fn stop(self, cell: u32, h: Self::Head, s: usize) -> Resume;
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1406-1418,1428-1444
/// The chains of one template, or with `TWO` of two: each template's heads (`hashtable`,
/// `hashtable2`) and links (`next_pos`, `next_pos2`). An element of a chain is its query offset
/// (1-based), and 0 ends the chain. A `Head` is the element, with the mark `SECOND` in the second
/// template's chain.
#[derive(Clone, Copy)]
struct ChainCells<'a, const TWO: bool> {
    heads: [&'a [u32]; 2],
    next: [&'a [u32]; 2],
}

impl<const TWO: bool> ChainCells<'_, TWO> {
    /// The template and the cell (or element) without its mark.
    #[inline(always)]
    fn at(cell: u32) -> (usize, usize) {
        if TWO {
            ((cell >> 31) as usize, (cell & !SECOND) as usize)
        } else {
            (0, cell as usize)
        }
    }
}

impl<const TWO: bool> Cells for ChainCells<'_, TWO> {
    type Head = u32;
    #[inline(always)]
    fn ahead(self, cell: u32) {
        let (t, c) = Self::at(cell);
        prefetch(self.heads[t].as_ptr().wrapping_add(c));
    }
    #[inline(always)]
    fn head(self, cell: u32) -> (u32, bool) {
        let (t, c) = Self::at(cell);
        let q = self.heads[t][c];
        (if TWO { q | (cell & SECOND) } else { q }, q != 0)
    }
    #[inline(always)]
    fn ahead_pairs(self, h: u32) {
        let (t, q) = Self::at(h);
        prefetch(self.next[t].as_ptr().wrapping_add(q));
    }
    #[inline(always)]
    fn each(self, h: u32, mut f: impl FnMut(u32, u32) -> bool) {
        let (t, q) = Self::at(h);
        let (next, mut q) = (self.next[t], q as u32);
        loop {
            if !f(q, q) {
                return;
            }
            q = next[q as usize];
            if q == 0 {
                return;
            }
        }
    }
    #[inline(always)]
    fn resume(self, cell: u32, h: u32, _skip: u32, node: u32) -> u32 {
        if node == 0 {
            h
        } else if TWO {
            node | (cell & SECOND)
        } else {
            node
        }
    }
    #[inline(always)]
    fn stop(self, cell: u32, h: u32, s: usize) -> Resume {
        Resume {
            node: h & !SECOND,
            second: TWO && cell & SECOND != 0,
            ..Resume::at(s)
        }
    }
}

/// The table laid out as CSR (`lookup::x_dc_csr`, one template): a cell's pairs are a run of `qs` in
/// the chain's order. A `Head` is the place of the pair in `qs` and the run's end.
#[derive(Clone, Copy)]
struct CsrCells<'a> {
    offsets: &'a [u32],
    qs: &'a [u32],
}

impl Cells for CsrCells<'_> {
    type Head = (u32, u32);
    #[inline(always)]
    fn ahead(self, cell: u32) {
        prefetch(self.offsets.as_ptr().wrapping_add(cell as usize));
    }
    #[inline(always)]
    fn head(self, cell: u32) -> ((u32, u32), bool) {
        let (a, b) = (self.offsets[cell as usize], self.offsets[cell as usize + 1]);
        ((a, b), a < b)
    }
    #[inline(always)]
    fn ahead_pairs(self, (a, b): (u32, u32)) {
        prefetch(self.qs.as_ptr().wrapping_add(a as usize));
        prefetch(self.qs.as_ptr().wrapping_add((b as usize).wrapping_sub(1)));
    }
    #[inline(always)]
    fn each(self, (a, b): (u32, u32), mut f: impl FnMut((u32, u32), u32) -> bool) {
        for (k, &q) in self.qs[a as usize..b as usize].iter().enumerate() {
            if !f((a + k as u32, b), q) {
                return;
            }
        }
    }
    #[inline(always)]
    fn resume(self, _cell: u32, (a, b): (u32, u32), skip: u32, _node: u32) -> (u32, u32) {
        (a + skip, b)
    }
    #[inline(always)]
    fn stop(self, cell: u32, (a, _): (u32, u32), s: usize) -> Resume {
        Resume {
            skip: a - self.offsets[cell as usize],
            ..Resume::at(s)
        }
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1406-1418,1428-1444
/// One block of words (place and cell of the words whose presence bit is set, in the scan's order)
/// in three loops: the cells, their first pairs, the seeds of their pairs. Returns whether the scan
/// goes on (`false` only with `PIECE`, where `out` has no room for a pair). Out of line: the scan
/// keeps its registers, for one call per block.
#[inline(never)]
fn block<C: Cells, O: SeedOut, const PIECE: bool>(
    x: &Inputs<'_>,
    cells: C,
    words: &[(u32, u32)],
    heads: &mut [(u32, u32, C::Head); MASK + 1],
    s_range: u32,
    cut: &Cut,
    out: &mut O,
) -> bool {
    for w in words {
        cells.ahead(w.1);
    }
    let mut m = 0usize;
    for &(s, cell) in words {
        let (h, any) = cells.head(cell);
        cells.ahead_pairs(h);
        heads[m & MASK] = (s, cell, h);
        m += usize::from(any);
    }
    let mut heads = &mut heads[..m];
    if PIECE {
        // The scan starts at the word where the piece before stopped, whose pairs are the first of
        // the first block; where it stopped in the second template's chain, that place's first
        // template, if it has pairs, was done before the stop.
        let (skip, (node, second)) = (cut.skip.replace(0), cut.chain_start());
        if skip != 0 || node != 0 {
            if second && heads.first().is_some_and(|h| h.1 & SECOND == 0) {
                heads = &mut heads[1..];
            }
            if let Some(h) = heads.first_mut() {
                h.2 = cells.resume(h.1, h.2, skip, node);
            }
        }
        for &(s, cell, h) in heads.iter() {
            cells.each(h, |at, q_off_1| {
                if out.room() == 0 {
                    cut.stop.set(Some(cells.stop(cell, at, s as usize)));
                    out.close();
                    return false;
                }
                pair(x, q_off_1, s, s_range, &mut |seed| out.push(seed));
                true
            });
            if !cut.go() {
                return false;
            }
        }
        return true;
    }
    out.x_push_all(Pairs {
        x,
        cells,
        heads,
        s_range,
    });
    true
}

/// The seeds of a block's words (`SeedOut::x_push_all`).
struct Pairs<'r, 'a, C: Cells> {
    x: &'r Inputs<'a>,
    cells: C,
    heads: &'r [(u32, u32, C::Head)],
    s_range: u32,
}

impl<C: Cells> SeedRun for Pairs<'_, '_, C> {
    #[inline(always)]
    fn each(self, push: &mut impl FnMut(Seed)) {
        for &(s, _, h) in self.heads {
            self.cells.each(h, |_, q_off_1| {
                pair(self.x, q_off_1, s, self.s_range, push);
                true
            });
        }
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:730-733
/// `seed_of_pair` for a pair of a discontiguous table, whose bounds test cannot fail. The
/// subject's half holds for every word of a strip (`scan`). The query's half (`q` plus the word
/// inside `q`'s context) holds for every pair of the table: `fill_disc_mb_tables` enters a word only
/// from the letters of one unmasked range of one context, with the word's first letter as its
/// query offset, so the word, as long as the template, ends inside that context.
#[inline(always)]
fn pair(x: &Inputs<'_>, q_off_1: u32, s: u32, s_range: u32, push: &mut impl FnMut(Seed)) {
    let q = q_off_1.wrapping_sub(1);
    debug_assert!({
        let ctx = &x.query_contexts[x.query_context_index.context_for_offset(q as usize)];
        q as usize + x.two_stage.lut_word_length() <= ctx.query_offset as usize + ctx.len
    });
    push(Seed {
        context: 0,
        q,
        s,
        s_range,
    });
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1456-1469
/// `scan_strip_disc_from` in blocks (module comment): `scan` on the cells of the table's form.
pub(super) fn scan_table<O: SeedOut, const PIECE: bool>(
    x: &Inputs<'_>,
    disc: &DiscTemplates,
    job: &StripJob,
    from: Resume,
    out: &mut O,
) -> Option<Resume> {
    if let Some(csr) = disc.x_csr() {
        let (offsets, qs) = (csr.offsets(), csr.qs());
        let cells = CsrCells { offsets, qs };
        return scan::<_, O, PIECE>(x, disc, cells, job, from, out);
    }
    let (heads, next) = x.two_stage.x_disc_chains(disc);
    if disc.two_templates {
        let cells = ChainCells::<true> { heads, next };
        scan::<_, O, PIECE>(x, disc, cells, job, from, out)
    } else {
        let cells = ChainCells::<false> { heads, next };
        scan::<_, O, PIECE>(x, disc, cells, job, from, out)
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1456-1469
/// `scan_table` for one form of the table.
#[inline(never)]
fn scan<C: Cells, O: SeedOut, const PIECE: bool>(
    x: &Inputs<'_>,
    disc: &DiscTemplates,
    cells: C,
    job: &StripJob,
    from: Resume,
    out: &mut O,
) -> Option<Resume> {
    let word = x.two_stage.lut_word_length();
    assert_eq!(word, x.two_stage.word_length(), "a discontiguous word");
    let s_range = job.s_range as u32;
    let cut = Cut::new(&from);
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:730-733,1647-1674
    // (the subject's half of `seed_of_pair`'s bounds test, against the end of the scan range, which
    // can lie past the subject's letters with `-db_soft_mask`: `plan_strips` ends a range's words a
    // template before it, and the word is no longer than the template, so it holds for every word)
    let end = job.end as i32;
    debug_assert!(job.start > job.end || job.end + word <= job.s_range);
    // (made at the first block, as `words_in_blocks`' buffer is at the first word: a strip without a
    // presence bit, as most subjects of a few letters are for a few short queries, fills none)
    let mut heads = None;
    let mut on_block = |words: &[(u32, u32)]| {
        let heads = heads.get_or_insert_with(buffer);
        block::<C, O, PIECE>(x, cells, words, heads, s_range, &cut, out)
    };
    let range = [from.s as i32, end];
    // One instance of the words' scan per template or pair of templates (the second is the next
    // enumerated value, `DiscTemplateType::next`), chosen once per strip.
    macro_rules! words {
        ($($one:literal)*; $($two:literal)*) => {
            match (disc.template_type as i32, disc.two_templates) {
                $(($one, false) => words_in_blocks::<$one, 1>(x, disc, range, &mut on_block),)*
                $(($two, true) => words_in_blocks::<$two, 2>(x, disc, range, &mut on_block),)*
                (template, two) => unreachable!("a discontiguous table: {template} {two}"),
            }
        };
    }
    words!(1 2 3 4 5 6 7 8 9 10 11 12; 1 3 5 7 9 11);
    cut.stop.get()
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1406-1418,1456-1469
/// The words of the scan of `range` whose presence bit is set, in the scan's order, in blocks to
/// `on_block`, until it returns `false`. `FIRST` and `T`: the table's template and how many it has
/// (`disc_scan_groups`). One instance for every form of the table and every list: `on_block` is a
/// `dyn` call once per block.
///
/// The words come in groups, the four places (of each template) that end in one byte. One test asks
/// whether any word of the group has its bit. If none has, which is nearly always so for a few short
/// queries, the group costs one predicted branch, where NCBI's loop has one per word; else all its
/// words are written and the bits move the buffer's end, so no branch depends on a single word.
#[inline(never)]
fn words_in_blocks<const FIRST: i32, const T: usize>(
    x: &Inputs<'_>,
    disc: &DiscTemplates,
    range: [i32; 2],
    on_block: &mut dyn FnMut(&[(u32, u32)]) -> bool,
) {
    let pv = x.two_stage.x_pv_view();
    if pv.is_empty() {
        return;
    }
    let mut words: Option<[(u32, u32); MASK + 1]> = None;
    let mut n = 0usize;
    let template_length = disc.template_length as i32;
    disc_scan_groups::<FIRST, T>(
        x.search_seq_packed,
        template_length,
        range,
        |first, cells| {
            let elements = cells.each_ref().map(|cells| pv.elements(cells));
            for g in 0..DISC_WORDS / 4 {
                let mut hits = [[0u32; T]; 4];
                let mut any = 0u32;
                for (k, hits) in hits.iter_mut().enumerate() {
                    for (t, hit) in hits.iter_mut().enumerate() {
                        *hit = pv.hit(elements[t][4 * k + g], cells[t][4 * k + g]);
                        any |= *hit;
                    }
                }
                if any == 0 {
                    continue;
                }
                let words = words.get_or_insert_with(buffer);
                let s = first + 4 * g as i32;
                // the first and the last step can hold places outside the range
                let across = s < range[0] || s + 3 > range[1];
                for (k, hits) in hits.iter().enumerate() {
                    let s = s + k as i32;
                    let inside = !across || (range[0] <= s && s <= range[1]);
                    for (t, &hit) in hits.iter().enumerate() {
                        words[n & MASK] = (s as u32, cells[t][4 * k + g] | (t as u32 * SECOND));
                        n += if inside { hit as usize } else { 0 };
                    }
                }
                if n >= BLOCK {
                    let go = on_block(&words[..n & MASK]);
                    n = 0;
                    if !go {
                        return false;
                    }
                }
            }
            true
        },
    );
    if let (Some(words), true) = (&words, n != 0) {
        on_block(&words[..n & MASK]);
    }
}
