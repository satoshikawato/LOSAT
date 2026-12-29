//! EXPERIMENT (LOSAT_X_DCEMITHOIST, prototype of DC-EMIT-CHAINS): the strips scan of a
//! discontiguous table in blocks of words, one pair loop for every form of the table (`Cells`:
//! chains of one or two templates, or CSR). Prototype: the text and the tests are step B.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1406-1418,1428-1444,1456-1469

use super::super::{Cut, Inputs, Resume, Seed, SeedOut, SeedRun, StripJob};
use crate::algorithm::blastn::disc_lookup::{
    choose_disc_scan_subject, disc_word_scan_subject_until,
};
use crate::algorithm::blastn::lookup::x_dc_csr::prefetch;
use crate::algorithm::blastn::lookup::{DiscTemplates, XPvView};

const fn form() -> u8 {
    match option_env!("DCFORM") {
        Some(s) => s.as_bytes()[0] - b'0',
        None => 3,
    }
}
/// 1: block + context per pair; 2: + context left to the fold; 3: + no branch on presence.
const FORM: u8 = form();
pub(super) const DEFER: bool = FORM >= 2;
const BRANCHLESS: bool = FORM >= 3;

const BLOCK: usize = 64;
const MASK: usize = 2 * BLOCK - 1;
/// The second template's mark in a word's cell (cells are below 4^12).
const SECOND: u32 = 1 << 31;

/// The cells of a table: where a cell's pairs start (`Head`) and the walk over them.
pub(super) trait Cells: Copy {
    type Head: Copy + Default;
    fn ahead(self, cell: u32);
    fn head(self, cell: u32) -> (Self::Head, bool);
    fn ahead_pairs(self, h: Self::Head);
    /// The pairs from `h` on, while `f` (the place and its query offset) says so.
    fn each(self, h: Self::Head, f: impl FnMut(Self::Head, u32) -> bool);
    fn resume(self, cell: u32, h: Self::Head, skip: u32, node: u32) -> Self::Head;
    fn stop(self, cell: u32, h: Self::Head, s: usize) -> Resume;
}

#[derive(Clone, Copy)]
pub(super) struct ChainCells<'a, const TWO: bool> {
    pub(super) heads: [&'a [u32]; 2],
    pub(super) next: [&'a [u32]; 2],
}

impl<const TWO: bool> ChainCells<'_, TWO> {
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
    // (the element of the chain; the second template's mark on it)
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

#[derive(Clone, Copy)]
pub(super) struct CsrCells<'a> {
    pub(super) offsets: &'a [u32],
    pub(super) qs: &'a [u32],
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

/// One block of words (those whose presence bit is set, in the scan's order) through the three
/// stages: cells, heads, pairs. Returns whether the scan goes on (`PIECE`).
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
        // (the word a piece starts at is the first with pairs)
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

#[inline(always)]
fn pair(x: &Inputs<'_>, q_off_1: u32, s: u32, s_range: u32, push: &mut impl FnMut(Seed)) {
    let q = q_off_1.wrapping_sub(1);
    let word = x.two_stage.lut_word_length();
    let context = if DEFER {
        debug_assert!({
            let ctx = &x.query_contexts[x.query_context_index.context_for_offset(q as usize)];
            q as usize + word <= ctx.query_offset as usize + ctx.len
        });
        0
    } else {
        let context = x.query_context_index.context_for_offset(q as usize);
        let ctx = &x.query_contexts[context];
        if q as usize + word > ctx.query_offset as usize + ctx.len {
            return;
        }
        context as u32
    };
    push(Seed {
        context,
        q,
        s,
        s_range,
    });
}

/// `scan_strip_disc_from` in blocks.
#[inline(never)]
pub(super) fn scan<C: Cells, O: SeedOut, const PIECE: bool>(
    x: &Inputs<'_>,
    disc: &DiscTemplates,
    cells: C,
    job: &StripJob,
    from: Resume,
    out: &mut O,
) -> Option<Resume> {
    let pv = x.two_stage.x_pv_view();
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
    let mut heads = [(0u32, 0u32, C::Head::default()); MASK + 1];
    words_in_blocks(x, disc, pv, [from.s as i32, end], &mut |words| {
        block::<C, O, PIECE>(x, cells, words, &mut heads, s_range, &cut, out)
    });
    cut.stop.get()
}

/// The words whose presence bit is set, in the scan's order, in blocks to `on_block`, until it says
/// stop. One instance for every table and list (`on_block` is called once per `BLOCK` words).
#[inline(never)]
fn words_in_blocks(
    x: &Inputs<'_>,
    disc: &DiscTemplates,
    pv: XPvView<'_>,
    range: [i32; 2],
    on_block: &mut dyn FnMut(&[(u32, u32)]) -> bool,
) {
    let mut words = [(0u32, 0u32); MASK + 1];
    let mut n = 0usize;
    let mut go = true;
    disc_word_scan_subject_until(
        choose_disc_scan_subject(disc.template_type, disc.two_templates),
        x.search_seq_packed,
        disc.template_type,
        disc.second_template_type,
        disc.template_length as i32,
        range,
        &mut |s_off, index, index2| {
            let hit = pv.has_hits(u64::from(index));
            if BRANCHLESS {
                words[n & MASK] = (s_off as u32, index);
                n += usize::from(hit);
                if let Some(index2) = index2 {
                    words[n & MASK] = (s_off as u32, index2 | SECOND);
                    n += usize::from(pv.has_hits(u64::from(index2)));
                }
            } else {
                if hit {
                    words[n & MASK] = (s_off as u32, index);
                    n += 1;
                }
                if let Some(index2) = index2 {
                    if pv.has_hits(u64::from(index2)) {
                        words[n & MASK] = (s_off as u32, index2 | SECOND);
                        n += 1;
                    }
                }
            }
            if n < BLOCK {
                return true;
            }
            go = on_block(&words[..n & MASK]);
            n = 0;
            go
        },
    );
    if go && n != 0 {
        on_block(&words[..n & MASK]);
    }
}
