//! Opt-in BLASTP word sharing. Two local u16 tables, one bounded OID block.
//! NCBI 598d8ae6 blast_aascan.c:83-124, blast_lookup.h:121-127.
//! Scheduling only. Never materialize the expanded hit stream. The direct
//! variant emits one (subject offset, cell) for each occupied cell per table.
//! The buffer variant stores exactly one key per start for both readers.
//! The worker is synchronous from selection through the fused scan. No borrowed
//! pointer is saved in TLS. A guard restores the previous selector on unwind.
use super::*;
use crate::algorithm::tblastx::lookup::BackboneCell16;
use std::cell::{Cell, RefCell};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::OnceLock;

pub(crate) type Lookup = BlastAaLookupTable<BackboneCell16>;
const LIMIT: usize = 256 * 1024;
#[derive(Default)]
struct Panel {
    keys: Vec<u16>,
    lists: [Vec<u64>; 2],
    ends: Vec<[usize; 2]>,
    direct: bool,
}

thread_local! {
    static LOCAL: RefCell<Panel> = RefCell::new(Panel::default());
    static ACTIVE: Cell<Option<(usize,usize)>> = const { Cell::new(None) };
}

pub(crate) fn dense() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var("LOSAT_SEED_MODE").as_deref() == Ok("dense"))
}
pub(crate) fn stats() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("LOSAT_TILE_STATS").is_some())
}

pub(crate) fn trace() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("LOSAT_SEED_TRACE").is_some())
}

thread_local! {static TAG: Cell<(usize,usize)> = const { Cell::new((0,usize::MAX)) };}
pub(crate) fn tag(table: usize, i: usize) {
    TAG.set((table, i));
}
pub(super) fn trace_subject() -> bool {
    TAG.get().1 == 0
}
pub(super) fn trace_table() -> usize {
    TAG.get().0
}
static WORDS: AtomicU64 = AtomicU64::new(0);
static PROBES: AtomicU64 = AtomicU64::new(0);
static RESIDUES: AtomicU64 = AtomicU64::new(0);
static SUBJECTS: AtomicU64 = AtomicU64::new(0);
static USED: AtomicU64 = AtomicU64::new(0);
static PEAK: AtomicU64 = AtomicU64::new(0);
static REDO: AtomicU64 = AtomicU64::new(0);
static REDO_AA: AtomicU64 = AtomicU64::new(0);
static SHOW: AtomicU64 = AtomicU64::new(0);
static SHOW_AA: AtomicU64 = AtomicU64::new(0);
static REJECT: AtomicU64 = AtomicU64::new(0);
static INIT: AtomicU64 = AtomicU64::new(0);
static CELLS: AtomicU64 = AtomicU64::new(0);
static HITS: AtomicU64 = AtomicU64::new(0);
static TWO: AtomicU64 = AtomicU64::new(0);
pub(crate) struct Report;
impl Drop for Report {
    fn drop(&mut self) {
        if stats() {
            let n = TWO.swap(0, Relaxed);
            let bad = REJECT.swap(0, Relaxed);
            eprintln!("[COUNT] subjects={} aa={} keys={} probes={} shared_scans={} cells={} hits={} candidates={} context_reject={} extensions={} init_hsps={} redo={} redo_aa={} shown={} shown_aa={} worker_buffer_bytes={} simd={}",
            SUBJECTS.swap(0,Relaxed), RESIDUES.swap(0,Relaxed), WORDS.swap(0,Relaxed),
            PROBES.swap(0,Relaxed), USED.swap(0,Relaxed), CELLS.swap(0,Relaxed), HITS.swap(0,Relaxed),n,bad,n.saturating_sub(bad),
            INIT.swap(0,Relaxed),REDO.swap(0,Relaxed),REDO_AA.swap(0,Relaxed),SHOW.swap(0,Relaxed),SHOW_AA.swap(0,Relaxed),PEAK.swap(0,Relaxed),x_diag_mode().name());
        }
    }
}
pub(super) fn count(c: u64, h: u64, n: u64) {
    CELLS.fetch_add(c, Relaxed);
    HITS.fetch_add(h, Relaxed);
    TWO.fetch_add(n, Relaxed);
}
pub(crate) fn rejected() {
    REJECT.fetch_add(1, Relaxed);
}
pub(crate) fn initial(n: usize) {
    INIT.fetch_add(n as u64, Relaxed);
}
pub(crate) fn reread(n: usize, shown: bool) {
    if stats() {
        if shown {
            SHOW.fetch_add(1, Relaxed);
            SHOW_AA.fetch_add(n as u64, Relaxed);
        } else {
            REDO.fetch_add(1, Relaxed);
            REDO_AA.fetch_add(n as u64, Relaxed);
        }
    }
}

pub(crate) fn supported(t: &Lookup) -> bool {
    t.word_length == 3
        && t.mask == 32767
        && t.charsize == 5
        && t.pv.len() >= 1024
        && (0..=i32::from(u16::MAX)).contains(&t.query_length)
}

#[inline(always)]
fn present(pv: &[u32], k: usize) -> bool {
    (pv[k >> 5] >> (k & 31)) & 1 != 0
}

#[inline(always)]
fn words(s: &[u8], mut emit: impl FnMut(usize, u16)) {
    let mut key = 0usize;
    for (i, &b) in s.iter().enumerate() {
        key = ((key << 5) | usize::from(b)) & 32767;
        if i >= 2 {
            emit(i - 2, key as u16);
        }
    }
}

// Longer blocks (e.g. an individual giant protein), and short subjects
// requiring the reference's sentinel padding, keep the ordinary scan.
pub(crate) fn prepare<'a>(
    a: &Lookup,
    b: &Lookup,
    direct: bool,
    n: usize,
    subject: impl Fn(usize) -> &'a [u8],
) -> bool {
    if n > LIMIT / 3 || !supported(a) || !supported(b) {
        return false;
    }
    let mut total = 0usize;
    for i in 0..n {
        let len = subject(i).len();
        if len < 3 || len > LIMIT - total {
            return false;
        }
        total += len;
    }
    LOCAL.with_borrow_mut(|p| {
        p.keys.clear();
        p.lists[0].clear();
        p.lists[1].clear();
        p.ends.clear();
        p.direct = direct;
        p.ends.push([0, 0]);
        let starts = total - 2 * n;
        if direct {
            for list in &mut p.lists {
                list.reserve_exact(starts);
            }
        } else {
            p.keys.reserve_exact(starts);
        }
        for i in 0..n {
            if direct {
                words(subject(i), |s, key| {
                    let at = ((s as u64) << 32) | u64::from(key);
                    if present(&a.pv, usize::from(key)) {
                        p.lists[0].push(at);
                    }
                    if present(&b.pv, usize::from(key)) {
                        p.lists[1].push(at);
                    }
                });
                p.ends.push([p.lists[0].len(), p.lists[1].len()]);
            } else {
                words(subject(i), |_, key| p.keys.push(key));
                p.ends.push([p.keys.len(); 2]);
            }
        }
        if stats() {
            WORDS.fetch_add(starts as u64, Relaxed);
            SUBJECTS.fetch_add(n as u64, Relaxed);
            RESIDUES.fetch_add(total as u64, Relaxed);
            PEAK.fetch_max(
                (p.keys.capacity() * 2
                    + p.lists.iter().map(|v| v.capacity() * 8).sum::<usize>()
                    + p.ends.capacity() * std::mem::size_of::<[usize; 2]>()) as u64,
                Relaxed,
            );
        }
    });
    true
}
pub(crate) struct Guard(Option<(usize, usize)>);
impl Drop for Guard {
    fn drop(&mut self) {
        ACTIVE.set(self.0);
    }
}
pub(crate) fn select(table: usize, i: usize) -> Guard {
    Guard(ACTIVE.replace(Some((table, i))))
}

#[inline(always)]
pub(super) fn selected() -> Option<(usize, usize)> {
    ACTIVE.get()
}

#[inline(always)]
pub(super) fn feed<K: XCell, C: FnMut(i32, &[K::Hit])>(
    lookup: &BlastAaLookupTable<K>,
    pair: (usize, usize),
    mut cell: C,
) {
    let (table, i) = pair;
    LOCAL.with_borrow(|p| {
        let range = p.ends[i][table]..p.ends[i + 1][table];
        let log_cells = trace() && trace_subject();
        let mut send = |s: i32, key: usize| {
            let hits = lookup.backbone[key].hits(&lookup.overflow);
            if log_cells {
                eprintln!(
                    "[WORD] table={table} s={s} key={key} hits={:?}",
                    hits.iter().map(|h| h.q()).collect::<Vec<_>>()
                );
            }
            cell(s, hits);
        };
        if p.direct {
            for &at in &p.lists[table][range] {
                send((at >> 32) as i32, (at as u32) as usize);
            }
        } else if !dense() {
            for (s, &key) in p.keys[range].iter().enumerate() {
                if present(&lookup.pv, usize::from(key)) {
                    send(s as i32, usize::from(key));
                }
            }
        } else {
            for (s, &key) in p.keys[range].iter().enumerate() {
                // x_layout_pass sets the presence bit iff the cell is nonempty.
                // Use the count already adjacent to the hit list instead of a
                // second dependent load. Codes outside the backbone stay absent.
                let k = usize::from(key);
                if lookup.backbone.get(k).is_some_and(|c| c.count() != 0) {
                    send(s as i32, k);
                }
            }
        }
    })
}
pub(super) fn scanned(len: usize, width: usize, paired: bool) {
    let n = len.saturating_sub(width) + 1;
    PROBES.fetch_add(n as u64, Relaxed);
    if paired {
        USED.fetch_add(1, Relaxed);
    } else {
        WORDS.fetch_add(n as u64, Relaxed);
        SUBJECTS.fetch_add(1, Relaxed);
        RESIDUES.fetch_add(len as u64, Relaxed);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn panel_keys_match_three_byte_index() {
        for len in [0, 1, 2, 3, 4, 41, 256, 257, 65536, 262144] {
            let raw: Vec<_> = (0..len).map(|i| ((i * 37 + i / 17) % 32) as u8).collect();
            let mut count = 0;
            words(&raw, |i, k| {
                let expected = (u16::from(raw[i]) << 10)
                    | (u16::from(raw[i + 1]) << 5)
                    | u16::from(raw[i + 2]);
                assert_eq!((i, k), (count, expected));
                count += 1;
            });
            assert_eq!(count, raw.len().saturating_sub(2));
        }
    }
}
