/// DB-weighted selector input, never a filter. Read at most 64 evenly spaced
/// protein prefixes, up to 258 residues each (16,384 three-letter words).
/// Skip half the ordinals even on a tiny DB. A failed probe defers to the
/// ordinary search, which reports read errors through its own paths.
pub(super) fn frequencies(database: Option<&super::database::BlastpDatabase>) -> Option<Vec<u32>> {
    let db = database?.seqdb();
    let n = u64::from(db.num_seqs());
    let samples = (n / 2).min(64);
    if samples == 0 {
        return None;
    }
    let mut counts = vec![0u32; 1 << 15];
    let mut any = false;
    for i in 0..samples {
        let oid = ((2 * i + 1) * n / (2 * samples)) as u32;
        let (seq, _) = db.x_read_protein_head(oid, 258, (0, 0)).ok()?;
        for w in seq[1..seq.len() - 1].windows(3) {
            if w[0] >= 28 || w[1] >= 28 || w[2] >= 28 {
                return None;
            }
            let word = ((w[0] as usize) << 10) | ((w[1] as usize) << 5) | w[2] as usize;
            counts[word] += 1;
            any = true;
        }
    }
    any.then_some(counts)
}

use super::{BlastpRuntimeLookup, QueryContext, ResolvedBlastpArgs, ScoringMatrix};
use crate::algorithm::blastp::args::BlastpSegSpec;
use crate::algorithm::common::diag_entry::{x_test_hit, DiagStruct};
use crate::algorithm::tblastx::lookup::{BlastAaLookupTable, XCell, XHit};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::time::Instant;

// A run of increasing lanes, in ORIGINAL cell order. Do not sort by query:
// a word's hits need not be monotonic across source words.
#[derive(Default, Clone, Copy)]
struct Row {
    group: u16,
    position: u16,
    lanes: u32,
}
struct Shared {
    start: Vec<u32>,
    rows: Vec<Row>,
    stride: usize,
    groups: usize,
    ring: usize,
}
#[derive(Default)]
pub(super) struct Plan {
    table: Option<Shared>,
    pub(super) probe: bool,
    pub(super) trace: bool,
    shared: AtomicU64,
    fallback: AtomicU64,
    residues: AtomicU64,
    rows: AtomicU64,
    visits: AtomicU64,
    splits: AtomicU64,
    extend: AtomicU64,
    extend_ns: AtomicU64,
    scan_ns: AtomicU64,
}
impl Drop for Plan {
    fn drop(&mut self) {
        if self.probe {
            eprintln!("STAT shared={} fallback={} residues={} rows={} visits={} splits={} extend={} extend_ns={} scan_ns={}",
                self.shared.load(Relaxed),self.fallback.load(Relaxed),self.residues.load(Relaxed),
                self.rows.load(Relaxed),self.visits.load(Relaxed),self.splits.load(Relaxed),
                self.extend.load(Relaxed),self.extend_ns.load(Relaxed),self.scan_ns.load(Relaxed));
        }
    }
}

fn build<K: XCell>(
    lookup: &BlastAaLookupTable<K>,
    len: usize,
    n: usize,
    freq: Option<&[u32]>,
    probe: bool,
) -> Option<Shared> {
    if lookup.charsize != 5
        || lookup.word_length != 3
        || lookup.mask != 32767
        || lookup.backbone.is_empty()
    {
        return None;
    }
    let stride = len + 1;
    let groups = n.div_ceil(32);
    let ring = len.next_power_of_two();
    let mut start = Vec::with_capacity(32769);
    let mut rows: Vec<Row> = Vec::new();
    let (mut flat, mut compact, mut partial) = (0u64, 0u64, 0u64);
    for w in 0..32768 {
        let begin = rows.len();
        start.push(begin as u32);
        if lookup.pv[w >> 5] & (1 << (w & 31)) == 0 {
            continue;
        }
        let hits = lookup.backbone[w].hits(&lookup.overflow);
        for hit in hits {
            let q = hit.q() as usize;
            let (idx, pos) = (q / stride, q % stride);
            if idx >= n || pos + 3 > len {
                return None;
            }
            let group = (idx / 32) as u16;
            let bit = 1u32 << (idx % 32);
            if rows.len() > begin {
                let row = rows.last_mut().unwrap();
                if row.group == group && row.position as usize == pos && row.lanes < bit {
                    row.lanes |= bit;
                    continue;
                }
            }
            rows.push(Row {
                group,
                position: pos as u16,
                lanes: bit,
            });
        }
        let wt = freq.map_or(1, |f| f[w] as u64);
        flat += wt * hits.len() as u64;
        compact += wt * (rows.len() - begin) as u64;
        for r in &rows[begin..] {
            let lanes = 32.min(n - r.group as usize * 32);
            if r.lanes.count_ones() as usize != lanes {
                partial += wt
            }
        }
    }
    start.push(rows.len() as u32);
    let bytes =
        8 * rows.len() + 4 * start.len() + groups * ring * (std::mem::size_of::<Cell>() + 16);
    if probe {
        eprintln!("STAT est_flat={flat} est_rows={compact} est_partial={partial} work_bytes={bytes} groups={groups}");
    }
    if freq.is_some()
        && (compact == 0 || flat < 12 * compact || partial * 10 > 9 * compact || bytes > 8388608)
    {
        return None;
    }
    Some(Shared {
        start,
        rows,
        stride,
        groups,
        ring,
    })
}
impl Plan {
    pub(super) fn new(
        args: &ResolvedBlastpArgs,
        ctx: &[QueryContext],
        lookup: &BlastpRuntimeLookup,
        db: Option<&super::database::BlastpDatabase>,
        eligible: bool,
    ) -> Self {
        let probe = std::env::var("LOSAT_PROBE").unwrap_or_default();
        let mut plan = Self::default();
        plan.probe = !probe.is_empty();
        plan.trace = probe == "trace";
        let mode = std::env::var("LOSAT_SHARE").unwrap_or_default();
        let auto = mode == "auto";
        if plan.probe {
            eprintln!("STAT blocks=1 queries={}", ctx.len())
        }
        if !(auto || mode == "force")
            || !eligible
            || ctx.is_empty()
            || args.task != "blastp"
            || args.word_size != 3
            || args.threshold != 11.0
            || args.window_size != 40
            || args.scoring.matrix != ScoringMatrix::Blosum62
            || args.db_mask.is_some()
            || args.lcase_masking
            || !matches!(args.seg, BlastpSegSpec::No)
            || args.psi_search.is_some()
            || args.rps_search.is_some()
        {
            return plan;
        }
        let t = Instant::now();
        let len = ctx[0].aa_len;
        if !(3..=4096).contains(&len)
            || ctx.len() * (len + 1) > 200000
            || ctx.iter().enumerate().any(|(i, c)| {
                c.frame_base as usize != i * (len + 1)
                    || c.aa_len != len
                    || c.aa_seq[1..=len]
                        .iter()
                        .any(|&b| !matches!(b, 1 | 3..=20 | 22))
            })
        {
            return plan;
        }
        let freq = if auto {
            // Cheap diversity gate. No full second table on unrelated inputs.
            if ctx.len() < 16
                || ctx.chunks(32).any(|g| {
                    let mut bad = 0;
                    for c in g {
                        for j in (1..=len).step_by(7) {
                            bad += usize::from(c.aa_seq[j] != g[0].aa_seq[j]);
                        }
                    }
                    bad * 12 > g.len() * len.div_ceil(7)
                })
            {
                return plan;
            }
            let Some(f) = frequencies(db) else {
                return plan;
            };
            if plan.probe {
                eprintln!("STAT sample_words={}", f.iter().sum::<u32>());
            }
            Some(f)
        } else {
            None
        };
        plan.table = match lookup {
            BlastpRuntimeLookup::Aa(k) => build(k, len, ctx.len(), freq.as_deref(), plan.probe),
            BlastpRuntimeLookup::Aa16(k) => build(k, len, ctx.len(), freq.as_deref(), plan.probe),
            _ => None,
        };
        if plan.probe {
            eprintln!(
                "STAT lookup_ns={} chosen_queries={}",
                t.elapsed().as_nanos(),
                if plan.active() { ctx.len() } else { 0 }
            )
        }
        plan
    }
    pub(super) fn active(&self) -> bool {
        self.table.is_some()
    }
    pub(super) fn record(&self, len: usize, t: Option<Instant>, active: bool) {
        if let Some(t) = t {
            self.scan_ns
                .fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
            self.residues.fetch_add(len as u64, Relaxed);
            (if active { &self.shared } else { &self.fallback }).fetch_add(1, Relaxed);
        }
    }
    pub(super) fn timed<'a, F>(
        &'a self,
        mut call: F,
    ) -> impl FnMut(i32, i32, i32, i32, &mut DiagStruct) + 'a
    where
        F: FnMut(i32, i32, i32, i32, &mut DiagStruct) + 'a,
    {
        move |q, s, h, d, entry| {
            let t = Instant::now();
            call(q, s, h, d, entry);
            self.extend_ns
                .fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
            self.extend.fetch_add(1, Relaxed);
        }
    }
    #[inline(never)]
    pub(super) fn scan<F>(&self, seq: &[u8], offset: i32, ws: &mut Workspace, call: F)
    where
        F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
    {
        if self.probe {
            self.run::<true, _>(seq, offset, ws, self.timed(call))
        } else {
            self.run::<false, _>(seq, offset, ws, call)
        }
    }
    fn run<const PROFILE: bool, F>(&self, seq: &[u8], offset: i32, ws: &mut Workspace, mut call: F)
    where
        F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
    {
        let k = self.table.as_ref().unwrap();
        let size = k.groups * k.ring;
        ws.hot.resize(size, Hot::default());
        for h in &mut ws.hot {
            h.tag = i32::MAX;
        }
        let (mut visits, mut rows, mut splits) = (0, 0, 0);
        for (s, word) in seq.windows(3).enumerate() {
            let w = ((word[0] as usize) << 10) | ((word[1] as usize) << 5) | word[2] as usize;
            let s = s as i32;
            for r in &k.rows[k.start[w] as usize..k.start[w + 1] as usize] {
                let u = r.position as i32;
                let key = u - s;
                let index = r.group as usize * k.ring + (key as usize & (k.ring - 1));
                let h = &mut ws.hot[index];
                if PROFILE {
                    visits += r.lanes.count_ones() as u64;
                    rows += 1;
                }
                // A diagonal can never return after the position wraps in its own query.
                // A query's first word starts fresh even across a concatenation sentinel.
                // See x_query_blocks.rs for the cross-context argument.
                let mut here = DiagStruct::default();
                here.set_last_hit(s + offset);
                if h.tag != key {
                    h.tag = key;
                    h.lanes = r.lanes;
                    h.entry = here;
                    continue;
                }
                if h.lanes != 0 {
                    // The next hit after expiry starts afresh, including lanes
                    // absent from this run. All previous offsets are then dead.
                    if (h.entry.flag() == 0 && s + offset - h.entry.last_hit() >= 40)
                        || (h.entry.flag() != 0 && s + offset >= h.entry.last_hit())
                    {
                        h.lanes = r.lanes;
                        h.entry = here;
                        continue;
                    }
                    if h.lanes == r.lanes {
                        let prior = h.entry;
                        let Some((last, d)) = x_test_hit(&mut h.entry, s, offset, 40, 3) else {
                            continue;
                        };
                        let mut pending = r.lanes;
                        let base = r.group as usize * 32 * k.stride + u as usize;
                        let mut done = 0;
                        // The two-hit test is common to all lanes; extensions are not.
                        while pending != 0 {
                            let lane = pending.trailing_zeros();
                            let bit = 1 << lane;
                            let mut out = prior;
                            call(
                                (base + lane as usize * k.stride) as i32,
                                s,
                                last,
                                d,
                                &mut out,
                            );
                            if done == 0 {
                                h.entry = out
                            } else if h.lanes != 0 && out != h.entry {
                                let first = h.entry;
                                let z = h.cold(&mut ws.cold);
                                z.n = 0;
                                z.add(done, first);
                                z.add(bit, out);
                                h.lanes = 0;
                            } else if h.lanes == 0 {
                                ws.cold[h.slot as usize - 1].add(bit, out);
                            }
                            done |= bit;
                            pending &= pending - 1;
                        }
                        continue;
                    }
                }
                let old = (h.lanes, h.entry);
                let z = h.cold(&mut ws.cold);
                if old.0 != 0 {
                    z.n = 1;
                    z.parts[0] = old;
                } else if PROFILE {
                    splits += 1
                }
                let mut todo = r.lanes;
                while todo != 0 {
                    let first = todo & todo.wrapping_neg();
                    let mut i = 0;
                    while i < z.n && z.parts[i].0 & first == 0 {
                        i += 1
                    }
                    let (lanes, mut entry) = if i == z.n {
                        let mut fresh = todo;
                        for p in &z.parts[..z.n] {
                            fresh &= !p.0
                        }
                        (fresh, DiagStruct::default())
                    } else {
                        (todo & z.parts[i].0, z.parts[i].1)
                    };
                    let next = x_test_hit(&mut entry, s, offset, 40, 3);
                    // Extension can change a lane's flag and last position independently.
                    // Defer no lane past a later run in the original cell.
                    let used = if let Some((last, d)) = next {
                        let q = (32 * r.group as usize + first.trailing_zeros() as usize)
                            * k.stride
                            + u as usize;
                        call(q as i32, s, last, d, &mut entry);
                        first
                    } else {
                        lanes
                    };
                    todo &= !used;
                    if i < z.n {
                        z.parts[i].0 &= !used;
                        if z.parts[i].0 == 0 {
                            z.n -= 1;
                            z.parts[i] = z.parts[z.n];
                        }
                    }
                    z.add(used, entry);
                }
                if z.n == 1 {
                    (h.lanes, h.entry) = z.parts[0];
                } else {
                    h.lanes = 0;
                }
            }
        }
        if PROFILE {
            self.visits.fetch_add(visits, Relaxed);
            self.rows.fetch_add(rows, Relaxed);
            self.splits.fetch_add(splits, Relaxed);
        }
    }
}
#[derive(Default)]
pub(super) struct Workspace {
    hot: Vec<Hot>,
    cold: Vec<Cell>,
}
// Common case: 16 bytes per diagonal and no scan of the partition list.
// slot is one-based, retained across subjects. A zero lane mask on a
// live diagonal denotes a split set, at least two disjoint nonempty parts.
#[derive(Clone, Copy, Default)]
struct Hot {
    tag: i32,
    lanes: u32,
    entry: DiagStruct,
    slot: u32,
}
impl Hot {
    #[inline(always)]
    fn cold<'a>(&mut self, pool: &'a mut Vec<Cell>) -> &'a mut Cell {
        if self.slot == 0 {
            pool.push(Cell::default());
            self.slot = pool.len() as u32;
        }
        &mut pool[self.slot as usize - 1]
    }
}
#[derive(Default)]
struct Cell {
    n: usize,
    parts: [(u32, DiagStruct); 32],
}
impl Cell {
    #[inline(always)]
    fn add(&mut self, lanes: u32, entry: DiagStruct) {
        for part in &mut self.parts[..self.n] {
            if part.1 == entry {
                part.0 |= lanes;
                return;
            }
        }
        self.parts[self.n] = (lanes, entry);
        self.n += 1;
    }
}
