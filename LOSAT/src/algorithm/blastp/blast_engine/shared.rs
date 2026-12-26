/// DB-weighted selector input, never a filter. Read at most 64 stratified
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
        // A varying position within each stratum avoids sampling the
        // identical few sequences in every copy of a replicated DB.
        let lo = i * n / samples;
        let span = (i + 1) * n / samples - lo;
        let oid = (lo + (((i * 2654435761 & 0xffff_ffff) * span) >> 32)) as u32;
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
    tiles: Vec<Row>,
    shift: usize,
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
    shift: usize,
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
    let groups = (n + shift).div_ceil(32);
    let mut tiles: Vec<Row> = Vec::new();
    let mut map = vec![usize::MAX; len];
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
            let idx = idx + shift;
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
        // Consecutive rows in a strictly increasing run of query offsets
        // can be transposed into position masks without storing an inverse
        // permutation: the inverse is just lane order then position order.
        let end = rows.len();
        let mut read = begin;
        let mut write = begin;
        while read < end {
            let mut next = read + 1;
            while next < end {
                let (a, b) = (rows[next - 1], rows[next]);
                let hi = 31 - a.lanes.leading_zeros();
                let lo = b.lanes.trailing_zeros();
                if a.group != b.group || lo < hi || (lo == hi && b.position <= a.position) {
                    break;
                }
                next += 1;
            }
            let from = tiles.len();
            let group = rows[read].group;
            if next - read >= 3 {
                for &r in &rows[read..next] {
                    let slot = &mut map[r.position as usize];
                    if *slot == usize::MAX {
                        *slot = tiles.len();
                        tiles.push(r)
                    } else {
                        tiles[*slot].lanes |= r.lanes
                    }
                }
                for r in &tiles[from..] {
                    map[r.position as usize] = usize::MAX
                }
            }
            let distinct = tiles.len() - from;
            let width =
                32.min(n + shift - group as usize * 32) - if group == 0 { shift } else { 0 };
            if distinct > 0 && distinct < next - read {
                tiles[from..].sort_unstable_by_key(|r| r.position);
                for r in &tiles[from..] {
                    partial += wt * u64::from(r.lanes.count_ones() as usize != width);
                }
                compact += wt * distinct as u64;
                rows[write] = Row {
                    group: group | 0x8000,
                    position: distinct as u16,
                    lanes: from as u32,
                };
                write += 1;
            } else {
                tiles.truncate(from);
                for i in read..next {
                    partial += wt * u64::from(rows[i].lanes.count_ones() as usize != width);
                    rows[write] = rows[i];
                    write += 1;
                }
                compact += wt * (next - read) as u64;
            }
            read = next;
        }
        rows.truncate(write);
    }
    start.push(rows.len() as u32);
    let bytes = 8 * (rows.capacity() + tiles.capacity())
        + 4 * start.len()
        + groups * ring * (std::mem::size_of::<Cell>() + 16);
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
        tiles,
        shift,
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
        // Restore a cut through a cluster at a pre-existing batch boundary.
        // The phase changes packing only, never the order of input records.
        let shift = if ctx.len() > 32 {
            let jump = (1..32).find(|&i| {
                (1..=len)
                    .step_by(7)
                    .filter(|&j| ctx[i - 1].aa_seq[j] != ctx[i].aa_seq[j])
                    .count()
                    * 2
                    > len.div_ceil(7)
            });
            match jump {
                Some(j) if j > 1 => 32 - j,
                _ => 0,
            }
        } else {
            0
        };
        let freq = if auto {
            // Cheap diversity gate. No full second table on unrelated inputs.
            if ctx.len() < 32
                || ctx[..32 - shift]
                    .chunks(32)
                    .chain(ctx[32 - shift..].chunks(32))
                    .any(|g| {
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
            BlastpRuntimeLookup::Aa(k) => {
                build(k, len, ctx.len(), shift, freq.as_deref(), plan.probe)
            }
            BlastpRuntimeLookup::Aa16(k) => {
                build(k, len, ctx.len(), shift, freq.as_deref(), plan.probe)
            }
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
                let mut apply = |r: &Row| {
                    Self::apply::<PROFILE, _>(
                        k,
                        &mut ws.hot,
                        &mut ws.cold,
                        s,
                        offset,
                        r,
                        &mut call,
                        &mut splits,
                    )
                };
                if r.group & 0x8000 == 0 {
                    if PROFILE {
                        visits += r.lanes.count_ones() as u64;
                        rows += 1;
                    }
                    apply(r);
                } else {
                    let a = r.lanes as usize;
                    let tile = &k.tiles[a..a + r.position as usize];
                    // Fully fresh diagonals need no callback. Resolve them
                    // at once and restore the original order on the rest.
                    ws.queued.clear();
                    let mut union = 0u32;
                    for item in tile {
                        let key = item.position as i32 - s;
                        let h = &mut ws.hot
                            [item.group as usize * k.ring + (key as usize & (k.ring - 1))];
                        if PROFILE {
                            visits += item.lanes.count_ones() as u64;
                            rows += 1;
                            if h.tag == key && h.lanes == 0 {
                                splits += 1
                            }
                        }
                        if h.tag != key || (h.lanes != 0 && s + offset - h.entry.last_hit() >= 40) {
                            h.tag = key;
                            h.lanes = item.lanes;
                            h.entry = DiagStruct::default();
                            h.entry.set_last_hit(s + offset);
                        } else {
                            ws.queued.push(*item);
                            union |= item.lanes;
                        }
                    }
                    if ws.queued.len() == 1 {
                        Self::apply::<false, _>(
                            k,
                            &mut ws.hot,
                            &mut ws.cold,
                            s,
                            offset,
                            &ws.queued[0],
                            &mut call,
                            &mut splits,
                        );
                    } else {
                        while union != 0 {
                            let bit = union & union.wrapping_neg();
                            union &= union - 1;
                            for item in &ws.queued {
                                if item.lanes & bit != 0 {
                                    Self::apply::<false, _>(
                                        k,
                                        &mut ws.hot,
                                        &mut ws.cold,
                                        s,
                                        offset,
                                        &Row {
                                            lanes: bit,
                                            ..*item
                                        },
                                        &mut call,
                                        &mut splits,
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
        if PROFILE {
            self.visits.fetch_add(visits, Relaxed);
            self.rows.fetch_add(rows, Relaxed);
            self.splits.fetch_add(splits, Relaxed);
        }
    }
    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    fn apply<const PROFILE: bool, F>(
        k: &Shared,
        hot: &mut [Hot],
        cold: &mut Vec<Cell>,
        s: i32,
        offset: i32,
        r: &Row,
        call: &mut F,
        splits: &mut u64,
    ) where
        F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
    {
        let u = r.position as i32;
        let key = u - s;
        let index = r.group as usize * k.ring + (key as usize & (k.ring - 1));
        let h = &mut hot[index];
        if PROFILE && r.lanes != 0 && h.tag == key && h.lanes == 0 {
            *splits += 1;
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
            return;
        }
        if h.lanes != 0 {
            // The next hit after expiry starts afresh, including lanes
            // absent from this run. All previous offsets are then dead.
            if (h.entry.flag() == 0 && s + offset - h.entry.last_hit() >= 40)
                || (h.entry.flag() != 0 && s + offset >= h.entry.last_hit())
            {
                h.lanes = r.lanes;
                h.entry = here;
                return;
            }
            if h.lanes == r.lanes {
                let prior = h.entry;
                let Some((last, d)) = x_test_hit(&mut h.entry, s, offset, 40, 3) else {
                    return;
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
                        (base + lane as usize * k.stride - k.shift * k.stride) as i32,
                        s,
                        last,
                        d,
                        &mut out,
                    );
                    if done == 0 {
                        h.entry = out
                    } else if h.lanes != 0 && out != h.entry {
                        let first = h.entry;
                        let z = h.cold(cold);
                        z.n = 0;
                        z.add(done, first);
                        z.add(bit, out);
                        h.lanes = 0;
                    } else if h.lanes == 0 {
                        cold[h.slot as usize - 1].add(bit, out);
                    }
                    done |= bit;
                    pending &= pending - 1;
                }
                return;
            }
        }
        let old = (h.lanes, h.entry);
        let z = h.cold(cold);
        if old.0 != 0 {
            z.n = 1;
            z.parts[0] = old;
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
                let q = (32 * r.group as usize + first.trailing_zeros() as usize - k.shift)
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
#[derive(Default)]
pub(super) struct Workspace {
    hot: Vec<Hot>,
    cold: Vec<Cell>,
    queued: Vec<Row>,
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
