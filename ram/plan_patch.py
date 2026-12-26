"""Apply the opt-in cache planner to LOSAT 1a240705 from the repository root."""
from pathlib import Path
p = Path("LOSAT/src/algorithm/blastp/blast_engine.rs")
s = p.read_text()
def sub(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a)
    s = s.replace(a,b)

sub('    (blocks.len() > 1 || may_split).then_some(blocks)', '''    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-287
    // The cache planner can split an input below the built-in letter threshold.
    let cache_may_split = query_batches.len() > 1 && x_cache_applies(args) && x_cache_requested();
    (blocks.len() > 1 || may_split || cache_may_split).then_some(blocks)''')
sub('''    let blocks = super::x_query_blocks::x_query_blocks(
        &query_batches,
        &lengths,
        super::x_query_blocks::x_bp_qblock()?,
        Some((&batch_words, x_aa_most_words(&counter, &batch_words))),
    )?;''','''    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-287
    let most = x_aa_most_words(&counter, &batch_words);
    let blocks = if x_cache_applies(args) && x_cache_requested() {
        // First validate exactly the same sequence of batches and retain the word bound.
        let standard = super::x_query_blocks::x_query_blocks(
            &query_batches, &lengths, super::x_query_blocks::x_bp_qblock()?,
            Some((&batch_words, most)),
        )?;
        x_cache_plan(&query_batches, &lengths, &batch_words, most, pool.threads().max(1))
            .unwrap_or(standard)
    } else {
        super::x_query_blocks::x_query_blocks(
            &query_batches, &lengths, super::x_query_blocks::x_bp_qblock()?,
            Some((&batch_words, most)),
        )?
    };''')

sub('''    // The kernel takes the subject from its caller: a record of the encoded FASTA set,''','''    if x_cache_log() && x_blocks.is_none() {
        // Actual vector lengths and reserved bytes, even when the planner is off.
        macro_rules! table_bytes {
            ($t:expr, $w:expr) => {{
                let t = $t;
                let cells = t.backbone.len() * 4 * $w;
                let overflow = t.overflow.len() * $w;
                let pv = t.pv.len() * 4;
                let shared = cells + overflow + pv + t.frame_bases.len() * 4 + t.row_max.len() * 4;
                let capacity = t.backbone.capacity() * 4 * $w + t.overflow.capacity() * $w
                    + (t.pv.capacity() + t.frame_bases.capacity() + t.row_max.capacity()) * 4;
                let diag = diag_array_size as usize * std::mem::size_of::<DiagStruct>();
                let pairs = offset_array_size as usize * std::mem::size_of::<OffsetPair>();
                let worker = diag + pairs;
                eprintln!("CACHE_ACTUAL n={} span={} width={} cells={cells} overflow={overflow} pv={pv} shared={shared} capacity={capacity} diag={diag} pairs={pairs} worker={worker} chain={} word={} threshold={} window={} blosum62={} threads={} block={}",
                    t.num_contexts, t.query_length, $w, t.longest_chain, t.word_length, t.threshold, window,
                    args.scoring.matrix == ScoringMatrix::Blosum62, blastp_parallel_pool.threads(), x_block_inputs.is_some());
            }};
        }
        match &lookup {
            BlastpRuntimeLookup::Aa(t) => table_bytes!(t, 4usize),
            BlastpRuntimeLookup::Aa16(t) => table_bytes!(t, 2usize),
            _ => {}
        }
    }
    // The kernel takes the subject from its caller: a record of the encoded FASTA set,''')

s += r"""

// Experimental CLI study only. No NCBI counterpart: scheduling existing whole
// batches only, same table builders, kernels, redo and writers. Not a strict-set
// switch. A missing or invalid budget gives the pre-existing plan.
fn x_cache_log() -> bool {
    static LOG: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *LOG.get_or_init(|| std::env::var("LOSAT_X_BPCACHE_LOG").as_deref() == Ok("1"))
}
// No NCBI counterpart: test configuration only.
fn x_cache_number(name: &str) -> Option<usize> {
    std::env::var(name).ok()?.parse().ok()
}
// No NCBI counterpart: test configuration only.
fn x_cache_requested() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| {
        x_cache_number("LOSAT_X_BPCACHE").is_some_and(|v| (1..=100).contains(&v))
            || std::env::var_os("LOSAT_X_BPCACHE_ENDS").is_some()
    })
}
// No NCBI counterpart: restrict test planning to the profiled kernel.
fn x_cache_applies(args: &ResolvedBlastpArgs) -> bool {
    args.app == BlastpApp::Blastp
        && args.lookup_table_type == BlastpLookupTableType::AaLookupTable
        && args.word_size == 3 && args.window_size == 40
        && args.scoring.matrix == ScoringMatrix::Blosum62 && args.threshold == 11.0
}

// No NCBI counterpart: Linux cache topology for scheduling only.
// Only a single shared L3 domain, not the sum over SMT siblings or sockets.
// An explicit override can describe a partition or a guest with no cache info.
fn x_cache_level(level: usize) -> Option<usize> {
    let name = if level == 3 { "LOSAT_X_BPCACHE_L3" } else { "LOSAT_X_BPCACHE_L2" };
    if let Some(size) = x_cache_number(name) { return (size > 0).then_some(size); }
    let cpu = std::fs::read_to_string("/proc/self/status").ok()
        .and_then(|s| s.lines().find_map(|l| l.strip_prefix("Cpus_allowed_list:"))
            .and_then(|l| l.trim().split([',','-']).next()?.parse::<usize>().ok())).unwrap_or(0);
    let root = format!("/sys/devices/system/cpu/cpu{cpu}/cache");
    for d in std::fs::read_dir(root).ok()?.flatten() {
        let read = |key| std::fs::read_to_string(d.path().join(key)).ok();
        if read("level").and_then(|s| s.trim().parse().ok()) != Some(level) { continue; }
        let size = read("size")?;
        let raw = size.trim();
        let (n, mul) = if let Some(n) = raw.strip_suffix('K') { (n,1024) }
            else if let Some(n) = raw.strip_suffix('M') { (n,1 << 20) }
            else { (raw,1) };
        return n.parse::<usize>().ok()?.checked_mul(mul).filter(|&v| v > 0);
    }
    None
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:346-357
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:109-146
// NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:255-288
// Arithmetic only on accepted calls (bounded Int4 span).
// The unmasked count upper bounds overflow: includes inline hits and masked words.
// Offset pairs use the floor allocation + one mean occupied canonical cell as a
// proxy for the longest chain. This cost model is not a memory limit.
fn x_cache_size(aa: usize, n: usize, words: u64) -> (usize,usize,usize,usize) {
    use crate::algorithm::tblastx::lookup::{compute_backbone_size, compute_mask,
        x_pv_words, LOOKUP_ALPHABET_SIZE};
    let span = aa + n - 1;
    let width = if x_bplk16() && span <= u16::MAX as usize {2usize} else {4usize};
    let entries = compute_backbone_size(3, LOOKUP_ALPHABET_SIZE, 5);
    let pv = x_pv_words(entries, compute_mask(3,5)) * 4;
    let padding = if width == 2 { 6 * 8 + 24 * 2 } else {0};
    let shared = (entries * 4 + words as usize) * width + pv + padding
        + (n + LOOKUP_ALPHABET_SIZE) * 4;
    let diag = (span + 40).next_power_of_two() * std::mem::size_of::<DiagStruct>();
    let worker = diag + (BLASTP_OFFSET_ARRAY_SIZE as usize + (words as usize).div_ceil(8000))
        * std::mem::size_of::<OffsetPair>();
    (width, diag, shared, worker)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-287
// Original batches stay indivisible. No NCBI counterpart for the capacity rule.
fn x_cache_plan(
    batches: &[seq_range::RangedBatch], lengths: &[usize], counts: &[u64],
    most: u64, workers: usize,
) -> Option<Vec<std::ops::Range<usize>>> {
    // Same-boundary control: no topology discovery and no capacity scoring.
    let fixed = std::env::var("LOSAT_X_BPCACHE_ENDS").ok().map(|s|
        s.split(',').map(str::parse::<usize>).collect::<std::result::Result<Vec<_>,_>>()).transpose().ok()?;
    let (budget,l2) = if fixed.is_some() { (0,0) } else {
        let Some(l3) = x_cache_level(3) else {
            if x_cache_log() { eprintln!("CACHE_FALLBACK reason=missing-L3"); }
            return None;
        };
        (l3.checked_mul(x_cache_number("LOSAT_X_BPCACHE")?)? / 100,
            x_cache_level(2).unwrap_or(usize::MAX))
    };
    let predict_ahead = workers > 1 && x_lookup_ahead::x_bp_lkp_ahead();
    let narrow = x_bplk16() && x_cache_number("LOSAT_X_BPCACHE_NARROW") == Some(1);
    let min_aa = x_cache_number("LOSAT_X_BPCACHE_MIN").unwrap_or(0);
    let mut result = Vec::new();
    let mut i = 0;
    while i < batches.len() {
        let start = batches[i].searched.start;
        let mut end = start;
        let mut aa = 0usize;
        let mut words = 0u64;
        let reason = loop {
            if i == batches.len() { break "last"; }
            let batch = &batches[i].searched;
            let next = batch.end;
            let add = lengths[batch.clone()].iter().sum::<usize>();
            let w = words.saturating_add(counts[i]);
            if end > start && w > most {
                if fixed.is_some() { return None; }
                break "word-limit";
            }
            if let Some(list) = &fixed {
                if next > *list.get(result.len())? { return None; }
            } else {
                let size = x_cache_size(aa + add, next - start, w);
                let (_, _, shared, worker) = size;
                // Reserve a second similarly sized table while building ahead.
                let cost = shared.saturating_mul(1 + predict_ahead as usize)
                    .saturating_add(worker.saturating_mul(workers));
                if end > start {
                    if narrow && aa + add + next - start - 1 > 65535 { break "u16"; }
                    if aa >= min_aa && worker > l2 { break "L2"; }
                    if aa >= min_aa && cost > budget { break "L3"; }
                }
            }
            aa += add;
            words = w;
            end = next;
            i += 1;
            if fixed.as_ref().is_some_and(|list| list[result.len()] == next) { break "fixed"; }
        };
        if x_cache_log() {
            let (width, diag, shared, worker) = x_cache_size(aa, end - start, words);
            let ahead = if predict_ahead && i < batches.len() { shared } else { 0 };
            let over = fixed.is_none() && (shared + ahead + worker * workers > budget || worker > l2);
            eprintln!("CACHE_BLOCK start={start} end={end} aa={aa} words={words} width={width} diag={diag} shared={shared} worker={worker} ahead={ahead} budget={budget} reason={reason} over={over} l2={l2} workers={workers}");
        }
        result.push(start..end);
    }
    if fixed.is_some_and(|list| list.len() != result.len()) { return None; }
    Some(result)
}
"""
p.write_text(s)
