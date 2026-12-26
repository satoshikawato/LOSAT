"""Apply to the pinned A or the resolved C in disposable trees only."""
from pathlib import Path
import sys
base = Path(sys.argv[1]) if len(sys.argv)>1 else Path("LOSAT/src/algorithm/blastp")
p=base/'blast_engine.rs'
q=base/'x_query_blocks.rs'
s=p.read_text()
t=q.read_text()
def one(s,a,b):
    assert s.count(a)==1, (a,s.count(a))
    return s.replace(a,b)
def inside(s,fn,a,b):
    i=s.index('fn '+fn+'(')
    j=s.index('\n}',i)
    return s[:i]+one(s[i:j],a,b)+s[j:]
t=one(t,'    if words.is_some_and(|(batch_words, _)|', '''    x_pack_batches(batches, lengths, block_letters, words, None)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-171
// Preserve batch boundaries, including one batch larger than either limit.
pub(crate) fn x_pack_batches(
    batches: &[RangedBatch],
    lengths: &[usize],
    block_letters: usize,
    words: Option<(&[u64], u64)>,
    limits: Option<(usize, usize)>,
) -> Option<Vec<Range<usize>>> {
    if words.is_some_and(|(batch_words, _)|''')
t=inside(t,'x_pack_batches','        if let Some((batch_words, most)) = words {','''        // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-292
        let add = lengths.get(batch.searched.clone())?.iter().sum::<usize>();
        if start < end && limits.is_some_and(|(n, aa)| {
            batch.searched.end - start > n || letters.saturating_add(add) > aa
        }) {
            blocks.push(start..end);
            start = end;
            letters = 0;
            block_words = 0;
        }
        if let Some((batch_words, most)) = words {''')
t=inside(t,'x_pack_batches','letters += lengths.get(batch.searched.clone())?.iter().sum::<usize>();','letters += add;')
t=one(t,'    x_block_words: Vec<((usize, usize), u64)>,','''    x_block_words: Vec<((usize, usize), u64)>,
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:279-292
    pub(crate) dense_output: std::sync::atomic::AtomicBool,''')
t=one(t,'            x_block_words: Vec::new(),','''            x_block_words: Vec::new(),
            dense_output: std::sync::atomic::AtomicBool::new(false),''')
s=one(s,'    let x_plan = x_query_block_plan(','''    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-292
    // Reuse the ordered writer and its eligibility, failure and scope checks.
    let stream = database.is_some()
        && args.lookup_table_type == BlastpLookupTableType::AaLookupTable
        && outputs.formats.len() == 1
        && matches!(outputs.formats[0].outfmt, b"6" | b"7")
        && outputs.hits.is_none()
        && outputs.observer.is_none()
        && super::x_query_blocks::x_bp_qblock().is_some();
    let limits = stream.then(x_stream_limits).flatten();
    let x_plan = x_query_block_plan(''')
s=one(s,'        record_hits.refusable,\n    );','        record_hits.refusable,\n        limits,\n    );')
s=inside(s,'x_query_block_plan','    reads_refusable: bool,','    reads_refusable: bool,\n    limits: Option<(usize, usize)>,')
s=one(s,'let blocks = x_batch_blocks(args, queries, &query_batches, true)?;', '''let blocks = if let Some(caps) = limits {
        // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-292
        let blocks = super::x_query_blocks::x_pack_batches(
            &query_batches, &lengths, super::x_query_blocks::x_bp_qblock()?, None, Some(caps),
        )?;
        if blocks.len() < 2 && !x_aa_one_block_splits(args, queries, &query_batches) {
            return None;
        }
        blocks
    } else {
        x_batch_blocks(args, queries, &query_batches, true)?
    };''')
s=one(s,'                    &x_initial_lookup,\n                ) else {','                    &x_initial_lookup,\n                    limits,\n                ) else {')
s=inside(s,'x_resolve_block_mode',') -> Option<XBlockRunMode> {','''    limits: Option<(usize, usize)>,
) -> Option<XBlockRunMode> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-292
    if limits.is_some() {
        let (planned, words) = x_aa_word_blocks(
            args, searched_queries, query_input, batch_size, pool, limits,
        ).unwrap_or_else(|| (blocks.to_vec(), Vec::new()));
        return (planned.len() > 1).then_some(XBlockRunMode::Static(planned, words));
    }''')
s=one(s,'x_aa_word_blocks(args, queries, query_input, batch_size, pool)','x_aa_word_blocks(args, queries, query_input, batch_size, pool, None)')
s=inside(s,'x_aa_word_blocks',') -> Option<(Vec<std::ops::Range<usize>>, Vec<u64>)> {','    limits: Option<(usize, usize)>,\n) -> Option<(Vec<std::ops::Range<usize>>, Vec<u64>)> {')
s=inside(s,'x_aa_word_blocks','let blocks = super::x_query_blocks::x_query_blocks(','let blocks = super::x_query_blocks::x_pack_batches(')
s=inside(s,'x_aa_word_blocks','Some((&batch_words, x_aa_most_words(&counter, &batch_words))),','Some((&batch_words, x_aa_most_words(&counter, &batch_words))),\n        limits,')
s=one(s,'                    run_one_block,\n                )','''                    run_one_block,
                    (limits.is_some() && x_stream_adaptive()).then_some(&x_subjects.dense_output),
                )''')
s=inside(s,'x_run_block_mode','    run_one_block: impl FnMut(', '    mut run_one_block: impl FnMut(')
s=inside(s,'x_run_block_mode',') -> Result<()> {\n    match mode {','''    density: Option<&std::sync::atomic::AtomicBool>,
) -> Result<()> {
    match mode {
        // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-292
        // Keep each in-flight table paired with its range. Only subdivide
        // an unstarted group so the word limit can never increase.
        XBlockRunMode::Static(blocks, _) if density.is_some() => {
            let dense = density.unwrap();
            let mut b = 0;
            let mut part = 0;
            let mut take = || {
                let outer = blocks.get(part)?;
                let start = all_batches.get(b)?.searched.start;
                let single = dense.load(std::sync::atomic::Ordering::Relaxed);
                loop {
                    let end = all_batches[b].searched.end;
                    b += 1;
                    if end == outer.end {
                        part += 1;
                        return Some(start..end);
                    }
                    if single {
                        return Some(start..end);
                    }
                }
            };
            let mut current = take();
            let mut i = 0;
            while let Some(block) = current {
                current = take();
                let later = current.as_ref().map_or(0, |n| 1 + usize::from(n.end < searched_queries.len()));
                let next = current.as_ref().map(|n| (&searched_queries[n.clone()], input_of(n)));
                x_ahead.run_block(next, later, |prepared| run_one_block(i, block, later == 0, prepared))?;
                i += 1;
            }
            Ok(())
        }''')
s=one(s,'    let first_batch_hits = query_batches.first().is_some_and(|batch| {','''    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:279-292
    // Keep one bit per run. Alignment count estimates output work and
    // never limits how many hits the formatter receives.
    if x_stream_adaptive() {
        if let Some(state) = blastp_parallel_pool.x_ext::<super::x_query_blocks::XBlockSubjects>() {
            let rows = blastp_seq_aligns(&hit_lists, !args.ungapped);
            state.dense_output.store(
                rows > hit_lists.len().saturating_mul(16), std::sync::atomic::Ordering::Relaxed,
            );
        }
    }
    let first_batch_hits = query_batches.first().is_some_and(|batch| {''')
s+='''
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-292
// A zero restores the original planner. Keep no HSPs or output buffers.
fn x_stream_limits() -> Option<(usize, usize)> {
    let value = |name: &str, default| std::env::var(name).ok().and_then(|v| v.parse::<usize>().ok()).unwrap_or(default);
    let n = value("LOSAT_BPS_Q", 640);
    let aa = value("LOSAT_BPS_AA", 32_000);
    (n != 0 && aa != 0).then_some((n, aa))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:279-292
fn x_stream_adaptive() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("LOSAT_BPS_ADAPT").as_deref() == Ok("1"))
}
'''
p.write_text(s)
q.write_text(t)
r=base/'blast_engine_tests.rs'
u=one(r.read_text(),'            10000,\n            false,\n        )\n        .map(|(_, blocks, _)| blocks.len())','            10000,\n            false,\n            None,\n        )\n        .map(|(_, blocks, _)| blocks.len())')
r.write_text(u+'''
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-171
#[test]
fn split_stream_keeps_whole_batches_and_word_bound() {
    use crate::algorithm::blastp::x_query_blocks::x_pack_batches;
    let b = |r: std::ops::Range<usize>| seq_range::RangedBatch { input: r.clone(), searched: r };
    let bs = [b(0..2), b(2..4), b(4..5), b(5..6)];
    let l = [10, 20, 10, 20, 33000, 1];
    let pack = |n, a| x_pack_batches(&bs, &l, 50000, None, Some((n, a))).unwrap();
    assert_eq!(pack(4, 60), vec![0..4, 4..5, 5..6]);
    for (n, a) in [(3, 60), (4, 59), (1, 1)] {
        assert_eq!(pack(n, a), vec![0..2, 2..4, 4..5, 5..6]);
    }
    assert_eq!(x_pack_batches(&bs, &l, 50000, Some((&[8, 8, 1, 1], 10)), Some((5, 60))).unwrap(), pack(3, 60));
    assert!(x_pack_batches(&[b(1..2)], &l, 50000, None, Some((2, 60))).is_none());
}
''')
