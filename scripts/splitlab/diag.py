"""Instrument a disposable A/B/C/D source tree, only for diagnostic runs."""
from pathlib import Path
import re

src = Path('LOSAT/src')
bp = src/'algorithm/blastp'
engine = bp/'blast_engine.rs'
edits = {}

def add(path, pattern, code, *, after=False):
    s = edits.get(path)
    if s is None:
        s = path.read_text()
    matches = list(re.finditer(pattern, s, re.M))
    assert len(matches) == 1, (path,pattern,len(matches))
    match = matches[0]
    at = match.end() if after else match.start()
    # Diagnostics count entries only. No search result or program input is logged.
    line = '\n    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-292\n    ' + code + '\n'
    edits[path] = s[:at]+line+s[at:]


add(engine, r'^    let epilog = batches.stop.is_none\(\);',
    'eprintln!("@@SL input {} {} {} {} {}", query_records.len(), query_records.iter().map(|q| q.seq().len()).sum::<usize>(), batches.starts.len(), usize::from(outputs.hits.is_some()), usize::from(outputs.observer.is_some()));')
add(engine, r'let run_one_block = \|index: usize,[^{]+?-> Result<\(\)> \{',
    'eprintln!("@@SL block {} {} {}", block.start, block.len(), searched_queries[block.clone()].iter().map(|q| q.seq().len()).sum::<usize>());', after=True)
add(engine, r'^    let first_batch_hits = query_batches.first\(',
    'eprintln!("@@SL prefetch {} {} {}", reports.x_queries_before, query_records.len(), blastp_seq_aligns(&hit_lists, !args.ungapped));')
add(engine, r'^    let later_search = outputs.later_search\(\);',
    'eprintln!("@@SL report {} {} {}", reports.x_queries_before, query_records.len(), query_records.iter().map(|q| q.seq().len()).sum::<usize>());')
if 'fn x_stream_limits(' in engine.read_text():
    add(engine, r'^    let x_plan = x_query_block_plan\(',
        'if let Some((n, aa)) = limits { eprintln!("@@SL cap {} {}", n, aa); }')
    if 'if single {' in engine.read_text():
        add(engine, r'if single \{\s*return Some\(start\.\.end\);',
            'if single { eprintln!("@@SL adapt"); }')
if 'fn x_search_block_again' in engine.read_text():
    add(engine, r'^        let again = run_resolved_in_pool\(',
        'eprintln!("@@SL replay");')
pre = bp/'blast_engine/prelim_run.rs'
add(pre, r'^            let input = x_block_input\(query_batches, block\);',
    'eprintln!("@@SL prelim {} {} {}", block.start, block.len(), query_records[block.clone()].iter().map(|q| q.seq().len()).sum::<usize>());')
# Both arms of search_database_blocks! enter exactly one database::search_blocks.
add(pre, r'^        macro_rules! search_database_blocks \{',
    'eprintln!("@@SL scan {} {}", query_records.len(), query_records.iter().map(|q| q.seq().len()).sum::<usize>());')
db = bp/'blast_engine/database.rs'
add(db, r'^        let mut db = shared::open_database\(name, SeqType::Protein, settings, program\)\?;',
    'eprintln!("@@SL open");', after=True)
add(db, r'^        shared::open_names_at_formatter\(', 'eprintln!("@@SL formatter");')
add(src/'utils/threading.rs', r'^            \*pool_slot.borrow_mut\(\) = Some\(pool\);',
    'eprintln!("@@SL pool {}", requested);')
add(src/'api/batches.rs', r'^    let \(inputs, call_end\) = queries.into_parts\(inputs\);\s+let lengths = query_lengths\(inputs\);',
    'eprintln!("@@SL batchapi {} {}", lengths.len(), lengths.iter().sum::<usize>());', after=True)
for path, code in edits.items():
    print('diagnostic',path,code.count('@@SL'))
    path.write_text(code)
