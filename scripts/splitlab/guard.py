"""After applying the port to C, preserve the original refusal block on unsafe data."""
from pathlib import Path
p=Path('LOSAT/src/algorithm/blastp/blast_engine.rs')
s=p.read_text()
old='    let limits = stream.then(x_stream_limits).flatten();'
assert s.count(old)==1
s=s.replace(old,'''    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-292
    // X-98-1: changing an output block before a header refusal changes the
    // number of rows already written. Never speculate on a reportable ID.
    let limits = stream.then(x_stream_limits).flatten().filter(|&(n, aa)| {
        !args.parse_deflines && args.query_range.is_none() && !args.ungapped
            && args.window_size >= 0 && batches.stop.is_none()
            && (searched_queries.len() > n || searched_queries.iter().map(|q| q.seq().len()).sum::<usize>() > aa)
            && database.is_some_and(|d| x_safe_stream_headers(d))
    });''')
pos=s.index('// A zero restores the original planner.')
s=s[:pos]+'''// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-292
// Narrow fast path. Only one simple defline or a simple parsed local ID,
// with no source lookup or deferred warning. An unknown header is not an
// error here: keep the original schedule and let the usual reporter decide.
fn x_safe_stream_headers(database: &database::BlastpDatabase) -> bool {
    use crate::seqid::{model::ObjectId, ParsedSeqId};
    let db = database.seqdb();
    fn simple(id: &[u8]) -> bool {
        id.len() <= 48 && id.first().is_some_and(u8::is_ascii_alphabetic)
            && id.iter().all(u8::is_ascii_alphanumeric)
    }
    if database.taxdb_found() || db.num_seqs() != db.num_oids() {
        return false;
    }
    match db.has_parsed_seqids() {
        Ok(false) => db.header_ranges(crate::seqdb::HEADER_RANGE_SEQS).into_iter().all(|range| {
            db.visit_deflines(range, |_, result| result.is_ok_and(|lines| {
                lines.len() == 1 && !lines[0].utf8 && lines[0].taxid == 0
                    && lines[0].replaced_title_bytes == 0 && simple(&lines[0].title)
            }))
        }),
        Ok(true) => (0..db.num_seqs()).all(|i| db.defline_set(i).is_ok_and(|set| {
            !set.utf8 && set.deflines.len() == 1 && {
                let h = &set.deflines[0];
                h.taxid.unwrap_or(0) == 0 && h.title.as_deref().unwrap_or_default().is_empty()
                    && matches!(h.ids.as_slice(), [ParsedSeqId::Local(ObjectId::Str(id))] if simple(id))
            }
        })),
        Err(_) => false,
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-292
'''+s[pos:]
p.write_text(s)
