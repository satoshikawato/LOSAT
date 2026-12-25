//! The optional serial index uses the current query lookup and normal collectors.
//! Direct mode replaces word enumeration only, inside the preliminary kernel.
use super::{
    block_subject, read_search_block, search_blocks, shared, BlastpDatabase, BlastpSubjectRef,
    BlastpSubjectResult, BlastpSubjectScratch, PrelimSink, BLOCK_BYTES,
};
use crate::algorithm::blastp::blast_engine::BlastpRuntimeLookup;
use crate::algorithm::blastp::x_word_read::{with_gate, ProteinWords, Run};
use crate::algorithm::tblastx::lookup::x_word_gate::Gate;
use crate::utils::threading::SearchPool;
use anyhow::Result;

#[path = "x_two_hit.rs"]
mod two_hit;

type PairLookup<'a> = (&'a BlastpRuntimeLookup, i32);

// NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:86-108
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83-115,269-312
// Probe this pass's actual standard or compressed table. A PSSM round builds an Aa table of its
// own; the database words it tests are independent of the profile used to build the lookup.
fn gate(lookup: &BlastpRuntimeLookup) -> Option<Gate<'_>> {
    match lookup {
        BlastpRuntimeLookup::Aa(table) => Gate::aa(table),
        BlastpRuntimeLookup::Aa16(table) => Gate::aa(table),
        BlastpRuntimeLookup::Compressed(table) => Gate::reference(table),
        BlastpRuntimeLookup::CompressedFlat(table) => Gate::flat(table),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1458
pub(in crate::algorithm::blastp::blast_engine) fn search_by_lookup<S, K, P>(
    database: &BlastpDatabase,
    pool: &SearchPool<'_>,
    window: i32,
    new_scratch: &S,
    process_subject: &K,
    sink: &mut P,
    lookup: Option<(&BlastpRuntimeLookup, Option<i32>)>,
) -> Result<()>
where
    S: Fn() -> BlastpSubjectScratch + Sync,
    K: Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult) + Sync,
    P: PrelimSink + Send,
{
    if let Some((lookup, mask)) = lookup {
        let Some(table) = gate(lookup) else {
            return search_blocks(database, pool, window, new_scratch, process_subject, sink);
        };
        let pairs = mask
            .filter(|_| database.seqdb().word_index.two_hit && table.width() == 3
                && table.scheme() == 0 && window > 0)
            .map(|m| (lookup, m));
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:480-505
        if database.seqdb().word_index.direct && pairs.is_none() {
            return search_blocks(database, pool, window, new_scratch, process_subject, sink);
        }
        return with_gate(3, table, |words| {
            search_by_words(
                database,
                pool,
                window,
                new_scratch,
                process_subject,
                sink,
                Some((words, pairs)),
            )
        });
    }
    search_blocks(database, pool, window, new_scratch, process_subject, sink)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1458,1553-1554
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:160-173
// A skipped sequence still leaves the diagonal offset of its own length (except PHI's pattern
// search) and the writer sees its empty lists. Do not take over the parallel stop-at-negative
// or negative-window walks. The first visit always reads and validates the original block.
pub(in crate::algorithm::blastp::blast_engine) fn search_by_words<S, K, P>(
    database: &BlastpDatabase,
    pool: &SearchPool<'_>,
    window: i32,
    new_scratch: &S,
    process_subject: &K,
    sink: &mut P,
    words: Option<(&ProteinWords<'_>, Option<PairLookup<'_>>)>,
) -> Result<()>
where
    S: Fn() -> BlastpSubjectScratch + Sync,
    K: Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult) + Sync,
    P: PrelimSink + Send,
{
    let db = database.seqdb();
    let Some((words, pairs)) = words.filter(|_| {
        !pool.enabled()
            && window >= 0
            && !db.mt_stop_at_negative()
            && !crate::utils::threading::diagnostics_enabled()
    }) else {
        return search_blocks(database, pool, window, new_scratch, process_subject, sink);
    };
    db.mt_check_scan_without_blocks()
        .map_err(|error| shared::search_read_error(error, database.program))?;
    let mut scratch = new_scratch();
    let mut result = BlastpSubjectResult::new(0);
    let mut next = 0;
    while let Some(range) = db.next_block(next, BLOCK_BYTES) {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1458
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-115
        // Keep the block read for extension and validation. Install positions
        // only on a later pass, never after a partial or failed build.
        if let Some((lookup, mask)) = pairs.filter(|_| db.word_index.direct) {
            use crate::algorithm::blastp::x_seed_fused::direct::Block;
            use std::sync::atomic::Ordering::Relaxed;
            let block = read_search_block(db, range, database.program)?;
            if let Some(compact) = db.word_index.mu {
                if let Some(index) = db.word_index.mu_block(range) {
                    scratch.direct = match lookup {
                        BlastpRuntimeLookup::Aa(t) => Block::mu(&index, &block, range.first_ordinal, t, mask, window),
                        BlastpRuntimeLookup::Aa16(t) => Block::mu(&index, &block, range.first_ordinal, t, mask, window),
                        _ => None,
                    };
                } else {
                    let start = std::time::Instant::now();
                    db.word_index.record_mu(range, &block, compact);
                    db.word_index.build_ns.fetch_add(start.elapsed().as_nanos() as usize, Relaxed);
                }
            } else if let Some(index) = db.word_index.positions(range) {
                let pv = match lookup {
                    BlastpRuntimeLookup::Aa(t) => &t.pv,
                    BlastpRuntimeLookup::Aa16(t) => &t.pv,
                    _ => unreachable!("standard 3-mer gate"),
                };
                scratch.direct = Block::build(&index, &block, range.first_ordinal, pv);
            } else {
                let start = std::time::Instant::now();
                db.word_index.record_positions(range, &block);
                db.word_index.build_ns.fetch_add(start.elapsed().as_nanos() as usize, Relaxed);
            }
            for i in 0..block.len() {
                let ordinal = range.first_ordinal as usize + i;
                process_subject(&mut scratch, ordinal, block_subject(&block, i), &mut result);
                sink.add(&mut result);
            }
            if let Some(map) = scratch.direct.take() {
                db.word_index.direct_rows.fetch_add(map.scans, Relaxed);
                db.word_index.direct_starts.fetch_add(map.starts, Relaxed);
                db.word_index.mu_pairs.fetch_add(map.joined, Relaxed);
                db.word_index.mu_calls.fetch_add(map.calls, Relaxed);
            }
            next = range.end_ordinal();
            continue;
        }
        let mut apply = |run: Run<'_>| -> Result<()> {
            match run {
                Run::Read(part) => {
                    let block = read_search_block(db, part, database.program)?;
                    if pairs.is_some() && part == range {
                        db.word_index.record_positions(range, &block);
                    }
                    for i in 0..block.len() {
                        let ordinal = part.first_ordinal + i as u32;
                        let subject = block_subject(&block, i);
                        if pairs.is_none() {
                            words.remember(db, ordinal, &subject.aa_seq[1..1 + subject.aa_len]);
                        }
                        process_subject(&mut scratch, ordinal as usize, subject, &mut result);
                        sink.add(&mut result);
                    }
                }
                Run::Empty(first, lengths) => {
                    let residues = lengths.iter().map(|&x| x.max(0) as usize).sum();
                    db.word_index
                        .residues_avoided
                        .fetch_add(residues, std::sync::atomic::Ordering::Relaxed);
                    db.word_index
                        .protein_reads_avoided
                        .fetch_add(lengths.len(), std::sync::atomic::Ordering::Relaxed);
                    for (i, &length) in lengths.iter().enumerate() {
                        if words.advance && length > 0 {
                            scratch.finish_subject(length as usize, window);
                        }
                        result.reset(first as usize + i);
                        sink.add(&mut result);
                    }
                }
            }
            Ok(())
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-573
        if let Some((lookup, mask)) = pairs {
            let skip = db.word_index.positions(range).and_then(|index| {
                two_hit::exclusions(&index, lookup, mask, window)
            });
            if let Some(skip) = skip {
                crate::algorithm::blastp::x_word_read::visit_selected(db, range, &skip, apply)?;
            } else {
                apply(Run::Read(range))?;
            }
        } else {
            words.visit(db, range, apply)?;
        }
        next = range.end_ordinal();
    }
    Ok(())
}

#[cfg(test)]
#[path = "x_word_skip_tests.rs"]
mod tests;
