//! Experimental, opt-in BLASTP CLI schedule. No candidate selection changes.
//! NCBI 598d8ae6: blastp_app.cpp:257-276 (whole query batches),
//! blast_engine.c:1409-1554 (subject loop), blast_extend.c:160-173 (diagonal offset).
//! A bounded panel of complete batches owns several independent local query tables.
//! One worker reads each OID block once per panel. For each table it scans every
//! sequence of this block before advancing to the next table. Reuse the worker's
//! scratch with a cleared diagonal ring at the original OID offset each time.
//! Each query belongs to one tile only. Its HSPs reach its heap in OID order even
//! though HSPs of different queries can interleave differently. Later redo and
//! formatting see the original whole batches. Disabled unless requested explicitly.

use super::*;
use crate::algorithm::blastp::x_seed_fused::panel;
fn mode() -> Option<&'static str> {
    match std::env::var("LOSAT_SEED_MODE").as_deref() {
        Ok("direct") => Some("direct"),
        Ok("buffer") => Some("buffer"),
        Ok("dense") => Some("dense"),
        _ => None,
    }
}
use crate::algorithm::blastp::{
    args::{BlastpApp, BlastpLookupTableType, ResolvedBlastpArgs},
    blast_engine::{
        self as be, prelim_kernel::BlastpPrelimKernel, BlastpPrelimValues, BlastpRuntimeLookup,
        CallTableWords, PrelimCollector, QueryContext, QueryFrame, TableWords,
    },
    hsp::HitListHsp,
    x_seed_fused::XContextTable,
    x_ungapped_sent::XSentQuery,
};
use crate::blastinput::seq_range::RangedBatch;
use crate::config::ScoringMatrix;
use std::ops::Range;
use std::sync::{
    atomic::{AtomicUsize, Ordering},
    Arc,
};

fn value(name: &str) -> Option<usize> {
    std::env::var(name).ok()?.parse().ok()
}

pub(in crate::algorithm::blastp::blast_engine) fn plan(
    args: &ResolvedBlastpArgs,
    batches: &[RangedBatch],
    lengths: &[usize],
) -> Option<Vec<Range<usize>>> {
    let no = |reason: &str| {
        if panel::stats() && std::env::var_os("LOSAT_TILE_BATCHES").is_some() {
            eprintln!(
                "[FALLBACK] reason={} q={} batches={}",
                reason,
                lengths.len(),
                batches.len()
            );
        }
        None
    };
    let Some(width) = value("LOSAT_TILE_BATCHES").filter(|n| (1..=8).contains(n)) else {
        return no("width");
    };
    if std::env::var_os("LOSAT_SEED_MODE").is_some() && mode().is_none() {
        return no("unknown_mode");
    }
    if args.threshold != 11.0 || args.window_size != 40 {
        return no("threshold_or_window");
    }
    if batches.len() <= width || batches.len() > width * 2 {
        return no("panel_size");
    }
    if !be::x_bplk16() {
        return no("wide_switch");
    }
    if args.app != BlastpApp::Blastp
        || args.window_size <= 0
        || args.word_size != 3
        || args.lookup_table_type != BlastpLookupTableType::AaLookupTable
        || args.scoring.matrix != ScoringMatrix::Blosum62
        || args.ungapped
        || args.phi.is_some()
        || args.psi_search.is_some()
        || args.rps_search.is_some()
        || args.sum_stats
        || args.culling_limit > 0
        || args.best_hit.is_some()
        || args.db_mask_resolved.is_some()
        || args.lcase_masking
        || batches.len() <= width
        || batches.len() > 16
        || lengths.contains(&0)
        || CallTableWords::of(args, batches, lengths, false)
            .ok()?
            .splits()
    {
        return no("unsupported_options_or_split");
    }
    let mut start = 0;
    for b in batches {
        if b.searched.start != start || b.searched.is_empty() {
            return None;
        }
        start = b.searched.end;
    }
    if start != lengths.len() {
        return None;
    }
    let groups: Vec<_> = batches
        .chunks(width)
        .map(|c| c[0].searched.start..c[c.len() - 1].searched.end)
        .collect();
    for r in &groups {
        let span = lengths[r.clone()]
            .iter()
            .try_fold(r.len() - 1, |x, &y| x.checked_add(y));
        if span.is_none_or(|len| len > usize::from(u16::MAX)) {
            if panel::stats() {
                eprintln!("[BOUND] span={span:?}");
            }
            return no("u16_span");
        }
    }
    Some(groups)
}

struct Tile {
    range: Range<usize>,
    ids: Vec<Arc<[u8]>>,
    table: BlastpRuntimeLookup,
    contexts: Vec<QueryContext>,
    concat: Vec<u8>,
    index: XContextTable,
    dropoffs: Vec<i32>,
    sent: Option<XSentQuery>,
    span: i32,
    diag: i32,
    mask: i32,
}

pub(in crate::algorithm::blastp::blast_engine) fn run(
    database: &BlastpDatabase,
    pool: &SearchPool<'_>,
    parts: &[Range<usize>],
    outer: &BlastpPrelimKernel<'_>,
    values: &BlastpPrelimValues<'_>,
    frames: &[Vec<QueryFrame>],
    sink: &mut PrelimCollector<'_>,
) -> Result<()> {
    let db = &database.db;
    let program = database.program;
    db.mt_check_scan_without_blocks()
        .map_err(|e| crate::algorithm::common::database::search_read_error(e, program))?;
    let window = outer.window;
    let bytes = value("LOSAT_TILE_KIB").unwrap_or(64).clamp(4, 256) as u64 * 1024;
    let mut tiles = Vec::new();
    for r in parts {
        let (table, mut contexts) =
            be::blastp_aa_lookup(outer.args, &frames[r.clone()], TableWords::All, false, pool);
        anyhow::ensure!(contexts.len() == r.len(), "unexpected BLASTP context count");
        for (i, ctx) in contexts.iter_mut().enumerate() {
            ctx.is_valid = outer.contexts[r.start + i].is_valid;
        }
        let concat = be::build_blastp_concatenated_query(&contexts);
        let base: Vec<i32> = contexts.iter().map(|c| c.frame_base).collect();
        let index = XContextTable::new(&base, concat.len());
        let dropoffs = outer.x_dropoff_per_context[r.clone()].to_vec();
        let sent = XSentQuery::new(
            &concat,
            &dropoffs,
            table.word_length(),
            outer.args.word_size,
        );
        let len = be::blastp_concatenated_query_length(&contexts);
        let (diag, mask) = be::compute_diag_table_shape(len, window);
        tiles.push(Tile {
            range: r.clone(),
            ids: outer.query_ids[r.clone()].to_vec(),
            table,
            contexts,
            concat,
            index,
            dropoffs,
            sent,
            span: len + 1,
            diag,
            mask,
        });
    }
    let request = mode();
    if panel::stats() {
        for t in &tiles {
            if let BlastpRuntimeLookup::Aa16(lookup) = &t.table {
                eprintln!(
                    "[TABLE] q={} span={} bits=16 lut_bytes={} diag={} start={} end={}",
                    t.ids.len(),
                    lookup.query_length,
                    std::mem::size_of_val(&lookup.backbone[..])
                        + lookup.overflow.len() * 2
                        + lookup.pv.len() * 4,
                    t.diag,
                    t.range.start,
                    t.range.end
                );
            } else {
                eprintln!("[TABLE] q={} span={} bits=32", t.ids.len(), t.span - 1);
            }
        }
    }
    let pair = match (&tiles[0].table, &tiles[1].table, request) {
        (BlastpRuntimeLookup::Aa16(a), BlastpRuntimeLookup::Aa16(b), Some(name))
            if panel::supported(a) && panel::supported(b) =>
        {
            Some((a, b, name))
        }
        _ => None,
    };
    let shared = AtomicUsize::new(0);
    let fallback = AtomicUsize::new(0);
    let logical = AtomicUsize::new(0);
    let max_diag = tiles.iter().map(|t| t.diag).max().unwrap();
    let offsets = tiles
        .iter()
        .map(|t| be::blastp_offset_array_size(t.table.longest_chain()))
        .max()
        .unwrap();
    // All paired searches use full subjects and the two-hit fused
    // scanner, which does not touch the one-hit offset pair array.
    let offsets = if panel::dense() && pair.is_some() {
        0
    } else {
        offsets
    };
    let make = || BlastpSubjectScratch::new(offsets, max_diag, window, outer.total_query_span);
    let views: Vec<_> = tiles
        .iter()
        .map(|t| {
            let r = t.range.clone();
            let kernel = BlastpPrelimKernel {
                query_ids: &t.ids,
                contexts: &t.contexts,
                context_lookup_bounds: be::blastp_context_lookup_bounds(&t.contexts),
                concatenated_query: &t.concat,
                lookup: &t.table,
                x_context_table: &t.index,
                x_dropoff_per_context: &t.dropoffs,
                x_ungap_sent: &t.sent,
                word_size: t.table.word_length(),
                diag_mask: t.mask,
                total_query_span: t.span,
                x_trace_query_base: outer.x_trace_query_base + r.start as u32,
                ..*outer
            };
            let local = BlastpPrelimValues {
                word_cutoff_scores: &values.word_cutoff_scores[r.clone()],
                hit_cutoff_scores: &values.hit_cutoff_scores[r.clone()],
                search_spaces: &values.search_spaces[r.clone()],
                prelim_evalue: values.prelim_evalue,
                sum_stats: None,
            };
            (r.start, t.diag, kernel, local)
        })
        .collect();
    let count = AtomicUsize::new(0);
    let oids = AtomicUsize::new(0);
    let check = std::env::var_os("LOSAT_TILE_STATS").is_some();
    let search = |db: &SeqDb,
                  program: &str,
                  range: BlockRange,
                  first: i32,
                  kit: &mut XKit|
     -> Result<(Vec<BlastpSubjectResult>, bool)> {
        let block = x_read_search_block_into(db, range, &mut kit.bytes, program)?;
        let stopped = block.stopped_at_negative();
        if check {
            count.fetch_add(1, Ordering::Relaxed);
            oids.fetch_add(block.len(), Ordering::Relaxed);
        }
        let ready = pair.is_some_and(|(a, b, name)| {
            panel::prepare(a, b, name == "direct", block.len(), |i| block.protein(i))
        });
        if check {
            logical.fetch_add(
                (0..block.len())
                    .map(|i| block.protein(i).len())
                    .sum::<usize>(),
                Ordering::Relaxed,
            );
            if ready {
                shared.fetch_add(block.len(), Ordering::Relaxed);
            } else if request.is_some() {
                fallback.fetch_add(block.len(), Ordering::Relaxed);
            }
        }
        let mut hits = Vec::new();
        let mut result = BlastpSubjectResult::new(0);
        for (lane, (start, diag, kernel, local)) in views.iter().enumerate() {
            // One allocation at the maximum size, but each fused kernel sees exactly its ring.
            kit.scratch
                .diag_array
                .resize(*diag as usize, Default::default());
            kit.scratch.prepare_independent_subject(first);
            for i in 0..block.len() {
                let oid = range.first_ordinal as usize + i;
                let _guard = ready.then(|| panel::select(lane, i));
                if panel::trace() {
                    panel::tag(lane, oid);
                }
                kernel.search_subject(
                    &mut kit.scratch,
                    oid,
                    block_subject(&block, i),
                    &mut result,
                    local,
                );
                if !result.x_compact_hsp_lists.is_empty() {
                    for (q, list) in &mut result.x_compact_hsp_lists {
                        *q += *start;
                        list.query_index = *q as u32;
                        for h in &mut list.hsps {
                            h.move_to_query(*q as u32, 0, outer.contexts[*q].aa_len);
                        }
                    }
                    hits.push(std::mem::replace(&mut result, BlastpSubjectResult::new(0)));
                }
            }
        }
        block.x_into_kept(&mut kit.bytes);
        Ok((hits, stopped))
    };
    if pool.enabled() && pool.threads() > 1 {
        let size = XWindowSize::of(pool.threads(), 8, x_bp_db_wide());
        x_search_window_with(database, pool, window, bytes, size, &make, &search, sink)?;
    } else {
        let mut kit = XKit {
            scratch: make(),
            bytes: Vec::new(),
        };
        let mut next = 0;
        let mut first = window;
        while let Some(range) = db.next_block(next, bytes) {
            let (found, stopped) = search(db, program, range, first, &mut kit)?;
            for mut result in found {
                sink.add(&mut result);
            }
            if stopped {
                break;
            }
            next = range.end_ordinal();
            first = diag_offset_after(db, range, first, window);
        }
    }
    if check {
        if shared.load(Ordering::Relaxed) > 0 {
            eprintln!(
                "[SEED] mode={} shared={} fallback={}",
                request.unwrap(),
                shared.load(Ordering::Relaxed),
                fallback.load(Ordering::Relaxed)
            );
        }
        if fallback.load(Ordering::Relaxed) > 0 {
            eprintln!(
                "[FALLBACK] reason={} subjects={}",
                if pair.is_some() {
                    "short_or_oversize_block"
                } else {
                    "table_shape"
                },
                fallback.load(Ordering::Relaxed)
            );
        }
        eprintln!(
            "[TILES] q={} parts={} bytes={} blocks={} oids={} max_diag={} read_aa={}",
            outer.query_ids.len(),
            parts.len(),
            bytes,
            count.load(Ordering::Relaxed),
            oids.load(Ordering::Relaxed),
            max_diag,
            logical.load(Ordering::Relaxed)
        );
    }
    Ok(())
}
