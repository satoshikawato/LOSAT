//! Bounded parallel work on the single-query PSI X-drop redo.
//! The owner still runs the ordered heap, fetch notes and error path.

use super::*;
use crate::utils::threading::SearchPool;
use rayon::prelude::*;

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/redo_alignment.c:1561-1579
// Before list i at most i subjects could have been inserted. If the heap
// might be full, the last conjunct of the early stop must be false. Use
// the original test, including its NaN semantics.
fn must_visit(heap: &BlastCompoHeap, index: usize, value: f64) -> bool {
    index < heap.heap_threshold
        || !crate::common::evalue_not_at_most(value, COMPO_HEAP_EVALUE_STRETCH * heap.ecutoff)
}

impl PssmRedo1<'_> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3093-3110,3670-3733
    // NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/redo_alignment.c:1173-1286
    // Every first HSP attempts an adjustment from the immutable starting
    // matrix. A successful adjustment overwrites every row. A failed one
    // skips the HSP, and if it has successors, redo_one_match stops the
    // worker before a stale matrix can be read. Retry the untouched list
    // serially on that dependency or any database error. Reads set only
    // the same idempotent residue flags as the ordered reader.
    pub(super) fn ordered_heap(
        &self,
        full: &Option<BlastpHitList>,
        compact: &Option<BlastpHitList<XPrelimHsp>>,
        pool: &SearchPool<'_>,
    ) -> Option<BlastCompoHeap> {
        const BLOCK: usize = 16;
        const WAVE: usize = BLOCK * 4;
        let count = compact
            .as_ref()
            .map(|l| l.hsplist_count)
            .or_else(|| full.as_ref().map(|l| l.hsplist_count))?;
        if count < BLOCK || self.context.aa_len > 4096 || pool.threads() < 2 {
            return None;
        }
        let mut heap = BlastCompoHeap::new(self.hitlist_size, self.inclusion_ethresh);
        // Check the suffix up front. A late uncertain item must not
        // force another pass over thousands of earlier subjects.
        for index in heap.heap_threshold..count {
            let value = if let Some(l) = compact {
                l.hsplist_array.get(index)?.best_evalue
            } else {
                full.as_ref()?.hsplist_array.get(index)?.best_evalue
            };
            if !must_visit(&heap, index, value) {
                return None;
            }
        }
        let ctx = self.context;
        let query = &ctx.aa_seq[1..ctx.aa_seq.len() - 1];
        let unmasked = ctx.aa_seq_nomask.as_deref().unwrap_or(&ctx.aa_seq);
        let query_nomask = &unmasked[1..unmasked.len() - 1];
        let karlin = KarlinParams {
            lambda: self.karlin.lambda / SCALING_FACTOR,
            k: self.info.gapped_k,
            ..*self.karlin
        };
        let log_k = self.info.gapped_k.glibc_ln();
        let gaps = (self.gap_open, self.gap_extend);
        let dropoffs = (self.x_drop_final_bits, self.x_drop_final);
        let pssm = self.pssm;
        let subjects = self.subjects;
        let redo = RedoMatch {
            info: self.info,
            stats: self.stats,
            expect_value: self.expect_value,
            query_length: ctx.aa_len as i32,
            rps_roles: false,
            matrix: self.matrix,
            link: self.link,
        };
        let prepared = PreparedPssmScale::new(self.info).map(std::sync::Arc::new);
        // Retain a bounded window of ordinary HSPs. A worker's DP
        // scratch is local to its block and never crosses a thread.
        for base in (0..count).step_by(WAVE) {
            let end = count.min(base + WAVE);
            let mut jobs = Vec::with_capacity(end - base);
            for index in base..end {
                let (oid, hsps): (_, Vec<_>) = if let Some(l) = compact {
                    let item = l.hsplist_array.get(index)?;
                    let hsps = item.hsps.iter().map(|h| h.hsp).collect();
                    (item.oid, hsps)
                } else {
                    let item = full.as_ref()?.hsplist_array.get(index)?;
                    let hsps = item
                        .hsps
                        .iter()
                        .map(super::super::traceback0::preliminary_hsp)
                        .collect();
                    (item.oid, hsps)
                };
                if !hsps.is_empty() {
                    jobs.push((oid, hsps));
                }
            }
            let blocks: Vec<_> = pool.install(|| {
                jobs.par_chunks(BLOCK)
                    .map(|group| {
                        let mut run = RedoRun::new(
                            query,
                            query_nomask,
                            karlin,
                            log_k,
                            gaps,
                            dropoffs,
                            pssm.clone(),
                            PssmGapScratch::new(),
                        );
                        run.independent = true;
                        run.prepared.clone_from(&prepared);
                        let mut results = Vec::with_capacity(group.len());
                        for (oid, hsps) in group {
                            let subject = subjects.read(*oid).ok()?;
                            let found = redo.redo_match(&mut run, *oid, hsps, subject.residues());
                            if run.needs_previous {
                                return None;
                            }
                            if let Some((list, score, value)) = found {
                                results.push((list, score, value, *oid));
                            }
                        }
                        Some(results)
                    })
                    .collect()
            });
            // par_chunks is indexed. Collection and this drain keep
            // OID ties, rejections and heap updates in preliminary order.
            for block in blocks {
                for (list, score, value, oid) in block? {
                    if heap.would_insert(value, score, oid) {
                        heap.insert(list, value, score, oid);
                    }
                }
            }
        }
        Some(heap)
    }
}

#[cfg(test)]
#[path = "ordered_redo_tests.rs"]
mod tests;
