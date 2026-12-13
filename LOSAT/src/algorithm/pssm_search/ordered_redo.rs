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
    index < heap.heap_threshold || !beyond_stretch(heap, value)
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
        let setup = self.redo_setup(SCALING_FACTOR);
        let subjects = self.subjects;
        let redo = self.match_parameters();
        let prepared = PreparedPssmScale::new(self.info).map(std::sync::Arc::new);
        // Read the unchanged input directly. A block only expands its current
        // subject, so the whole wave never owns a second copy of all its HSPs.
        let item = |index: usize| {
            if let Some(l) = compact {
                let list = l.hsplist_array.get(index)?;
                Some((list.oid, Preliminary::Compact(&list.hsps)))
            } else {
                let list = full.as_ref()?.hsplist_array.get(index)?;
                Some((list.oid, Preliminary::Full(&list.hsps)))
            }
        };
        for base in (0..count).step_by(WAVE) {
            let end = count.min(base + WAVE);
            let blocks: Vec<_> = pool.install(|| {
                (0..(end - base).div_ceil(BLOCK))
                    .into_par_iter()
                    .map(|block| {
                        let mut run = setup.run();
                        run.independent = true;
                        run.prepared.clone_from(&prepared);
                        let begin = base + block * BLOCK;
                        let stop = end.min(begin + BLOCK);
                        let mut results = Vec::with_capacity(stop - begin);
                        let mut hsps = Vec::new();
                        for index in begin..stop {
                            let (oid, input) = item(index)?;
                            input.expand(&mut hsps);
                            if hsps.is_empty() {
                                continue;
                            }
                            let subject = subjects.read(oid).ok()?;
                            let found = redo.redo_match(&mut run, oid, &hsps, subject.residues());
                            if run.needs_previous {
                                return None;
                            }
                            if let Some(result) = found {
                                results.push((oid, result));
                            }
                        }
                        Some(results)
                    })
                    .collect()
            });
            // The parallel range is indexed. Drain in order even for OID ties.
            for block in blocks {
                for (oid, result) in block? {
                    commit_redo(&mut heap, oid, result);
                }
            }
        }
        Some(heap)
    }
}

#[cfg(test)]
#[path = "ordered_redo_tests.rs"]
mod tests;
