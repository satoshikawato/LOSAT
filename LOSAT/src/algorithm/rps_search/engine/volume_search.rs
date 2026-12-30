//! The search of a run's queries against one profile volume, in steps that any thread may run:
//! the set-up (`RpsRun::set_up_volume`), its units, each a valid context of a query
//! (`VolumeSearch::run_unit`, which ends with the query's traceback in its last unit), and the
//! results (`RpsVolumeSearch::take_results`). `volume_flow` hands the units out.

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;

use anyhow::Result;

use super::{
    finish_volume_list, scale_overflow, sum_stats_refusal, MovedSetUp, RpsCutoffs, RpsFrame,
    RpsRun, RpsScratch, RpsVolumeResults,
};
use crate::algorithm::blastp::gapalign::BlastpPreliminaryHsp;
use crate::algorithm::rps_search::prelim::{scan_length, RpsPrelim};
use crate::algorithm::rps_search::profile::RowAfter;
use crate::algorithm::rps_search::redo::RpsRedoParams;
use crate::algorithm::rps_search::scan::RpsTable;
use crate::algorithm::rps_search::traceback::{formatter_identities, RpsTraceback, RpsTraced};
use crate::algorithm::rps_search::volumes::ProfileLetters;
use crate::algorithm::rps_search::wordfinder::RpsWordParams;
use crate::algorithm::rps_search::{RpsPastRows, RpsRows};
use crate::seqdb::rps::RpsVolumeFiles;
use crate::stats::KarlinParams;
use crate::utils::call_boundary::out_of_line;

/// What the set-up of a volume's search computes from the run and the volume's `.aux`, the units
/// of the search and their results.
pub(crate) struct RpsVolumeSearch {
    /// The `.aux` scale, and what the run's costs and X-drops are at it.
    scale: f64,
    gap_open: i32,
    gap_extend: i32,
    x_drop_gapped: i32,
    x_drop_final: i32,
    /// `RpsRun::lambda_after` and the traceback's set-ups that read it
    /// (`RpsRun::traceback_set_ups`).
    lambda_after: f64,
    set_ups: Vec<MovedSetUp>,
    /// Whether the close of the volume's stream trims each query's preliminary hit list
    /// (`ADAPTIVE_CBS`: `BlastHSPCBSStreamClose`, blast_traceback.c:1839-1846;
    /// `core::blast_hspstream`).
    cbs_close: bool,
    /// Each query's refusal of its cutoffs, or the cutoffs of its contexts.
    refused: Mutex<Vec<Option<anyhow::Error>>>,
    cutoffs: Vec<Vec<RpsCutoffs>>,
    /// NCBI's row after the rows (`RpsVolumeFiles::row_after_rows`) where the unit's concatenated
    /// length is above the rows: the extensions then read it (`RpsRows::past`).
    past_row: Option<[Option<i32>; 28]>,
    /// The units (D2 of PS12s): each valid context of each query whose cutoffs exist, query by
    /// query in the context order, each searched on its own (`RpsPrelim::search_frame`) with its
    /// HSPs kept apart. A context's search reads nothing another context writes: the diagonal
    /// table's entries of earlier contexts read as empty (`wordfinder.rs`) and each context's scan
    /// starts its own runs of hits.
    units: Vec<(usize, usize)>,
    /// The first unit of each query.
    first_unit: Vec<usize>,
    /// The longest piece of a context that one scan reads (a context above `MAX_DBSEQ_LEN`
    /// letters is searched in chunks, `prelim::scan_length`), which bounds the diagonals of the
    /// workers' tables (`wordfinder::diag_table_length`).
    longest: usize,
    /// The next unit to hand out, and the units not finished yet.
    next: AtomicUsize,
    unfinished: AtomicUsize,
    /// Each query's units not searched yet.
    remaining: Vec<AtomicUsize>,
    /// Each unit's HSPs, kept until the last unit of its query is searched.
    searched_units: Vec<Mutex<Option<Result<Vec<BlastpPreliminaryHsp>>>>>,
    /// Each searched query's result (`None` for a query refused at its cutoffs).
    results: Vec<Mutex<Option<Result<RpsTraced>>>>,
}

/// The value of a mutex that a thread which panicked may have held: the panic ends the run.
pub(crate) fn locked<T>(mutex: &Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    mutex
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
}

impl RpsRun<'_> {
    /// The set-up of the search of the volume `files`, or the volume's refusal before the queries'
    /// cutoffs (`RpsRun::refused_volume` gives its results).
    pub(crate) fn set_up_volume(&self, files: &RpsVolumeFiles) -> Result<RpsVolumeSearch> {
        let scale = files.aux.scale;
        // (A whole number of 1 or more, `rps_hooks::rps_search`.)
        if scale > f64::from(i32::MAX) {
            return Err(scale_overflow(scale, self.program));
        }
        let int_scale = scale as i32;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:558-563
        let (Some(gap_open), Some(gap_extend)) = (
            files.aux.gap_open.checked_mul(int_scale),
            files.aux.gap_extend.checked_mul(int_scale),
        ) else {
            return Err(scale_overflow(scale, self.program));
        };
        // The X-drops at the scale (`gapped_x_drops`, NCBI's `BlastExtensionParametersNew`).
        let (x_drop_gapped, x_drop_final) =
            self.gapped_x_drops(self.gapped.lambda, scale, gap_open, gap_extend)?;
        let lambda_after = self.lambda_after(scale);
        let costs = (gap_open, gap_extend);
        let set_ups = self.traceback_set_ups(lambda_after, scale, costs, x_drop_final);
        let (cutoffs, refused) = self.query_cutoffs(scale);
        // The concatenated length `Lc` of the volume's unit, NCBI's `query->length` of the
        // search: the length of the diagonal table (`RpsWordScratch::prepare_for`), the bound of
        // the extensions to the right (`RpsRows`, within 0 and the rows) and the end of the
        // interval tree (`RpsPrelim::concat_length`). Where `Lc` is above the rows the extensions
        // read NCBI's row after the rows (`RpsRows::past`, `RpsVolumeFiles::row_after_rows`), and
        // one that reads what NCBI cannot is LOSAT's refusal (`RpsPastRows::overran`).
        let past_row = (i64::from(self.concat_length) > files.rows().len() as i64)
            .then(|| files.row_after_rows());
        let mut units: Vec<(usize, usize)> = Vec::new();
        let mut longest = 0usize;
        let mut first_unit = Vec::with_capacity(self.queries.len());
        let mut remaining = Vec::with_capacity(self.queries.len());
        let mut results = Vec::with_capacity(self.queries.len());
        for (q_idx, query) in self.queries.iter().enumerate() {
            first_unit.push(units.len());
            let searched = refused[q_idx].is_none();
            if searched {
                for (context, frame) in query.frames.iter().enumerate() {
                    if frame.valid {
                        units.push((q_idx, context));
                        longest = longest.max(frame.length());
                    }
                }
            }
            let count = units.len() - first_unit[q_idx];
            results.push(Mutex::new((searched && count == 0).then_some(Ok(
                RpsTraced {
                    hit_list: None,
                    k_mark: None,
                },
            ))));
            remaining.push(AtomicUsize::new(count));
        }
        Ok(RpsVolumeSearch {
            scale,
            gap_open,
            gap_extend,
            x_drop_gapped,
            x_drop_final,
            lambda_after,
            set_ups,
            cbs_close: crate::core::blast_hspstream::adaptive_cbs_close(
                self.cbs > 0,
                self.hitlist_size,
            ),
            refused: Mutex::new(refused),
            cutoffs,
            past_row,
            first_unit,
            longest: scan_length(longest),
            next: AtomicUsize::new(0),
            unfinished: AtomicUsize::new(units.len()),
            remaining,
            searched_units: units.iter().map(|_| Mutex::new(None)).collect(),
            results,
            units,
        })
    }

    /// Every query's cutoffs, before the search (`BlastHitSavingParametersNew` and
    /// `BlastInitialWordParametersNew` set them for the whole batch before its scan); a query
    /// whose cutoffs are refused keeps that refusal apart (`RpsVolumeResults::batches` reads it
    /// before any search error of its batch) and is not searched.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1372-1374
    #[allow(clippy::type_complexity)]
    fn query_cutoffs(&self, scale: f64) -> (Vec<Vec<RpsCutoffs>>, Vec<Option<anyhow::Error>>) {
        let mut refused: Vec<Option<anyhow::Error>> = Vec::with_capacity(self.queries.len());
        let mut cutoffs: Vec<Vec<RpsCutoffs>> = Vec::with_capacity(self.queries.len());
        // With `-sum_stats true` the hit cutoffs are NCBI's with sum statistics, so that a query
        // is refused where NCBI's preliminary list keeps an HSP (`finish_query`).
        let sum_stats = self.options.sum_stats.then(|| self.sum_stats_cutoffs());
        for (q_idx, query) in self.queries.iter().enumerate() {
            let frames = query.frames.len();
            let frame_cutoffs = |context: usize, frame: &RpsFrame<'_>, prelim_space: i64| {
                if frame.valid {
                    let sum_stats = sum_stats.as_ref().map(|cutoffs| cutoffs[q_idx][context]);
                    self.cutoffs(frame, prelim_space, frames, scale, sum_stats)
                } else {
                    Ok(RpsCutoffs {
                        x_dropoff: 0,
                        word_cutoff: 0,
                        hit_cutoff: 0,
                    })
                }
            };
            // The preliminary stage's spaces are the contexts' own (`search_space`) unless the run
            // has its own (`prelim_spaces`).
            let frames = match &self.prelim_spaces {
                None => query
                    .frames
                    .iter()
                    .enumerate()
                    .map(|(context, frame)| frame_cutoffs(context, frame, frame.search_space))
                    .collect::<Result<Vec<_>>>(),
                Some(spaces) => query
                    .frames
                    .iter()
                    .zip(&spaces[q_idx * frames..])
                    .enumerate()
                    .map(|(context, (frame, &space))| frame_cutoffs(context, frame, space))
                    .collect::<Result<Vec<_>>>(),
            };
            match frames {
                Ok(frames) => {
                    cutoffs.push(frames);
                    refused.push(None);
                }
                Err(refusal) => {
                    cutoffs.push(Vec::new());
                    refused.push(Some(refusal));
                }
            }
        }
        (cutoffs, refused)
    }
}

impl RpsVolumeSearch {
    /// The next unit that no thread has taken.
    pub(super) fn take_unit(&self) -> Option<usize> {
        let unit = self.next.fetch_add(1, Ordering::Relaxed);
        (unit < self.units.len()).then_some(unit)
    }

    /// Whether a unit is left that no thread has taken.
    pub(super) fn has_units(&self) -> bool {
        self.next.load(Ordering::Relaxed) < self.units.len()
    }

    /// The number of units of the query `q_idx`.
    fn units_of(&self, q_idx: usize) -> std::ops::Range<usize> {
        let end = self.first_unit.get(q_idx + 1).copied();
        self.first_unit[q_idx]..end.unwrap_or(self.units.len())
    }

    /// Every query's result, in query order, once every unit has finished; `run` is the search's.
    pub(super) fn take_results(&self, run: &RpsRun<'_>) -> RpsVolumeResults {
        let refused = std::mem::take(&mut *locked(&self.refused));
        let searched = self
            .results
            .iter()
            .zip(&refused)
            .map(|(result, refusal)| {
                let result = locked(result).take();
                match refusal {
                    Some(_) => None,
                    None => {
                        Some(result.expect("every searched query of the volume has its result"))
                    }
                }
            })
            .collect();
        RpsVolumeResults {
            refused,
            set_up: None,
            searched,
            first_valid: run.first_valid(),
            moved_lengths: (self.set_ups.iter())
                .filter(|set_up| set_up.moved.load(Ordering::Relaxed))
                .filter_map(|set_up| set_up.lengths)
                .collect(),
        }
    }
}

/// A volume's search as its units read it: the run, the volume's files (those that
/// `RpsRun::set_up_volume` read) and profile letters, and the search's own state.
pub(crate) struct VolumeSearch<'v> {
    pub(super) run: &'v RpsRun<'v>,
    pub(super) files: &'v RpsVolumeFiles,
    /// The profiles' `.psq` letters.
    pub(super) letters: &'v ProfileLetters<'v>,
    pub(super) search: &'v RpsVolumeSearch,
}

impl<'v> VolumeSearch<'v> {
    /// One unit: its context's HSPs, kept until the query's last context is searched; the worker
    /// that searches that one finishes the query at once, so a query's preliminary HSPs live only
    /// while the query is in flight. True for the unit that finishes the volume's last query.
    pub(super) fn run_unit(&self, scratch: &mut RpsScratch, unit: usize) -> bool {
        let search = self.search;
        let (q_idx, context) = search.units[unit];
        let frame = &self.run.queries[q_idx].frames[context];
        // The worker's table (of the unit's length) and buckets (of the volume's rows) for
        // this volume (what the worker kept stays).
        scratch.prelim.word.prepare_for(
            self.files.rows().len(),
            self.run.concat_length,
            self.run.window,
            search.longest,
        );
        let past = search.past_row.as_ref().map(|row| RpsPastRows {
            row,
            concat_length: self.run.concat_length,
            overran: AtomicBool::new(false),
        });
        let mut hsps = Vec::new();
        let subject_seq = &frame.aa_seq[1..];
        let cells = self.letters.cell_check(self.files);
        let searched = cells
            .table_for(&subject_seq[..subject_seq.len() - 1])
            .and_then(|table| {
                self.prelim_of(q_idx, context, table, past.as_ref())
                    .search_frame(&mut scratch.prelim, subject_seq, frame.frame, &mut hsps)
            })
            .map(|()| hsps);
        *locked(&search.searched_units[unit]) = Some(searched);
        if search.remaining[q_idx].fetch_sub(1, Ordering::AcqRel) == 1 {
            // The rest of the query's search, out of line: the unit's search, whose scan is
            // inlined here, does not take its code, so the scan's registers and stack slots do
            // not depend on the traceback's code. A change there had moved them and made the
            // scan's branches mispredict 3-4 % more (CDD searches 0.9-1.3 % slower; series
            // PR, item PS10e).
            let traced = out_of_line(|| self.finish_query(scratch, q_idx));
            *locked(&search.results[q_idx]) = Some(traced);
        }
        search.unfinished.fetch_sub(1, Ordering::AcqRel) == 1
    }

    /// The preliminary stage of one context of a query (NCBI's frame loop: each context scanned
    /// as a subject with its own cutoffs), which scans `table`; `past` is what its extensions
    /// read past the rows.
    fn prelim_of<'p>(
        &'p self,
        q_idx: usize,
        context: usize,
        table: RpsTable<'p>,
        past: Option<&'p RpsPastRows<'p>>,
    ) -> RpsPrelim<'p> {
        let (run, files, search) = (self.run, self.files, self.search);
        let rows = files.rows();
        let cutoffs = &search.cutoffs[q_idx][context];
        RpsPrelim {
            word: RpsWordParams {
                rows: RpsRows {
                    rows,
                    length: run.concat_length.clamp(0, rows.len() as i32) as usize,
                    past,
                },
                table,
                window: run.window,
                cutoff: cutoffs.word_cutoff,
                dropoff: cutoffs.x_dropoff,
            },
            rows,
            offsets: files.offsets(),
            scores: self.letters.score_check(files),
            concat_length: run.concat_length,
            gap_open: search.gap_open,
            gap_extend: search.gap_extend,
            x_drop_gapped: search.x_drop_gapped,
            hit_cutoff: cutoffs.hit_cutoff,
            karlin: KarlinParams {
                lambda: run.gapped.lambda / search.scale,
                ..run.gapped
            },
            stats: run.queries[q_idx].frames[context].stats(run.gumbel.as_ref()),
            prelim_evalue: run.prelim_evalue,
            prelim_hitlist_size: run.prelim_hitlist_size,
            query_index: q_idx as u32,
            program: run.program,
        }
    }

    /// What the traceback of a query of the volume reads.
    fn traceback(&self) -> RpsTraceback<'_> {
        let (run, files, search) = (self.run, self.files, self.search);
        let redo = run.sbp.filter(|_| run.cbs > 0).map(|sbp| RpsRedoParams {
            files,
            sbp,
            matrix: run.matrix,
            gap_open: files.aux.gap_open,
            gap_extend: files.aux.gap_extend,
            x_drop_final_bits: run.x_drop_final_bits,
            smith_waterman: run.options.use_sw_tback,
            program: run.program,
        });
        RpsTraceback {
            rows: files.rows(),
            offsets: files.offsets(),
            // Only the traceback without the redo reads it (`RpsTraceback::row_after`).
            row_after_rows: redo
                .is_none()
                .then(|| RowAfter::new(files.row_after_rows())),
            letters: self.letters,
            alphabet: files.alphabet,
            scale: search.scale,
            karlin_k: &files.aux.karlin_k,
            gap_open: search.gap_open,
            gap_extend: search.gap_extend,
            x_drop_final: search.x_drop_final,
            set_ups: &search.set_ups,
            matrix: run.matrix,
            gapped: run.gapped,
            expect_value: run.evalue,
            hitlist_size: run.hitlist_size,
            redo,
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:874-891
            lambda_after: search.lambda_after,
            start_lambda: if run.gumbel.is_some() {
                search.lambda_after
            } else {
                run.gapped.lambda
            },
            program: run.program,
        }
    }

    /// The rest of a query's search on this volume, run by the worker that searched its last
    /// context: its contexts' HSPs concatenated in the context order (`Blast_HSPListAppend`
    /// of NCBI's frame loop), the e-values, the reap and the collector (`finish`), then the
    /// traceback. A context whose search failed gives the query its error, the first in the
    /// context order (where NCBI's loop, and the search before PS12s, stopped); else a
    /// combined list that keeps an HSP meets, with `-sum_stats true`, LOSAT's refusal of the
    /// links that NCBI makes in place of the e-values (`sum_stats_refusal`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:844-891
    fn finish_query(&self, scratch: &mut RpsScratch, q_idx: usize) -> Result<RpsTraced> {
        let (run, search) = (self.run, self.search);
        let query = &run.queries[q_idx];
        let none = RpsTraced {
            hit_list: None,
            k_mark: None,
        };
        let mut combined = std::mem::take(&mut scratch.prelim.combined);
        combined.clear();
        let mut failed = None;
        let mut last = 0;
        for unit in search.units_of(q_idx) {
            let searched = locked(&search.searched_units[unit])
                .take()
                .expect("each context of a query is searched before its last one finishes");
            match searched {
                Ok(hsps) if failed.is_none() => combined.extend(hsps),
                Ok(_) => {}
                Err(error) => {
                    failed.get_or_insert(error);
                }
            }
            last = search.units[unit].1;
        }
        // A list that has an HSP here gets e-values, which move Lambda (blast_engine.c:874-891),
        // whether or not they keep it.
        let moved = MovedSetUp::of(&search.set_ups, q_idx).filter(|_| !combined.is_empty());
        let finished = match failed {
            Some(error) => Err(error),
            None if run.options.sum_stats && !combined.is_empty() => {
                Err(sum_stats_refusal(run.program))
            }
            None => Ok(self
                // (It scans nothing.)
                .prelim_of(q_idx, last, RpsTable::EMPTY, None)
                .finish(&mut combined, query.stat_length())),
        };
        combined.clear();
        scratch.prelim.combined = combined;
        let finished = finished?;
        if let Some(set_up) = moved {
            if let Some(refusal) = &set_up.refused {
                return Err(anyhow::anyhow!("{refusal}"));
            }
            set_up.moved.store(true, Ordering::Relaxed);
        }
        let Some(mut lists) = finished else {
            return Ok(none);
        };
        if search.cbs_close {
            lists.cbs_close_trim(run.hitlist_size);
        }
        let mut traced = self.traceback().trace_query(
            lists,
            query,
            q_idx as u32,
            run.gumbel.as_ref(),
            &mut scratch.trace,
        )?;
        if let Some(hit_list) = traced.hit_list.as_mut() {
            if query
                .frames
                .iter()
                .any(|frame| frame.aa_seq_nomask.is_some())
            {
                formatter_identities(hit_list, query, |oid| self.letters.of(oid))?;
            }
            finish_volume_list(
                hit_list,
                run.options.max_hsps_per_subject,
                run.options.query_cov_hsp_perc,
                query,
                run.hitlist_size,
                run.sorts_results,
            );
            crate::algorithm::blastp::hsp::hit_list_to_seqalign_scores(hit_list);
            // The list leaves with an exact array; the one it grew in stays the worker's.
            scratch.trace.keep_exact(hit_list);
        }
        Ok(traced)
    }
}
