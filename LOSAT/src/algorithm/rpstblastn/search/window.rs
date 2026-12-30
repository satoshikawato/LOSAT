//! The searches of a window of query batches (D1 of PS12s): the batches' set-up
//! (`TranslatedRpsSearch::search_window`), each volume's opening (`WindowSearch::open_volume`)
//! and the merge of its results (`WindowMerge::volume`), which `volume_flow` calls.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, OnceLock};

use super::*;
use crate::algorithm::rps_search::engine::volume_flow::{search_volumes, RpsVolumeStart};
use crate::algorithm::rps_search::engine::RpsVolumeResults;
use crate::algorithm::rps_search::volumes::{merge_evalue_absent_refusal, RpsUnit};
use crate::core::psi::PsiScoreBlk;
use crate::seqdb::rps::RpsVolumeFiles;
use crate::utils::threading::SearchPool;

/// What the search of a window keeps for each of its query batches (D1 of PS12s): the values
/// NCBI's search of the batch alone holds (`search_window`).
struct WindowBatch {
    prepared: PreparedQueryBatch,
    /// The SEG intervals of the queries' frames.
    segs: RpsFrameSegs,
    /// The frames' score blocks (`score_block_for`), with the search spaces of the first unit
    /// (`effective_lengths`) where a frame is valid: the statistics that the reports print
    /// (`RpsVolumeSet::first`, as rpsblast's footers).
    parameters: Vec<ContextParameters>,
}

impl WindowBatch {
    /// Whether NCBI searches the batch (`CheckInternalData`): a frame is valid.
    fn valid(&self) -> bool {
        self.parameters.iter().any(|p| p.valid)
    }

    /// The `EffectiveSearchSpace` option that the search of the batch leaves in NCBI's options
    /// handle, which the search strategy's next request and the BLAST archive hold: `-searchsp`
    /// as given, else the last unit's value for its context 0 (`RpsUnits::request_space`, with the
    /// context's Karlin block as its search space reads it); `None` for a batch that no volume
    /// searched (`searched`).
    fn request_space(
        &self,
        searched: bool,
        units: &RpsUnits,
        options: &ResolvedOptions,
        gapped: &KarlinParams,
    ) -> Result<Option<i64>> {
        if !searched {
            return Ok(None);
        }
        if options.effective_search_space != 0 {
            return Ok(Some(options.effective_search_space));
        }
        let Some(context0) = self.parameters.first() else {
            return Ok(None);
        };
        let length = if context0.valid {
            self.prepared.contexts[0].length as i64
        } else {
            0
        };
        let ka = if options.gapped {
            *gapped
        } else {
            context0.ungapped
        };
        units.request_space(length, &ka, PROGRAM).map(Some)
    }

    /// The batch's results (`unsearched_batch` where no volume searched it).
    fn results(self, lists: BatchLists) -> BatchResults {
        let parameters = lists.reported.unwrap_or(self.parameters);
        if !lists.searched {
            return unsearched_batch(&self.prepared, parameters);
        }
        BatchResults {
            query_ordinal: 0,
            in_report_order: false,
            queries: lists
                .hit_lists
                .into_iter()
                .enumerate()
                .map(|(query, list)| blastx_lists(list, query))
                .collect(),
            prepared: self.prepared.x_for_results(),
            parameters,
            search_skipped: false,
            fetched_utf8: None,
            request_space: lists.request_space,
            unlisted_subject_row_throws: lists
                .unlisted
                .as_ref()
                .is_some_and(|unlisted| unlisted.subject_row_throws),
            unlisted: lists
                .unlisted
                .map(|unlisted| unlisted.hsps)
                .unwrap_or_default(),
            shown: Vec::new(),
            gapped_k: lists.gapped_k,
        }
    }
}

/// What the merge of the volumes keeps for each query batch of a window.
struct BatchLists {
    /// Whether a volume searched the batch.
    searched: bool,
    hit_lists: Vec<Option<BlastpHitList>>,
    /// The first unit's statistics where its traceback's set-up moved some
    /// (`RpsVolumeResults::moved_lengths`), which the reports then print.
    reported: Option<Vec<ContextParameters>>,
    /// The `EffectiveSearchSpace` option that the batch's search leaves
    /// (`WindowBatch::request_space`).
    request_space: Option<i64>,
    /// The HSPs of each query's profiles that left its merged list past the formatter's cut
    /// (`report_ordinal_ids`; `BatchResults::unlisted` and `unlisted_subject_row_throws`).
    unlisted: Option<crate::algorithm::rps_search::volumes::Unlisted>,
    /// The queries' footer K with composition-based statistics (`footer_gapped_k`).
    gapped_k: Option<Vec<f64>>,
    /// Whether a merge of the volumes compared a Seq-align without its E-value (`merge_volume`).
    merge_evalue_absent: bool,
}

impl BatchLists {
    fn new(queries: usize) -> Self {
        Self {
            searched: false,
            hit_lists: vec![None; queries],
            reported: None,
            request_space: None,
            unlisted: None,
            gapped_k: None,
            merge_evalue_absent: false,
        }
    }
}

/// The batches of a window that have not failed, and the error of the first that did.
struct LiveBatches {
    /// The batches `[0, count)` have not failed: a failing batch ends the window's search there
    /// (`fail`), as its error ends NCBI's loop.
    count: usize,
    /// The error of the batch `count`, where one failed.
    failed: Option<anyhow::Error>,
}

impl LiveBatches {
    /// `batch`, one of the live ones, fails with `error`: a later batch that failed before is not
    /// reached (NCBI's loop ends here).
    fn fail(&mut self, batch: usize, error: anyhow::Error) {
        debug_assert!(batch < self.count);
        self.count = batch;
        self.failed = Some(error);
    }
}

/// What the volumes' openings read, the same for every volume of the window.
struct WindowSearch<'w> {
    search: &'w TranslatedRpsSearch,
    records: &'w [&'w [FastaRecord]],
    batches: &'w [WindowBatch],
    /// The first unit's lengths (`RpsUnits::eff_lengths`), with which `WindowBatch::parameters`
    /// were computed, and the first batch, if any, where that failed, with its error, which the
    /// first volume's opening takes.
    first_lengths: (i64, i32),
    first_failed: Option<usize>,
    first_error: Mutex<Option<anyhow::Error>>,
    options: &'w ResolvedOptions,
    volumes: &'w RpsVolumeSet<'w>,
    units: &'w RpsUnits,
    setup: &'w RpsVolumeSetup,
    /// The matrix's score block for the redo's matrix information, with composition-based
    /// statistics.
    sbp: Option<&'w PsiScoreBlk>,
    gapped: KarlinParams,
    /// The frames' letters masked for a database of 26 columns (`Blast_MaskUnsupportedAA`), by
    /// batch and context, made when the first such volume opens.
    masked: OnceLock<Vec<Vec<Option<Vec<u8>>>>>,
    /// The batches that had not failed when the last volume was merged.
    live: AtomicUsize,
}

/// What the opening of a volume leaves for its merge.
#[derive(Default)]
struct WindowSetUp {
    /// The first batch whose set-up for the volume failed, with its error.
    failed: Option<(usize, anyhow::Error)>,
    /// The batches that search the volume, in order, and their numbers of queries.
    searching: Vec<usize>,
    spans: Vec<usize>,
    /// The `.aux` Ks of the first volume with composition-based statistics, which the footers'
    /// K reads.
    karlin_k: Vec<f64>,
}

impl WindowSetUp {
    /// The set-up of a volume whose files fail, which the first batch meets.
    fn of_files_error(error: anyhow::Error) -> Self {
        Self {
            failed: Some((0, error)),
            ..Self::default()
        }
    }
}

impl TranslatedRpsSearch {
    /// The searches of a window of query batches (D1 of PS12s), each batch in NCBI's order of
    /// its set-up (`blast_aux_priv.cpp` `BlastSetupPreliminarySearchEx`): the queries
    /// (`prepare_unit_queries`), then for each volume its RPS files (NCBI's errors) and the score
    /// blocks of the frames (`score_block_for`), the batch searched in the volume only where a frame
    /// is valid (NCBI's `CheckInternalData`). A batch without a valid frame keeps BLASTX's
    /// unsearched results: with one volume its queries get the Karlin-Altschul warning, with
    /// several the merge drops the warnings and gives each query an empty alignment set
    /// (`ResolvedOptions::merged_volumes`).
    ///
    /// Each volume is mapped once for every batch of the window, whose queries search it together
    /// (every frame of every query a unit of the run's pool), as NCBI's `CLocalRPSBlast` searches
    /// each batch alone: every value a batch holds (its queries' frames, statistics, masks,
    /// `-qcov_hsp_perc`'s first query, merged lists) is the batch's own. The units of all volumes
    /// are one sequence (`volume_flow`); the volumes are merged in order (`WindowMerge::volume`).
    /// Returns each batch's results or the error NCBI's loop meets first in it (its set-up, then
    /// volume by volume: the files, the search spaces, the volume's refusals (LOSAT's refusal of
    /// `-ungapped`, `check_options`, among them), then the first query in order that fails
    /// (`-sum_stats true` among them); after the volumes, LOSAT's refusal of a profile that the
    /// reports would not find, `report_ordinal_ids`); the batches after the first that fails have
    /// none (`None`). Each volume is a search unit of `units` (`RpsUnits`), whose statistics its
    /// search reads: the frames' search spaces, the Gumbel block and the subject length of the
    /// hit cutoff.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:158-164
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:176-181
    #[allow(clippy::too_many_arguments)]
    pub(super) fn search_window(
        &self,
        batches: &[&[FastaRecord]],
        options: &ResolvedOptions,
        database: &BlastxDatabase,
        volumes: &RpsVolumeSet<'_>,
        units: &RpsUnits,
        setup: &RpsVolumeSetup,
        pool: &SearchPool<'_>,
        workers: &RpsWorkers,
    ) -> Vec<Option<Result<BatchResults>>> {
        let mut outcome: Vec<Option<Result<BatchResults>>> = batches.iter().map(|_| None).collect();
        if batches.is_empty() {
            return outcome;
        }
        // The composition-based statistics mode (`-comp_based_stats`; 1 by default), and with
        // it the matrix's score block for the redo's matrix information (rpsblast's,
        // `rps_hooks::rps_search`), before any batch.
        let gapped = gapped_karlin(options);
        let sbp = if self.search.requested_cbs > 0 {
            match crate::algorithm::rps_search::redo::redo_score_block(
                options.scoring,
                crate::core::psi::KarlinBlk {
                    lambda: gapped.lambda,
                    k: gapped.k,
                    h: gapped.h,
                },
            ) {
                Ok(sbp) => Some(sbp),
                Err(error) => {
                    outcome[0] = Some(Err(error));
                    return outcome;
                }
            }
        } else {
            None
        };
        let mut live = LiveBatches {
            count: batches.len(),
            failed: None,
        };
        let first_lengths = units.eff_lengths(units.first());
        let mut first_failed = None;
        let mut window: Vec<WindowBatch> = Vec::with_capacity(batches.len());
        for (batch, prepared) in prepare_batches(batches, options, pool)
            .into_iter()
            .enumerate()
        {
            let prepared = match prepared {
                Ok(prepared) => prepared,
                Err(error) => {
                    live.fail(batch, RpsBatchError::Setup(error).into());
                    break;
                }
            };
            // With the ideal block of the `.aux`'s matrix, as BLASTX's (`check_ideal`).
            //
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2746-2748
            let mut parameters = score_block_for(&prepared, options.scoring);
            if first_failed.is_none() && parameters.iter().any(|p| p.valid) {
                let (length, count) = first_lengths;
                if let Err(error) =
                    effective_lengths(&prepared, &mut parameters, options, length, count, None)
                {
                    first_failed = Some((batch, error));
                }
            }
            window.push(WindowBatch {
                segs: RpsFrameSegs::new(prepared.contexts.len()),
                prepared,
                parameters,
            });
        }
        let mut lists: Vec<BatchLists> = (window.iter())
            .zip(batches)
            .map(|(_, records)| BatchLists::new(records.len()))
            .collect();
        let (first_failed, first_error) = first_failed.unzip();
        if !window.is_empty() {
            let search = WindowSearch {
                search: self,
                records: batches,
                batches: &window,
                first_lengths,
                first_failed,
                first_error: Mutex::new(first_error),
                options,
                volumes,
                units,
                setup,
                sbp: sbp.as_ref(),
                gapped,
                masked: OnceLock::new(),
                live: AtomicUsize::new(window.len()),
            };
            let mut merge = WindowMerge {
                window: &search,
                live: &mut live,
                lists: &mut lists,
            };
            // (A frame with a valid block has letters.)
            let frames = window.iter().flat_map(|batch| &batch.parameters);
            search_volumes(
                volumes.order.len().min(units.units().len()),
                frames.filter(|p| p.valid).count(),
                pool,
                workers,
                &|position| search.open_volume(position),
                &mut |position, set_up, results| merge.volume(position, set_up, results),
            );
        }
        self.finish_batches(&window, &mut lists, &mut live, database, units, options);
        for (batch, (state, lists)) in window.into_iter().zip(lists).take(live.count).enumerate() {
            outcome[batch] = Some(Ok(state.results(lists)));
        }
        if let Some(error) = live.failed {
            outcome[live.count] = Some(Err(error));
        }
        outcome
    }

    /// The live batches' ends after every volume. The reports look the profiles up by ordinal id
    /// (`report_ordinal_ids`), batch after batch as NCBI's loop reports them: a profile that they
    /// would not find among those they report (the first `-max_target_seqs` of each query's merged
    /// list, `ResolvedOptions::shown_lists`) ends the run at its batch; one past that cut leaves
    /// the list, its HSPs counted (`BatchResults::unlisted`). Then each batch's
    /// `EffectiveSearchSpace` option that its search leaves in the options handle
    /// (`WindowBatch::request_space`). A batch whose merge compared a Seq-align without its E-value
    /// is refused before its reports (`merge_evalue_absent_refusal`).
    fn finish_batches(
        &self,
        window: &[WindowBatch],
        lists: &mut [BatchLists],
        live: &mut LiveBatches,
        database: &BlastxDatabase,
        units: &RpsUnits,
        options: &ResolvedOptions,
    ) {
        let db = database.x_seqdb();
        let gapped = gapped_karlin(options);
        for batch in 0..live.count {
            let lists = &mut lists[batch];
            if lists.merge_evalue_absent {
                live.fail(batch, merge_evalue_absent_refusal(PROGRAM));
                break;
            }
            let checked = report_ordinal_ids(
                db,
                &mut lists.hit_lists,
                options.shown_lists(),
                PROGRAM,
                units.searches_volumes_bare(),
            )
            .and_then(|unlisted| {
                lists.unlisted = unlisted;
                if self.strategy {
                    window[batch].request_space(lists.searched, units, options, &gapped)
                } else {
                    Ok(None)
                }
            });
            match checked {
                Ok(request_space) => lists.request_space = request_space,
                Err(error) => {
                    live.fail(batch, error);
                    break;
                }
            }
        }
    }
}

impl<'w> WindowSearch<'w> {
    /// The volume at `position` of the order, set up for the window's batches that have not
    /// failed: its files, the same for every batch, so that their error is the first batch's
    /// (with composition-based statistics the volume's frequency ratios, `.freq`, open too), then
    /// each batch's set-up in the reader's order (`batch_set_up`).
    fn open_volume(&'w self, position: usize) -> (WindowSetUp, RpsVolumeStart<'w>) {
        let index = self.volumes.order[position];
        let volume = &self.volumes.volumes[index];
        let cbs = self.search.search.requested_cbs > 0;
        let files = match self.setup.reopen(volume, cbs) {
            Ok(Ok(files)) => files,
            Ok(Err(error)) => {
                let text = match error {
                    RpsVolumeError::Files(text) => text,
                    // The `.aux`'s matrix or gap costs fail every query's score block (a query
                    // read past its earlier record's end keeps the failure of its read,
                    // `score_block_message`).
                    RpsVolumeError::ScoreBlock(errors) => {
                        score_block_message(&errors, self.records[0])
                    }
                };
                let error = RpsBatchError::Engine(text).into();
                return (
                    WindowSetUp::of_files_error(error),
                    RpsVolumeStart::Ended(None),
                );
            }
            Err(refusal) => {
                return (
                    WindowSetUp::of_files_error(refusal),
                    RpsVolumeStart::Ended(None),
                );
            }
        };
        let unit = &self.units.units()[position];
        let mut set_up = WindowSetUp::default();
        if position == 0 && cbs {
            set_up.karlin_k = files.aux.karlin_k.clone();
        }
        let masked = self.masked(&files);
        let mut queries = Vec::new();
        // The preliminary stage's lengths where they are not the setup's
        // (`RpsUnits::prelim_lengths`: one volume whose total is negative), and its spaces of
        // every frame of every searching batch's queries, in their order
        // (`RpsRun::prelim_spaces`).
        let prelim_lengths = self
            .units
            .prelim_lengths(unit, self.options.effective_search_space);
        let mut prelim_spaces: Option<Vec<i64>> = prelim_lengths.map(|_| Vec::new());
        for batch in 0..self.live.load(Ordering::Relaxed) {
            let state = &self.batches[batch];
            if !state.valid() {
                continue;
            }
            let own = match self.batch_set_up(position, unit, batch, prelim_lengths) {
                Ok(own) => own,
                Err(error) => {
                    set_up.failed = Some((batch, error));
                    break;
                }
            };
            if let (Some(own), Some(spaces)) = (own.prelim, prelim_spaces.as_mut()) {
                spaces.extend(own.iter().map(|context| context.search_space));
            }
            let start = queries.len();
            queries.extend(frame_queries(
                &state.prepared,
                own.parameters.as_deref().unwrap_or(&state.parameters),
                masked.map_or(&[][..], |masked| &masked[batch][..]),
                &state.segs,
                !crate::blastinput::app::ReportFormat::from_number(i32::from(self.options.outfmt))
                    .is_some_and(crate::blastinput::app::ReportFormat::writes_seqaligns),
            ));
            set_up.searching.push(batch);
            set_up.spans.push(queries.len() - start);
        }
        if set_up.searching.is_empty() {
            return (set_up, RpsVolumeStart::Ended(None));
        }
        let run = self.run(unit, queries, set_up.spans.clone(), prelim_spaces);
        // The volume's search, or LOSAT's refusal of `-ungapped` before any query is searched
        // (`check_options`), which the first batch with a valid frame meets
        // (`RpsRun::refused_volume`). `-sum_stats true` is refused in the search of each query
        // whose preliminary list keeps an HSP (`RpsSearch::sum_stats`), as rpsblast's.
        let start = match self.search.check_options() {
            Ok(()) => {
                let letters = ProfileLetters::new(self.setup, volume, self.volumes.starts[index]);
                RpsVolumeStart::of(run, files, letters)
            }
            Err(refusal) => RpsVolumeStart::Ended(Some(run.refused_volume(refusal))),
        };
        (set_up, start)
    }

    /// The set-up of the batch `batch`, which has a valid frame, for the unit `unit` at
    /// `position`: its search spaces there, then the unit's checks.
    fn batch_set_up(
        &self,
        position: usize,
        unit: &RpsUnit,
        batch: usize,
        prelim_lengths: Option<(i64, i32)>,
    ) -> Result<BatchSetUp> {
        let state = &self.batches[batch];
        let options = self.options;
        let set_up_error = |error| anyhow::Error::from(RpsBatchError::Setup(error));
        let spaces = |(length, count): (i64, i32)| {
            let mut parameters = state.parameters.clone();
            effective_lengths(
                &state.prepared,
                &mut parameters,
                options,
                length,
                count,
                None,
            )
            .map(|()| parameters)
            .map_err(set_up_error)
        };
        // The unit's own search spaces (`RpsUnits::eff_lengths`), computed where they are not the
        // first unit's (in the common case every unit's are the first's).
        let lengths = self.units.eff_lengths(unit);
        let parameters = if lengths != self.first_lengths {
            Some(spaces(lengths)?)
        } else if self.first_failed == Some(batch) {
            // The first volume's opening takes the error, which ends the window's search at this
            // batch: a later volume's, opened ahead, is never read.
            let error = (position == 0).then(|| locked(&self.first_error).take());
            let error = error.flatten().unwrap_or_else(|| {
                anyhow::anyhow!(
                    "LOSAT internal error: {PROGRAM}'s batch failed in the first volume"
                )
            });
            return Err(set_up_error(error));
        } else {
            None
        };
        // The frames' search spaces of the preliminary stage (`RpsRun::prelim_spaces`).
        let prelim = prelim_lengths.map(spaces).transpose()?;
        // The rest of the unit's setup (`BLAST_GapAlignSetUp` after its effective lengths)
        // and its engine's start, the same for every batch: the first batch that searches
        // the unit meets them. A count of 0 without the Gumbel block and a concatenated
        // length NCBI cannot search are LOSAT's refusals (`RpsUnit::check_setup_count`,
        // `check_engine_length`), an average below one letter and the hit-saving
        // parameters of `-sum_stats true` on a negative average NCBI's errors
        // (`RpsUnit::setup_error`, one owner with rpsblast's; review A of D1a-4, MF5;
        // review B, MF1: after the batch's query set-up).
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-987 (cited
        // at `RpsUnit::setup_error`)
        let gumbel_block = options.has_gumbel_block();
        unit.check_setup_count(gumbel_block, PROGRAM)?;
        let sum_stats = self.search.search.sum_stats;
        if let Some(text) = unit.setup_error(gumbel_block, sum_stats, !self.search.ungapped) {
            return Err(set_up_error(anyhow::anyhow!(text)));
        }
        unit.check_engine_length(options.window_size, PROGRAM)?;
        Ok(BatchSetUp { parameters, prelim })
    }

    /// The run of `queries`, batch after batch (`spans`), on the volume of `unit`.
    fn run(
        &self,
        unit: &RpsUnit,
        queries: Vec<RpsQuery<'w>>,
        spans: Vec<usize>,
        prelim_spaces: Option<Vec<i64>>,
    ) -> RpsRun<'w> {
        let options = self.options;
        let cbs = self.search.search.requested_cbs;
        let x_drops = self.search.search.x_drop_bits();
        // The unit's Gumbel block and `avg_subject_length` of the hit cutoff
        // (`RpsUnit::setup_subject_length`, as rpsblast's `cutoff_subject_length`; `None` is
        // NCBI's setup error, which each batch meets before the search, `batch_set_up`).
        let gumbel = gumbel_block(options, self.units.gumbel_length(unit));
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:932-940
        // (The stretch is NCBI's only inside the Gumbel block's branch: blast_parameters.c:922-945.)
        let prelim_evalue = if cbs > 1 && gumbel.is_some() {
            5.0 * options.evalue
        } else {
            options.evalue
        };
        RpsRun {
            queries,
            batches: spans,
            matrix: options.scoring,
            gapped: self.gapped,
            gumbel,
            cutoff_subject_length: unit
                .setup_subject_length(options.has_gumbel_block())
                .unwrap_or(0),
            eff_lengths: self.units.eff_lengths(unit),
            evalue: options.evalue,
            prelim_evalue,
            cbs,
            sbp: self.sbp,
            hitlist_size: options.hitlist_size.max(1) as usize,
            prelim_hitlist_size: crate::algorithm::blastx::results::prelim_hitlist_size(options),
            window: options.window_size,
            // The unit's concatenated length `Lc` (an alias file's `LENGTH` and `NSEQ` over
            // one volume).
            concat_length: unit.concat_length(),
            sorts_results: unit.sorts_results,
            prelim_spaces,
            x_drop_ungapped_bits: x_drops.ungapped,
            x_drop_gapped_bits: x_drops.gapped,
            x_drop_final_bits: x_drops.final_,
            gap_trigger_bits: x_drops.gap_trigger,
            options: &self.search.search,
            program: PROGRAM,
        }
    }

    /// `Blast_MaskUnsupportedAA` of a 26-column database, per batch and frame; `None` for a
    /// database of 28 columns, which masks none.
    fn masked(&self, files: &RpsVolumeFiles) -> Option<&Vec<Vec<Option<Vec<u8>>>>> {
        if files.alphabet >= crate::core::blast_util::BLASTAA_SIZE {
            return None;
        }
        let mask = |batch: &WindowBatch| -> Vec<Option<Vec<u8>>> {
            let prepared = &batch.prepared;
            (prepared.contexts.iter())
                .map(|context| {
                    (context.length > 0).then(|| {
                        let letters = &prepared.sequence_start
                            [context.offset..context.offset + context.length + 2];
                        mask_unsupported_letters(letters, files.alphabet)
                    })?
                })
                .collect()
        };
        Some(
            self.masked
                .get_or_init(|| self.batches.iter().map(mask).collect()),
        )
    }
}

/// A batch's set-up for a volume (`WindowSearch::batch_set_up`).
struct BatchSetUp {
    /// The frames' statistics with the unit's search spaces, where they are not the first unit's
    /// (`WindowBatch::parameters`).
    parameters: Option<Vec<ContextParameters>>,
    /// Those with the preliminary stage's search spaces, where they are not the set-up's.
    prelim: Option<Vec<ContextParameters>>,
}

/// The value of a mutex that a thread which panicked may have held: the panic ends the run.
fn locked<T>(mutex: &Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    mutex
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
}

/// The merge of the window's volumes, in the volumes' order.
struct WindowMerge<'m, 'w> {
    window: &'m WindowSearch<'w>,
    live: &'m mut LiveBatches,
    lists: &'m mut [BatchLists],
}

impl WindowMerge<'_, '_> {
    /// The volume at `position`: each live batch's lists, or its error in NCBI's order: the
    /// volume's files, the batch's set-up, then the volume's search (`RpsVolumeResults::batches`):
    /// the volume's refusal before the cutoffs, which the first batch that searches it meets (the
    /// batches of `WindowSetUp::searching` have a valid frame), the first refusal of its queries'
    /// cutoffs, then the first error of its queries' searches in query order. The batches before
    /// a failing one still set up the later volumes, whose NCBI errors they meet first (review of
    /// PS12s, B1); a batch that failed in a volume before this one is not read here. False once no
    /// batch is live.
    fn volume(
        &mut self,
        position: usize,
        set_up: WindowSetUp,
        results: Option<RpsVolumeResults>,
    ) -> bool {
        if let Some((batch, error)) = set_up.failed.filter(|(batch, _)| *batch < self.live.count) {
            self.live.fail(batch, error);
        }
        if let Some(results) = results {
            let moved_lengths = results.moved_lengths().to_vec();
            // The run's queries of the batches before.
            let mut before = 0;
            let batches = results.batches(&set_up.spans);
            for (&batch, traced) in set_up.searching.iter().zip(batches) {
                if batch >= self.live.count {
                    break;
                }
                let traced = match traced {
                    Ok(traced) => traced,
                    Err(error) => {
                        self.live.fail(batch, error);
                        break;
                    }
                };
                // The query with the effective lengths of the batch's traceback set-up at the moved
                // Lambda (`RpsVolumeResults::moved_lengths`).
                let queries = before..before + traced.len();
                before = queries.end;
                let moved = (moved_lengths.iter())
                    .find(|moved| queries.contains(&moved.query))
                    .map(|moved| (moved.query - queries.start, moved));
                self.batch(position, batch, traced, moved, &set_up.karlin_k);
            }
        }
        self.window.live.store(self.live.count, Ordering::Relaxed);
        self.live.count > 0
    }

    /// The lists of the batch `batch` of the volume at `position`, with its moved effective
    /// lengths, merged into its lists of the volumes before.
    fn batch(
        &mut self,
        position: usize,
        batch: usize,
        traced: Vec<RpsTraced>,
        moved: Option<(usize, &MovedLengths)>,
        karlin_k: &[f64],
    ) {
        let WindowSearch {
            batches,
            volumes,
            search,
            gapped,
            ..
        } = self.window;
        let start = volumes.starts[volumes.order[position]];
        let k_marks: Vec<Option<u32>> = traced.iter().map(|traced| traced.k_mark).collect();
        let lists: Vec<Option<BlastpHitList>> = traced
            .into_iter()
            .map(|traced| {
                let mut list = traced.hit_list;
                if let Some(list) = list.as_mut() {
                    // (The volume's search left the list with exactly its count,
                    // `RpsTraceScratch::keep_exact`.)
                    shift_ordinal_ids(list, start);
                }
                list
            })
            .collect();
        let state = &mut self.lists[batch];
        state.searched = true;
        if position > 0 {
            // A merge that compared a Seq-align without its E-value refuses the batch
            // after its searches of every volume (`merge_evalue_absent_refusal`).
            if merge_volume(&mut state.hit_lists, lists).is_some() {
                state.merge_evalue_absent = true;
            }
            return;
        }
        state.hit_lists = lists;
        let parameters = &batches[batch].parameters;
        if let Some((query, moved)) = moved {
            let mut reported = parameters.clone();
            let context = &mut reported[query * NUM_FRAMES + moved.context];
            context.search_space = moved.lengths.eff_searchsp;
            context.length_adjustment = moved.lengths.length_adjustment;
            state.reported = Some(reported);
        }
        // The K of the footers: volume 0's marks and `.aux` Ks, as rpsblast's
        // (`thread_results[0]`).
        if search.search.requested_cbs > 0 {
            state.gapped_k = Some(footer_gapped_k(
                &k_marks,
                karlin_k,
                gapped.k,
                parameters[0].valid,
            ));
        }
    }
}
