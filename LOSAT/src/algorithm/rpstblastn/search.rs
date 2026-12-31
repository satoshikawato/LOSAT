//! RPSTBLASTN's search of BLASTX's query batches (series PR, item PS12a, DECISIONS 38 D1): the six
//! frames of each nucleotide query, set up as BLASTX sets them up (`prepare_unit_queries`: frames,
//! strands, genetic codes, masks, `-query_loc`; `score_block_for` and `effective_lengths`: the frames'
//! Karlin-Altschul blocks and search spaces), are the "subjects" of the reversed RPS search
//! (`rps_search::translated`); its final HSPs become BLASTX's results (`blastx_lists`), which
//! BLASTX's reports write. The search takes the place of BLASTX's own (`RpsTblastnSearch`).
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:191-209

mod window;

use std::io::Write;
use std::sync::Arc;

use anyhow::{bail, Result};

use crate::algorithm::blastp::hsp::{BlastpHitList, BlastpHsp};
use crate::algorithm::blastx::args::{ResolvedOptions, RpsTblastnSearch};
use crate::algorithm::blastx::database::BlastxDatabase;
use crate::algorithm::blastx::input::FastaRecord;
use crate::algorithm::blastx::native::{engine, BatchRender, QueryBatchReader};
use crate::algorithm::blastx::parameters::{
    effective_lengths, gapped_karlin, gumbel_block, score_block_for, ContextParameters,
};
use crate::algorithm::blastx::preliminary::PreliminaryHsp;
use crate::algorithm::blastx::query_setup::{
    prepare_unit_queries, score_block_message, PreparedQueryBatch,
};
use crate::algorithm::blastx::results::{Hsp, HspList};
use crate::algorithm::blastx::runtime::BatchResults;
use crate::algorithm::rps_search::engine::{
    batch_gapped_k, MovedLengths, RpsFrame, RpsFrameSegs, RpsQuery, RpsRun, RpsSearch, RpsWorkers,
    NUM_FRAMES,
};
use crate::algorithm::rps_search::scoring::RpsScoring;
use crate::algorithm::rps_search::traceback::RpsTraced;
use crate::algorithm::rps_search::volumes::{
    mask_unsupported_letters, merge_volume, report_ordinal_ids, shift_ordinal_ids, ProfileLetters,
    RpsUnits, RpsVolumeError, RpsVolumeSet, RpsVolumeSetup,
};
use crate::config::ProteinScoringSpec;
use crate::core::blast_util::frame_to_context;
use crate::stats::KarlinParams;

/// The program of LOSAT's refusals.
const PROGRAM: &str = "RPSTBLASTN";

/// The RPS search of an RPSTBLASTN run: `RpsSearch` (rpsblast's options of the RPS engine),
/// `-ungapped`, and what the run's database tells (`for_database`). The formatting options are
/// BLASTX's (`BlastxArgs::formatting`; `ResolvedOptions::report_sort` keeps NCBI's no-sort).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct TranslatedRpsSearch {
    pub(crate) search: RpsSearch,
    /// `-ungapped` (with composition-based statistics 0: NCBI's options error at the others is
    /// BLASTX's `resolve`).
    pub(crate) ungapped: bool,
    /// Whether the database has several volumes, whose results NCBI merges
    /// (`RpsTblastnSearch::merges_volumes`); set by `for_database`.
    pub(crate) several_volumes: bool,
    /// The volumes' matrix and gap costs as their set-up read them (`RpsVolumeSetup::costs`), for
    /// the requests of the archive and of the search strategy (`handle_sets`); set by `for_database`
    /// of a run that writes one.
    pub(crate) costs: Option<(String, i32, i32)>,
    /// The database length that `x_AdjustDbSize` writes into the options handle
    /// (`RpsUnits::strategy_db_length`), for the same requests; set with `costs`.
    pub(crate) strategy_db_length: Option<i64>,
    /// The search units of the database and their statistics (`RpsUnits`), set by
    /// `for_database`.
    pub(crate) units: Option<RpsUnits>,
    /// Whether the run writes a BLAST archive or a search strategy, the readers of each batch's
    /// `EffectiveSearchSpace` option (`WindowBatch::request_space`); set by `for_database`.
    pub(crate) strategy: bool,
    /// The set-up that checked the volumes in `for_database` (series PR, item PS12m): the run
    /// maps them again for each batch with it (`RpsVolumeSetup::reopen`), which keeps what
    /// the batches have checked of them; set by `for_database`.
    pub(crate) setup: Option<Arc<RpsVolumeSetup>>,
}

impl RpsTblastnSearch for TranslatedRpsSearch {
    fn take_scoring(
        &self,
        options: &mut ResolvedOptions,
        database: &BlastxDatabase,
        matrix_search: &crate::blastinput::ncbi_environment::MatrixSearch,
    ) -> Arc<dyn RpsTblastnSearch> {
        if let Some(scoring) = RpsScoring::of_database(database.x_seqdb(), PROGRAM) {
            options.matrix_bytes = scoring.name.as_bytes().to_vec();
            options.matrix = scoring.name;
            options.scoring = scoring.spec.matrix;
            options.gap_open = scoring.spec.gap_open;
            options.gap_extend = scoring.spec.gap_extend;
        }
        let mut search = self.clone();
        search.search.matrix_search = matrix_search.clone();
        Arc::new(search)
    }

    fn for_database(
        &self,
        options: &ResolvedOptions,
        database: Option<&BlastxDatabase>,
        requests: bool,
    ) -> Result<Arc<dyn RpsTblastnSearch>> {
        let Some(database) = database else {
            bail!("a search without -db is not supported by LOSAT's {PROGRAM}");
        };
        // The search units and their statistics (one owner with rpsblast's, line RG D1a-4),
        // whose refusals come at each unit's search of a batch (`search_window`).
        let units = RpsUnits::of(
            database.x_seqdb(),
            database.statistics(),
            options.effective_search_space,
            options.db_length,
            PROGRAM,
        )?;
        let strategy_db_length = requests.then(|| units.strategy_db_length()).flatten();
        // LOSAT's refusals of what the opening of the volumes' files reads come before the first
        // byte, as rpsblast's do (those of a profile's scores and of a lookup table's hits come in
        // the search of the batch that meets them, `rps_search::{score_check, cell_check}`);
        // NCBI's own errors of the files stay where NCBI's search of a batch raises them, as
        // LOSAT's refusal of `-ungapped` does (`search_window`, `check_options`).
        let volumes = RpsVolumeSet::with_order(database.x_seqdb(), units.order().to_vec());
        let mut setup = RpsVolumeSetup::new(PROGRAM)
            .with_scoring(
                &self.search.matrix_search,
                ProteinScoringSpec {
                    matrix: options.scoring,
                    gap_open: options.gap_open,
                    gap_extend: options.gap_extend,
                },
            )
            .with_database(database.name(), volumes.volumes.len(), false);
        // The files open as each batch's set-up opens them (`search_window`'s `reopen`): with
        // composition-based statistics the `.freq` file too, in NCBI's order.
        for &index in &volumes.order {
            // (NCBI's own error of the files: met again where a batch's search opens them.)
            let _ = setup.check(&volumes.volumes[index], self.search.requested_cbs > 0)?;
        }
        // The volumes' costs are read for the requests of the archive and of the search strategy only (`handle_sets`;
        // after volume files that failed NCBI's checks, `costs` opens the first volume's again).
        let costs = requests.then(|| setup.costs(volumes.first())).flatten();
        Ok(Arc::new(Self {
            several_volumes: volumes.order.len() > 1,
            costs,
            strategy_db_length,
            units: Some(units),
            strategy: requests,
            setup: Some(Arc::new(setup)),
            ..self.clone()
        }))
    }

    fn run_query_batches(
        &self,
        options: &ResolvedOptions,
        database: Option<&BlastxDatabase>,
        read: &mut QueryBatchReader<'_>,
        (diagnostics, archive): (
            &mut dyn Write,
            Option<&crate::report::archive::ArchiveHandle>,
        ),
        search_error: &dyn Fn(anyhow::Error) -> anyhow::Error,
        render: &mut BatchRender<'_>,
        take: &mut dyn FnMut(&mut dyn Write, &[FastaRecord], usize) -> Result<()>,
    ) -> Result<usize> {
        let Some(database) = database else {
            bail!("a search without -db is not supported by LOSAT's {PROGRAM}");
        };
        // The queries of the batches replayed so far: each batch's search strategy request and
        // render take the number before it.
        let processed = std::cell::Cell::new(0usize);
        let diagnostics = std::cell::RefCell::new(diagnostics);
        let (Some(units), Some(setup)) = (self.units.as_ref(), self.setup.as_deref()) else {
            bail!("LOSAT internal error: {PROGRAM}'s query batches are searched before its database is set up");
        };
        let volumes = RpsVolumeSet::with_order(database.x_seqdb(), units.order().to_vec());
        // `-num_threads 0`: one thread for each volume (NCBI's "auto", as rpsblast's).
        let threads = if self.search.auto_threads {
            volumes.order.len()
        } else {
            usize::try_from(options.num_threads.max(1)).unwrap_or(1)
        };
        // The letters the reader reads ahead of the searches (D1 of PS12s): four reader batches
        // (`BATCH_SIZE` letters each, NCBI's batch size of rpstblastn by default) for each
        // thread. The bound only sets how far the reader reads ahead: every input and thread
        // count takes the same path, and a long record, a batch of its own, makes a window of at
        // most the bound plus that batch. (`native::run` refused a `BATCH_SIZE` it cannot read.)
        let batch_size = crate::blastinput::app::query_batch_size(
            crate::algorithm::blastx::query_setup::RPSTBLASTN_BATCH_SIZE as u32,
        )? as usize;
        let bound = batch_size.saturating_mul(threads).saturating_mul(4);
        crate::utils::threading::x_with_search_pool_local(threads, PROGRAM, |pool| {
            // The workers' scratch, kept from window to window and volume to volume
            // (`RpsWorkers`).
            let workers = RpsWorkers::new(pool.threads());
            let window = std::cell::RefCell::new(RpsWindow::default());
            let failed = std::cell::Cell::new(false);
            // The window's batches searched together (`search_window`), then its events
            // replayed in the reader's order (`replay`): what NCBI's one-batch loop writes, in
            // its order, up to the first batch that fails, which ends the run with its error.
            // Each batch's search strategy request (`take`, `-export_search_strategy`) is
            // written in the replay, before the batch's report or error, as NCBI writes it
            // before the batch's search (`SaveSearchStrategy`, cited in the module's header):
            // after the batches before it are reported (their search spaces, which the request
            // holds, `StrategyExport::note_searched`), and none for a batch after one that fails.
            // NCBI's posts of the bytes replaced in it go to the diagnostics there, after the
            // batch's reader messages (its `Warn` events, replayed before it; K4b-2 of line RG).
            let mut flush = || -> Result<()> {
                let events = std::mem::take(&mut *window.borrow_mut()).events;
                let batches: Vec<&[FastaRecord]> = events
                    .iter()
                    .filter_map(|event| match event {
                        RpsEvent::Batch(queries) => Some(queries.as_slice()),
                        RpsEvent::Warn(_) => None,
                    })
                    .collect();
                let searched = self.search_window(
                    &batches, options, database, &volumes, units, setup, pool, &workers,
                );
                replay(
                    &events,
                    searched,
                    &mut |bytes| Ok(diagnostics.borrow_mut().write_all(bytes)?),
                    &mut |queries| take(&mut **diagnostics.borrow_mut(), queries, processed.get()),
                    &mut |queries, results| {
                        // The window's searches are done: the pool is free to format the batch's
                        // reports.
                        render(
                            &mut **diagnostics.borrow_mut(),
                            queries,
                            &mut vec![results],
                            processed.get(),
                            Some(pool),
                        )?;
                        processed.set(processed.get() + queries.len());
                        Ok(())
                    },
                    &mut || {
                        // What the batch's RPS search wrote before its error.
                        database
                            .rps_failed_read_posts()
                            .write(&mut **diagnostics.borrow_mut(), archive)?;
                        Ok(())
                    },
                )
                .map_err(|error| match error.downcast::<RpsBatchError>() {
                    // NCBI's errors of the set-up of the batch (`BLAST engine error`).
                    Ok(RpsBatchError::Setup(error)) => search_error(error),
                    Ok(RpsBatchError::Engine(text)) => crate::blastinput::app::engine_error(text),
                    Err(error) => error,
                })
                .inspect_err(|_| failed.set(true))
            };
            let read_result = read(
                &mut |queries| {
                    // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
                    // (After the batches before it, which NCBI's loop has written.)
                    if queries.is_empty() {
                        flush()?;
                        return Err(engine("Empty CBlastQueryVector"));
                    }
                    let full = {
                        let mut window = window.borrow_mut();
                        window.letters = queries.iter().fold(window.letters, |sum, q| {
                            sum.saturating_add(q.sequence.len())
                        });
                        window.events.push(RpsEvent::Batch(queries.to_vec()));
                        window.letters >= bound
                    };
                    if full {
                        flush()?;
                    }
                    Ok(())
                },
                &mut |bytes: &[u8]| {
                    window
                        .borrow_mut()
                        .events
                        .push(RpsEvent::Warn(bytes.to_vec()));
                    Ok(())
                },
            );
            // What the reader delivered before its end or its error, searched and replayed
            // before that error; nothing after a batch that failed.
            if !failed.get() {
                flush()?;
            }
            read_result
        })?;
        Ok(processed.get())
    }

    fn merges_volumes(&self) -> bool {
        self.several_volumes
    }

    fn handle_sets(&self) -> Vec<crate::report::archive::options::Param> {
        crate::algorithm::rps_search::volumes::search_sets(
            self.strategy_db_length,
            self.costs.clone(),
        )
    }
}

/// What ends the search of a query batch besides LOSAT's refusals: NCBI's error of the batch's
/// set-up (BLASTX's, `prepare_unit_queries`), or NCBI's engine error with its text.
#[derive(Debug)]
enum RpsBatchError {
    Setup(anyhow::Error),
    Engine(Vec<u8>),
}

impl std::fmt::Display for RpsBatchError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Setup(error) => write!(f, "{error}"),
            Self::Engine(text) => f.write_str(&String::from_utf8_lossy(text)),
        }
    }
}

impl std::error::Error for RpsBatchError {}

impl TranslatedRpsSearch {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1108-1124
    /// LOSAT's refusal of `-ungapped` (without composition-based statistics: NCBI's options error
    /// with them). NCBI BLAST+ 2.17.0's traceback of an RPS search reads the gapped Karlin blocks
    /// of the batch's score block, which an ungapped search does not make (DECISIONS 38 D3: every
    /// probed query segfaults after the search, valgrind: a read at address 0 in
    /// `BLAST_ComputeTraceback_MT`): it fails in every batch it searches, with HSPs or without,
    /// before it reads one. The refusal comes where the first volume's search of the first batch
    /// with a valid frame would start (`search_window`, `RpsRun::refused_volume`), after the
    /// reports of the batches before, as NCBI searches no batch without a valid frame
    /// (`CheckInternalData`): a run without a valid frame is not refused.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177
    pub(crate) fn check_options(&self) -> Result<()> {
        if self.ungapped {
            bail!("{}", crate::cli::run_refusal(PROGRAM, "ungapped"));
        }
        Ok(())
    }
}

/// One of the reader's events held in a window (`run_query_batches`, D1 of PS12s): a warning as
/// its bytes, a query batch as a copy of its records.
enum RpsEvent {
    Warn(Vec<u8>),
    Batch(Vec<FastaRecord>),
}

/// The reader's events not yet searched and written, and the letters of their batches.
#[derive(Default)]
struct RpsWindow {
    events: Vec<RpsEvent>,
    letters: usize,
}

/// The events of a window in the reader's order (D1 of PS12s): each warning written (`warn`),
/// each batch's search strategy request taken (`take`), then its results reported (`report`)
/// with its records, from `searched` (one entry per batch, `search_window`); a batch that failed
/// ends the replay with its error, after its request, the events before it and what NCBI's
/// search of it wrote before the error (`failed`), as it ended NCBI's loop of one batch at a
/// time.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:193-208
fn replay<T>(
    events: &[RpsEvent],
    searched: Vec<Option<Result<T>>>,
    warn: &mut dyn FnMut(&[u8]) -> Result<()>,
    take: &mut dyn FnMut(&[FastaRecord]) -> Result<()>,
    report: &mut dyn FnMut(&[FastaRecord], T) -> Result<()>,
    failed: &mut dyn FnMut() -> Result<()>,
) -> Result<()> {
    let mut searched = searched.into_iter();
    for event in events {
        match event {
            RpsEvent::Warn(bytes) => warn(bytes)?,
            RpsEvent::Batch(queries) => {
                // The batch's request, before its search's result or error is looked at.
                take(queries)?;
                let results = match searched
                    .next()
                    .flatten()
                    .expect("each batch up to the first that failed is searched")
                {
                    Ok(results) => results,
                    Err(error) => {
                        failed()?;
                        return Err(error);
                    }
                };
                report(queries, results)?;
            }
        }
    }
    Ok(())
}

/// The gapped K of the footers of a batch's queries with composition-based statistics: the
/// redo of each list writes `kbp_gap[0]`, and the stream of a translated query's lists reads
/// them by ordinal id (`stream_lists`), so the batch's highest mark leaves it
/// (`RpsTraced::k_mark`, `batch_gapped_k` of the batch). Only a footer that reads `kbp_gap[0]`
/// shows it: the first query's, where its first valid context is 0 (frame +1,
/// `first_frame_valid`); every other footer shows the table's K `table_k`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-104
fn footer_gapped_k(
    k_marks: &[Option<u32>],
    karlin_k: &[f64],
    table_k: f64,
    first_frame_valid: bool,
) -> Vec<f64> {
    if !first_frame_valid {
        return vec![table_k; k_marks.len()];
    }
    batch_gapped_k(&[0..k_marks.len()], k_marks, karlin_k, table_k, false)
}

/// Each batch of a window prepared (`prepare_batch`), the batches at the same time on the run's
/// pool; each batch's result is its own.
fn prepare_batches(
    batches: &[&[FastaRecord]],
    options: &ResolvedOptions,
    pool: &crate::utils::threading::SearchPool<'_>,
) -> Vec<Result<PreparedQueryBatch>> {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if pool.enabled() && pool.threads() > 1 {
        use rayon::prelude::*;
        return pool.install(|| {
            batches
                .par_iter()
                .with_max_len(1)
                .map(|queries| prepare_batch(queries, options))
                .collect()
        });
    }
    let _ = pool;
    batches
        .iter()
        .map(|queries| prepare_batch(queries, options))
        .collect()
}

/// A batch's set-up before its RPS structures: the query splitter's `CHUNK_SIZE`, then the
/// queries (`prepare_unit_queries`: frames, masks, `-query_loc`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:59-61
/// NCBI reads it in the set-up of every query batch (`CQuerySplitter`), before its RPS
/// structures; RPSTBLASTN never splits a query (`split_query_aux_priv.cpp:88`), so a value it
/// reads changes nothing, and one it cannot convert is its `CStringException`
/// (`app::read_query_split_variable`), which the batch's error frame passes on as it is
/// (`native::database_search_error`): the first batch stops here, after the outfmt 0 prolog,
/// the messages of its records and its search strategy request (`replay`).
fn prepare_batch(queries: &[FastaRecord], options: &ResolvedOptions) -> Result<PreparedQueryBatch> {
    crate::blastinput::app::read_query_split_variable("CHUNK_SIZE")?;
    prepare_unit_queries(queries, None, options)
}

/// The results of a batch that is not searched: no list for any query, BLASTX's unsearched
/// batch (its reports warn for each query, unless the run merges volumes).
fn unsearched_batch(
    prepared: &PreparedQueryBatch,
    parameters: Vec<ContextParameters>,
) -> BatchResults {
    BatchResults {
        query_ordinal: 0,
        in_report_order: false,
        queries: vec![Vec::new(); prepared.original_lengths.len()],
        prepared: prepared.x_for_results(),
        parameters,
        search_skipped: true,
        fetched_utf8: None,
        request_space: None,
        unlisted: Vec::new(),
        unlisted_subject_row_throws: false,
        shown: Vec::new(),
        gapped_k: None,
    }
}

/// The frames of each query of a prepared batch as the RPS engine reads them, with the
/// statistics of their contexts (`score_block_for`, `effective_lengths`): BLASTX's layout of
/// `sequence_start` holds each frame with letters between two sentinels at its context's offset;
/// `masked` holds a frame's letters where a 26-column database masks some
/// (`mask_unsupported_letters`; empty where no frame has any masked); `segs` the SEG intervals of each context. `-qcov_hsp_perc` reads
/// the batch's first query's frames.
/// `recount_identities` is false for the Seq-aligns as they are (outfmt 8, 9, 11, 12:
/// `ReportFormat::writes_seqaligns`), which show the traceback's counts on the searched letters,
/// not the formatter's counts on the letters as read (`traceback::formatter_identities`).
pub(crate) fn frame_queries<'a>(
    prepared: &'a PreparedQueryBatch,
    parameters: &[ContextParameters],
    masked: &'a [Option<Vec<u8>>],
    segs: &'a RpsFrameSegs,
    recount_identities: bool,
) -> Vec<RpsQuery<'a>> {
    let frame = |context: usize| -> RpsFrame<'a> {
        let c = &prepared.contexts[context];
        let p = &parameters[context];
        let letters = |buffer: &'a [u8]| -> &'a [u8] {
            if c.length == 0 {
                &[]
            } else {
                &buffer[c.offset..c.offset + c.length + 2]
            }
        };
        let searched = letters(&prepared.sequence_start);
        let nomask = letters(&prepared.sequence_start_nomask);
        let aa_seq = (masked.get(context).and_then(Option::as_deref)).unwrap_or(searched);
        RpsFrame {
            frame: c.frame,
            aa_seq,
            aa_seq_nomask: (recount_identities && nomask != aa_seq).then_some(nomask),
            valid: p.valid && c.length > 0,
            kbp_std: p.ungapped,
            search_space: p.search_space,
            first_query_length: prepared.contexts[context % NUM_FRAMES].length,
        }
    };
    let batch_kbp = parameters
        .iter()
        .find(|p| p.valid)
        .map_or_else(KarlinParams::default, |p| p.ungapped);
    (0..prepared.original_lengths.len())
        .map(|query| RpsQuery {
            frames: (0..NUM_FRAMES)
                .map(|i| frame(query * NUM_FRAMES + i))
                .collect(),
            batch_kbp,
            segs: segs.frames_of(query),
        })
        .collect()
}

/// An RPS final HSP as BLASTX's results hold it: the roles are back (the query side is the
/// user query's frame, in protein letters; the subject side the profile's consensus), so the
/// coordinates become BLASTX's 0-based half-open ones on the frame and the profile, the context
/// is the query's frame context, and the scores, the e-value, the counts, the edit script and
/// the composition-based method are the traceback's. The ends stay the HSP's, which NCBI's sort
/// before the Seq-aligns reads; the reports print the Seq-align's (`Hsp::seqalign_ends`).
fn blastx_hsp(hsp: &BlastpHsp, query_index: usize) -> Hsp {
    let to_i32 = |value: usize| i32::try_from(value).expect("a position below 2^31");
    Hsp {
        hsp: PreliminaryHsp {
            context: query_index * NUM_FRAMES + frame_to_context(hsp.query_frame),
            frame: hsp.query_frame as i8,
            score: hsp.raw_score,
            q_start: to_i32(hsp.q_start) - 1,
            q_end: to_i32(hsp.q_end),
            q_gapped_start: hsp.gapped_q_start,
            s_start: to_i32(hsp.s_start) - 1,
            s_end: to_i32(hsp.s_end),
            s_gapped_start: hsp.gapped_s_start,
        },
        // No sum statistics (`do_sum_stats` is FALSE for RPSTBLASTN): no linked set.
        num: 0,
        evalue: hsp.e_value,
        bit_score: hsp.bit_score,
        identity: hsp.num_ident,
        positive: hsp.num_positives,
        edit_script: hsp.gap_info.clone().unwrap_or_default(),
        composition_method: i32::from(hsp.comp_adjustment_method),
        query_left_out: 0,
    }
}

/// A query's final hit list as BLASTX's results: one list per profile in the hit list's order,
/// each with its HSPs in their order, named by the profile's ordinal id in the database.
fn blastx_lists(hit_list: Option<BlastpHitList>, query_index: usize) -> Vec<HspList> {
    let Some(hit_list) = hit_list else {
        return Vec::new();
    };
    hit_list
        .hsplist_array
        .into_iter()
        .take(hit_list.hsplist_count)
        .filter(|list| !list.hsps.is_empty())
        .map(|list| {
            let mut converted = HspList {
                query_index,
                oid: list.oid as usize,
                hsps: list
                    .hsps
                    .iter()
                    .map(|hsp| blastx_hsp(hsp, query_index))
                    .collect(),
                best_evalue: list.best_evalue,
            };
            converted.refresh();
            converted
        })
        .collect()
}

#[cfg(test)]
#[path = "search_tests.rs"]
mod tests;
