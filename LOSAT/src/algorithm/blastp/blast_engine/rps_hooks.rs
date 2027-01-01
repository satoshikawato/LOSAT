//! The stages of an rpsblast search (series PR, item PS11a) that differ from blastp's, called
//! once per run from `search_cli` and once per call from `run_call` (the run's queries, or a block
//! of their batches, `x_query_blocks.rs`) when the search is RPS-BLAST's
//! (`ResolvedBlastpArgs::rps_search`): the check of the database's frequency ratios, the queries'
//! contexts, and the whole RPS search (`algorithm::rps_search`) into the final hit lists, whose
//! subjects are the profiles' consensus sequences of the database. blastp's driver does the rest
//! (the query batches, the database's statistics, the reports). Every function is out of line
//! and cold: blastp's default path only tests `rps_search`.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:129-141

use crate::wording::ENGINE_ERROR;
use anyhow::{bail, Result};

use super::{database, BlastpRuntimeLookup};
use crate::algorithm::blastp::args::{BlastpCompositionMode, ResolvedBlastpArgs};
use crate::algorithm::blastp::hsp::BlastpHitList;
use crate::algorithm::rps_search::engine::{
    batch_gapped_k, RpsFrame, RpsQuery, RpsRun, RpsSearch, RpsWorkers,
};
use crate::algorithm::rps_search::scoring::RpsScoring;
use crate::algorithm::rps_search::volumes::{
    mask_unsupported_letters, merge_volume, report_ordinal_ids, shift_ordinal_ids, ProfileLetters,
    RpsUnits, RpsVolumeError, RpsVolumeSet, RpsVolumeSetup,
};
use crate::algorithm::tblastx::lookup::{
    prepare_blosum62_lookup_query_for_word_size, prepare_matrix_lookup_query_for_word_size,
    QueryContext,
};
use crate::algorithm::tblastx::translation::QueryFrame;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::query_batch::QueryScopesFrom;
use crate::config::ScoringMatrix;
use crate::stats::setup::ContextEffLengths;
use crate::stats::KarlinParams;

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:158-164
/// The error of the RPS files that NCBI reports itself (`BLAST engine error: <text>`, exit
/// status 3): a volume's files that cannot be mapped or read, or the score block of an `.aux`
/// without a matrix name (review B of PS12a, N4). NCBI sets up every volume's files in the first
/// batch's set-up (`BlastSetupPreliminarySearchEx`, before `CheckInternalData` looks at the
/// batch's queries), so the error is the first batch's whatever its queries' validity, after
/// what that batch writes before (`preliminary_search_error`; series PR, item PS12f, review S1).
#[derive(Debug)]
pub(super) struct RpsEngineError(pub(super) Vec<u8>);

impl std::fmt::Display for RpsEngineError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{ENGINE_ERROR} {}", String::from_utf8_lossy(&self.0))
    }
}

impl std::error::Error for RpsEngineError {}

/// `CheckForFreqRatioFile`: with composition-based statistics, each database name of `-db` whose
/// first volume has no `.freq` file (none that is a regular file) gets NCBI's warning and the
/// search runs without them (`args.comp_based_stats` becomes mode 0). Only the first volume of
/// each name is looked at: a later volume without `.freq` fails inside the search
/// (`RpsVolumeFiles::open_freq`).
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:807-840
#[cold]
#[inline(never)]
pub(super) fn check_freq_ratio_file(
    args: &mut ResolvedBlastpArgs,
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
    diagnostics: &mut dyn std::io::Write,
) -> Result<()> {
    if !args.comp_based_stats.is_enabled() {
        return Ok(());
    }
    let Some(name) = args.db.as_deref() else {
        return Ok(());
    };
    let path = crate::seqdb::SearchPath::from_environment(settings.blastdb.as_deref());
    let mut failed: Vec<&[u8]> = Vec::new();
    for db in name.split(|&byte| byte == b' ').filter(|db| !db.is_empty()) {
        let volumes =
            crate::seqdb::SeqDb::volume_and_alias_paths(db, crate::seqdb::SeqType::Protein, &path)
                .ok()
                .map(|(volumes, _)| volumes)
                .filter(|volumes| !volumes.is_empty())
                .ok_or_else(|| {
                    crate::blastinput::app::engine_error("Cannot retrieve path to RPS database")
                })?;
        // NCBI reference (598d8ae6): c++/include/corelib/ncbifile.hpp:4038-4042
        // `CFile::Exists` is `IsFile`: a `.freq` that is not a regular file (a directory) has
        // no frequency ratios either.
        let freq = [volumes[0].as_slice(), b".freq"].concat();
        if !crate::seqdb::alias::exists(&crate::utils::os_bytes::path_of_bytes(&freq)) {
            failed.push(db);
        }
    }
    if failed.is_empty() {
        return Ok(());
    }
    args.comp_based_stats.mode =
        crate::algorithm::blastp::args::BlastpCompositionMode::NoCompositionBasedStats;
    let mut warning = b"Warning: [rpsblast] ".to_vec();
    for (idx, db) in failed.iter().enumerate() {
        if idx > 0 {
            warning.extend_from_slice(b", ");
        }
        warning.extend_from_slice(db);
    }
    warning.extend_from_slice(
        b" contain(s) no freq ratios needed for composition-based statistics.\nRPSBLAST will be run without composition-based statistics.\n",
    );
    match &args.archive {
        Some(handle) => handle.write_warning(diagnostics, &warning)?,
        None => diagnostics.write_all(&warning)?,
    }
    Ok(())
}

/// What rpsblast sets in the options handle that the requests of the archive and of the search
/// strategy hold
/// (`report::archive::OptionsHandle::set_search_sets`): before the batches, the composition-based
/// statistics that `check_freq_ratio_file` turned off (NCBI's `SetCompositionBasedStats` in place:
/// `CompositionBasedStats 0` in every request, NCBI BLAST+ 2.17.0 `p9.rps.err.nofreq`); at each
/// batch's set-up, the database's length and `.aux` costs (`rps_search::volumes::search_sets`).
#[cold]
#[inline(never)]
pub(super) fn note_handle_sets(
    handle: &crate::report::archive::OptionsHandle,
    rps: &RpsSearch,
    args: &ResolvedBlastpArgs,
    database: &database::BlastpDatabase,
) -> Result<()> {
    use crate::report::archive::fields;
    use crate::report::archive::options::{Param, ParamValue};
    let before_batches = (rps.requested_cbs != 0 && !args.comp_based_stats.is_enabled())
        .then(|| Param::new(fields::COMPOSITION_BASED_STATS, ParamValue::Integer(0)))
        .into_iter()
        .collect();
    // The volumes' matrix and gap costs as the first volume's files read them (the search sets the
    // volumes up again, `rps_search`), after `x_AdjustDbSize`'s length (`RpsUnits`).
    let db_length = database.rps_units().and_then(RpsUnits::strategy_db_length);
    let volumes = RpsVolumeSet::of(database.seqdb());
    let costs = RpsVolumeSetup::new(rps.program()).costs(volumes.first());
    handle.set_search_sets(
        before_batches,
        crate::algorithm::rps_search::volumes::search_sets(db_length, costs),
        Vec::new(),
    )
}

/// `database` as the database of rpsblast's search, with the run's `-searchsp` and `-dbsize`,
/// where the database opens (`open_search_database`): its search units and their statistics
/// (`rps_search::volumes::RpsUnits`, one owner with rpstblastn's) are built once per run where the
/// search reads the database at its formatter, from the statistics read there
/// (`BlastpDatabase::read_at_formatter`; line WQA-LOG item D35-RPSOID0). Their refusals come
/// where NCBI meets them: the setup's counts in `run_call` where a query of the run is valid
/// (`call_setup::setup_fails`), the concatenated lengths at each unit's search (`rps_search`,
/// `RpsUnit::check_engine_length`). The search looks for the file of a matrix that NCBI's tables
/// do not have with `settings`.
#[cold]
#[inline(never)]
pub(super) fn with_units(
    args: &mut ResolvedBlastpArgs,
    database: database::BlastpDatabase,
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
) -> database::BlastpDatabase {
    if let Some(rps) = args.rps_search.as_mut() {
        std::sync::Arc::make_mut(rps).matrix_search = settings.matrix_search.clone();
    }
    database.with_rps_search(args.searchsp.unwrap_or(0), args.dbsize)
}

/// The scoring of the database's `.aux` (`RpsScoring`) in place of the run's defaults, as NCBI's
/// set-up of each batch writes it into the options: read once at the formatter, after the check of
/// the XInclude formats (a run that ends there opens no RPS file, `DbUse::ending_at_xinclude`) and
/// before the queries are set up. A database whose `.aux` names no scoring that LOSAT searches
/// keeps the defaults: the volume's set-up meets its error. The formatter, made before the first
/// batch, keeps BLOSUM62 (`ResolvedBlastpArgs::shown_matrix`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:72-84
/// NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:162-186
#[cold]
#[inline(never)]
pub(super) fn take_scoring(args: &mut ResolvedBlastpArgs, database: &database::BlastpDatabase) {
    let Some(rps) = args.rps_search.as_deref() else {
        return;
    };
    if let Some(scoring) = RpsScoring::of_database(database.seqdb(), rps.program()) {
        args.matrix_bytes = scoring.name.as_bytes().to_vec();
        args.matrix_name = scoring.name;
        args.scoring = scoring.spec;
    }
}

/// The queries' contexts (their letters and `kbp_std`, the composition with the matrix, and
/// validity) and an empty lookup table: the RPS search scans with the database's prebuilt table.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2746-2748
#[cold]
#[inline(never)]
pub(super) fn rps_contexts(
    args: &ResolvedBlastpArgs,
    query_frames: &[Vec<QueryFrame>],
) -> (BlastpRuntimeLookup, Vec<QueryContext>) {
    let (_, _, contexts) = match args.scoring.matrix {
        ScoringMatrix::Blosum62 => {
            prepare_blosum62_lookup_query_for_word_size(query_frames, args.word_size, false)
        }
        matrix => prepare_matrix_lookup_query_for_word_size(
            query_frames,
            args.word_size,
            false,
            matrix,
            None,
        ),
    };
    (super::empty_aa_lookup(args.word_size), contexts)
}

/// The per-run values of the search that `run_call` computed for blastp.
pub(super) struct RpsSearchRun<'a> {
    pub(super) contexts: &'a [QueryContext],
    /// The searched queries (`run_call`'s `query_records`, one per context) and their scopes
    /// (`BlastpReports::query_scopes`): the reader's messages of each query of the first batch
    /// in the error of an `.aux` without a matrix name.
    pub(super) query_records: &'a [FastaRecord],
    pub(super) query_scopes: Option<QueryScopesFrom<'a>>,
    /// `kbp_gap_std`: the table's values of the `.aux` matrix and gap costs.
    pub(super) gapped_params: &'a KarlinParams,
    /// Whether the search has the Gumbel block (none with `-searchsp`, at any value, or
    /// `OLD_FSC`): each unit's is made from its length (`RpsUnits::gumbel_length`).
    pub(super) gumbel: bool,
    /// The search units of the run and their statistics (`units`; `None` without a database):
    /// each query's search space, the Gumbel block and the hit cutoff's subject length in each
    /// volume's search.
    pub(super) units: Option<&'a RpsUnits>,
    /// Each query's effective search space in the first unit, which the set-up computed with that
    /// unit's numbers (`RpsSetup`; `exact_search_spaces`, `None` where the length is 0).
    pub(super) search_spaces: &'a [Option<i64>],
    pub(super) prelim_hitlist_size: usize,
    /// The query batches (searched-query ranges) of the call.
    pub(super) batches: Vec<std::ops::Range<usize>>,
    /// Whether the engine counts each HSP's identities again for the reports: NCBI's reports
    /// count them on the sequences of their scope (outfmt 0 always, the tabular formats inside
    /// their alignment block), not on the masked query of the traceback's count
    /// (`rps_search::traceback::formatter_identities`). LOSAT's outfmt 0 and default tabular
    /// writers print the HSP's count, so the engine counts again for them; the tabular writer of
    /// a field list or outfmt 10 counts on the rows itself; the traceback's count says there which
    /// subjects NCBI reads for `nident` alone (`tabular::needs_rows`). Decided once from the
    /// formats that the search writes (`rps_counts_again`).
    pub(super) recount_identities: bool,
}

/// What blastp's set-up of an rpsblast search reads of its first search unit in place of the
/// database's numbers (`run_call`): the merged result keeps that unit's statistics
/// (`thread_results[0]`), whose search spaces the footers print; each unit's search reads its own
/// (`rps_search`).
#[derive(Clone, Copy)]
pub(super) struct RpsSetup {
    /// `BLAST_GapAlignSetUp`'s total and count (`RpsUnit::setup_total`, `setup_count`): the
    /// average of the hit cutoff without the Gumbel block and the "too short" test.
    pub(super) setup_total: i64,
    pub(super) setup_count: i32,
    /// `BLAST_CalcEffLengths`' length and count (`RpsUnits::eff_lengths`).
    pub(super) eff_db_length: i64,
    pub(super) eff_num_seqs: i32,
    /// The Gumbel block's length (`RpsUnits::gumbel_length`, `-dbsize` included).
    pub(super) gumbel_db_length: i64,
    /// The hit cutoff's subject length with the Gumbel block (`RpsUnit::min_length`).
    pub(super) min_length: i32,
}

impl RpsSetup {
    /// The first unit of `units`.
    pub(super) fn of(units: &RpsUnits) -> Self {
        let first = units.first();
        let (eff_db_length, eff_num_seqs) = units.eff_lengths(first);
        Self {
            setup_total: first.setup_total,
            setup_count: first.setup_count,
            eff_db_length,
            eff_num_seqs,
            gumbel_db_length: units.gumbel_length(first),
            min_length: first.min_length,
        }
    }
}

/// The number of volumes that an RPS search of the database runs (`-num_threads 0` runs a thread
/// for each: NCBI's "auto"). A volume that the alias files reach twice is one volume of the
/// database's set (`SeqDb`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:414-424
#[cold]
#[inline(never)]
pub(super) fn volume_count(database: &database::BlastpDatabase) -> usize {
    database.seqdb().volumes().len().max(1)
}

/// What the RPS search of a call returns besides the hit lists.
pub(super) struct RpsSearched {
    /// The gapped K of each query's outfmt 0 footer.
    pub(super) gapped_k: Vec<f64>,
    /// The queries whose reports print the effective lengths that the first unit's traceback set-up
    /// computed at the moved Lambda, with those (`RpsVolumeResults::moved_lengths`).
    pub(super) moved_lengths: Vec<(usize, ContextEffLengths)>,
    /// The number of volumes searched.
    pub(super) volumes: usize,
    /// The HSPs of each query's profiles that the alias files' OID range leaves out past the
    /// formatter's cut (`report_ordinal_ids`), which left the hit lists: outfmt 7's count and the
    /// prefetch's limit count them (`report_prep::report_values`). Empty where none left.
    pub(super) unlisted: Vec<usize>,
}

/// The search's composition-based statistics mode as NCBI's RPS engine numbers it (0 to 3).
fn cbs_mode(args: &ResolvedBlastpArgs) -> u8 {
    match args.comp_based_stats.mode {
        BlastpCompositionMode::NoCompositionBasedStats => 0,
        BlastpCompositionMode::CompositionBasedStats => 1,
        BlastpCompositionMode::CompositionMatrixAdjust => 2,
        BlastpCompositionMode::ForceFullMatrixAdjust => 3,
    }
}

/// NCBI's error of a query batch (`records`, the first of them the call's query `start`; their
/// scopes `scopes`) whose RPS set-up fails at a volume's files (`RpsVolumeError`): NCBI's bytes
/// of a missing, short or unreadable file, or the errors of the score block of the `.aux`'s matrix
/// and gap costs (`RpsScoring::of`; blastp's of a matrix that it cannot load): each query's, then its
/// reader's messages (the O warning, `Sequence contains no data`, or the failure of a read past
/// an earlier record: `score_block_message`), valid or not.
fn rps_volume_error(
    error: RpsVolumeError,
    records: &[FastaRecord],
    scopes: Option<QueryScopesFrom<'_>>,
    start: usize,
) -> RpsEngineError {
    match error {
        RpsVolumeError::Files(text) => RpsEngineError(text),
        RpsVolumeError::ScoreBlock(errors) => {
            RpsEngineError(super::score_block_message(&errors, records, scopes, start))
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-90
// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:72-84
// NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:518-526
/// The RPS set-up of the domain search of deltablast's query batch whose search does not set it
/// up (`DeltaRun::batch_set_up`: a batch whose PSSM engine fails, a domain database of several
/// volumes; `records`, `scopes`, `start` as `rps_volume_error`'s), before that search runs or is
/// refused (`DeltaRun::cdd_domains`). NCBI's domain search opens the first volume alone
/// (`CBlastRPSInfo` of the `-rpsdb` name's first volume path, the search's first volume:
/// `RpsVolumeSet::first`; the `.freq` error names the `-rpsdb` value, `with_database`), whose
/// error is the batch's (`rps_volume_error`, with the reader's messages of the run's scopes; a
/// batch the scopes refuse keeps that refusal before any set-up error,
/// `QueryBatches::next_batch`). LOSAT's refusals here are those of what the set-up reads
/// (`RpsVolumeSetup::set_up`); those of the search come with it (`cdd_domains`).
pub(super) fn rps_set_up(
    args: &ResolvedBlastpArgs,
    database: &database::BlastpDatabase,
    records: &[FastaRecord],
    scopes: Option<QueryScopesFrom<'_>>,
    start: usize,
) -> Result<()> {
    let (Some(rps), Some(units)) = (args.rps_search.as_deref(), database.rps_units()) else {
        return Ok(());
    };
    let volumes = RpsVolumeSet::with_order(database.seqdb(), units.order().to_vec());
    let setup = RpsVolumeSetup::new(rps.program())
        .with_scoring(&rps.matrix_search, args.scoring)
        .with_database(database.name(), volumes.volumes.len(), rps.domain_search);
    match setup.set_up(volumes.first(), cbs_mode(args) > 0)? {
        Ok(()) => Ok(()),
        Err(error) => {
            let RpsEngineError(text) = rps_volume_error(error, records, scopes, start);
            Err(crate::blastinput::app::engine_error(text))
        }
    }
}

/// The RPS search of every query of the call (the run's queries, or a block of whole query batches,
/// `x_query_blocks.rs`) against each volume of the database in turn: the final hit lists of the
/// volumes merged into `hit_lists` (by query; their subjects named by the database's ordinal ids,
/// `report_ordinal_ids`; with several volumes longer than `-max_target_seqs` and not to be sorted
/// or cut by blastp's driver before the formatter's cut), and the gapped K of each query's outfmt 0
/// footer (volume 0's).
///
/// Every volume is searched alone, the queries in parallel, and its files are unmapped before
/// the next volume's are mapped. NCBI searches the volumes in the sorted order of their paths
/// (a `set<string>`, `FindVolumePaths`), each a search unit with its own statistics
/// (`RpsUnits`: the search spaces, the Gumbel block and the shortest length under
/// `x_AdjustDbSize`'s length and count), a per-volume hit list size, and merges each query's
/// results into volume 0's (`s_MergeAlignSet`, `merge_volume`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:341-346
#[cold]
#[inline(never)]
pub(super) fn rps_search(
    rps: &RpsSearch,
    args: &ResolvedBlastpArgs,
    run: &RpsSearchRun<'_>,
    database: Option<&database::BlastpDatabase>,
    pool: &crate::utils::threading::SearchPool<'_>,
    hit_lists: &mut [Option<BlastpHitList>],
) -> Result<RpsSearched> {
    let program = rps.program();
    let (Some(database), Some(units)) = (database, run.units) else {
        bail!("a search without -db is not supported by LOSAT's {program}");
    };
    let db = database.seqdb();
    let RpsVolumeSet {
        volumes: db_volumes,
        starts,
        order,
    } = RpsVolumeSet::with_order(db, units.order().to_vec());
    let cbs = cbs_mode(args);
    let searchsp = args.searchsp.unwrap_or(0);
    // Each query's effective search space in the unit being searched, with the effective lengths
    // of the unit it was computed for (`RpsUnits::eff_lengths`): the set-up's are the first unit's;
    // a unit of other lengths computes its own (`RpsUnits::search_space`; in the common case
    // every unit's lengths are the first's).
    let mut spaces: ((i64, i32), Vec<i64>) = (
        units.eff_lengths(units.first()),
        run.contexts
            .iter()
            .zip(run.search_spaces)
            .map(|(ctx, &space)| {
                if ctx.is_valid && ctx.aa_len > 0 {
                    space.unwrap_or(0)
                } else {
                    0
                }
            })
            .collect(),
    );
    let lambda = run.gapped_params.lambda;
    // The score block for the matrix information of the redo.
    let sbp = if cbs > 0 {
        Some(crate::algorithm::rps_search::redo::redo_score_block(
            args.scoring.matrix,
            crate::core::psi::KarlinBlk {
                lambda,
                k: run.gapped_params.k,
                h: run.gapped_params.h,
            },
        )?)
    } else {
        None
    };
    // The X-drops in bits and the gap trigger (`RpsSearch::x_drop_bits`); the engine converts
    // them at each volume's scale (`RpsRun::cutoffs`, `RpsRun::gapped_x_drops`).
    let x_drops = rps.x_drop_bits();
    // The reports' identities (`RpsSearchRun::recount_identities`).
    let recount_identities = run.recount_identities;
    // The first query of each query's batch: its length (`-qcov_hsp_perc`) and, among the batch's
    // valid queries, the ungapped block that the redo's score block copy holds (`kbp_psi[0]`).
    let mut first_query_length = vec![0usize; run.contexts.len()];
    let mut batch_kbp: Vec<KarlinParams> =
        run.contexts.iter().map(|ctx| ctx.karlin_params).collect();
    for batch in &run.batches {
        if let Some(first) = run.contexts.get(batch.start) {
            for length in &mut first_query_length[batch.clone()] {
                *length = first.aa_len;
            }
        }
        if let Some(valid) = run.contexts[batch.clone()]
            .iter()
            .find(|ctx| ctx.is_valid && ctx.aa_len > 0)
        {
            for kbp in &mut batch_kbp[batch.clone()] {
                *kbp = valid.karlin_params;
            }
        }
    }
    let mut gapped_k = Vec::new();
    let mut moved_lengths = Vec::new();
    // The volumes' set-up kept from search to search of the database (`RpsRunState`); worker
    // scratches (`RpsWorkers`) live only for this search and are dropped before prefetch/reports
    // or DELTABLAST's main `-db` rounds.
    use crate::algorithm::rps_search::engine::probe;
    let t_call = std::time::Instant::now();
    let mut state = database.rps_state();
    let state = &mut *state;
    // Another scoring: the `.aux` has changed since the search that made the set-up.
    if (state.setup.as_ref()).is_some_and(|setup| !setup.is_of(&rps.matrix_search, args.scoring)) {
        state.setup = None;
    }
    let setup = state.setup.get_or_insert_with(|| {
        RpsVolumeSetup::new(program)
            .with_scoring(&rps.matrix_search, args.scoring)
            .with_database(database.name(), db_volumes.len(), rps.domain_search)
    });
    let workers = RpsWorkers::new(pool.threads());
    // The first failing batch (its number and error) of the volumes searched so far: the run
    // ends there after the reports of the batches before it (`batch_report_error`).
    let spans: Vec<usize> = run.batches.iter().map(|batch| batch.len()).collect();
    let mut failed: Option<(usize, anyhow::Error)> = None;
    // The first query batch whose merge of the volumes compared a Seq-align without its E-value
    // (`merge_volume`): refused where NCBI would report it, after its searches of every volume
    // and the reports of the batches before it (`batch_report_error`).
    let mut merge_evalue_absent: Option<usize> = None;
    for ((position, &index), unit) in order.iter().enumerate().zip(units.units()) {
        let volume = &db_volumes[index];
        // The query batches (`run.batches`) whose search of this volume NCBI reaches: NCBI
        // finishes batch 0 over every volume before it sets up batch 1, so a failing batch ends
        // the run only when it is batch 0; otherwise the later volumes go on for the batches
        // before it (one of them may fail there first), as `search_window` of RPSTBLASTN does.
        let live = failed.as_ref().map_or(spans.len(), |(batch, _)| *batch);
        // The unit's Gumbel block (none with `-searchsp`, at any value, or `OLD_FSC`), from its
        // own length (`RpsUnits::gumbel_length`).
        let gumbel = if run.gumbel {
            Some(
                crate::stats::lookup_protein_gumbel_params(
                    &args.scoring,
                    units.gumbel_length(unit),
                )
                .ok_or_else(|| {
                    anyhow::anyhow!("missing NCBI gumbel parameters for supported blastp scoring")
                })?,
            )
        } else {
            None
        };
        let t_open = std::time::Instant::now();
        let again = setup.is_checked(volume);
        let opened = match state.kept.take() {
            Some(files) => Ok(files),
            None => setup.open(volume, cbs > 0)?,
        };
        let files = match opened {
            Ok(files) => {
                if again && probe("P_POP") {
                    files.populate();
                }
                files
            }
            Err(error) => {
                let first = run.batches.first().cloned().unwrap_or_default();
                return Err(rps_volume_error(
                    error,
                    &run.query_records[first.clone()],
                    run.query_scopes,
                    first.start,
                )
                .into());
            }
        };
        // The unit's concatenated length where NCBI's engine meets it, in the unit's search of the
        // first batch with a valid query (after the queries' set-up and the unit's setup, which
        // `run_call` checked): LOSAT's refusal (`RpsUnit::check_engine_length`), held for that
        // batch (`RpsRun::refused_volume`; none where no query is searched).
        let engine_length = unit.check_engine_length(args.window_size, program).err();
        let masked: Vec<Option<Vec<u8>>> = run
            .contexts
            .iter()
            .map(|ctx| mask_unsupported_letters(&ctx.aa_seq, files.alphabet))
            .collect();
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:932-940
        // (The stretch is NCBI's only inside the Gumbel block's branch: blast_parameters.c:922-945.)
        let prelim_evalue = if cbs > 1 && gumbel.is_some() {
            5.0 * args.evalue
        } else {
            args.evalue
        };
        // Each query's effective search space in this unit (`spaces`).
        let lengths = units.eff_lengths(unit);
        if lengths != spaces.0 {
            spaces = (
                lengths,
                run.contexts
                    .iter()
                    .map(|ctx| {
                        if !(ctx.is_valid && ctx.aa_len > 0) {
                            Ok(0)
                        } else {
                            units.search_space(
                                unit,
                                ctx.aa_len as i64,
                                run.gapped_params,
                                searchsp,
                                program,
                            )
                        }
                    })
                    .collect::<Result<Vec<i64>>>()?,
            );
        }
        let search_spaces = &spaces.1;
        // The preliminary stage's spaces where its lengths are not the setup's
        // (`RpsUnits::prelim_lengths`: one volume whose total is negative; `RpsRun::prelim_spaces`).
        let prelim_spaces = units
            .prelim_lengths(unit, searchsp)
            .map(|(length, count)| {
                run.contexts
                    .iter()
                    .map(|ctx| {
                        if !(ctx.is_valid && ctx.aa_len > 0) {
                            Ok(0)
                        } else {
                            Ok(crate::stats::setup::calc_eff_lengths(
                                ctx.aa_len as i64,
                                length,
                                count,
                                run.gapped_params,
                                0,
                                program,
                            )?
                            .eff_searchsp)
                        }
                    })
                    .collect::<Result<Vec<i64>>>()
            })
            .transpose()?;
        let engine = RpsRun {
            queries: run
                .contexts
                .iter()
                .zip(&first_query_length)
                .zip(&masked)
                .zip(&batch_kbp)
                .zip(search_spaces)
                .map(
                    |((((ctx, &first), masked), &batch_kbp), &search_space)| RpsQuery {
                        frames: vec![RpsFrame {
                            frame: 0,
                            search_space,
                            aa_seq: masked.as_deref().unwrap_or(&ctx.aa_seq),
                            valid: ctx.is_valid && ctx.aa_len > 0,
                            kbp_std: ctx.karlin_params,
                            first_query_length: first,
                            // The letters as read where the searched ones are masked: before
                            // SEG and the lower-case masks (`aa_seq_nomask`), else before the
                            // 26-column mask. The tabular report with a field list counts its
                            // identities on the rows itself, inside NCBI's alignment block,
                            // which the engine's count opens (`tabular::needs_rows`): it keeps
                            // that count.
                            aa_seq_nomask: if recount_identities {
                                ctx.aa_seq_nomask
                                    .as_deref()
                                    .or(masked.as_ref().map(|_| ctx.aa_seq.as_slice()))
                            } else {
                                None
                            },
                        }],
                        batch_kbp,
                        segs: &[],
                    },
                )
                .collect(),
            matrix: args.scoring.matrix,
            gapped: *run.gapped_params,
            gumbel: gumbel.as_ref(),
            batches: &spans,
            eff_lengths: lengths,
            // The hit cutoff's subject length (`RpsUnit::setup_subject_length`): the unit's
            // shortest length with the Gumbel block (where the cutoff reads it), else its total
            // over its count, which only the cutoff with sum statistics reads. `None` (NCBI's
            // setup error) is refused before (`call_setup::setup_fails`).
            cutoff_subject_length: unit.setup_subject_length(run.gumbel).unwrap_or(0),
            evalue: args.evalue,
            prelim_evalue,
            cbs,
            sbp: sbp.as_ref(),
            hitlist_size: args.traceback_hitlist_size(),
            prelim_hitlist_size: run.prelim_hitlist_size,
            window: args.window_size,
            // The unit's concatenated length `Lc` (an alias file's `LENGTH` and `NSEQ` over one
            // volume).
            concat_length: unit.concat_length(),
            sorts_results: unit.sorts_results,
            prelim_spaces: prelim_spaces.as_deref(),
            x_drop_ungapped_bits: x_drops.ungapped,
            x_drop_gapped_bits: x_drops.gapped,
            x_drop_final_bits: x_drops.final_,
            gap_trigger_bits: x_drops.gap_trigger,
            options: rps,
            program,
        };
        let t_search = std::time::Instant::now();
        // The volume's search, or its refusal before any query is searched (the unit's
        // concatenated length), which the first batch with a valid query meets
        // (`RpsRun::refused_volume`). `-sum_stats true` is refused in the search of each query
        // whose preliminary list keeps an HSP (`RpsSearch::sum_stats`).
        let results = match engine_length {
            Some(refusal) => engine.refused_volume(refusal),
            None => engine.search_volume(
                &files,
                &ProfileLetters::new(setup, volume, starts[index]),
                pool,
                &workers,
            ),
        };
        if position == 0 {
            let moved = results.moved_lengths();
            moved_lengths.extend(moved.iter().map(|moved| (moved.query, moved.lengths)));
        }
        // The live batches' results in NCBI's order (`RpsVolumeResults::batches`): each batch's
        // traced lists, up to the first batch that fails.
        let mut traced = Vec::new();
        for (number, batch) in results.batches(&spans).into_iter().take(live).enumerate() {
            match batch {
                Ok(results) => traced.extend(results),
                Err(error) => {
                    failed = Some((number, error));
                    break;
                }
            }
        }
        // The volume's mappings and per-volume data go before the next volume is opened (and
        // before its lists are merged): at most one volume's pages are resident.
        let t_drop = std::time::Instant::now();
        drop(engine);
        drop(masked);
        let aux_karlin_k = files.aux.karlin_k.clone();
        let t_files = std::time::Instant::now();
        if probe("P_KEEP") && order.len() == 1 {
            state.kept = Some(files);
        } else {
            drop(files);
        }
        if probe("P_TIME") {
            eprintln!(
                "[P] vol call_at={} open_to_search={} search={} take_and_drop={} unmap={}",
                (t_open - t_call).as_micros(),
                (t_search - t_open).as_micros(),
                (t_drop - t_search).as_micros(),
                (t_files - t_drop).as_micros(),
                t_files.elapsed().as_micros()
            );
        }
        // After a failing batch, the volume's lists of the batches before it (`traced` holds only
        // those) are merged still, as NCBI searches each of them over every volume before it
        // reaches the failing one, whose reports they precede (`search_window` of RPSTBLASTN).
        // A failure of batch 0 leaves nothing to merge or report: blastp's driver writes what
        // NCBI writes before it (`batch_report_error`).
        if matches!(failed, Some((0, _))) {
            break;
        }
        // The volume's local ordinal ids become the database's.
        let start = starts[index];
        let mut lists: Vec<Option<BlastpHitList>> = Vec::with_capacity(traced.len());
        let mut k_marks = Vec::with_capacity(traced.len());
        for traced in traced {
            let mut list = traced.hit_list;
            if let Some(list) = list.as_mut() {
                // (Each list holds exactly its `hsplist_count` lists already: the volume's search
                // cut it to its count, `RpsTraceScratch::keep_exact`.)
                shift_ordinal_ids(list, start);
            }
            lists.push(list);
            k_marks.push(traced.k_mark);
        }
        if position == 0 {
            // The K of the footers: volume 0's marks and `.aux` Ks (`thread_results[0]`), of every
            // batch (a failed run reports none of them here: at the failing batch, NCBI's error
            // or LOSAT's refusal, blastp's driver searches the batches before again alone and
            // reports them, `batch_report_error`).
            if failed.is_none() {
                gapped_k = batch_gapped_k(
                    &run.batches,
                    &k_marks,
                    &aux_karlin_k,
                    run.gapped_params.k,
                    cbs > 0,
                );
            }
            for (slot, list) in hit_lists.iter_mut().zip(lists) {
                *slot = list;
            }
        } else {
            // Merged into the running lists at once: no later volume's lists are held.
            if let Some(query) = merge_volume(hit_lists, lists) {
                let batch = run
                    .batches
                    .iter()
                    .take_while(|batch| batch.end <= query)
                    .count();
                merge_evalue_absent = Some(merge_evalue_absent.map_or(batch, |b| b.min(batch)));
            }
        }
    }
    drop(workers);
    if probe("P_TIME") {
        static LAST: std::sync::Mutex<Option<std::time::Instant>> = std::sync::Mutex::new(None);
        let mut last = LAST.lock().unwrap();
        eprintln!(
            "[P] call wall={} since_last_call_end={}",
            t_call.elapsed().as_micros(),
            last.map_or(0, |last| (t_call - last).as_micros())
        );
        *last = Some(std::time::Instant::now());
    }
    // The reports look the profiles up by ordinal id (`report_ordinal_ids`), batch after batch as
    // NCBI's loop reports them, up to a batch whose search failed: a profile that they would not
    // find among those they report (the first `-max_target_seqs` of each query's merged list)
    // ends the run at its batch; one past that cut leaves the list, its HSPs counted
    // (`RpsSearched::unlisted`). A batch whose merge compared a Seq-align without its E-value is
    // refused before its reports (`merge_evalue_absent_refusal`). Either refusal ends the run
    // after the reports of the batches before (`batch_report_error`), as RPSTBLASTN's `replay`,
    // and so does a failure of a batch's search.
    let live = failed
        .as_ref()
        .map_or(run.batches.len(), |(batch, _)| *batch);
    let mut unlisted: Vec<usize> = Vec::new();
    for (number, batch) in run.batches.iter().enumerate().take(live) {
        if merge_evalue_absent == Some(number) {
            return Err(batch_report_error(
                &run.batches,
                number,
                crate::algorithm::rps_search::volumes::merge_evalue_absent_refusal(program),
            ));
        }
        match report_ordinal_ids(
            db,
            &mut hit_lists[batch.clone()],
            args.max_target_seqs,
            program,
            units.searches_volumes_bare(),
        ) {
            Ok(None) => {}
            Ok(Some(dropped)) => {
                if unlisted.is_empty() {
                    unlisted = vec![0; hit_lists.len()];
                }
                unlisted[batch.clone()].copy_from_slice(&dropped.hsps);
            }
            Err(refusal) => return Err(batch_report_error(&run.batches, number, refusal)),
        }
    }
    if let Some((batch, error)) = failed {
        return Err(batch_report_error(&run.batches, batch, error));
    }
    Ok(RpsSearched {
        gapped_k,
        moved_lengths,
        volumes: order.len(),
        unlisted,
    })
}

/// The `EffectiveSearchSpace` option that the search of a query batch leaves in NCBI's options
/// handle, which the search strategy's next request holds, for the batch's first query `ctx`
/// (`RpsUnits::request_space` of the last unit; `-searchsp` as given, also for an invalid query,
/// whose space is 0 without it).
#[cold]
#[inline(never)]
pub(super) fn request_space(
    units: &RpsUnits,
    args: &ResolvedBlastpArgs,
    ctx: &QueryContext,
    gapped: &KarlinParams,
) -> Result<i64> {
    let program = args
        .rps_search
        .as_deref()
        .map_or("RPSBLAST", RpsSearch::program);
    match args.searchsp.unwrap_or(0) {
        0 if ctx.is_valid && ctx.aa_len > 0 => {
            units.request_space(ctx.aa_len as i64, gapped, program)
        }
        0 => Ok(0),
        searchsp => Ok(searchsp),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:193-213
/// The run's error at the query batch `batch` of `batches` (`rps_search`), the one owner of a
/// batch's failure. NCBI reads, writes the search strategy request of, searches and reports one
/// batch before it reads the next, so a failure of a batch ends the run after the reports of the
/// batches before it (without the epilog; for the first batch after the outfmt 0 prolog) and after
/// that batch's reader messages and request: the batch's (`ErrorAfterBatchReports`, named by its
/// first query), whose batches before blastp's driver searches again and reports alone
/// (`search_after_formatter`), as in RPSTBLASTN's `replay`. That is every failure of a batch's
/// search: NCBI's error of its own (a profile volume's sequence file that the batch's traceback
/// reads, `ProfileLetters`: `BLAST Database error`, exit status 2; the traceback fails before the
/// batch's Seq-aligns, so NCBI read none of its headers) and LOSAT's refusal of a step that NCBI's
/// search of the batch meets (`RpsVolumeResults::batches`: the query's batch, or for a refusal of
/// the volume the first batch with a valid query); and every refusal of its reports, which NCBI
/// meets at them: a merge that compared a Seq-align without its E-value
/// (`merge_evalue_absent_refusal`), a profile that the reports would not find or NCBI's error of a
/// header that they read (`report_ordinal_ids`).
#[cold]
#[inline(never)]
fn batch_report_error(
    batches: &[std::ops::Range<usize>],
    batch: usize,
    error: anyhow::Error,
) -> anyhow::Error {
    crate::blastinput::app::ErrorAfterBatchReports::of_batch(batches[batch].start, error).into()
}

#[cfg(test)]
#[path = "rps_hooks_tests.rs"]
mod tests;
