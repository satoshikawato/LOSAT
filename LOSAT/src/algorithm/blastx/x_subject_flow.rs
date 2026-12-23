//! EXPERIMENT (LOSAT_X_BXSUBJFLOW[=k], in the strict set: on unless `=0`):
//! the subject loop of a query chunk as a flow of tasks of `k` consecutive subjects
//! (`search::X_BX_CHUNK` = 64, the waves' subjects per worker, when the variable is `1` or not a
//! number from 2 to 65,536), searched ahead by the other threads of the pool and handed to the sink
//! in subject order by the thread that runs the loop. Shadow: `LOSAT_X_BXSUBJFLOWSHADOW`. With
//! `LOSAT_X_BXTASKRES` (in the strict set: on unless `=0`) a task also ends before the subject that
//! would take its residues past `k` times the mean subject length (`XTasks`).
//!
//! The waves of `search::search_core` search `threads x X_BX_CHUNK` (= 64) subjects, wait for
//! the slowest worker of the wave, then hand the wave's subjects to the sink on one thread while
//! the other threads wait for the next wave. Here the helpers of `utils::xahead` search the tasks
//! up to a window ahead of the owner (the thread of the loop) without stopping between waves; the
//! owner takes each task's subjects in order, or searches the task itself when no helper has
//! started it, and makes the same sink calls, in the same order, as the waves.
//!
//! A task's value is `compute_subject` for each of its subjects, which depends on the subject and
//! the query chunk alone, not on the diagonal table it runs on, while no diagonal offset passes
//! 2^30: an entry left by an earlier subject lies at least a window behind the next subject's
//! offsets (`Diagonals::finish_subject`), as in a cleared table. `chosen` keeps the waves when
//! `-window_size` plus twice the longest subject exceeds 2^28, where the bit-field wrap of NCBI's
//! `DiagStruct` could make the table's history matter; otherwise the offset, reset at
//! INT4_MAX / 4, stays below 2^29 + 2^28 < 2^30.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1413
//! NCBI scans the subjects one after another in this loop (with `-num_threads 1`). The flow keeps
//! the loop's order for everything after `compute_subject` (the sink: linking, reaping, the HSP
//! stream) and changes only which thread computes a subject and when.

use super::{compute_subject_any, SubjectComputation};
use crate::algorithm::blastx::{
    args::ResolvedOptions,
    parameters::ContextParameters,
    query_setup::PreparedQueryBatch,
    search::PreliminarySink,
    seed::{BxLookup, Diagonals},
    subjects::Subjects,
};
use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::XBuildBoard;
use crate::utils::xahead::x_with_helpers_idle;
use anyhow::Result;
use std::sync::OnceLock;

/// No NCBI counterpart: the subjects of one task, the oid of the first subject `compute_subject`
/// refused and its error. A task stops at its first error, so the owner hands the subjects before
/// it to the sink and then returns the error, as the waves do.
type Task = (
    Vec<(usize, SubjectComputation)>,
    Option<(usize, anyhow::Error)>,
);

/// EXPERIMENT (LOSAT_X_BXSUBJFLOW[=k]): subjects per task; `None` when the switch is off.
pub(super) fn subjects_per_task() -> Option<usize> {
    static K: OnceLock<Option<usize>> = OnceLock::new();
    *K.get_or_init(|| {
        crate::utils::xswitch::value("LOSAT_X_BXSUBJFLOW", 2..=65_536, super::X_BX_CHUNK)
    })
}

/// EXPERIMENT (LOSAT_X_BXTASKRES, in the strict set: on unless `=0`): whether the flow's tasks are
/// cut by residues as well as by subjects (`XTasks`).
fn task_residues() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BXTASKRES"))
}

/// No NCBI counterpart: the subjects of each task of a flow (scheduling only). `Grid`: task `t` is
/// the subjects `t * k..(t + 1) * k`. `Cut` (`LOSAT_X_BXTASKRES`): the first subject of each task,
/// then the number of subjects; a task ends after `k` subjects or before the subject that would
/// take its residues past `k` times the mean subject length, so a run of long subjects (the
/// isoforms of one long protein, stored next to each other) is spread over several tasks instead
/// of making one task many times the others, which the ordered flow then waits for at its end.
/// With `-db` read in blocks the bounds for each `k` are made once per run and shared
/// (`XStreamDb::x_task_starts`): a database of tens of millions of sequences would otherwise read
/// its index and hold a copy of the bounds for every query batch.
pub(super) enum XTasks {
    Grid { k: usize, subjects: usize },
    Cut(std::sync::Arc<[u32]>),
}

impl XTasks {
    /// The tasks of `k` subjects (at most) of `subjects`. `Grid` without the switch, and where the
    /// lengths cannot be read (an index read error: the task that reads the subject then meets the
    /// error where it did before) or the subjects do not fit `u32`.
    pub(super) fn new(k: usize, subjects: Subjects<'_>) -> Self {
        let n = subjects.len();
        let grid = XTasks::Grid { k, subjects: n };
        if !task_residues() {
            return grid;
        }
        let tasks = Self::cut(k, subjects);
        crate::utils::xreach::x_reach!("LOSAT_X_BXTASKRES", tasks.is_some());
        tasks.unwrap_or(grid)
    }

    /// `Cut`, or `None` where `new` keeps the grid.
    fn cut(k: usize, subjects: Subjects<'_>) -> Option<Self> {
        match subjects {
            Subjects::Stream(stream) => stream.db.x_task_starts(k, || Self::starts(k, subjects)),
            _ => Self::starts(k, subjects),
        }
        .map(XTasks::Cut)
    }

    /// `Cut`'s bounds for tasks of `k` subjects of `subjects`, or `None` where `new` keeps the grid.
    fn starts(k: usize, subjects: Subjects<'_>) -> Option<std::sync::Arc<[u32]>> {
        let n = subjects.len();
        if n == 0 || u32::try_from(n).is_err() {
            return None;
        }
        let total = match subjects.included_length() {
            Some(total) if total > 0 => u128::from(total),
            _ => return None,
        };
        // `k` times the mean length, rounded up.
        let budget = (k as u128 * total).div_ceil(n as u128) as u64;
        let mut starts = vec![0u32];
        let (mut count, mut residues, mut oid) = (0usize, 0u64, 0usize);
        while oid < n {
            let lengths = subjects.x_lengths_from(oid).ok()?;
            if lengths.is_empty() {
                return None;
            }
            for length in lengths {
                let length = u64::from(length);
                if count == k || (count > 0 && residues + length > budget) {
                    starts.push(oid as u32);
                    (count, residues) = (0, 0);
                }
                count += 1;
                residues += length;
                oid += 1;
            }
        }
        starts.push(n as u32);
        Some(starts.into())
    }

    /// The number of tasks.
    pub(super) fn count(&self) -> usize {
        match self {
            XTasks::Grid { k, subjects } => subjects.div_ceil(*k),
            XTasks::Cut(starts) => starts.len() - 1,
        }
    }

    /// The subjects of task `task`.
    pub(super) fn range(&self, task: usize) -> std::ops::Range<usize> {
        match self {
            XTasks::Grid { k, subjects } => task * k..(*subjects).min((task + 1) * k),
            XTasks::Cut(starts) => starts[task] as usize..starts[task + 1] as usize,
        }
    }
}

/// No NCBI counterpart: reads the shadow switch; it does not change any value NCBI computes.
/// `LOSAT_X_BXSUBJFLOWSHADOW`: the owner searches every task again on its own table and compares.
fn shadow() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("LOSAT_X_BXSUBJFLOWSHADOW").is_some())
}

/// No NCBI counterpart: whether the subject loop runs as a flow, and with how many subjects per
/// task (fewer inside the capped batch flow and for a reader batch searched whole, `whole`: the
/// threads it is left, `x_bx_mem::flow_subjects_per_task`). Not without a pool, with one task
/// only, or when a diagonal offset could pass 2^30 (module comment).
pub(super) fn chosen(
    pool: &crate::utils::threading::SearchPool<'_>,
    options: &ResolvedOptions,
    subjects: Subjects<'_>,
    whole: Option<usize>,
) -> Option<usize> {
    // Dispatch point (LOSAT_X_BXCAPFILL, in the strict set): inside the capped batch flow, and for
    // a reader batch searched whole, tasks of fewer subjects (x_bx_mem::flow_subjects_per_task).
    let k = super::x_bx_mem::flow_subjects_per_task(
        pool,
        options,
        subjects.len(),
        subjects_per_task()?,
        whole,
    );
    let own = fits(k, pool, options, subjects);
    crate::utils::xreach::x_reach!("LOSAT_X_BXSUBJFLOW", own);
    own.then_some(k)
}

/// No NCBI counterpart: `chosen`'s rule for tasks of `k` subjects, without recording a side.
pub(super) fn fits(
    k: usize,
    pool: &crate::utils::threading::SearchPool<'_>,
    options: &ResolvedOptions,
    subjects: Subjects<'_>,
) -> bool {
    !(!pool.enabled() || pool.threads() < 2 || subjects.len() <= k)
        && offsets_stay_below_2_30(options.window_size, subjects.longest_length())
}

/// No NCBI counterpart: the fewest subjects per pool thread with which `LOSAT_X_BXCHUNKFLOW`
/// searches the chunks of a split query one after another (`chunks_in_order`): four tasks of 64.
const CHUNK_FLOW_SUBJECTS_PER_THREAD: usize = 256;
/// No NCBI counterpart: the fewest subjects in all for `chunks_in_order`: 32 tasks of 64.
const CHUNK_FLOW_MIN_SUBJECTS: usize = 2_048;

/// EXPERIMENT (LOSAT_X_BXCHUNKFLOW, in the strict set: on unless `=0`): whether
/// the chunks of a split query are searched one after another, each chunk's subjects as the flow
/// on the whole pool, instead of side by side, one chunk per thread. It holds
/// where the flow runs in each chunk (`chosen`) and there are at least
/// `CHUNK_FLOW_SUBJECTS_PER_THREAD` subjects per thread and `CHUNK_FLOW_MIN_SUBJECTS` subjects.
/// With fewer subjects per thread the flow leaves threads idle in every chunk; with fewer subjects
/// in all, each chunk's setup on the loop's thread (its lookup table, the helpers' start)
/// outweighs the flow at two to four threads. There the chunks side by side are faster. The rule
/// counts subjects, not tasks, so that `LOSAT_X_BXSUBJFLOW=k` does not move it. No NCBI
/// counterpart: it chooses between two schedules of the same chunk loop and changes no value NCBI
/// computes (the sink sees the chunks in order either way, `search::search_core`).
pub(super) fn chunks_in_order(
    pool: &crate::utils::threading::SearchPool<'_>,
    options: &ResolvedOptions,
    subjects: Subjects<'_>,
) -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    if !*ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BXCHUNKFLOW")) {
        return false;
    }
    let own = subjects_per_task().is_some_and(|k| {
        fits(k, pool, options, subjects)
            && subjects.len()
                >= CHUNK_FLOW_MIN_SUBJECTS.max(CHUNK_FLOW_SUBJECTS_PER_THREAD * pool.threads())
    });
    crate::utils::xreach::x_reach!("LOSAT_X_BXCHUNKFLOW", own);
    own
}

/// EXPERIMENT (LOSAT_X_BXCHUNKCROSS, in the strict set: on unless `=0`): `Some(k)` where the chunk
/// loop of `search::search_core` would search `chunks` (two or more) one after another, each with
/// the subject flow in tasks of `k` (`chosen`): they then run as one flow (`run_chunks`). No
/// condition of its own. A batch of several chunks is one query (NCBI splits no batch of several
/// queries), never a reader batch of several places (`x_bx_mem::whole_batch_threads`).
pub(super) fn crosses_chunks(
    pool: &crate::utils::threading::SearchPool<'_>,
    options: &ResolvedOptions,
    subjects: Subjects<'_>,
    chunks: usize,
) -> Option<usize> {
    static ON: OnceLock<bool> = OnceLock::new();
    if chunks < 2 || !*ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BXCHUNKCROSS")) {
        return None;
    }
    let k = chosen(pool, options, subjects, None);
    crate::utils::xreach::x_reach!("LOSAT_X_BXCHUNKCROSS", k.is_some());
    k
}

/// No NCBI counterpart: whether `-window_size` plus twice the longest subject is at most 2^28,
/// so that no diagonal offset of any table history passes 2^30 (module comment).
pub(super) fn offsets_stay_below_2_30(window_size: i32, longest: usize) -> bool {
    u64::try_from(window_size)
        .ok()
        .and_then(|window| window.checked_add(2 * longest as u64))
        .is_some_and(|reach| reach <= 1 << 28)
}

/// No NCBI counterpart: the subjects `range` of one task, searched on `diagonals`; see `Task`.
#[allow(clippy::too_many_arguments)]
fn search_task(
    range: std::ops::Range<usize>,
    subjects: Subjects<'_>,
    batch: &PreparedQueryBatch,
    params: &[ContextParameters],
    options: &ResolvedOptions,
    lookup: &BxLookup,
    diagonals: &mut Diagonals,
    xdrop: i32,
    x_containment: bool,
) -> Task {
    let mut kept = Vec::new();
    let (first, end) = (range.start, range.end);
    // The task's subjects, read at once when the subjects are read in blocks; an error stops the
    // flow at the task's first subject.
    let x_block = match subjects.x_read_range(first, end) {
        Ok(block) => block,
        Err(error) => return (kept, Some((first, error))),
    };
    let subjects = subjects.x_with_block(x_block.as_ref());
    for oid in first..end {
        match search_subject(
            subjects,
            batch,
            params,
            options,
            lookup,
            diagonals,
            xdrop,
            oid,
            x_containment,
        ) {
            Ok(Some(computed)) => kept.push((oid, computed)),
            Ok(None) => {}
            Err(error) => return (kept, Some((oid, error))),
        }
    }
    (kept, None)
}

/// No NCBI counterpart: one subject of a task (`search_task`, and a part of a task in the flow
/// across chunks, `XSplit`): `compute_subject_any`, `None` for a subject without results (a task
/// keeps only the subjects with results).
#[allow(clippy::too_many_arguments)]
fn search_subject(
    subjects: Subjects<'_>,
    batch: &PreparedQueryBatch,
    params: &[ContextParameters],
    options: &ResolvedOptions,
    lookup: &BxLookup,
    diagonals: &mut Diagonals,
    xdrop: i32,
    oid: usize,
    x_containment: bool,
) -> Result<Option<SubjectComputation>> {
    let computed = compute_subject_any(
        subjects,
        batch,
        params,
        options,
        lookup,
        diagonals,
        xdrop,
        oid,
        x_containment,
    )?;
    Ok((!computed.is_empty()).then_some(computed))
}

/// EXPERIMENT (LOSAT_X_BXSUBJFLOWSHADOW): tasks compared so far.
static X_SHADOW_TASKS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

// No NCBI counterpart: prints the shadow-mode summary (from `x_seed_scan::print_shadow_stats`);
// it does not change any value NCBI computes.
pub(crate) fn x_print_shadow_summary() {
    if subjects_per_task().is_some() && shadow() {
        crate::report::ostream::diag_line!(
            "[X_SHADOW] BXSUBJFLOW tasks_compared={} (subject results identical)",
            X_SHADOW_TASKS.load(std::sync::atomic::Ordering::Relaxed)
        );
    }
}

/// No NCBI counterpart: the shadow check of one task: `again` (the owner's second search of it)
/// must give the subjects and the error position of the value the loop used.
fn x_shadow_check(kept: &[(usize, SubjectComputation)], failed_at: Option<usize>, again: &Task) {
    assert_eq!(
        failed_at,
        again.1.as_ref().map(|(oid, _)| *oid),
        "LOSAT_X_BXSUBJFLOWSHADOW: the first refused subject differs"
    );
    assert_eq!(
        kept.len(),
        again.0.len(),
        "LOSAT_X_BXSUBJFLOWSHADOW: the subjects with results differ"
    );
    for ((oa, ca), (ob, cb)) in kept.iter().zip(&again.0) {
        assert!(
            oa == ob
                && ca.raw == cb.raw
                && ca.purged == cb.purged
                && ca.containment == cb.containment
                && ca.prepared_link == cb.prepared_link,
            "LOSAT_X_BXSUBJFLOWSHADOW: subject {oa} differs"
        );
    }
    X_SHADOW_TASKS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1413
/// The subject loop of one query chunk: every subject of `subjects` in oid order, with the sink
/// calls of the waves' replay loop (`subject_start`, `containment`, `preliminary_purge`,
/// `subject`); `diagonals` is the owner's table, `helper_tables` one table per helper (its own, or
/// with `LOSAT_X_BXDIAGKEEP` the one its thread keeps, `x_bx_mem::XScratch`); `leaving` = the
/// helpers leave once every task is claimed: the chunk's batch is one of the capped batch flow
/// (`x_bx_mem::in_capped_batch`) or a reader batch searched whole
/// (`x_bx_mem::whole_batch_threads`), which other units may search beside it.
#[allow(clippy::too_many_arguments)]
pub(super) fn run(
    k: usize,
    subjects: Subjects<'_>,
    batch: &PreparedQueryBatch,
    params: &[ContextParameters],
    options: &ResolvedOptions,
    lookup: &BxLookup,
    diagonals: &mut Diagonals,
    helper_tables: Vec<super::x_bx_mem::XScratch<'_>>,
    xdrop: i32,
    x_containment: bool,
    leaving: bool,
    sink: &mut impl PreliminarySink,
) -> Result<()> {
    let bounds = XTasks::new(k, subjects);
    let tasks = bounds.count();
    // A helper for each task but the first at most: the owner searches a task itself when no helper
    // has taken it, and a helper with no task to take only wakes a thread of the pool (each spawn
    // wakes a sleeping one), which then takes other work and keeps its tables and its glibc arena
    // for the rest of the run: 800 cDNAs x 2 yeast proteins `-subject` has 2 tasks a batch, and at
    // 64 threads all 64 searched subjects and kept a diagonal table each.
    let helper_tables: Vec<_> = helper_tables
        .into_iter()
        .take(tasks.saturating_sub(1))
        .collect();
    // The fused loop's choice for the lookup table, worked out here once for every helper (a
    // helper's thread may have searched another table's tasks in between).
    let x_ratio =
        crate::algorithm::blastx::seed::x_seed_diag::x_shared_table_ratio(lookup, options);
    let compute = |task: usize, scratch: &mut super::x_bx_mem::XScratch<'_>| {
        crate::algorithm::blastx::seed::x_seed_diag::x_take_table_ratio(lookup, x_ratio);
        let range = bounds.range(task);
        let table = match scratch.get() {
            Ok(table) => table,
            Err(error) => return (Vec::new(), Some((range.start, error))),
        };
        search_task(
            range,
            subjects,
            batch,
            params,
            options,
            lookup,
            table,
            xdrop,
            x_containment,
        )
    };
    // Four tasks per thread ahead of the owner: a helper always finds one while the owner hands a
    // task to the sink, and the tasks held at once stay few (only subjects with hits are kept).
    // Inside the capped batch flow (LOSAT_X_BXUNITCAP) and for a reader batch searched whole, the
    // helpers leave once every task is claimed: the other batches searched at the time want the
    // threads (x_bx_mem.rs).
    let ahead = if leaving {
        crate::utils::xahead::Ahead::x_new_leaving(4 * (helper_tables.len() + 1))
    } else {
        crate::utils::xahead::Ahead::new(4 * (helper_tables.len() + 1))
    };
    let x_t = super::super::x_timing::lap();
    let mut own = super::x_bx_mem::XScratch::Borrowed(diagonals);
    let result = crate::utils::xahead::with_helpers(Some(&ahead), helper_tables, &compute, || {
        for task in 0..tasks {
            ahead.announce(task, tasks, |_| true);
            let (kept, error) = match ahead.take(task, &mut own, &compute) {
                Some(value) => value,
                None => compute(task, &mut own),
            };
            if shadow() {
                // The owner searches the task again on its own table (one that has seen other
                // tasks than the helper's), also when it searched the task itself.
                x_shadow_check(
                    &kept,
                    error.as_ref().map(|(oid, _)| *oid),
                    &compute(task, &mut own),
                );
            }
            let range = bounds.range(task);
            let end = error.as_ref().map_or(range.end, |(oid, _)| *oid);
            let mut kept = kept.into_iter().peekable();
            for oid in range.start..end {
                let computed = match kept.next_if(|(kept_oid, _)| *kept_oid == oid) {
                    Some((_, computed)) => computed,
                    None => SubjectComputation::empty(),
                };
                sink.subject_start(oid, batch, params, computed.prepared_link)?;
                for (h, contained) in &computed.containment {
                    sink.containment(h, *contained);
                }
                let SubjectComputation { raw, purged, .. } = computed;
                if options.gapped && !raw.is_empty() {
                    sink.preliminary_purge(oid, &raw, &purged)?;
                }
                sink.subject(oid, &purged, batch, params)?;
            }
            if let Some((_, error)) = error {
                return Err(error);
            }
        }
        Ok(())
    });
    super::super::x_timing::subject_flow(x_t, tasks as u64, ahead.counts(), 0);
    result
}

/// No NCBI counterpart: tasks per thread that the flow across chunks searches ahead of the loop's
/// thread (`run_chunks`; scheduling only).
const X_CROSS_AHEAD: usize = 16;

/// No NCBI counterpart: what the subject loop of one query chunk needs, made by the statements of
/// `search::search_core` before that loop (`LOSAT_X_BXCHUNKCROSS`): the chunk's Karlin blocks with
/// its subject parameters, its lookup table, its X-drop, and a diagonal table of its length for
/// the loop's thread.
pub(super) struct XChunkSetup {
    pub(super) params: Vec<ContextParameters>,
    pub(super) lookup: BxLookup,
    pub(super) xdrop: i32,
    pub(super) table: Diagonals,
    pub(super) length: usize,
}

// No NCBI counterpart: a chunk's setup in the flow across chunks, with the fused loop's choice for
// its lookup table (worked out once, as `run` does) and the length of its diagonal tables.
struct XChunkReady {
    params: Vec<ContextParameters>,
    lookup: BxLookup,
    xdrop: i32,
    ratio: Option<u64>,
    length: usize,
    table: std::sync::Mutex<Option<Diagonals>>,
}

// No NCBI counterpart: the state of one chunk's setup in the flow across chunks. `Failed`: making it
// returned an error (the loop's thread returns it) or unwound; `Ended`: the loop has ended the chunk
// and dropped its setup.
enum XSetupState {
    Empty,
    Building,
    Ready(std::sync::Arc<XChunkReady>),
    Skipped,
    Failed,
    Ended,
}

// No NCBI counterpart: what a thread finds for a chunk.
enum XGot {
    Ready(std::sync::Arc<XChunkReady>),
    Skipped,
    Failed,
}

// No NCBI counterpart: a mutex lock that ignores poisoning (no lock is held while a setup is made).
fn x_lock<T>(mutex: &std::sync::Mutex<T>) -> std::sync::MutexGuard<'_, T> {
    mutex
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

// No NCBI counterpart: the setups of the chunks of one flow across chunks, each made by the loop's
// thread when it reaches the chunk (`make`), the passes of its lookup table's build posted on
// `board` for the threads that wait for that setup (`get`).
struct XSetups<'s> {
    slots: Vec<std::sync::Mutex<XSetupState>>,
    make: &'s (dyn Fn(usize) -> Result<Option<XChunkSetup>> + Sync),
    options: &'s ResolvedOptions,
    board: XBuildBoard,
}

// No NCBI counterpart: marks a chunk's setup `Failed` if making it unwinds, and wakes the threads
// waiting for it on the board, so that they stop waiting (the loop's thread passes the panic on).
struct XUnbuilt<'a>(&'a std::sync::Mutex<XSetupState>, &'a XBuildBoard, bool);

impl Drop for XUnbuilt<'_> {
    fn drop(&mut self) {
        if self.2 {
            *x_lock(self.0) = XSetupState::Failed;
            self.1.wake();
        }
    }
}

impl XSetups<'_> {
    // No NCBI counterpart: makes chunk `c`'s setup on the loop's thread; `None`: the chunk has no
    // valid context. Its slot is `Building` before `opened` offers the chunk's tasks, so a helper
    // that takes one waits for the setup in `get` and meanwhile takes parts of its lookup table's
    // build from the board.
    fn make(&self, c: usize, opened: impl FnOnce()) -> Result<Option<std::sync::Arc<XChunkReady>>> {
        let slot = &self.slots[c];
        *x_lock(slot) = XSetupState::Building;
        let mut unbuilt = XUnbuilt(slot, &self.board, true);
        opened();
        let (state, made) = match self.board.build(|| (self.make)(c)) {
            Ok(Some(setup)) => {
                let ratio = crate::algorithm::blastx::seed::x_seed_diag::x_shared_table_ratio(
                    &setup.lookup,
                    self.options,
                );
                let ready = std::sync::Arc::new(XChunkReady {
                    params: setup.params,
                    lookup: setup.lookup,
                    xdrop: setup.xdrop,
                    ratio,
                    length: setup.length,
                    table: std::sync::Mutex::new(Some(setup.table)),
                });
                (
                    XSetupState::Ready(std::sync::Arc::clone(&ready)),
                    Ok(Some(ready)),
                )
            }
            Ok(None) => (XSetupState::Skipped, Ok(None)),
            Err(error) => (XSetupState::Failed, Err(error)),
        };
        unbuilt.2 = false;
        *x_lock(slot) = state;
        // The helpers waiting on the board for this setup look at its slot again.
        self.board.wake();
        made
    }

    // No NCBI counterpart: chunk `c`'s setup for a helper that took one of its tasks, waited for
    // while the loop's thread makes it (a large chunk's table takes seconds even in parts), the
    // helper taking items of its lookup table's build from the board meanwhile, and through the
    // build's serial steps spinning a little, then sleeping on the board until a pass is posted or
    // the setup is made (`XBuildBoard::wait`). A wait that spun, then yielded, held a CPU per
    // helper there beside the threads building (31 helpers at 32 threads, fly 2L 50 kb x the fly
    // proteins: 0.76 s of system time against 0.07 s when the next chunk's setup was made ahead;
    // 0.22 s with this wait and the flow's naps, `Ahead::x_new_flow_napping`).
    fn get(&self, c: usize) -> XGot {
        let (mut idle, mut drained) = (0u32, 0usize);
        loop {
            // Read before the slot: a pass posted or the setup's end after it ends the wait below.
            let seen = self.board.generation();
            match &*x_lock(&self.slots[c]) {
                XSetupState::Ready(ready) => return XGot::Ready(std::sync::Arc::clone(ready)),
                XSetupState::Skipped => return XGot::Skipped,
                XSetupState::Failed | XSetupState::Ended => return XGot::Failed,
                // `Empty` is not met: the slot is `Building` before the chunk's tasks are offered.
                XSetupState::Empty | XSetupState::Building => {}
            }
            if self.board.join(&mut drained) {
                idle = 0;
                continue;
            }
            idle = idle.saturating_add(1);
            if idle < 128 {
                std::hint::spin_loop();
            } else {
                self.board.wait(seen);
                idle = 0;
            }
        }
    }

    // No NCBI counterpart: the loop has ended chunk `c`: its setup is dropped (once the helpers
    // holding it let go).
    fn end(&self, c: usize) {
        *x_lock(&self.slots[c]) = XSetupState::Ended;
    }
}

// No NCBI counterpart (buffer reuse): a thread's diagonal table in the flow across chunks, made again
// when a task's chunk has another length (the last chunk of a split query is shorter): the table
// its thread keeps (`LOSAT_X_BXDIAGKEEP`, `x_bx_mem::XDiagSlot`) or one of its own.
enum XCrossScratch {
    Slot(usize, Option<super::x_bx_mem::XDiagSlot>),
    Owned(usize, Option<Diagonals>),
}

impl XCrossScratch {
    // No NCBI counterpart: whether the table serves a chunk of `length` letters (`Diagonals::x_fits`).
    fn fits(&self, length: usize, window: i32) -> bool {
        match self {
            Self::Slot(have, slot) => *have == length && slot.is_some(),
            Self::Owned(_, table) => table
                .as_ref()
                .is_some_and(|table| table.x_fits(length, window)),
        }
    }

    // No NCBI counterpart: buffer reuse only (a new table is `Diagonals::new`, the NCBI port).
    fn get(&mut self, length: usize, window: i32) -> Result<&mut Diagonals> {
        let fits = self.fits(length, window);
        match self {
            Self::Slot(have, slot) => {
                if !fits {
                    // The slot left gives its table back to this thread first.
                    *slot = None;
                    *slot = Some(super::x_bx_mem::XDiagSlot::new(length, window));
                    *have = length;
                }
                slot.as_mut().expect("set above").get()
            }
            Self::Owned(have, table) => {
                if !fits {
                    *table = Some(Diagonals::new(length, window)?);
                    *have = length;
                }
                Ok(table.as_mut().expect("set above"))
            }
        }
    }
}

/// No NCBI counterpart (scheduling only, item M8-FIX-DPPX7 of line RG-X): one part of a task in
/// `XSplit`: the subjects `first..end` searched in oid order by one thread, `next` the first not
/// started.
struct XPart<V> {
    first: usize,
    next: usize,
    /// Lowered when another thread takes the tail of the part (`XSplit::split`), or after a subject
    /// of this part or of one before it met an error (no later subject of the task is needed).
    end: usize,
    /// Whether a thread searches the part (not after it was left, `XSplit::leave`).
    taken: bool,
    /// The part's value once searched: its subjects with results, and the first error.
    value: Option<XValue<V>>,
}

/// No NCBI counterpart: a task's value as `Task` with values of type `V` (`SubjectComputation`).
type XValue<V> = (Vec<(usize, V)>, Option<(usize, anyhow::Error)>);

/// No NCBI counterpart: the parts of an `XSplit` and what its subjects are searched with, which the
/// task's own thread takes away once every part has its value (`XSplit::finish`).
struct XParts<W, V> {
    with: Option<std::sync::Arc<W>>,
    parts: Vec<XPart<V>>,
}

/// No NCBI counterpart (scheduling only, item M8-FIX-DPPX7 of line RG-X): a task of the flow across
/// chunks while it is searched (`run_chunks`), with what its subjects are searched with (`W`: the
/// chunk, its setup and the subjects' block), in parts. The thread that took the task searches its
/// first part; a thread with no task to take (a helper, or the task's own thread once its part is
/// searched) splits the part with the most subjects not yet started and takes the second half of
/// those as a part of its own (`split`). A task's last subjects are then searched on several
/// threads, so that at a chunk's end the helpers do not wait while one thread each searches the
/// chunk's last tasks (the next chunk's setup waits for that end: one lookup table at a time). The
/// task's value is its parts' values in oid order, up to the first part with an error: the value
/// of the task searched on one thread, as each subject's value depends on the subject and its chunk
/// alone (module comment) and a task ends at its first error. A thread lets go of `W` before it
/// sets its part's value, and the task's own thread takes `W` away once every part has its value,
/// so no thread holds the chunk's setup once the task's value is returned.
struct XSplit<W, V> {
    parts: std::sync::Mutex<XParts<W, V>>,
    /// Told when a part's value is set or a part is left.
    ended: std::sync::Condvar,
}

impl<W, V> XSplit<W, V> {
    // No NCBI counterpart: a task of the subjects `range`, one part, taken by the caller.
    fn new(with: std::sync::Arc<W>, range: std::ops::Range<usize>) -> Self {
        Self {
            parts: std::sync::Mutex::new(XParts {
                with: Some(with),
                parts: vec![XPart {
                    first: range.start,
                    next: range.start,
                    end: range.end,
                    taken: true,
                    value: None,
                }],
            }),
            ended: std::sync::Condvar::new(),
        }
    }

    // No NCBI counterpart: the most subjects not started in one part of the task (0: none, or the
    // task's value is being returned).
    fn left(&self) -> usize {
        let parts = x_lock(&self.parts);
        if parts.with.is_none() {
            return 0;
        }
        parts
            .parts
            .iter()
            .map(|part| part.end - part.next)
            .max()
            .unwrap_or(0)
    }

    // No NCBI counterpart: takes a part for this thread: for the task's own thread (`own`), a part
    // no thread searches (left, `leave`) if there is one; else the second half of the subjects not
    // started of the part with the most of them (the first such part), as a new part. Its index with
    // `W`, or `None` when no part has a subject not started.
    fn split_in(parts: &mut XParts<W, V>, own: bool) -> Option<(usize, std::sync::Arc<W>)> {
        let with = std::sync::Arc::clone(parts.with.as_ref()?);
        let parts = &mut parts.parts;
        if let Some(left) = parts
            .iter()
            .position(|part| own && !part.taken && part.value.is_none())
        {
            parts[left].taken = true;
            return Some((left, with));
        }
        let (widest, _) = parts
            .iter()
            .enumerate()
            .map(|(index, part)| (index, part.end - part.next))
            .filter(|&(_, left)| left > 0)
            .fold(
                None,
                |best: Option<(usize, usize)>, (index, left)| match best {
                    Some((_, most)) if most >= left => best,
                    _ => Some((index, left)),
                },
            )?;
        let part = &mut parts[widest];
        let (mid, end) = (part.next + (part.end - part.next) / 2, part.end);
        part.end = mid;
        parts.push(XPart {
            first: mid,
            next: mid,
            end,
            taken: true,
            value: None,
        });
        Some((parts.len() - 1, with))
    }

    // No NCBI counterpart: `split_in` on this task's parts for a thread with no task to take.
    fn split(&self) -> Option<(usize, std::sync::Arc<W>)> {
        Self::split_in(&mut x_lock(&self.parts), false)
    }

    // No NCBI counterpart: a thread lets go of part `part` without its value (its search unwound,
    // or the thread has no diagonal table for it): the task's own thread searches it, from its first
    // subject (`finish`).
    fn leave(&self, part: usize) {
        let part = &mut x_lock(&self.parts).parts[part];
        (part.next, part.taken) = (part.first, false);
        self.ended.notify_all();
    }

    // No NCBI counterpart: searches part `part` in oid order with `subject` (one subject's value,
    // `None` without results), up to its end as other threads lower it, lets go of `with`, and sets
    // the part's value. A part whose search unwinds is left (`leave`), after `with` is let go.
    fn search(
        &self,
        part: usize,
        with: std::sync::Arc<W>,
        mut subject: impl FnMut(&W, usize) -> Result<Option<V>>,
    ) {
        // Holds `W` while the part is searched; if the search unwinds, lets go of it, then of the
        // part.
        struct Leave<'a, W, V>(&'a XSplit<W, V>, usize, Option<std::sync::Arc<W>>);
        impl<W, V> Drop for Leave<'_, W, V> {
            fn drop(&mut self) {
                if let Some(with) = self.2.take() {
                    drop(with);
                    self.0.leave(self.1);
                }
            }
        }
        let mut leave = Leave(self, part, Some(with));
        let (mut kept, mut error) = (Vec::new(), None);
        loop {
            let oid = {
                let part = &mut x_lock(&self.parts).parts[part];
                if part.next >= part.end {
                    break;
                }
                part.next += 1;
                part.next - 1
            };
            let with = leave
                .2
                .as_deref()
                .expect("held until the part's value is set");
            match subject(with, oid) {
                Ok(Some(value)) => kept.push((oid, value)),
                Ok(None) => {}
                Err(failed) => {
                    // `next` is `oid + 1`, and no thread lowers `end` below `next`. The parts after
                    // `oid` are not in the task's value (`finish`): none starts another subject.
                    let parts = &mut x_lock(&self.parts).parts;
                    for later in parts.iter_mut().filter(|later| later.first > oid) {
                        later.end = later.end.min(later.next);
                    }
                    parts[part].end = oid + 1;
                    error = Some((oid, failed));
                    break;
                }
            }
        }
        leave.2 = None;
        x_lock(&self.parts).parts[part].value = Some((kept, error));
        self.ended.notify_all();
    }

    // No NCBI counterpart: the task's own thread once its first part is searched: it searches the
    // parts it takes (`split_in`, with `search`) while one is left, then waits for the parts other
    // threads search, takes `W` away, and returns the task's value (its parts' values in oid order
    // up to the first error).
    fn finish(&self, mut search: impl FnMut(usize, std::sync::Arc<W>)) -> XValue<V> {
        let mut parts = x_lock(&self.parts);
        loop {
            if let Some((part, with)) = Self::split_in(&mut parts, true) {
                drop(parts);
                search(part, with);
                parts = x_lock(&self.parts);
            } else if parts.parts.iter().all(|part| part.value.is_some()) {
                break;
            } else {
                parts = self
                    .ended
                    .wait(parts)
                    .unwrap_or_else(std::sync::PoisonError::into_inner);
            }
        }
        parts.with = None;
        let parts = &mut parts.parts;
        parts.sort_unstable_by_key(|part| part.first);
        let mut kept = Vec::new();
        for part in parts.drain(..) {
            let (values, error) = part.value.expect("every part has its value");
            kept.extend(values);
            if error.is_some() {
                return (kept, error);
            }
        }
        (kept, None)
    }
}

/// No NCBI counterpart: what the parts of a task of the flow across chunks are searched with
/// (`XSplit`): its chunk, the chunk's setup, and the task's subjects read at once (`search_task`).
struct XWith {
    chunk: usize,
    ready: std::sync::Arc<XChunkReady>,
    block: Option<crate::algorithm::blastx::x_db_stream::XBlock>,
}

/// No NCBI counterpart (scheduling only): the tasks of a flow across chunks being searched
/// (`XSplit`), for the threads with no task to take.
struct XSplits<W, V>(std::sync::Mutex<Vec<std::sync::Arc<XSplit<W, V>>>>);

/// No NCBI counterpart: takes a task off `XSplits` when its own thread is done with it, also when
/// that thread unwinds.
struct XListed<'a, W, V>(&'a XSplits<W, V>, std::sync::Arc<XSplit<W, V>>);

impl<W, V> Drop for XListed<'_, W, V> {
    fn drop(&mut self) {
        let mut tasks = x_lock(&(self.0).0);
        if let Some(at) = tasks
            .iter()
            .position(|task| std::sync::Arc::ptr_eq(task, &self.1))
        {
            tasks.swap_remove(at);
        }
    }
}

impl<W, V> XSplits<W, V> {
    // No NCBI counterpart: an empty list.
    fn new() -> Self {
        Self(std::sync::Mutex::new(Vec::new()))
    }

    // No NCBI counterpart: lists `task` until the guard returned is dropped.
    fn list(&self, task: &std::sync::Arc<XSplit<W, V>>) -> XListed<'_, W, V> {
        x_lock(&self.0).push(std::sync::Arc::clone(task));
        XListed(self, std::sync::Arc::clone(task))
    }

    // No NCBI counterpart: the listed task with the most subjects not started in one part (the
    // first listed of those), if any has one.
    fn widest(&self) -> Option<std::sync::Arc<XSplit<W, V>>> {
        let tasks = x_lock(&self.0);
        let mut best: Option<(usize, &std::sync::Arc<XSplit<W, V>>)> = None;
        for task in tasks.iter() {
            let left = task.left();
            if left > best.map_or(0, |(most, _)| most) {
                best = Some((left, task));
            }
        }
        best.map(|(_, task)| std::sync::Arc::clone(task))
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:237-271
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1413
/// EXPERIMENT (LOSAT_X_BXCHUNKCROSS, in the strict set): the chunk loop of a split query whose chunks
/// `search::search_core` searches one after another, each with the subject flow
/// (`LOSAT_X_BXCHUNKFLOW`), as one flow of tasks across the chunks. Task `c * tasks + t` is task `t`
/// (at most `k` subjects, `XTasks`) of chunk `c`. This thread makes each chunk's setup (`make(c)`:
/// `search_core`'s statements before the chunk's subject loop, a function of the chunk alone) when
/// it reaches the chunk, once it has ended the chunk before, so one chunk's setup is alive at a
/// time; the parts of its lookup table's build (`LOSAT_X_BXBUILDPAR`) are taken by this thread and
/// by the helpers that wait for the setup, on a build board (`XBuildBoard`, `x_clut_par.rs`), for
/// every chunk alike. The helpers search up to a window ahead of this thread within its chunk: the
/// tasks offered are those of this thread's chunk only, offered once its setup is being made, so
/// that the helpers that take the first of them wait for the setup there and take its parts. This
/// thread makes the sink calls of the loop in its order: per chunk `chunk_start`, the subjects as
/// `run` hands them, `chunk_end`; a chunk without a valid context gets `chunk_start` only; a setup
/// that fails returns its error after that chunk's `chunk_start`. A task's value depends on its
/// chunk and subjects alone (module comment), so only which thread computes what, and when,
/// changes.
#[allow(clippy::too_many_arguments)]
pub(super) fn run_chunks(
    k: usize,
    chunks: &[crate::algorithm::blastx::split::QueryChunk],
    make: &(dyn Fn(usize) -> Result<Option<XChunkSetup>> + Sync),
    subjects: Subjects<'_>,
    options: &ResolvedOptions,
    helpers: usize,
    keep: bool,
    x_containment: bool,
    capped: bool,
    is_split: bool,
    sink: &mut impl PreliminarySink,
) -> Result<()> {
    let bounds = XTasks::new(k, subjects);
    let tasks = bounds.count();
    let total = chunks.len() * tasks;
    let setups = XSetups {
        slots: (0..chunks.len())
            .map(|_| std::sync::Mutex::new(XSetupState::Empty))
            .collect(),
        make,
        options,
        board: XBuildBoard::new(),
    };
    let window = options.window_size;
    // The tasks being searched, in parts (`XSplit`): with the chunk's index, its setup and the
    // subjects' block.
    let splits = XSplits::new();
    // Searches part `part` of `task` with `with` on `table`.
    let search_part = |task: &XSplit<XWith, SubjectComputation>,
                       part: usize,
                       with: std::sync::Arc<XWith>,
                       table: &mut Diagonals| {
        crate::algorithm::blastx::seed::x_seed_diag::x_take_table_ratio(
            &with.ready.lookup,
            with.ready.ratio,
        );
        task.search(part, with, |with, oid| {
            search_subject(
                subjects.x_with_block(with.block.as_ref()),
                &chunks[with.chunk].prepared,
                &with.ready.params,
                options,
                &with.ready.lookup,
                table,
                with.ready.xdrop,
                oid,
                x_containment,
            )
        });
    };
    let compute = |index: usize, scratch: &mut XCrossScratch| -> Task {
        let (c, task) = (index / tasks, index % tasks);
        // A chunk without a valid context (or whose setup failed) has no task to search; the loop
        // does not take its values.
        let XGot::Ready(ready) = setups.get(c) else {
            return (Vec::new(), None);
        };
        crate::algorithm::blastx::seed::x_seed_diag::x_take_table_ratio(&ready.lookup, ready.ratio);
        let range = bounds.range(task);
        let table = match scratch.get(ready.length, window) {
            Ok(table) => table,
            Err(error) => return (Vec::new(), Some((range.start, error))),
        };
        // The task's subjects, read at once when the subjects are read in blocks (`search_task`);
        // an error stops the flow at the task's first subject.
        let block = match subjects.x_read_range(range.start, range.end) {
            Ok(block) => block,
            Err(error) => return (Vec::new(), Some((range.start, error))),
        };
        let with = std::sync::Arc::new(XWith {
            chunk: c,
            ready,
            block,
        });
        let task = std::sync::Arc::new(XSplit::new(std::sync::Arc::clone(&with), range));
        let _listed = splits.list(&task);
        search_part(&task, 0, with, table);
        task.finish(|part, with| search_part(&task, part, with, table))
    };
    // A helper with no task to take searches part of a task another thread searches (`XSplit`):
    // the task with the most subjects not started in one part, if this thread has a diagonal table
    // for its chunk.
    let idle = |scratch: &mut XCrossScratch| -> bool {
        let Some(task) = splits.widest() else {
            return false;
        };
        let Some((part, with)) = task.split() else {
            return false;
        };
        match scratch.get(with.ready.length, window) {
            Ok(table) => {
                search_part(&task, part, with, table);
                true
            }
            Err(_) => {
                drop(with);
                task.leave(part);
                false
            }
        }
    };
    // Sixteen tasks per thread ahead of this thread (`run` keeps four): a task much slower than
    // the others (a subject with many hits) holds this thread at its place in the order while the
    // helpers search the rest of the window, and with four per thread they ran out of tasks and
    // spun (16 threads, fly 2L 50 kb x the fly proteins: 1.6 s of `sched_yield` in 0.69 s); with
    // sixteen they seldom do (0.08 s), and the tasks held at once stay few next to the lookup
    // tables (only subjects with hits are kept). Waits nap (the helpers wait at each chunk's end).
    // Inside the capped batch flow the helpers leave once every task is claimed.
    let ahead =
        crate::utils::xahead::Ahead::x_new_flow_napping(X_CROSS_AHEAD * (helpers + 1), capped);
    let scratches: Vec<_> = (0..helpers)
        .map(|_| {
            if keep {
                XCrossScratch::Slot(0, None)
            } else {
                XCrossScratch::Owned(0, None)
            }
        })
        .collect();
    let x_t = super::super::x_timing::lap();
    let mut own = XCrossScratch::Owned(0, None);
    let result = x_with_helpers_idle(Some(&ahead), scratches, &compute, &idle, || {
        for (c, chunk) in chunks.iter().enumerate() {
            sink.chunk_start(chunk)?;
            // The tasks offered are this chunk's only (`x_announce_until`), so that no thread
            // waits for a setup this thread does not make yet (this thread too takes offered tasks
            // while it waits for one, `Ahead::take`); the indexes left below `first` (the tasks of
            // a chunk without a valid context not yet offered) are closed.
            let (first, end) = (c * tasks, (c + 1) * tasks);
            let offer = |at: usize| ahead.x_announce_until(at, end, total, |index| index >= first);
            let Some(ready) = setups.make(c, || offer(first))? else {
                // No valid context: the serial loop goes on to the next chunk.
                continue;
            };
            if !own.fits(ready.length, window) {
                if let Some(table) = x_lock(&ready.table).take() {
                    own = XCrossScratch::Owned(ready.length, Some(table));
                }
            }
            let batch = &chunk.prepared;
            let params = &ready.params;
            for task in 0..tasks {
                let index = first + task;
                offer(index);
                let (kept, error) = match ahead.take(index, &mut own, &compute) {
                    Some(value) => value,
                    None => compute(index, &mut own),
                };
                if shadow() {
                    x_shadow_check(
                        &kept,
                        error.as_ref().map(|(oid, _)| *oid),
                        &compute(index, &mut own),
                    );
                }
                let range = bounds.range(task);
                let end = error.as_ref().map_or(range.end, |(oid, _)| *oid);
                let mut kept = kept.into_iter().peekable();
                for oid in range.start..end {
                    let computed = match kept.next_if(|(kept_oid, _)| *kept_oid == oid) {
                        Some((_, computed)) => computed,
                        None => SubjectComputation::empty(),
                    };
                    sink.subject_start(oid, batch, params, computed.prepared_link)?;
                    for (h, contained) in &computed.containment {
                        sink.containment(h, *contained);
                    }
                    let SubjectComputation { raw, purged, .. } = computed;
                    if options.gapped && !raw.is_empty() {
                        sink.preliminary_purge(oid, &raw, &purged)?;
                    }
                    sink.subject(oid, &purged, batch, params)?;
                }
                if let Some((_, error)) = error {
                    return Err(error);
                }
            }
            drop(ready);
            setups.end(c);
            sink.chunk_end(chunk, is_split)?;
        }
        Ok(())
    });
    super::super::x_timing::subject_flow(
        x_t,
        total as u64,
        ahead.counts(),
        setups.board.posted_passes() as u64,
    );
    result
}

#[cfg(test)]
#[path = "x_subject_flow_tests.rs"]
mod tests;
