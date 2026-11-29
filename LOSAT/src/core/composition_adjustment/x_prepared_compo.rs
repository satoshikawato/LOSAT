//! Prepared BLASTP composition inputs. The opt-in experiment retains only one bounded group.
//! NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1439-1530
//! No NCBI counterpart: ownership and diagnostics around the existing exact helpers. No result
//! is accepted on a pointer or a hash; every input of the reused preparation is compared by bits.

use super::*;
use crate::core::composition_adjustment::x_newton_lanes::{
    self, NewtonInput, NewtonOutput, NewtonQ,
};
use std::cell::{Cell, RefCell};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::time::Instant;

// No NCBI counterpart: storage limits, checked before preparation or allocation. A skipped
// input is computed by the original call later. These limits change no search decision.
const MAX_ENTRIES: usize = 64;
const MAX_BYTES: usize = 512 * 1024;

// No NCBI counterpart: a directly exercised experimental switch, read once per process.
#[inline]
pub(crate) fn enabled() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("LOSAT_X_PREPARED_COMPO").is_some_and(|v| v == "1"))
}

// No NCBI counterpart: the comparison workflow sets this diagnostic in a separate process.
#[inline]
fn timing() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("LOSAT_PREPARED_TIMING").is_some_and(|v| v == "1"))
}

// No NCBI counterpart: inclusive intervals, restricted to BLASTP redo and its prefetch.
#[derive(Clone, Copy)]
pub(crate) enum Phase {
    PrefetchPrepare,
    RedoPrepare,
    Range,
    Adjust,
    Lookup,
    Prefix,
    Input,
    Newton,
    Matrix,
    RedoDp,
    TraceWalk,
    EditCopy,
    Handoff,
}
const PHASE_NAMES: [&str; 13] = [
    "prefetch_prepare",
    "redo_prepare",
    "range",
    "adjust",
    "lookup",
    "prefix",
    "input",
    "newton",
    "matrix",
    "redo_dp",
    "trace_walk",
    "edit_copy",
    "handoff",
];
static NS: [AtomicU64; 13] = [const { AtomicU64::new(0) }; 13];
static CALLS: [AtomicU64; 13] = [const { AtomicU64::new(0) }; 13];
static BUILT: AtomicU64 = AtomicU64::new(0);
static HITS: AtomicU64 = AtomicU64::new(0);
static MISSES: AtomicU64 = AtomicU64::new(0);
static DECLINED: AtomicU64 = AtomicU64::new(0);
static DROPPED: AtomicU64 = AtomicU64::new(0);
static PEAK_ENTRIES: AtomicUsize = AtomicUsize::new(0);
static PEAK_BYTES: AtomicUsize = AtomicUsize::new(0);

thread_local! {
    // No NCBI counterpart: diagnostics only; not consulted by the search or the prepared store.
    static DEPTH: Cell<usize> = const { Cell::new(0) };
    // No NCBI counterpart: one bounded batch per worker, replaced at the next BLASTP prefetch.
    static READY: RefCell<Option<PreparedBatch>> = const { RefCell::new(None) };
}

// No NCBI counterpart: guards restore the diagnostic context also on a returned error.
pub(crate) struct Scope(bool);
impl Scope {
    #[inline]
    pub(crate) fn enter() -> Self {
        let on = timing();
        if on {
            DEPTH.with(|depth| depth.set(depth.get() + 1));
        }
        Self(on)
    }
}
impl Drop for Scope {
    fn drop(&mut self) {
        if self.0 {
            DEPTH.with(|depth| depth.set(depth.get() - 1));
        }
    }
}

// No NCBI counterpart: no clock or thread-local access when the diagnostic is off.
pub(crate) struct Timer(Option<(Instant, Phase)>);
impl Timer {
    #[inline]
    pub(crate) fn start(phase: Phase) -> Self {
        let active = timing() && DEPTH.with(|depth| depth.get() != 0);
        Self(active.then(|| (Instant::now(), phase)))
    }
}
impl Drop for Timer {
    fn drop(&mut self) {
        if let Some((start, phase)) = self.0 {
            NS[phase as usize].fetch_add(start.elapsed().as_nanos() as u64, Ordering::Relaxed);
            CALLS[phase as usize].fetch_add(1, Ordering::Relaxed);
        }
    }
}

// No NCBI counterpart: the counters are not used by any calculation or admission decision.
fn count(counter: &AtomicU64, n: usize) {
    if timing() {
        counter.fetch_add(n as u64, Ordering::Relaxed);
    }
}

// No NCBI counterpart: one separate record at the existing end-of-command diagnostic hook.
pub(crate) fn print() {
    if !timing() {
        return;
    }
    let mut line = format!(
        "[PREPARED_COMPO] enabled={} built={} hits={} misses={} declined={} dropped={} max_entries={} max_bytes={}",
        usize::from(enabled()), BUILT.load(Ordering::Relaxed), HITS.load(Ordering::Relaxed),
        MISSES.load(Ordering::Relaxed), DECLINED.load(Ordering::Relaxed),
        DROPPED.load(Ordering::Relaxed), PEAK_ENTRIES.load(Ordering::Relaxed),
        PEAK_BYTES.load(Ordering::Relaxed),
    );
    use std::fmt::Write;
    for (i, name) in PHASE_NAMES.iter().enumerate() {
        let _ = write!(
            line,
            " {}_ns={} {}_calls={}",
            name,
            NS[i].load(Ordering::Relaxed),
            name,
            CALLS[i].load(Ordering::Relaxed)
        );
    }
    eprintln!("{line}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1354-1399,1487-1517
// No NCBI counterpart: the workspace inputs shared by this batch. mat_final is an output and
// is deliberately not a key. start_matrix/start_freq_ratios/ungapped_lambda are read from the
// current MatrixInfo by finalization; they do not enter the reused preparation or Newton solve.
struct Context {
    matrix: ScoringMatrix,
    position_based: bool,
    mat_b: [[f64; COMPO_NUM_TRUE_AA]; COMPO_NUM_TRUE_AA],
    first: [f64; COMPO_NUM_TRUE_AA],
    second: [f64; COMPO_NUM_TRUE_AA],
}

fn bits_equal(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(a, b)| a.to_bits() == b.to_bits())
}

impl Context {
    fn new(matrix: &BlastMatrixInfo, workspace: &BlastCompositionWorkspace) -> Self {
        Self {
            matrix: matrix.matrix,
            position_based: matrix.position_based,
            mat_b: workspace.mat_b,
            first: workspace.first_standard_freq,
            second: workspace.second_standard_freq,
        }
    }
    fn matches(&self, matrix: &BlastMatrixInfo, workspace: &BlastCompositionWorkspace) -> bool {
        self.matrix == matrix.matrix
            && self.position_based == matrix.position_based
            && bits_equal(&self.first, &workspace.first_standard_freq)
            && bits_equal(&self.second, &workspace.second_standard_freq)
            && self
                .mat_b
                .iter()
                .zip(workspace.mat_b.iter())
                .all(|(a, b)| bits_equal(a, b))
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1439-1453,1487-1517
// No NCBI counterpart: exact caller inputs of the preparation, not a sequence identifier.
struct Key {
    query: BlastAminoAcidComposition,
    subject: BlastAminoAcidComposition,
    query_length: i32,
    subject_length: i32,
    mode: BlastCompoAdjustMode,
}
impl Key {
    fn matches(
        &self,
        query: &BlastAminoAcidComposition,
        qlen: i32,
        subject: &BlastAminoAcidComposition,
        slen: i32,
        mode: BlastCompoAdjustMode,
    ) -> bool {
        self.query_length == qlen
            && self.subject_length == slen
            && self.mode == mode
            && self.query.num_true_amino_acids == query.num_true_amino_acids
            && self.subject.num_true_amino_acids == subject.num_true_amino_acids
            && bits_equal(&self.query.prob, &query.prob)
            && bits_equal(&self.subject.prob, &subject.prob)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1354-1408,1487-1517
// No NCBI counterpart: the existing helper prepares these exact arrays once; a successful key
// check transfers them and the solver's result to the original Blast_AdjustScores call.
struct Pending {
    key: Key,
    query: [f64; COMPO_NUM_TRUE_AA],
    subject: [f64; COMPO_NUM_TRUE_AA],
    input: NewtonInput,
}
pub(super) struct PreparedCompoAdjust {
    pending: Pending,
    output: Box<NewtonOutput>,
}
impl PreparedCompoAdjust {
    pub(super) fn probabilities(&self) -> ([f64; COMPO_NUM_TRUE_AA], [f64; COMPO_NUM_TRUE_AA]) {
        (self.pending.query, self.pending.subject)
    }
    // x_newton_input returns only this rule's constrained problems.
    pub(super) fn rule(&self) -> EMatrixAdjustRule {
        EMatrixAdjustRule::UserSpecifiedRelEntropy
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1401-1408
    // Failure leaves mat_final alone and falls through to the unchanged scaling path. Success
    // installs the same final iterate before the same score conversion and integer rounding.
    pub(super) fn finish(
        self,
        matrix: &BlastMatrixInfo,
        workspace: &mut BlastCompositionWorkspace,
    ) -> Option<AdjustedProteinMatrix> {
        if self.output.status != 0 {
            return None;
        }
        for i in 0..COMPO_NUM_TRUE_AA {
            for j in 0..COMPO_NUM_TRUE_AA {
                workspace.mat_final[i][j] = self.output.x[i * COMPO_NUM_TRUE_AA + j];
            }
        }
        Some(scores_std_alphabet(
            &workspace.mat_final,
            matrix,
            &self.pending.input.row,
            &self.pending.input.col,
        ))
    }
}

// No NCBI counterpart: the conservative bound includes both construction and completed-batch
// vectors, their capacities, one shared q, the context, all outputs, and wrapper slots. No
// sequence, HSP list, or whole-database result is retained here.
fn accounted_bytes(capacity: usize) -> usize {
    std::mem::size_of::<Context>()
        + std::mem::size_of::<[f64; 400]>()
        + std::mem::size_of::<BatchBuilder>()
        + std::mem::size_of::<PreparedBatch>()
        + capacity
            * (std::mem::size_of::<Pending>()
                + std::mem::size_of::<NewtonInput>()
                + std::mem::size_of::<PreparedCompoAdjust>()
                + std::mem::size_of::<NewtonOutput>()
                + 4 * std::mem::size_of::<usize>())
}

pub(crate) struct BatchBuilder {
    context: Context,
    pending: Vec<Pending>,
    shared_q: Option<NewtonQ>,
}
impl BatchBuilder {
    fn new(matrix: &BlastMatrixInfo, workspace: &BlastCompositionWorkspace) -> Self {
        Self {
            context: Context::new(matrix, workspace),
            pending: Vec::new(),
            shared_q: None,
        }
    }
    // No NCBI counterpart: release the previous group's leftovers before allocating the next
    // group. Keeping both while solving would double the declared memory bound.
    pub(crate) fn begin(matrix: &BlastMatrixInfo, workspace: &BlastCompositionWorkspace) -> Self {
        READY.with(|ready| {
            if let Some(old) = ready.borrow_mut().take() {
                count(
                    &DROPPED,
                    old.entries.iter().filter(|entry| entry.is_some()).count(),
                );
            }
        });
        Self::new(matrix, workspace)
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1354-1399,1487-1517
    // No NCBI counterpart: keeps the existing x_newton_input result and its original inputs.
    // If the bounded group cannot hold another problem, the original call computes it later.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn push(
        &mut self,
        matrix: &BlastMatrixInfo,
        query: &BlastAminoAcidComposition,
        qlen: i32,
        subject: &BlastAminoAcidComposition,
        slen: i32,
        mode: BlastCompoAdjustMode,
        workspace: &BlastCompositionWorkspace,
    ) {
        if self.pending.len() == MAX_ENTRIES
            || accounted_bytes(MAX_ENTRIES) > MAX_BYTES
            || !self.context.matches(matrix, workspace)
        {
            count(&DECLINED, 1);
            return;
        }
        let Some(input) = x_newton_input(
            matrix,
            query,
            qlen,
            subject,
            slen,
            mode,
            workspace,
            &mut self.shared_q,
        ) else {
            count(&DECLINED, 1);
            return;
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1450-1453
        // These are copied, unmodified inputs for the pair p-value, which is still computed at
        // its original call site. The pseudocounted arrays in input have a different purpose.
        let mut permuted_query = [0.0; COMPO_NUM_TRUE_AA];
        let mut permuted_subject = [0.0; COMPO_NUM_TRUE_AA];
        gather_letter_probs(&mut permuted_query, &query.prob);
        gather_letter_probs(&mut permuted_subject, &subject.prob);
        self.pending.push(Pending {
            key: Key {
                query: query.clone(),
                subject: subject.clone(),
                query_length: qlen,
                subject_length: slen,
                mode,
            },
            query: permuted_query,
            subject: permuted_subject,
            input,
        });
    }
    fn solve(self) -> PreparedBatch {
        let handoff_timer = Timer::start(Phase::Handoff);
        let inputs: Vec<_> = self
            .pending
            .iter()
            .map(|entry| entry.input.clone())
            .collect();
        let mut outputs: Vec<_> = (0..inputs.len())
            .map(|_| Box::new(NewtonOutput::new()))
            .collect();
        drop(handoff_timer);
        x_newton_lanes::solve_batch(&inputs, &mut outputs);
        let _handoff_timer = Timer::start(Phase::Handoff);
        let entries = self
            .pending
            .into_iter()
            .zip(outputs)
            .map(|(pending, output)| Some(PreparedCompoAdjust { pending, output }))
            .collect();
        PreparedBatch {
            context: self.context,
            entries,
        }
    }
    pub(crate) fn install(self) {
        let count_built = self.pending.len();
        let batch = self.solve();
        count(&BUILT, count_built);
        if timing() {
            PEAK_ENTRIES.fetch_max(count_built, Ordering::Relaxed);
            PEAK_BYTES.fetch_max(accounted_bytes(MAX_ENTRIES), Ordering::Relaxed);
        }
        READY.with(|ready| {
            let mut ready = ready.borrow_mut();
            if let Some(old) = ready.take() {
                count(
                    &DROPPED,
                    old.entries.iter().filter(|entry| entry.is_some()).count(),
                );
            }
            *ready = Some(batch);
        });
    }
}

struct PreparedBatch {
    context: Context,
    entries: Vec<Option<PreparedCompoAdjust>>,
}
impl PreparedBatch {
    #[allow(clippy::too_many_arguments)]
    fn take(
        &mut self,
        matrix: &BlastMatrixInfo,
        query: &BlastAminoAcidComposition,
        qlen: i32,
        subject: &BlastAminoAcidComposition,
        slen: i32,
        mode: BlastCompoAdjustMode,
        workspace: &BlastCompositionWorkspace,
    ) -> Option<PreparedCompoAdjust> {
        // No mutation until the entire preparation context and caller input match by bits.
        if !self.context.matches(matrix, workspace) {
            return None;
        }
        let index = self.entries.iter().position(|entry| {
            entry
                .as_ref()
                .is_some_and(|entry| entry.pending.key.matches(query, qlen, subject, slen, mode))
        })?;
        self.entries[index].take()
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1439-1530
// No NCBI counterpart: a miss changes no workspace or search state. The original path follows.
#[allow(clippy::too_many_arguments)]
pub(super) fn take(
    matrix: &BlastMatrixInfo,
    query: &BlastAminoAcidComposition,
    qlen: i32,
    subject: &BlastAminoAcidComposition,
    slen: i32,
    mode: BlastCompoAdjustMode,
    workspace: &BlastCompositionWorkspace,
) -> Option<PreparedCompoAdjust> {
    if !enabled() {
        return None;
    }
    let _timer = Timer::start(Phase::Lookup);
    let result = READY.with(|ready| {
        ready
            .borrow_mut()
            .as_mut()
            .and_then(|batch| batch.take(matrix, query, qlen, subject, slen, mode, workspace))
    });
    count(if result.is_some() { &HITS } else { &MISSES }, 1);
    result
}

#[cfg(test)]
#[path = "x_prepared_compo_tests.rs"]
mod tests;
