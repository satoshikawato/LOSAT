//! Readers of NCBI's frozen trace files (`docs/evidence/...`) for the TBLASTN unit tests, and the
//! usual profile of their runs. A test names the folder, the options that differ from the usual
//! ones and what it expects; the loads, the row parsers and the event loops stand here once.
//!
//! A missing file, a short row or a number that does not parse panics, as `unwrap` does in a test.
//! `Trace::rows` returns every row of a record and does not count them: a test that needs a number
//! asserts it, and a test that compares the list with the Rust side fails on a row too many or too
//! few. Some readers leave rows out on purpose, and say so: `Trace::table` (the header line),
//! `Trace::first` (the later rows), `Trace::events` (the other events), `traceback_outputs` (the
//! passes that ended at a fence) and `link_rows_by_oid` (the events that the test does not take or
//! that have no subject).
//!
//! No NCBI counterpart: test plumbing. Each trace file comes from a comparison-only probe of NCBI's
//! code (`docs/evidence/tlosan_stage_c/ncbi_*_trace.c`, `docs/evidence/tlosan_stage_d/`); the
//! parsers name the probe that defines their columns, and the test that reads a file cites the NCBI
//! code that the probe follows.

use super::search_gapped::{
    preliminary_hsps_of_letters, GappedHsp, PreliminaryEvent, PreliminaryProfile, PreliminaryStages,
};
use super::search_init::InitHsp;
use super::search_seed::Seed;
use super::stage_d_kappa_params::{local_extension_final_xdrop, local_kappa_redo_params};
use super::stage_d_linking::{link_preliminary_hsps, reap_by_evalue, LinkedHsp, LinkedHspList};
use super::stage_d_stats::{
    local_parameters_for_call, LocalLinkParameters, LocalParameterCall, LocalParameterOptions,
    LocalSubjectParameters,
};
use crate::common::GapEditOp;
use crate::config::{ProteinScoringSpec, ScoringMatrix};
use crate::core::composition_adjustment::adjust_scores::read_aa_composition;
use crate::core::composition_adjustment::redo_alignment::{
    build_query_word_hashes, BlastCompoAdjustMode, BlastCompoAlignment, BlastCompoQueryInfo,
    BlastCompoSequenceData, BlastRedoAlignParams,
};
use crate::stats::spouge::{lookup_protein_gumbel_params, BlastGumbelBlk};
use crate::stats::tables::{
    lookup_protein_params_gapped, lookup_protein_params_ungapped, KarlinParams,
};
use crate::utils::matrix::{aa_char_to_ncbistdaa, BLASTAA_SIZE};
use crate::utils::seg::SegParams;
use std::collections::HashMap;
use std::fmt::Debug;
use std::fs;
use std::str::FromStr;

/// The frames of a subject in the order of NCBI's six frame calls.
pub(super) const FRAMES: [i8; 6] = [1, 2, 3, -1, -2, -3];

/// The run that most traces come from: BLOSUM62, word size 3, threshold 13, gap costs 11 and 1,
/// one query context, no masking, cutoffs 0. A test writes the fields where its run differs.
pub(super) const PROFILE: PreliminaryProfile<'static> = PreliminaryProfile {
    seg: None,
    soft_masking: false,
    threshold: 13,
    window: 40,
    word_xdrop: &[16],
    word_cutoff: &[0],
    mask_lowercase: false,
    matrix: ScoringMatrix::Blosum62,
    word_size: 3,
    gap_open: 11,
    gap_extend: 1,
    gap_xdrop: 38,
    gapped_cutoff: &[0],
    hsp_num_max: i32::MAX as usize,
    gapped: true,
    subject_besthit: false,
};

/// `PROFILE` for the three query contexts of the multi-query run. Its word and gapped cutoffs are
/// 0, 0 and `i32::MAX`, the last for the third context (`no_hit_x`, 120 X: an invalid context);
/// the tests that take the gapped cutoffs of all three from the probe's files write them.
pub(super) const MULTI_QUERY: PreliminaryProfile<'static> = PreliminaryProfile {
    word_xdrop: &[16, 16, 0],
    word_cutoff: &[0, 0, i32::MAX],
    gapped_cutoff: &[0, 0, i32::MAX],
    ..PROFILE
};

const EVIDENCE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../docs/evidence/");

/// (score, frame, q_start, q_end, s_start, s_end): the fields of an HSP that the trace rows of an
/// append, a traceback and a link share. The trace side (`Row::append_out`, `traceback_out`) and
/// the Rust side (`hsp_row`, `context_row`) are compared as these tuples.
pub(super) type HspRow = (i32, i8, i32, i32, i32, i32);
/// (context, `HspRow`).
pub(super) type ContextRow = (usize, HspRow);
/// (q_seed, s_seed, q_start, s_start, length, score): an `INIT` row and an `InitHsp`.
pub(super) type InitRow = (u32, u32, i32, i32, i32, i32);

/// The bytes of a file; a missing file panics.
fn read_text(path: &str) -> String {
    fs::read_to_string(path).unwrap()
}

/// The records of a FASTA file as (header line without `>`, sequence). The id of a record is its
/// whole header line.
fn read_fasta(path: &str) -> Vec<(String, Vec<u8>)> {
    let text = read_text(path);
    let mut records: Vec<(String, Vec<u8>)> = Vec::new();
    for line in text.lines() {
        if let Some(id) = line.strip_prefix('>') {
            records.push((id.to_string(), Vec::new()));
        } else {
            records.last_mut().unwrap().1.extend(line.as_bytes());
        }
    }
    records
}

/// The sequences of `records`.
pub(super) fn slices(records: &[(String, Vec<u8>)]) -> Vec<&[u8]> {
    records
        .iter()
        .map(|(_, sequence)| sequence.as_slice())
        .collect()
}

/// The bytes as two hex digits each, as the probes print query bytes.
pub(super) fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|byte| format!("{byte:02x}")).collect()
}

/// A subject of `before` codons ATG, then `insert`, then `after` codons ATG.
pub(super) fn atg_around(insert: &[u8], before: usize, after: usize) -> Vec<u8> {
    [b"ATG".repeat(before), insert.to_vec(), b"ATG".repeat(after)].concat()
}

/// The long subject of the chunked runs: `plus1` of `run_20260923` between 4,999,950 and 250
/// codons ATG (15,000,962 bases), so that a search cuts it into two chunks.
pub(super) fn long_subject() -> Vec<u8> {
    let plus1 = Folder::stage_c("run_20260923").subject_named("plus1");
    let subject = atg_around(&plus1, 4_999_950, 250);
    assert_eq!(subject.len(), 15_000_962);
    subject
}

/// Asserts `actual == expected`; a difference panics with the first differing item and the counts.
pub(super) fn assert_same_list<T: PartialEq + Debug>(what: &str, actual: &[T], expected: &[T]) {
    if actual != expected {
        let first = actual
            .iter()
            .zip(expected)
            .position(|(left, right)| left != right)
            .unwrap_or(actual.len().min(expected.len()));
        panic!(
            "first {what} difference at {first}: Rust={:?}, NCBI={:?}; counts Rust={} NCBI={}",
            actual.get(first),
            expected.get(first),
            actual.len(),
            expected.len()
        );
    }
}

/// One folder of `docs/evidence`: the query, the subjects and the trace files of a run.
pub(super) struct Folder {
    root: String,
}

impl Folder {
    /// `name` is the folder below `docs/evidence`, for example `tlosan_stage_d/run_20260924`.
    pub(super) fn new(name: &str) -> Self {
        Self {
            root: format!("{EVIDENCE}{name}/"),
        }
    }

    /// A run of stage C (`tlosan_stage_c/{name}`).
    pub(super) fn stage_c(name: &str) -> Self {
        Self::new(&format!("tlosan_stage_c/{name}"))
    }

    fn path(&self, file: &str) -> String {
        format!("{}{file}", self.root)
    }

    pub(super) fn text(&self, file: &str) -> String {
        read_text(&self.path(file))
    }

    pub(super) fn trace(&self, file: &str) -> Trace {
        Trace {
            text: self.text(file),
        }
    }

    pub(super) fn fasta(&self, file: &str) -> Vec<(String, Vec<u8>)> {
        read_fasta(&self.path(file))
    }

    /// The records of `query.faa`.
    pub(super) fn queries(&self) -> Vec<(String, Vec<u8>)> {
        self.fasta("query.faa")
    }

    /// The first record of `query.faa`.
    pub(super) fn query(&self) -> Vec<u8> {
        self.queries().remove(0).1
    }

    /// The first record of `subjects.fna`.
    pub(super) fn subject(&self) -> Vec<u8> {
        self.fasta("subjects.fna").remove(0).1
    }

    /// The record `id` of `subjects.fna`.
    pub(super) fn subject_named(&self, id: &str) -> Vec<u8> {
        let subjects = self.fasta("subjects.fna");
        subjects.into_iter().find(|(name, _)| name == id).unwrap().1
    }
}

/// The text of a trace file. Its rows are lines of tab-separated fields, the first field the
/// record.
pub(super) struct Trace {
    text: String,
}

impl Trace {
    /// The lines that are `key` or begin with `key` and a tab; `key` is a record (`GAPPED_HSP`) or
    /// its first fields (`D_HSP\t0\tlink_before`).
    fn raw(&self, key: &str) -> Vec<&str> {
        let prefix = format!("{key}\t");
        let lines = self.text.lines();
        lines
            .filter(|line| *line == key || line.starts_with(&prefix))
            .collect()
    }

    pub(super) fn rows(&self, key: &str) -> Vec<Row<'_>> {
        self.raw(key).into_iter().map(Row::new).collect()
    }

    /// The first row of `key`; a trace without one panics. Later rows of `key` are left out and not
    /// counted.
    pub(super) fn first(&self, key: &str) -> Row<'_> {
        self.rows(key).remove(0)
    }

    /// The rows of `record` whose third field is `event` (`redo_enter` of a `K_CALL`, `redone` of
    /// a `K_ALIGN`). The rows of other events are left out.
    pub(super) fn events(&self, record: &str, event: &str) -> Vec<Row<'_>> {
        let rows = self.rows(record);
        rows.into_iter().filter(|row| row.str(2) == event).collect()
    }

    /// Every line.
    pub(super) fn lines(&self) -> Vec<Row<'_>> {
        self.text.lines().map(Row::new).collect()
    }

    /// Every line but the first, which is the header of a table: its first field is a lower-case
    /// word (`call`, `code`, `event`), where a row begins with a number or a record in capitals.
    pub(super) fn table(&self) -> Vec<Row<'_>> {
        let mut lines = self.lines().into_iter();
        let header = lines.next().unwrap();
        assert!(
            header.name().chars().all(|c| c.is_ascii_lowercase()),
            "the first line of a table is its header: {:?}",
            header.fields()
        );
        lines.collect()
    }
}

/// One line of a trace, split at the tabs.
pub(super) struct Row<'a> {
    fields: Vec<&'a str>,
}

impl<'a> Row<'a> {
    fn new(line: &'a str) -> Self {
        Self {
            fields: line.split('\t').collect(),
        }
    }

    /// The record, the first field.
    pub(super) fn name(&self) -> &'a str {
        self.fields[0]
    }

    pub(super) fn fields(&self) -> &[&'a str] {
        &self.fields
    }

    pub(super) fn str(&self, index: usize) -> &'a str {
        self.fields[index]
    }

    pub(super) fn get<T: FromStr>(&self, index: usize) -> T
    where
        T::Err: Debug,
    {
        self.fields[index].parse().unwrap()
    }

    /// The field `index` parsed as an f64, as its bits.
    pub(super) fn bits(&self, index: usize) -> u64 {
        self.get::<f64>(index).to_bits()
    }

    /// A `K_ADJUSTED` row of NCBI's Kappa probe (`ncbi_kappa_composition_trace.c`): the record, the
    /// event and the scores of the composition-adjusted matrix (`BLASTAA_SIZE` rows of
    /// `BLASTAA_SIZE` numbers).
    pub(super) fn matrix(&self) -> [[i32; BLASTAA_SIZE]; BLASTAA_SIZE] {
        assert_eq!(self.fields.len(), 2 + BLASTAA_SIZE * BLASTAA_SIZE);
        let mut scores = [[0i32; BLASTAA_SIZE]; BLASTAA_SIZE];
        for (row, cells) in self.fields[2..].chunks_exact(BLASTAA_SIZE).enumerate() {
            for (col, value) in cells.iter().enumerate() {
                scores[row][col] = value.parse().unwrap();
            }
        }
        scores
    }

    /// The call number of a `CAND`, `INIT`, `GAPPED_HSP`, `APPEND_OUT_HSP` or `MERGE_*` row, its
    /// second field. That of some other rows is something else (the context of a
    /// `TRACEBACK_CONTEXT`, the index of an `ENDPOINT_IN_HSP`).
    pub(super) fn call(&self) -> usize {
        self.get(1)
    }

    /// An HSP whose fields stand in `columns`, in the order of the fields of `GappedHsp`: (score,
    /// frame, q_start, q_end, q_gapped_start, s_start, s_end, s_gapped_start).
    pub(super) fn hsp_at(&self, columns: [usize; 8]) -> GappedHsp {
        let [score, frame, q_start, q_end, q_gapped_start, s_start, s_end, s_gapped_start] =
            columns;
        GappedHsp {
            frame: self.get(frame),
            score: self.get(score),
            q_start: self.get(q_start),
            q_end: self.get(q_end),
            q_gapped_start: self.get(q_gapped_start),
            s_start: self.get(s_start),
            s_end: self.get(s_end),
            s_gapped_start: self.get(s_gapped_start),
        }
    }

    /// The fields of an `HspRow` from `columns`, in its order.
    fn hsp_fields(&self, columns: [usize; 6]) -> HspRow {
        let [score, frame, q_start, q_end, s_start, s_end] = columns;
        (
            self.get(score),
            self.get(frame),
            self.get(q_start),
            self.get(q_end),
            self.get(s_start),
            self.get(s_end),
        )
    }

    /// A `GAPPED_HSP` row (also a row of a `gapped_hsps.tsv`): the context and the HSP. The probe
    /// is `ncbi_gapped_trace.c`, which follows `blast_gapalign.c:4057-4091`.
    pub(super) fn gapped_hsp(&self) -> (usize, GappedHsp) {
        (self.get(4), self.hsp_at([3, 9, 6, 7, 8, 10, 11, 12]))
    }

    /// A `MERGE_IN_HSP`, `MERGE_OLD_HSP` or `MERGE_OUT_HSP` row: the context and the HSP
    /// (`ncbi_gapped_trace.c`, `blast_engine.c:572-586`).
    pub(super) fn merge_hsp(&self) -> (usize, GappedHsp) {
        (self.get(3), self.hsp_at([4, 5, 6, 7, 8, 9, 10, 11]))
    }

    /// A `D_HSP` row of stage D, after its event, label and HSP index: the context and the HSP,
    /// which has no query gapped start (`ncbi_d_call_trace.c`, `link_hsps.c:1765-1810`).
    pub(super) fn d_hsp(&self) -> (usize, GappedHsp) {
        let hsp = GappedHsp {
            frame: self.get(5),
            score: self.get(10),
            q_start: self.get(6),
            q_end: self.get(7),
            q_gapped_start: 0,
            s_start: self.get(8),
            s_end: self.get(9),
            s_gapped_start: self.get(16),
        };
        (self.get(4), hsp)
    }

    /// A `K_TRACE_PRELIM` row of NCBI's Kappa probe (`ncbi_kappa_traceback_trace.c`): the HSP that
    /// the preliminary stage hands to Kappa (`blast_kappa.c:3577-3595`).
    pub(super) fn prelim_hsp(&self) -> GappedHsp {
        self.hsp_at([3, 5, 6, 7, 8, 9, 10, 11])
    }

    /// A `CAND` row: the seed, placed in the frame and chunk that `place` gives for the row's call
    /// (`frame_call`, `long_chunk_call`); `ncbi_candidate_trace.c`, `aa_ungapped.c:478-505`.
    pub(super) fn seed(&self, place: impl Fn(usize) -> (i8, u32)) -> Seed {
        let (frame, chunk_offset) = place(self.call());
        Seed {
            frame,
            chunk_offset,
            query_offset: self.get(3),
            subject_offset: self.get(4),
        }
    }

    /// An initial HSP placed in `(frame, chunk_offset)`. Its six fields (`InitRow`) begin at column
    /// `first`: 3 in an `INIT` row (`wordfinder.stderr`, `frame_chunks.tsv`, `trace.tsv`). The
    /// tables `ncbi_init_trace.tsv` hold the same fields without the record name: from column 4
    /// after call, subject, frame and index, or in `code32_20260923` from column 2 after frame and
    /// index. All come from `ncbi_wordfinder_trace.c` (`aa_ungapped.c:200-234`).
    pub(super) fn init_hsp(&self, first: usize, (frame, chunk_offset): (i8, u32)) -> InitHsp {
        InitHsp {
            frame,
            chunk_offset,
            q_seed: self.get(first),
            s_seed: self.get(first + 1),
            q_start: self.get(first + 2),
            s_start: self.get(first + 3),
            length: self.get(first + 4),
            score: self.get(first + 5),
        }
    }

    /// An `APPEND_OUT_HSP` row (`ncbi_gapped_trace.c`, `blast_engine.c:840-850`).
    pub(super) fn append_out(&self) -> ContextRow {
        (self.get(3), self.hsp_fields([4, 5, 6, 7, 8, 9]))
    }

    /// A `TRACEBACK_OUT_HSP` row (`ncbi_gapped_trace.c`, `blast_traceback.c:1644-1684`).
    pub(super) fn traceback_out(&self) -> HspRow {
        self.hsp_fields([3, 4, 5, 6, 7, 8])
    }
}

pub(super) fn hsp_row(hsp: &GappedHsp) -> HspRow {
    (
        hsp.score,
        hsp.frame,
        hsp.q_start,
        hsp.q_end,
        hsp.s_start,
        hsp.s_end,
    )
}

pub(super) fn context_row((context, hsp): &(usize, GappedHsp)) -> ContextRow {
    (*context, hsp_row(hsp))
}

pub(super) fn init_row(hsp: &InitHsp) -> InitRow {
    (
        hsp.q_seed,
        hsp.s_seed,
        hsp.q_start,
        hsp.s_start,
        hsp.length,
        hsp.score,
    )
}

/// The `APPEND_OUT_HSP` rows of `trace`, one list per append call (`calls` of them).
pub(super) fn append_snapshots(trace: &Trace, calls: usize) -> Vec<Vec<ContextRow>> {
    let mut snapshots = vec![Vec::new(); calls];
    for row in trace.rows("APPEND_OUT_HSP") {
        snapshots[row.call()].push(row.append_out());
    }
    snapshots
}

/// The `CAND` rows of `trace`, one list per call (`calls` of them), placed by `place`.
pub(super) fn seeds_by_call(
    trace: &Trace,
    calls: usize,
    place: impl Fn(usize) -> (i8, u32),
) -> Vec<Vec<Seed>> {
    let mut seeds = vec![Vec::new(); calls];
    for row in trace.rows("CAND") {
        seeds[row.call()].push(row.seed(&place));
    }
    seeds
}

/// A subject in one chunk: call `n` is frame `n`.
pub(super) fn frame_call(call: usize) -> (i8, u32) {
    (FRAMES[call], 0)
}

/// A subject in two chunks, the second at 4,999,900: call `n` is chunk `n % 2` of frame `n / 2`.
pub(super) fn long_chunk_call(call: usize) -> (i8, u32) {
    let chunk = if call.is_multiple_of(2) { 0 } else { 4_999_900 };
    (FRAMES[call / 2], chunk)
}

/// The gapped HSPs of `stages`.
pub(super) fn gapped_hsps(stages: &PreliminaryStages) -> Vec<GappedHsp> {
    stages.gapped.iter().map(|(_, hsp, _)| *hsp).collect()
}

/// The HSPs of `list` that belong to query context `context`.
pub(super) fn hsps_of_context(list: &[(usize, GappedHsp)], context: usize) -> Vec<GappedHsp> {
    let of_context = list.iter().filter(|(index, _)| *index == context);
    of_context.map(|(_, hsp)| *hsp).collect()
}

/// The HSP of the only `GAPPED_HSP` row of `trace`.
pub(super) fn single_gapped_hsp(trace: &Trace) -> GappedHsp {
    let rows = trace.rows("GAPPED_HSP");
    assert_eq!(rows.len(), 1);
    rows[0].gapped_hsp().1
}

/// The `TRACEBACK_OUT_HSP` rows of the traceback passes that ended without a fence (the
/// `TRACEBACK_OUTPUT` row before them has 0 in its fifth field), one list per query context
/// (`TRACEBACK_CONTEXT`; `contexts` of them). The rows of a pass that ended at a fence are left out.
pub(super) fn traceback_outputs(trace: &Trace, contexts: usize) -> Vec<Vec<HspRow>> {
    let mut outputs = vec![Vec::new(); contexts];
    let mut context = 0usize;
    let mut successful_pass = false;
    for row in trace.lines() {
        match row.name() {
            "TRACEBACK_CONTEXT" => context = row.get(1),
            "TRACEBACK_OUTPUT" => successful_pass = row.str(4) == "0",
            "TRACEBACK_OUT_HSP" if successful_pass => outputs[context].push(row.traceback_out()),
            _ => {}
        }
    }
    outputs
}

/// The HSPs that a traceback returned as rows; each had (`retried`) or had not its list retried
/// after a fence.
pub(super) fn traceback_rows(rows: &[(GappedHsp, bool)], retried: bool) -> Vec<HspRow> {
    rows.iter()
        .map(|(hsp, flag)| {
            assert_eq!(*flag, retried, "the retry of the list after a fence");
            hsp_row(hsp)
        })
        .collect()
}

/// The query bytes that NCBI's probe printed (`seg_state.stderr`, `ncbi_seg_query_state_trace.c`):
/// six `WORD_QUERY_BYTES` rows, one per call, and one `GAPPED_QUERY_BYTES` row, each of the
/// query's `length` and `hex` bytes, and one `IDENTITY_STATE` row: `identity` is its text after
/// `IDENTITY_STATE\t0\t`, the fields (score, num_ident, align_length, q_start, q_end, the
/// unmasked query bytes in hex) joined by tabs.
pub(super) fn assert_query_state(state: &Trace, length: usize, hex: &str, identity: &str) {
    let words = state.raw("WORD_QUERY_BYTES");
    assert_eq!(words.len(), 6);
    for (call, row) in words.iter().enumerate() {
        assert_eq!(*row, format!("WORD_QUERY_BYTES\t{call}\t{length}\t{hex}"));
    }
    assert_eq!(
        state.raw("GAPPED_QUERY_BYTES"),
        [format!("GAPPED_QUERY_BYTES\t0\t{length}\t{hex}")]
    );
    assert_eq!(
        state.raw("IDENTITY_STATE"),
        [format!("IDENTITY_STATE\t0\t{identity}")]
    );
}

/// The events of a search of one chunk against a subject with a single HSP: a `Candidates` event
/// per frame call with the seeds of `candidates`, an `Initial` event after each, the first with
/// the `InitRow`s `first_initial` (q_seed, s_seed, q_start, s_start, length, score) and the others
/// with none, and an `Appended` event per frame with `integrated`.
pub(super) fn assert_six_frame_events(
    events: &[PreliminaryEvent],
    candidates: &[Vec<Seed>],
    first_initial: &[InitRow],
    integrated: &[(usize, GappedHsp)],
) {
    let (mut calls, mut initials, mut appends) = (0, 0, 0);
    for event in events {
        match event {
            PreliminaryEvent::Candidates(frame, offset, seeds) => {
                assert_eq!(
                    (*frame, *offset, seeds),
                    (FRAMES[calls], 0, &candidates[calls])
                );
                calls += 1;
            }
            PreliminaryEvent::Initial(frame, _, hsps) => {
                assert_eq!((*frame, initials + 1), (FRAMES[calls - 1], calls));
                let rows: Vec<_> = hsps.iter().map(init_row).collect();
                assert_eq!(rows, if initials == 0 { first_initial } else { &[] });
                initials += 1;
            }
            PreliminaryEvent::Appended(frame, hsps) => {
                assert_eq!(*frame, FRAMES[appends]);
                assert_eq!(hsps.as_slice(), integrated);
                appends += 1;
            }
            _ => {}
        }
    }
    assert_eq!((calls, initials, appends), (6, 6, 6));
}

/// What a stage D test takes from `default_local_parameters`.
pub(super) struct DefaultParameters {
    pub gapped: KarlinParams,
    pub gumbel: BlastGumbelBlk,
    pub parameters: LocalSubjectParameters,
}

/// The parameters of NCBI's first call for query contexts `(length, is the context valid)`
/// against a subject of `subject_nt_length` bases: BLOSUM62, gap costs 11 and 1, expect value 10, composition-based
/// statistics 2 and `min_subject_length` amino acids.
pub(super) fn default_local_parameters(
    query_contexts: &[(usize, bool)],
    subject_nt_length: usize,
    min_subject_length: i32,
) -> DefaultParameters {
    let gapped = lookup_protein_params_gapped(ScoringMatrix::Blosum62);
    let ungapped = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let gumbel = lookup_protein_gumbel_params(
        &ProteinScoringSpec {
            matrix: ScoringMatrix::Blosum62,
            gap_open: 11,
            gap_extend: 1,
        },
        (subject_nt_length / 3) as i64,
    )
    .unwrap();
    let contexts = query_contexts.len();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:729-847:
    let parameters = local_parameters_for_call(
        query_contexts,
        subject_nt_length as i64,
        1,
        &vec![gapped; contexts],
        &vec![ungapped; contexts],
        LocalParameterOptions {
            expect_value: 10.0,
            do_sum_stats: true,
            max_intron_length: 0,
            gap_trigger_bits: 22.0,
            word_xdrop_bits: 7.0,
            scale_factor: 1.0,
            gumbel: Some(&gumbel),
            eff_searchsp_override: None,
            ungapped: None,
        },
        LocalParameterCall::Initial {
            min_subject_length,
            composition_based_stats: 2,
        },
    )
    .unwrap();
    DefaultParameters {
        gapped,
        gumbel,
        parameters,
    }
}

impl DefaultParameters {
    /// `gapped` with the lambda of the scaled matrices of Kappa's redo (scale factor 32).
    pub(super) fn scaled(&self) -> KarlinParams {
        KarlinParams {
            lambda: self.gapped.lambda / 32.0,
            ..self.gapped
        }
    }

    /// The link parameters of the links after Kappa's redo: those of the first call, with the
    /// small-gap cutoff 0.
    pub(super) fn post_link(&self) -> LocalLinkParameters {
        LocalLinkParameters {
            cutoff_small_gap: 0,
            ..self.parameters.link.unwrap()
        }
    }

    /// Rust's preliminary stage (`preliminary_hsps_of_letters`) of `queries` (letters) against
    /// `subject`, with SEG and the cutoffs of the first call for each query context.
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-899;
    /// c++/src/algo/blast/core/blast_kappa.c:3577-3595
    pub(super) fn stage_c(
        &self,
        queries: &[&[u8]],
        subject: &[u8],
        db_gencode: u8,
    ) -> Vec<(usize, GappedHsp)> {
        let seg = SegParams::default();
        let cutoffs = &self.parameters.cutoffs;
        let word_xdrop: Vec<_> = cutoffs.iter().map(|cutoff| cutoff.word_xdrop).collect();
        let word_cutoff: Vec<_> = cutoffs.iter().map(|cutoff| cutoff.word_cutoff).collect();
        let hit_cutoff: Vec<_> = cutoffs.iter().map(|cutoff| cutoff.hit_cutoff).collect();
        let profile = PreliminaryProfile {
            seg: Some(&seg),
            word_xdrop: &word_xdrop,
            word_cutoff: &word_cutoff,
            gapped_cutoff: &hit_cutoff,
            ..PROFILE
        };
        preliminary_hsps_of_letters(queries, subject, db_gencode, profile).unwrap()
    }

    /// The link of `hsps` (context, HSP) of a subject of `subject_length` bases that stage D runs
    /// before Kappa, for query contexts of `query_lengths`.
    pub(super) fn link(
        &self,
        hsps: &[(usize, GappedHsp)],
        query_lengths: &[i32],
        subject_length: i32,
    ) -> LinkedHspList {
        link_preliminary_hsps(
            hsps,
            query_lengths,
            &self.parameters.lengths,
            subject_length,
            &vec![self.gapped; query_lengths.len()],
            Some(&self.gumbel),
            self.parameters.link.as_ref().unwrap(),
        )
        .unwrap()
    }

    /// The parameters of Kappa's redo for query contexts with the validity `valid` and a longest
    /// query of `max_query_length`: composition matrix adjustment, gap costs 11 and 1.
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2352-2390,2418-2479:
    /// s_GetAlignParams reads the initial hit cutoffs and scaled score block.
    pub(super) fn redo_params(
        &self,
        valid: &[bool],
        max_query_length: i32,
    ) -> BlastRedoAlignParams {
        local_kappa_redo_params(
            ScoringMatrix::Blosum62,
            11,
            1,
            &vec![self.gapped; valid.len()],
            valid,
            &self.parameters,
            max_query_length,
            BlastCompoAdjustMode::CompositionMatrixAdjust,
            false,
            25.0,
            local_extension_final_xdrop(15.0, 25.0, self.gapped.lambda).unwrap(),
        )
        .unwrap()
    }
}

/// Asserts that the gapping parameters and the cutoff of a redo are those of NCBI's call: `call`
/// is a `K_TRACE_ENTER` row (`ncbi_kappa_traceback_trace.c`: x-drop, gap open, gap extend), `redo` a
/// `K_CALL redo_enter` row (`ncbi_kappa_mode2_trace.c`: cutoff score, lambda); `scaled_lambda` is
/// the lambda of the scaled matrices.
pub(super) fn assert_redo_params(
    params: &BlastRedoAlignParams,
    call: &Row,
    redo: &Row,
    scaled_lambda: f64,
) {
    assert_eq!(params.gapping_params.x_dropoff, call.get(8));
    assert_eq!(params.gapping_params.gap_open, call.get(9));
    assert_eq!(params.gapping_params.gap_extend, call.get(10));
    assert_eq!(params.cutoff_score, redo.get(11));
    assert_eq!(scaled_lambda.to_bits(), redo.bits(4));
}

/// The letters (FASTA protein bytes) as NCBISTDAA.
pub(super) fn to_ncbistdaa(letters: &[u8]) -> Vec<u8> {
    letters.iter().copied().map(aa_char_to_ncbistdaa).collect()
}

/// A query (NCBISTDAA) as the redo takes it, with the effective search space of its context.
pub(super) fn compo_query_info(query: &[u8], eff_search_space: f64) -> BlastCompoQueryInfo {
    BlastCompoQueryInfo {
        origin: 0,
        seq: BlastCompoSequenceData::from_ncbistdaa(query),
        composition: read_aa_composition(query),
        eff_search_space,
        words: Some(build_query_word_hashes(query)),
        without_selenocysteine: std::sync::OnceLock::new(),
    }
}

/// The HSP of a redone alignment, without gapped starts.
pub(super) fn alignment_hsp(alignment: &BlastCompoAlignment) -> GappedHsp {
    GappedHsp {
        frame: alignment.frame as i8,
        score: alignment.score,
        q_start: alignment.query_start,
        q_end: alignment.query_end,
        q_gapped_start: 0,
        s_start: alignment.match_start,
        s_end: alignment.match_end,
        s_gapped_start: 0,
    }
}

/// Asserts that a redone alignment is the `K_ALIGN redone` row `row` of NCBI's Kappa probe
/// (`ncbi_kappa_mode2_trace.c`): score, matrix adjust rule, query and subject ends, frame. `what`
/// says which alignment it is.
pub(super) fn assert_alignment_row(alignment: &BlastCompoAlignment, row: &Row, what: &str) {
    assert_eq!(alignment.score, row.get(5), "{what} score");
    assert_eq!(
        alignment.matrix_adjust_rule as i32,
        row.get(6),
        "{what} rule"
    );
    assert_eq!(alignment.query_start, row.get(8), "{what} qstart");
    assert_eq!(alignment.query_end, row.get(9), "{what} qend");
    assert_eq!(alignment.match_start, row.get(10), "{what} sstart");
    assert_eq!(alignment.match_end, row.get(11), "{what} send");
    assert_eq!(alignment.frame, row.get(12), "{what} frame");
}

/// The edit script as the probes print it: `3:n` for a substitution run, `0:n` a deletion, `6:n`
/// an insertion.
pub(super) fn edit_ops(script: &[GapEditOp]) -> Vec<String> {
    script
        .iter()
        .map(|op| match op {
            GapEditOp::Sub(n) => format!("3:{n}"),
            GapEditOp::Del(n) => format!("0:{n}"),
            GapEditOp::Ins(n) => format!("6:{n}"),
        })
        .collect()
}

/// Asserts that the HSPs of a Rust link or reap are the `D_HSP` rows `rows` (`what` says which):
/// the number, and for each the score, the linked count and the E-value bit for bit. A message
/// names the index of the HSP.
pub(super) fn assert_linked_rows(hsps: &[LinkedHsp], rows: &[Row], what: &str) {
    assert_eq!(hsps.len(), rows.len(), "{what} count");
    for (index, (hsp, row)) in hsps.iter().zip(rows).enumerate() {
        assert_eq!(hsp.hsp.score, row.get(10), "{what} HSP {index} score");
        assert_eq!(hsp.num, row.get(12), "{what} HSP {index} num");
        assert_eq!(
            hsp.evalue.to_bits(),
            row.bits(13),
            "{what} HSP {index} E-value"
        );
    }
}

/// Asserts that the HSPs of a Rust link are the `K_TRACE_PRELIM` rows of call `redo_index` in
/// Kappa's trace.
pub(super) fn assert_prelim_rows(hsps: &[LinkedHsp], kappa: &Trace, redo_index: usize) {
    let rows = kappa.rows(&format!("K_TRACE_PRELIM\t{redo_index}"));
    assert_eq!(hsps.len(), rows.len(), "redo {redo_index} prelim count");
    for (index, (linked, row)) in hsps.iter().zip(rows).enumerate() {
        assert_eq!(
            linked.hsp,
            row.prelim_hsp(),
            "redo {redo_index} prelim HSP {index}"
        );
    }
}

/// The query contexts of call 0 as (query index, frame base, length, is valid): its
/// `QUERY_CONTEXT` rows (`ncbi_gapped_trace.c`, `blast_query_info.c:68-96`).
pub(super) fn query_contexts(trace: &Trace) -> Vec<(usize, i32, usize, bool)> {
    let rows = trace.rows("QUERY_CONTEXT\t0");
    let contexts = rows.iter();
    contexts
        .map(|row| (row.get(3), row.get(4), row.get(5), row.str(7) == "1"))
        .collect()
}

/// The `D_HSP` rows of the preliminary links of stage D (`ncbi_d_call_trace.c`), by the oid of their
/// subject.
pub(super) struct OidRows<'a> {
    pub before: HashMap<usize, Vec<Row<'a>>>,
    pub after: HashMap<usize, Vec<Row<'a>>>,
}

/// The `link_before` and `link_after` rows of the events that `is_event` accepts. The subject of
/// an event is the fourth field of its `D_LIST link_before` row; `NULL` is no subject. The rows of
/// the other events, and of events without a subject, are left out.
pub(super) fn link_rows_by_oid(trace: &Trace, is_event: impl Fn(usize) -> bool) -> OidRows<'_> {
    let mut event_oid = HashMap::new();
    for row in trace.rows("D_LIST") {
        let event: usize = row.get(1);
        if is_event(event) && row.str(2) == "link_before" && row.str(3) != "NULL" {
            event_oid.insert(event, row.get::<usize>(3));
        }
    }
    let mut by_oid = OidRows {
        before: HashMap::new(),
        after: HashMap::new(),
    };
    for row in trace.rows("D_HSP") {
        let Some(&oid) = event_oid.get(&row.get::<usize>(1)) else {
            continue;
        };
        match row.str(2) {
            "link_before" => by_oid.before.entry(oid).or_default().push(row),
            "link_after" => by_oid.after.entry(oid).or_default().push(row),
            _ => {}
        }
    }
    by_oid
}

/// Runs Rust's preliminary stages (stage C, link, reap) of `query` (letters) against each of
/// `subjects` and asserts each against the rows of its oid (`rows`): the HSPs before the link
/// with their subject gapped start, the HSPs after it with their score, linked count and E-value.
/// Returns the (oid, list) of the subjects that keep an HSP, in oid order.
pub(super) fn retained_lists(
    query: &[u8],
    subjects: &[&[u8]],
    defaults: &DefaultParameters,
    rows: &OidRows,
) -> Vec<(usize, LinkedHspList)> {
    let mut retained: Vec<(usize, LinkedHspList)> = Vec::new();
    for (oid, subject) in subjects.iter().enumerate() {
        let preliminary = defaults.stage_c(&[query], subject, 1);
        let expected = rows.before.get(&oid).map(Vec::as_slice).unwrap_or(&[]);
        assert_eq!(preliminary.len(), expected.len(), "OID {oid} prelink count");
        for (index, ((context, hsp), row)) in preliminary.iter().zip(expected).enumerate() {
            let (row_context, row_hsp) = row.d_hsp();
            assert_eq!(
                context_row(&(*context, *hsp)),
                context_row(&(row_context, row_hsp)),
                "OID {oid} prelink HSP {index}"
            );
            assert_eq!(
                hsp.s_gapped_start, row_hsp.s_gapped_start,
                "OID {oid} prelink HSP {index} gapped start"
            );
        }
        if preliminary.is_empty() {
            continue;
        }
        let mut linked = defaults.link(&preliminary, &[query.len() as i32], subject.len() as i32);
        let expected_linked = rows.after.get(&oid).map(Vec::as_slice).unwrap_or(&[]);
        assert_linked_rows(&linked.hsps, expected_linked, &format!("OID {oid} linked"));
        reap_by_evalue(&mut linked, defaults.parameters.prelim_evalue);
        if !linked.hsps.is_empty() {
            retained.push((oid, linked));
        }
    }
    retained
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1765-1810:
/// Asserts that `list`, the output of a Rust link, is the list of the `link_after` rows of `event`
/// in the stage D trace (context, frame, offsets, score, num and E-value bit for bit) and has its
/// best E-value. `what` names the trace; a message adds the event, the index of the HSP and the
/// field.
pub(super) fn assert_stage_d_link_list_matches_trace(
    list: &LinkedHspList,
    trace: &Trace,
    event: usize,
    what: &str,
) {
    let what = format!("{what} link event {event}");
    let expected = trace.rows(&format!("D_HSP\t{event}\tlink_after"));
    assert_linked_rows(&list.hsps, &expected, &what);
    for (index, (actual, row)) in list.hsps.iter().zip(&expected).enumerate() {
        assert_eq!(
            context_row(&(actual.context, actual.hsp)),
            context_row(&row.d_hsp()),
            "{what} HSP {index} (context, (score, frame, q_start, q_end, s_start, s_end))"
        );
    }
    let list_row = trace.first(&format!("D_LIST\t{event}\tlink_after"));
    assert_eq!(
        list.best_evalue.to_bits(),
        list_row.bits(6),
        "{what} best E-value"
    );
}
