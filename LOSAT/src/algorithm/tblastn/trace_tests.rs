//! Readers of NCBI's frozen trace files (`docs/evidence/...`) for the TBLASTN unit tests, and the
//! usual profile of their runs. A test names the folder, the options that differ from the usual
//! ones and what it expects; the loads, the row parsers and the event loops stand here once.
//!
//! A missing file, a short row or a number that does not parse panics, as `unwrap` does in a test.
//! `Trace::rows` returns every row of a record and does not count them: a test that needs a number
//! asserts it, and a test that compares the list with the Rust side fails on a row too many or too
//! few. Three readers leave rows out on purpose, and say so: `Trace::table` (the header line),
//! `traceback_outputs` (the passes that ended at a fence) and `assert_query_state` (it reads
//! the query rows and nothing else).
//!
//! No NCBI counterpart: test plumbing. Each trace file comes from a comparison-only probe of NCBI's
//! code (`docs/evidence/tlosan_stage_c/ncbi_*_trace.c`, `docs/evidence/tlosan_stage_d/`); the
//! parsers name the probe that defines their columns, and the test that reads a file cites the NCBI
//! code that the probe follows.

use super::search_gapped::{GappedHsp, PreliminaryEvent, PreliminaryProfile, PreliminaryStages};
use super::search_init::InitHsp;
use super::search_seed::Seed;
use super::stage_d_linking::LinkedHspList;
use super::stage_d_stats::{
    local_parameters_for_call, LocalParameterCall, LocalParameterOptions, LocalSubjectParameters,
};
use crate::config::{ProteinScoringSpec, ScoringMatrix};
use crate::stats::spouge::{lookup_protein_gumbel_params, BlastGumbelBlk};
use crate::stats::tables::{
    lookup_protein_params_gapped, lookup_protein_params_ungapped, KarlinParams,
};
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
/// 0, 0 and `i32::MAX` (the probe's values for the third, empty context); the tests that take the
/// gapped cutoffs of the first two from the probe's files write them.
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
    pub(super) fn name(&self) -> &str {
        self.fields[0]
    }

    pub(super) fn fields(&self) -> &[&str] {
        &self.fields
    }

    pub(super) fn str(&self, index: usize) -> &str {
        self.fields[index]
    }

    pub(super) fn get<T: FromStr>(&self, index: usize) -> T
    where
        T::Err: Debug,
    {
        self.fields[index].parse().unwrap()
    }

    /// The call number of a `CAND`, `INIT`, `GAPPED_HSP` or `APPEND_OUT_HSP` row, its second field.
    /// The second field of other rows is something else (the context of a `TRACEBACK_CONTEXT`, the
    /// index of an `ENDPOINT_IN_HSP`).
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

    /// An `INIT` row, placed as for `seed`. Its six fields (`InitRow`) begin at column `first`: 3 in
    /// `wordfinder.stderr` and `frame_chunks.tsv` (`ncbi_wordfinder_trace.c`, `aa_ungapped.c:200-234`).
    pub(super) fn init_hsp(&self, first: usize, place: impl Fn(usize) -> (i8, u32)) -> InitHsp {
        let (frame, chunk_offset) = place(self.call());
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

/// The parameters of NCBI's first call for query contexts `(length, true)` ... against a subject of
/// `subject_nt_length` bases: BLOSUM62, gap costs 11 and 1, expect value 10, composition-based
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

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1765-1810:
/// Asserts that `list`, the output of a Rust link, is the list of the `link_after` rows of `event`
/// in the stage D trace (context, frame, offsets, score, num and E-value bit for bit) and has its
/// best E-value.
pub(super) fn assert_stage_d_link_list_matches_trace(
    list: &LinkedHspList,
    trace: &Trace,
    event: usize,
) {
    let expected = trace.rows(&format!("D_HSP\t{event}\tlink_after"));
    assert_eq!(list.hsps.len(), expected.len());
    for (actual, row) in list.hsps.iter().zip(expected) {
        assert_eq!(
            context_row(&(actual.context, actual.hsp)),
            context_row(&row.d_hsp())
        );
        assert_eq!(actual.num, row.get::<i32>(12));
        assert_eq!(actual.evalue.to_bits(), row.get::<f64>(13).to_bits());
    }
    let list_row = &trace.rows(&format!("D_LIST\t{event}\tlink_after"))[0];
    assert_eq!(list.best_evalue.to_bits(), list_row.get::<f64>(6).to_bits());
}
