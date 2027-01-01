//! Readers of NCBI's frozen trace files (`docs/evidence/...`) for the TBLASTN unit tests, and the
//! usual profile of their runs. A test names the folder, the options that differ from the usual
//! ones and what it expects; the loads, the row parsers and the event loops stand here once.
//!
//! A reader never skips a row silently: a missing file, a short row or a number that does not
//! parse panics, as `unwrap` does in a test. Where a reader keeps the rows of one record, the
//! test asserts their number.
//!
//! No NCBI counterpart: test plumbing. Each trace file comes from a comparison-only probe of NCBI's
//! code; the test that reads it cites the NCBI code that the probe follows.

use super::search_gapped::{GappedHsp, PreliminaryEvent, PreliminaryProfile, PreliminaryStages};
use super::search_init::InitHsp;
use super::search_seed::Seed;
use crate::config::ScoringMatrix;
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

/// `PROFILE` for the three query contexts of the multi-query run. Its gapped cutoffs are 0 here;
/// the tests that take them from a probe write them.
pub(super) const MULTI_QUERY: PreliminaryProfile<'static> = PreliminaryProfile {
    word_xdrop: &[16, 16, 0],
    word_cutoff: &[0, 0, i32::MAX],
    gapped_cutoff: &[0, 0, i32::MAX],
    ..PROFILE
};

const EVIDENCE: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../docs/evidence/");

// The rows of a trace file as the tests compare them: one tuple per row, on the trace side and on
// the Rust side (`append_row`, `traceback_row`, `link_row`, `init_row`).
/// (context, score, frame, q_start, q_end, s_start, s_end): `APPEND_OUT_HSP`.
pub(super) type AppendRow = (usize, i32, i8, i32, i32, i32, i32);
/// (score, frame, q_start, q_end, s_start, s_end): `TRACEBACK_OUT_HSP`.
pub(super) type TracebackRow = (i32, i8, i32, i32, i32, i32);
/// (context, frame, q_start, q_end, s_start, s_end, score): `D_HSP`.
pub(super) type LinkRow = (usize, i8, i32, i32, i32, i32, i32);
/// (q_seed, s_seed, q_start, s_start, length, score): `INIT`.
pub(super) type InitRow = (u32, u32, i32, i32, i32, i32);

/// The fields of `GappedHsp` in the order (score, frame, q_start, q_end, q_gapped_start, s_start,
/// s_end, s_gapped_start), as the columns of a `GAPPED_HSP` row.
pub(super) const GAPPED_HSP_COLUMNS: [usize; 8] = [3, 9, 6, 7, 8, 10, 11, 12];
/// The same for the columns of a `MERGE_IN_HSP`, `MERGE_OLD_HSP` or `MERGE_OUT_HSP` row.
pub(super) const MERGE_HSP_COLUMNS: [usize; 8] = [4, 5, 6, 7, 8, 9, 10, 11];

pub(super) fn read_text(path: &str) -> String {
    fs::read_to_string(path).unwrap()
}

pub(super) fn read_fasta(path: &str) -> Vec<(String, Vec<u8>)> {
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
    let mut subject = Vec::with_capacity(3 * (before + after) + insert.len());
    for _ in 0..before {
        subject.extend_from_slice(b"ATG");
    }
    subject.extend_from_slice(insert);
    for _ in 0..after {
        subject.extend_from_slice(b"ATG");
    }
    subject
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

    pub(super) fn path(&self, file: &str) -> String {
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
    pub(super) fn raw(&self, key: &str) -> Vec<&str> {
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

    /// Every line but the first, the header of a table.
    pub(super) fn table(&self) -> Vec<Row<'_>> {
        self.text.lines().skip(1).map(Row::new).collect()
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

    /// The call number of a row, its second field.
    pub(super) fn call(&self) -> usize {
        self.get(1)
    }

    /// An HSP whose fields stand in `columns` (`GAPPED_HSP_COLUMNS`).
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

    /// A `GAPPED_HSP` row (also a row of a `gapped_hsps.tsv`): the context and the HSP.
    pub(super) fn gapped_hsp(&self) -> (usize, GappedHsp) {
        (self.get(4), self.hsp_at(GAPPED_HSP_COLUMNS))
    }

    /// A `MERGE_IN_HSP`, `MERGE_OLD_HSP` or `MERGE_OUT_HSP` row: the context and the HSP.
    pub(super) fn merge_hsp(&self) -> (usize, GappedHsp) {
        (self.get(3), self.hsp_at(MERGE_HSP_COLUMNS))
    }

    /// A `CAND` row, of the frame and chunk offset `at` (`frame_call`, `long_chunk_call`).
    pub(super) fn seed(&self, (frame, chunk_offset): (i8, u32)) -> Seed {
        Seed {
            frame,
            chunk_offset,
            query_offset: self.get(3),
            subject_offset: self.get(4),
        }
    }

    /// An `INIT` row, placed as for `seed`.
    pub(super) fn init_hsp(&self, (frame, chunk_offset): (i8, u32)) -> InitHsp {
        InitHsp {
            frame,
            chunk_offset,
            q_seed: self.get(3),
            s_seed: self.get(4),
            q_start: self.get(5),
            s_start: self.get(6),
            length: self.get(7),
            score: self.get(8),
        }
    }

    /// An `APPEND_OUT_HSP` row.
    pub(super) fn append_out(&self) -> AppendRow {
        (
            self.get(3),
            self.get(4),
            self.get(5),
            self.get(6),
            self.get(7),
            self.get(8),
            self.get(9),
        )
    }

    /// A `TRACEBACK_OUT_HSP` row.
    pub(super) fn traceback_out(&self) -> TracebackRow {
        (
            self.get(3),
            self.get(4),
            self.get(5),
            self.get(6),
            self.get(7),
            self.get(8),
        )
    }

    /// A `D_HSP` row (stage D), after its event, label and HSP index.
    pub(super) fn d_hsp(&self) -> LinkRow {
        (
            self.get(4),
            self.get(5),
            self.get(6),
            self.get(7),
            self.get(8),
            self.get(9),
            self.get(10),
        )
    }
}

/// The `APPEND_OUT_HSP` rows of `trace`, one list per append call (`calls` of them).
pub(super) fn append_snapshots(trace: &Trace, calls: usize) -> Vec<Vec<AppendRow>> {
    let mut snapshots = vec![Vec::new(); calls];
    for row in trace.rows("APPEND_OUT_HSP") {
        snapshots[row.call()].push(row.append_out());
    }
    snapshots
}

/// The `CAND` rows of `trace`, one list per call (`calls` of them).
pub(super) fn seeds_by_call(
    trace: &Trace,
    calls: usize,
    place: impl Fn(usize) -> (i8, u32),
) -> Vec<Vec<Seed>> {
    let mut seeds = vec![Vec::new(); calls];
    for row in trace.rows("CAND") {
        seeds[row.call()].push(row.seed(place(row.call())));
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

/// The first `GAPPED_HSP` row of `trace`.
pub(super) fn first_gapped_hsp(trace: &Trace) -> GappedHsp {
    trace.rows("GAPPED_HSP")[0].gapped_hsp().1
}

/// The `TRACEBACK_OUT_HSP` rows of the traceback pass that ended without a fence (the
/// `TRACEBACK_OUTPUT` row before them has 0 in its fifth field), one list per query context
/// (`TRACEBACK_CONTEXT`; `contexts` of them).
pub(super) fn traceback_outputs(trace: &Trace, contexts: usize) -> Vec<Vec<TracebackRow>> {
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

/// The `TRACEBACK_OUT_HSP` rows of the second pass (the second `TRACEBACK_INPUT`) of a table file;
/// it has two passes.
pub(super) fn second_pass_output(trace: &Trace) -> Vec<TracebackRow> {
    let mut pass = 0;
    let mut output = Vec::new();
    for row in trace.table() {
        if row.name() == "TRACEBACK_INPUT" {
            pass += 1;
        }
        if pass == 2 && row.name() == "TRACEBACK_OUT_HSP" {
            output.push(row.traceback_out());
        }
    }
    assert_eq!(pass, 2);
    output
}

/// The HSPs that a traceback returned as rows; each had (`retried`) or had not its list retried
/// after a fence.
pub(super) fn traceback_rows(rows: &[(GappedHsp, bool)], retried: bool) -> Vec<TracebackRow> {
    rows.iter()
        .map(|(hsp, flag)| {
            assert_eq!(*flag, retried, "the retry of the list after a fence");
            traceback_row(hsp)
        })
        .collect()
}

pub(super) fn traceback_row(hsp: &GappedHsp) -> TracebackRow {
    (
        hsp.score,
        hsp.frame,
        hsp.q_start,
        hsp.q_end,
        hsp.s_start,
        hsp.s_end,
    )
}

pub(super) fn append_row((context, hsp): &(usize, GappedHsp)) -> AppendRow {
    (
        *context,
        hsp.score,
        hsp.frame,
        hsp.q_start,
        hsp.q_end,
        hsp.s_start,
        hsp.s_end,
    )
}

pub(super) fn link_row((context, hsp): &(usize, GappedHsp)) -> LinkRow {
    (
        *context,
        hsp.frame,
        hsp.q_start,
        hsp.q_end,
        hsp.s_start,
        hsp.s_end,
        hsp.score,
    )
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

/// The query bytes that NCBI's probe printed (`seg_state.stderr`): six `WORD_QUERY_BYTES` rows, one
/// per call, and one `GAPPED_QUERY_BYTES` row, each of the query's `length` and `hex` bytes; with
/// `identity`, one `IDENTITY_STATE` row that is `IDENTITY_STATE\t0\t{identity}`.
pub(super) fn assert_query_state(state: &Trace, length: usize, hex: &str, identity: Option<&str>) {
    let words = state.raw("WORD_QUERY_BYTES");
    assert_eq!(words.len(), 6);
    for (call, row) in words.iter().enumerate() {
        assert_eq!(*row, format!("WORD_QUERY_BYTES\t{call}\t{length}\t{hex}"));
    }
    assert_eq!(
        state.raw("GAPPED_QUERY_BYTES"),
        [format!("GAPPED_QUERY_BYTES\t0\t{length}\t{hex}")]
    );
    if let Some(identity) = identity {
        assert_eq!(
            state.raw("IDENTITY_STATE"),
            [format!("IDENTITY_STATE\t0\t{identity}")]
        );
    }
}

/// The events of a search of one chunk against a subject with a single HSP: a `Candidates` event
/// per frame call with the seeds of `candidates`, an `Initial` event after each, the first with
/// `first_initial` and the others with none, and an `Appended` event per frame with `integrated`.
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
