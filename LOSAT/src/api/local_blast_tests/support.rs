//! The harness shared by the in-crate `run_local` tests of every program: one sink per requested
//! format, the collected hit records, and the byte range that the observer reports for
//! every HSP in every format. (The tests that compare with the `losat` binary are integration
//! tests and use `losat::api`: `tests/run_local_support/mod.rs`.)

use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{SystemTime, UNIX_EPOCH};

use crate::api::held::HeldDatabases;
use crate::api::local_blast::{FormatObserver, FormatOutput, HspIndex, OutputSink, ReportOutputs};
use crate::blastinput::fasta_reader::{read_all, FastaInputSource, FastaRecord, ReaderConfig};
use crate::report::PairwiseHit;

/// Whether the program writes every hit with its own record's values, also where the Seq-ids of
/// two records meet, and looks no sequence up by its Seq-id
/// (`docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.md`, `report::db_subject::ParsedSubject::into_own`).
pub(super) fn shows_own_records(program: &str) -> bool {
    matches!(program, "blastn" | "blastx" | "tblastx")
}

/// The sequence of the first record of a FASTA file in `LOSAT/tests/fasta`.
pub(super) fn fixture_sequence(name: &str) -> Vec<u8> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name);
    read_records(&path)
        .into_iter()
        .next()
        .expect("fixture record")
        .seq()
        .to_vec()
}

/// A path in the temporary directory that no other call of this process gets. The tests of
/// one binary run at the same time and remove their files when they end; the process id and
/// the clock alone give two of them the same path where the clock ticks in microseconds
/// (macOS), so a counter of the calls is part of the name. A suite binary holds one copy of this
/// module per file that declares it, each with its own counter, so the module path is part of
/// the name too.
pub(super) fn temp_path(name: &str) -> PathBuf {
    static CALLS: AtomicUsize = AtomicUsize::new(0);
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .expect("clock")
        .as_nanos();
    crate::utils::test_dir::temp_dir().join(format!(
        "losat_run_local_{}_{}_{nanos}_{}_{name}",
        module_path!().replace("::", "-"),
        crate::utils::test_dir::process_id(),
        CALLS.fetch_add(1, Ordering::Relaxed)
    ))
}

/// A temporary FASTA file, removed when dropped.
pub(super) struct TempFasta(pub PathBuf);

impl TempFasta {
    /// Writes `records` (id, sequence) with 60 residues per line.
    pub(super) fn new(name: &str, records: &[(&str, &[u8])]) -> Self {
        let path = temp_path(name);
        let mut text = Vec::new();
        for (id, sequence) in records {
            text.extend_from_slice(format!(">{id}\n").as_bytes());
            for line in sequence.chunks(60) {
                text.extend_from_slice(line);
                text.push(b'\n');
            }
        }
        std::fs::write(&path, text).expect("write temporary FASTA");
        Self(path)
    }
}

impl Drop for TempFasta {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// The records of a fixture of either molecule (protein flags take every nucleotide letter).
pub(super) fn read_records(path: &Path) -> Vec<FastaRecord> {
    reader_records(path, ReaderConfig::query("BLASTP", true, false))
}

/// The records of a FASTA file as NCBI's reader reads them (`config`), the records of the
/// programs that read with `fasta_reader`.
pub(super) fn reader_records(path: &Path, config: ReaderConfig) -> Vec<FastaRecord> {
    let file = std::fs::File::open(path).expect("FASTA");
    read_all(&mut FastaInputSource::from_file(file, config), &mut |_| {
        Ok(())
    })
    .expect("records")
}

/// A sink that publishes how many bytes it holds, so the observer can read positions.
struct CountingSink {
    bytes: Vec<u8>,
    len: Arc<AtomicUsize>,
}

impl Write for CountingSink {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.bytes.extend_from_slice(data);
        self.len.store(self.bytes.len(), Ordering::SeqCst);
        Ok(data.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

struct RecordingObserver {
    lengths: Vec<Arc<AtomicUsize>>,
    open: Vec<Option<(HspIndex, usize)>>,
    ranges: Vec<Vec<(HspIndex, usize, usize)>>,
    open_subject: Vec<Option<(HspIndex, usize)>>,
    subjects: Vec<Vec<(HspIndex, usize, usize)>>,
}

impl FormatObserver for RecordingObserver {
    fn hsp_begin(&mut self, format: usize, hsp: HspIndex) {
        assert!(self.open[format].is_none(), "nested HSP in format {format}");
        self.open[format] = Some((hsp, self.lengths[format].load(Ordering::SeqCst)));
    }
    fn hsp_end(&mut self, format: usize, hsp: HspIndex) {
        let (begun, start) = self.open[format].take().expect("end without begin");
        assert_eq!(begun, hsp, "end for a different HSP in format {format}");
        let end = self.lengths[format].load(Ordering::SeqCst);
        self.ranges[format].push((hsp, start, end));
    }
    fn subject_begin(&mut self, format: usize, first_hsp: HspIndex) {
        assert!(self.open[format].is_none(), "subject heading inside an HSP");
        assert!(
            self.open_subject[format].is_none(),
            "nested subject heading"
        );
        self.open_subject[format] = Some((first_hsp, self.lengths[format].load(Ordering::SeqCst)));
    }
    fn subject_end(&mut self, format: usize, first_hsp: HspIndex) {
        let (begun, start) = self.open_subject[format].take().expect("end without begin");
        assert_eq!(
            begun, first_hsp,
            "end for a different subject in format {format}"
        );
        let end = self.lengths[format].load(Ordering::SeqCst);
        self.subjects[format].push((first_hsp, start, end));
    }
}

/// What one `run_local` call wrote.
pub(super) struct Run {
    /// The bytes of each requested format, in request order.
    pub(super) outputs: Vec<Vec<u8>>,
    pub(super) diagnostics: Vec<u8>,
    pub(super) hits: Vec<PairwiseHit>,
    /// Per format: (HSP index, start, end) of every row or section, in write order.
    pub(super) ranges: Vec<Vec<(HspIndex, usize, usize)>>,
    /// Per format: (index of the subject's first HSP, start, end) of every subject
    /// heading, in write order.
    pub(super) subjects: Vec<Vec<(HspIndex, usize, usize)>>,
}

/// Calls `search` with one sink per format. With `observe`, it also requests the hit
/// records and the observer.
pub(super) fn run_formats(
    formats: &[&str],
    observe: bool,
    search: impl FnOnce(&mut ReportOutputs<'_>) -> anyhow::Result<()>,
) -> Run {
    run_formats_with(formats, observe, observe, search)
}

/// `run_formats`, with the observer (`observe`) and the hit records (`hits`) requested apart.
pub(super) fn run_formats_with(
    formats: &[&str],
    observe: bool,
    hits: bool,
    search: impl FnOnce(&mut ReportOutputs<'_>) -> anyhow::Result<()>,
) -> Run {
    let mut sinks: Vec<CountingSink> = formats
        .iter()
        .map(|_| CountingSink {
            bytes: Vec::new(),
            len: Arc::new(AtomicUsize::new(0)),
        })
        .collect();
    let mut observer = RecordingObserver {
        lengths: sinks.iter().map(|sink| sink.len.clone()).collect(),
        open: vec![None; formats.len()],
        ranges: vec![Vec::new(); formats.len()],
        open_subject: vec![None; formats.len()],
        subjects: vec![Vec::new(); formats.len()],
    };
    let collected = Arc::new(Mutex::new(Vec::new()));
    let collected_sink = collected.clone();
    let mut on_hits =
        move |hits: Arc<Vec<PairwiseHit>>| collected_sink.lock().unwrap().extend_from_slice(&hits);
    let mut diagnostics = Vec::new();
    {
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: formats
                .iter()
                .zip(sinks.iter_mut())
                .map(|(outfmt, sink)| FormatOutput {
                    outfmt: outfmt.as_bytes(),
                    refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(sink),
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: hits.then_some(&mut on_hits as _),
            observer: if observe { Some(&mut observer) } else { None },
        };
        search(&mut outputs).expect("run_local");
    }
    for (format, open) in observer.open.iter().enumerate() {
        assert!(open.is_none(), "HSP left open in format {format}");
    }
    for (format, open) in observer.open_subject.iter().enumerate() {
        assert!(
            open.is_none(),
            "subject heading left open in format {format}"
        );
    }
    let hits = collected.lock().unwrap().clone();
    Run {
        outputs: sinks.into_iter().map(|sink| sink.bytes).collect(),
        diagnostics,
        hits,
        ranges: observer.ranges,
        subjects: observer.subjects,
    }
}

/// The `index`-th tab-separated field of a tabular row.
pub(super) fn field(row: &[u8], index: usize) -> String {
    let row = std::str::from_utf8(row).expect("utf-8 row").trim_end();
    row.split('\t').nth(index).expect("field").to_string()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1970-1973
/// Checks the observer ranges of the tabular formats: the outfmt 6 rows (at position
/// `fmt6` of the request) are in HSP index order and tile the output, one line each;
/// with `fmt7`, the outfmt 7 rows are its non-comment lines and equal the outfmt 6 rows.
/// Returns the number of rows.
pub(super) fn assert_tabular_ranges(
    run: &Run,
    fmt6: usize,
    fmt7: Option<usize>,
    context: &str,
) -> usize {
    let (out6, rows6) = (&run.outputs[fmt6], &run.ranges[fmt6]);
    let mut position = 0;
    for (expected_index, &(hsp, start, end)) in rows6.iter().enumerate() {
        assert_eq!(hsp, expected_index, "{context}: outfmt 6 order");
        assert_eq!(start, position, "{context}: outfmt 6 HSP {hsp} start");
        let row = &out6[start..end];
        assert_eq!(row.iter().filter(|&&byte| byte == b'\n').count(), 1);
        position = end;
    }
    assert_eq!(
        position,
        out6.len(),
        "{context}: outfmt 6 rows tile the output"
    );

    if let Some(fmt7) = fmt7 {
        let (out7, rows7) = (&run.outputs[fmt7], &run.ranges[fmt7]);
        assert_eq!(rows7.len(), rows6.len(), "{context}: outfmt 7 rows");
        for (&(hsp6, s6, e6), &(hsp7, s7, e7)) in rows6.iter().zip(rows7) {
            assert_eq!(hsp6, hsp7, "{context}: outfmt 7 order");
            assert_eq!(
                &out6[s6..e6],
                &out7[s7..e7],
                "{context}: outfmt 7 HSP {hsp7}"
            );
        }
        let data_lines = out7
            .split_inclusive(|&byte| byte == b'\n')
            .filter(|line| !line.starts_with(b"#"))
            .count();
        assert_eq!(data_lines, rows6.len(), "{context}: outfmt 7 data lines");
    }
    rows6.len()
}

/// Checks the observer ranges of outfmt 0, 6 and 7 (at the given positions of the
/// request) against the hit records: `assert_tabular_ranges`; the same index has the
/// same coordinates in the hit record and in its outfmt 6 row; and each outfmt 0
/// section is one score block with the raw score and the query and subject
/// coordinates of its HSP, inside the report block of its query.
pub(super) fn assert_observer_ranges(run: &Run, [fmt0, fmt6, fmt7]: [usize; 3], context: &str) {
    let hits = &run.hits;
    assert!(!hits.is_empty(), "{context}: the fixture must produce hits");
    let rows = assert_tabular_ranges(run, fmt6, Some(fmt7), context);
    assert_eq!(rows, hits.len(), "{context}: outfmt 6 rows");
    for &(hsp, start, end) in &run.ranges[fmt6] {
        let hit = &hits[hsp].hit;
        let row = &run.outputs[fmt6][start..end];
        assert_eq!(
            [6, 7, 8, 9].map(|index| field(row, index)),
            [hit.q_start, hit.q_end, hit.s_start, hit.s_end].map(|value| value.to_string()),
            "{context}: outfmt 6 HSP {hsp} coordinates"
        );
    }

    let (out0, sections) = (&run.outputs[fmt0], &run.ranges[fmt0]);
    assert_eq!(sections.len(), hits.len(), "{context}: outfmt 0 sections");
    // Byte offsets of the "Query=" lines that open each query's report block.
    let query_blocks: Vec<usize> = out0
        .windows(7)
        .enumerate()
        .filter(|&(offset, window)| {
            window == b"Query= " && (offset == 0 || out0[offset - 1] == b'\n')
        })
        .map(|(offset, _)| offset)
        .collect();
    let mut seen = vec![false; hits.len()];
    for &(hsp, start, end) in sections {
        assert!(
            !std::mem::replace(&mut seen[hsp], true),
            "{context}: HSP {hsp} twice"
        );
        let section = std::str::from_utf8(&out0[start..end]).expect("utf-8 section");
        assert!(
            section.starts_with(" Score ="),
            "{context}: section {hsp}: {section:.20?}"
        );
        assert_eq!(
            section.matches(" Score =").count(),
            1,
            "{context}: section {hsp}"
        );
        assert!(
            section.contains(&format!("bits ({}),", hits[hsp].hit.raw_score)),
            "{context}: raw score of HSP {hsp}"
        );
        let hit = &hits[hsp].hit;
        assert_eq!(
            alignment_span(section, "Query"),
            (hit.q_start, hit.q_end),
            "{context}: query coordinates of HSP {hsp}"
        );
        assert_eq!(
            alignment_span(section, "Sbjct"),
            (hit.s_start, hit.s_end),
            "{context}: subject coordinates of HSP {hsp}"
        );
        // The section lies in the report block of its own query.
        let q_idx = hit.q_idx as usize;
        assert!(
            query_blocks[q_idx] < start,
            "{context}: HSP {hsp} before its query block"
        );
        if let Some(&next) = query_blocks.get(q_idx + 1) {
            assert!(end <= next, "{context}: HSP {hsp} after its query block");
        }
    }

    // One heading per subject of each query, just before the section of its first HSP.
    let group_starts: Vec<HspIndex> = (0..hits.len())
        .filter(|&index| {
            index == 0
                || (hits[index].hit.q_idx, hits[index].hit.s_idx)
                    != (hits[index - 1].hit.q_idx, hits[index - 1].hit.s_idx)
        })
        .collect();
    let headings = &run.subjects[fmt0];
    assert_eq!(
        headings
            .iter()
            .map(|&(first, _, _)| first)
            .collect::<Vec<_>>(),
        group_starts,
        "{context}: one heading per subject, marked with its first HSP"
    );
    for &(first, start, end) in headings {
        let heading = std::str::from_utf8(&out0[start..end]).expect("utf-8 heading");
        assert!(
            heading.starts_with("> "),
            "{context}: heading of HSP {first}: {heading:.20?}"
        );
        let section_start = sections
            .iter()
            .find(|&&(hsp, _, _)| hsp == first)
            .map(|&(_, start, _)| start)
            .expect("section of the first HSP");
        assert_eq!(
            end, section_start,
            "{context}: heading of HSP {first} ends at its section"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1970-1973
/// The first and last coordinates on the `label` ("Query" or "Sbjct") lines of one
/// outfmt 0 alignment section.
fn alignment_span(section: &str, label: &str) -> (usize, usize) {
    let numbers: Vec<Vec<usize>> = section
        .lines()
        .filter(|line| line.starts_with(label))
        .map(|line| {
            line.split_whitespace()
                .filter_map(|word| word.parse().ok())
                .collect()
        })
        .collect();
    let first = *numbers
        .first()
        .and_then(|line| line.first())
        .expect("first coordinate");
    let last = *numbers
        .last()
        .and_then(|line| line.last())
        .expect("last coordinate");
    (first, last)
}

/// A library call of the engine of the command line `argv` (blastp's, psiblast's, blastn's,
/// blastx's, tblastn's or tblastx's, with `-subject` or `-db`, or the strategy of its
/// `-import_search_strategy`, imported as the library imports it, `api::strategy::apply`, whose
/// queries and database `-query` and `-db` give; paths under `tests/` are the crate's) that writes
/// the formats `formats`
/// (outfmt, whether it fails alone: `FormatRefusal::FailsAlone`, else `FailsCall`), each to its
/// own writer: the call's result, each format's bytes and the error of each format that failed
/// alone. The records are read as the library's call reads them (`api::input::read_search_inputs`,
/// whose ids under `-parse_deflines` the search keeps: `api::input::set_id_scope`).
pub(super) fn search_refusing(
    argv: &[&str],
    formats: &[(&str, bool)],
) -> (Result<(), String>, Vec<Vec<u8>>, Vec<Option<String>>) {
    let (result, sinks, refused, _) = search_refusing_posts(argv, formats);
    (result, sinks, refused)
}

/// `search_refusing`, with the run's posts (its diagnostics stream). An `-export_search_strategy`
/// file of `argv` is made as LOSAT Web makes it (`web_adapter::open_strategy_file` on the disk,
/// `web_adapter::give_strategy` with the first format's number).
pub(super) fn search_refusing_posts(
    argv: &[&str],
    formats: &[(&str, bool)],
) -> (
    Result<(), String>,
    Vec<Vec<u8>>,
    Vec<Option<String>>,
    Vec<u8>,
) {
    search_refusing_posts_with(argv, formats, false)
}

/// [`search_refusing_posts`], whose call takes the hits where `hits` (`ReportOutputs::hits`, as
/// LOSAT Web's calls do: BLASTN and TBLASTX then report a query batch after its search instead of
/// streaming it, `x_rpt_stream::refused_before_reading`'s `Off::Outputs`).
pub(super) fn search_refusing_posts_with(
    argv: &[&str],
    formats: &[(&str, bool)],
    hits: bool,
) -> (
    Result<(), String>,
    Vec<Vec<u8>>,
    Vec<Option<String>>,
    Vec<u8>,
) {
    let called = search_called(argv, formats, hits, None, None);
    (called.result, called.sinks, called.refused, called.posts)
}

/// [`assert_receivers_as_alone`] of a call that writes every format, whose second format's run
/// alone writes a line beside the first format's (the case is pinned). Gives each format's
/// receiver.
pub(super) fn assert_later_receivers_as_alone(argv: &[&str], formats: &[&str]) -> Vec<Vec<u8>> {
    let (refused, later) = assert_receivers_as_alone(argv, formats);
    assert_eq!(
        refused,
        vec![None; formats.len()],
        "outfmt {formats:?}: the call refuses nothing"
    );
    assert!(
        formats.len() < 2 || !later[1].is_empty(),
        "outfmt {formats:?}: outfmt {} gives a line of its own",
        formats[1]
    );
    later
}

/// The library call of `argv` with `formats` (the first one the argv's, each later one failing
/// alone, as LOSAT Web's calls are), whose receivers take each format's lines
/// (`ReportOutputs::later_warnings`): the call's diagnostics hold the lines that a receiver notes
/// as copies (`LaterPosts::copies`); those without them are the lines that the run of every format
/// writes, and those with a format's receiver are the lines of that format's run alone (multisets
/// of lines), which ends as the call ends that format. Gives each format's refusal and receiver.
pub(super) fn assert_receivers_as_alone(
    argv: &[&str],
    formats: &[&str],
) -> (Vec<Option<String>>, Vec<Vec<u8>>) {
    let marked: Vec<(&str, bool)> = formats
        .iter()
        .enumerate()
        .map(|(at, &outfmt)| (outfmt, at > 0))
        .collect();
    assert_marked_receivers_as_alone(argv, &marked)
}

/// [`assert_receivers_as_alone`] of the formats `marked`, each with whether it fails alone. Where
/// the first ones do, the call's diagnostics hold what the first written format's receiver and
/// those before it note as copies (LOSAT Web's count, `Diagnostics::shared`). The call goes through
/// the owner of a format's run alone ([`search_owned`]), as LOSAT Web's: a format that ended in a
/// run of its own has that run's whole text (`LaterPosts::alone`) in place of those lines and its
/// receiver.
pub(super) fn assert_marked_receivers_as_alone(
    argv: &[&str],
    marked: &[(&str, bool)],
) -> (Vec<Option<String>>, Vec<Vec<u8>>) {
    let (called, later) = call_with_receivers_as_alone(argv, marked);
    (called.refused, later)
}

/// The call that [`assert_marked_receivers_as_alone`] checks, with each format's receiver. The
/// bytes of each format that the call does not refuse are those of its run alone too.
pub(super) fn call_with_receivers_as_alone(
    argv: &[&str],
    marked: &[(&str, bool)],
) -> (Called, Vec<Vec<u8>>) {
    let formats: Vec<&str> = marked.iter().map(|&(outfmt, _)| outfmt).collect();
    let mut later = vec![Vec::new(); formats.len()];
    let called = search_owned(argv, marked, false, Some(&mut later), None);
    let what = format!("outfmt {formats:?}");
    assert_eq!(called.result, Ok(()), "{what}: the call");
    let lines = |bytes: &[u8]| -> Vec<String> {
        let mut lines: Vec<String> = bytes
            .split_inclusive(|&byte| byte == b'\n')
            .map(|line| String::from_utf8_lossy(line).into_owned())
            .collect();
        lines.sort();
        lines
    };
    let mut shared = lines(&called.posts);
    for (at, posts) in called.received.iter().enumerate() {
        for line in posts.copies().flat_map(lines) {
            let held = shared.iter().position(|held| *held == line);
            shared.remove(held.unwrap_or_else(|| {
                panic!("{what}: the copied line {line:?} of format {at} in the posts")
            }));
        }
    }
    for (at, &outfmt) in formats.iter().enumerate() {
        let (result, sinks, _, alone) = search_refusing_posts(argv, &[(outfmt, false)]);
        assert_eq!(
            called.refused[at],
            result.err(),
            "{what}: outfmt {outfmt} refused as its run alone"
        );
        if called.refused[at].is_none() && called.sinks[at] != sinks[0] {
            let (call, alone) = (&called.sinks[at], &sinks[0]);
            let same = call.iter().zip(alone).take_while(|(a, b)| a == b).count();
            let text = |bytes: &[u8]| {
                let end = bytes.len().min(same + 80);
                String::from_utf8_lossy(&bytes[same.saturating_sub(80)..end]).into_owned()
            };
            panic!(
                "{what}: the bytes of outfmt {outfmt} differ from its run alone at {same}: \
                 {:?} of {} for {:?} of {}",
                text(call),
                call.len(),
                text(alone),
                alone.len()
            );
        }
        let mut expected = match called.received[at].alone {
            Some(_) => Vec::new(),
            None => shared.clone(),
        };
        expected.extend(lines(&later[at]));
        expected.sort();
        assert_eq!(
            lines(&alone),
            expected,
            "{what}: outfmt {outfmt} alone as the call's text of it"
        );
    }
    (called, later)
}

/// The call of `argv` whose first batch's query hits a sequence that outfmt 6's and 0's prefetch
/// posts NCBI's (803.10) warning of a UTF8String header at, and whose later batch's query one that
/// the search's own read posts it at (`later_batch`; else the later batch comes first, and the
/// read is the first of every format's run): each format's receiver, with the lines of the run of
/// every format, holds that warning once, as its run alone writes it.
pub(super) fn assert_once_per_process_warning_as_alone(argv: &[&str], later_batch: bool) {
    let posts = |receiver: &[u8]| {
        String::from_utf8_lossy(receiver)
            .matches("Warning: (803.10)")
            .count()
    };
    for formats in [&["8", "6"][..], &["8", "0"], &["8", "6", "11"]] {
        let (refused, receivers) = assert_receivers_as_alone(argv, formats);
        assert_eq!(
            refused,
            vec![None; formats.len()],
            "{argv:?}, outfmt {formats:?}: the call refuses nothing"
        );
        for (outfmt, receiver) in formats.iter().zip(&receivers) {
            assert_eq!(
                posts(receiver),
                usize::from(later_batch),
                "{argv:?}, outfmt {formats:?}: the receiver of outfmt {outfmt}"
            );
        }
        let (.., alone) = search_refusing_posts(argv, &[(formats[1], false)]);
        assert_eq!(posts(&alone), 1, "{argv:?}: outfmt {} alone", formats[1]);
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
/// The prefetch of a format after one that makes none (outfmt 8), against `database`, whose lookup
/// of `gnl|PIG|x001` throws on the id (`-parse_deflines`, one query a batch: `BATCH_SIZE=1`): it
/// does not fail in a batch whose scope finds that subject as its query, the last record of the
/// file `queries` (the second batch, after a query without hits), so the format's receiver holds
/// nothing and its report is its run's alone; it fails in a later batch of another query, whose
/// warning the receiver holds, and the format stops as its run alone.
pub(super) fn assert_later_prefetch_leaves_found_queries_out(
    program: &str,
    database: &str,
    queries: &str,
) {
    let records = read_records(&Path::new(env!("CARGO_MANIFEST_DIR")).join(queries));
    let hit = records.last().expect("a query").seq().to_vec();
    let unlike: Vec<u8> = hit.iter().rev().copied().collect();
    let own = ("gnl|PIG|x001", hit.as_slice());
    for (name, records, fails) in [
        ("found_second", [("lcl|qr", unlike.as_slice()), own], false),
        ("found_first", [own, ("lcl|qb", hit.as_slice())], true),
    ] {
        let query = TempFasta::new(&format!("{program}_{name}.fa"), &records);
        let path = query.0.to_str().expect("a UTF-8 path");
        let argv = [
            "losat",
            program,
            "-query",
            path,
            "-db",
            database,
            "-parse_deflines",
            "-evalue",
            "1e-5",
        ];
        for outfmt in ["0", "1", "6"] {
            let (refused, later) = assert_receivers_as_alone(&argv, &["8", outfmt]);
            let what = format!("{program}, {name}, outfmt {outfmt}: {refused:?}");
            assert!(
                refused[0].is_none() && refused[1].is_some() == fails,
                "{what}"
            );
            let warning = format!("Warning: [{program}] Error pre-fetching sequence data\n");
            assert_eq!(
                String::from_utf8_lossy(&later[1]),
                if fails { warning.as_str() } else { "" },
                "{what}"
            );
            assert_formats_as_alone(&argv, &[("8", false), (outfmt, fails)]);
        }
    }
}

/// The call of `argv` with `formats` as LOSAT Web's (the later formats' warnings to their
/// receivers, a later format's refusal its own) refuses each format as the format's run alone
/// refuses it (`None`: writes it); the call's refusals. The run alone is the command line's, whose
/// one format fails the call: a refusal of the reads that its batches share is the call's error.
pub(super) fn assert_refusals_as_alone(argv: &[&str], formats: &[&str]) -> Vec<Option<String>> {
    let marked: Vec<(&str, bool)> = formats
        .iter()
        .enumerate()
        .map(|(at, &outfmt)| (outfmt, at > 0))
        .collect();
    let mut later = vec![Vec::new(); formats.len()];
    let called = search_called(argv, &marked, false, Some(&mut later), None);
    let what = format!("outfmt {formats:?}");
    assert_eq!(called.result, Ok(()), "{what}: the call");
    for (at, &outfmt) in formats.iter().enumerate() {
        let (alone, ..) = search_refusing_posts(argv, &[(outfmt, false)]);
        assert_eq!(
            called.refused[at],
            alone.err(),
            "{what}: outfmt {outfmt} refused as its run alone"
        );
    }
    called.refused
}

/// The volumes `names` (paths under `tests/db_search`) as one `-db` value.
pub(super) fn db_search_volumes(names: &[&str]) -> String {
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search");
    let volumes: Vec<String> = names
        .iter()
        .map(|name| directory.join(name).display().to_string())
        .collect();
    volumes.join(" ")
}

/// What a call of [`search_called`] gave: its result, each format's bytes, the error of each
/// format that failed alone, the call's posts, the hit lists it handed over and their hits.
pub(super) struct Called {
    pub(super) result: Result<(), String>,
    pub(super) sinks: Vec<Vec<u8>>,
    pub(super) refused: Vec<Option<String>>,
    pub(super) posts: Vec<u8>,
    pub(super) hit_lists: usize,
    pub(super) hit_records: Vec<PairwiseHit>,
    /// The receivers of the first search's formats (none without `later`).
    pub(super) received: Vec<crate::api::local_blast::LaterPosts>,
}

/// [`search_refusing_posts_with`], whose call gives the later formats' warnings to `later`
/// (`ReportOutputs::later_warnings`, as LOSAT Web's calls do: `LaterPosts::own`, and the whole
/// standard error of a format whose text the call's diagnostics hold no line of,
/// `LaterPosts::alone`) and its events to `observer`
/// (`ReportOutputs::observer`) where they are given.
pub(super) fn search_called(
    argv: &[&str],
    formats: &[(&str, bool)],
    hits: bool,
    later: Option<&mut [Vec<u8>]>,
    observer: Option<&mut (dyn crate::api::local_blast::FormatObserver + Send)>,
) -> Called {
    search_called_to(argv, formats, hits, later, observer, false)
}

/// A receiver of side files that keeps none (`report::run_files::FileReceiver`).
struct Dropped;

impl crate::report::run_files::FileReceiver for Dropped {
    fn receive(&self, _name: &[u8], _bytes: &[u8]) -> io::Result<()> {
        Ok(())
    }
}

/// [`search_called`], whose outfmt 13 and 14 go, where `side_files`, to the caller's receiver of
/// their side files (`OutputSink::Files` of `-out results`, the sink kind that LOSAT Web gives
/// them; the receiver keeps none), and else, as every other format, to writers.
pub(super) fn search_called_to(
    argv: &[&str],
    formats: &[(&str, bool)],
    hits: bool,
    later: Option<&mut [Vec<u8>]>,
    observer: Option<&mut (dyn crate::api::local_blast::FormatObserver + Send)>,
    side_files: bool,
) -> Called {
    let mut databases = HeldDatabases::default();
    search_called_on(
        &mut databases,
        argv,
        formats,
        hits,
        later,
        observer,
        side_files,
    )
}

/// One search of `command` against the database of its `-db`, through the dispatch of the library
/// and LOSAT Web (`api::run::search_database`), with the default application settings and on
/// databases of its own.
pub(super) fn search_database_alone(
    command: crate::cli::Commands,
    query: &[FastaRecord],
    query_end: &crate::api::QueryEnd,
    outputs: &mut ReportOutputs<'_>,
) -> anyhow::Result<()> {
    crate::api::search_database(
        command,
        query,
        None,
        query_end,
        crate::blastinput::ncbi_environment::ApplicationSettings::default(),
        &mut HeldDatabases::default(),
        outputs,
    )
}

/// [`search_called_to`] on the databases `databases` of a run, which its searches share
/// (`api::held`).
pub(super) fn search_called_on(
    databases: &mut HeldDatabases,
    argv: &[&str],
    formats: &[(&str, bool)],
    hits: bool,
    later: Option<&mut [Vec<u8>]>,
    observer: Option<&mut (dyn crate::api::local_blast::FormatObserver + Send)>,
    side_files: bool,
) -> Called {
    let hits_files = (hits, side_files);
    search_group(databases, argv, formats, hits_files, later, observer, None)
}

/// [`search_called`] through the owner of a format's run alone in a call
/// (`ReportOutputs::search_formats_alone`, as the library's `api::run` and LOSAT Web's searches
/// call it; line RG-XT X7-2h unit U1b): a format that the call's shared search cannot serve takes
/// its run alone, of the argv read again as the call reads it (`api::alone::alone_command`).
pub(super) fn search_owned(
    argv: &[&str],
    formats: &[(&str, bool)],
    hits: bool,
    later: Option<&mut [Vec<u8>]>,
    observer: Option<&mut (dyn crate::api::local_blast::FormatObserver + Send)>,
) -> Called {
    search_grouped(argv, formats, (hits, false), later, observer)
}

/// [`search_owned`], whose outfmt 13 and 14 go, where `side_files`, to the caller's receiver of
/// their side files, as [`search_called_to`]'s.
pub(super) fn search_owned_to(
    argv: &[&str],
    formats: &[(&str, bool)],
    hits: bool,
    side_files: bool,
) -> Called {
    search_grouped(argv, formats, (hits, side_files), None, None)
}

/// [`search_refusing`] through the owner of a format's run alone ([`search_owned`]).
pub(super) fn owned_refusing(
    argv: &[&str],
    formats: &[(&str, bool)],
) -> (Result<(), String>, Vec<Vec<u8>>, Vec<Option<String>>) {
    let called = search_owned(argv, formats, false, None, None);
    (called.result, called.sinks, called.refused)
}

/// [`search_refusing_posts`] through the owner of a format's run alone ([`search_owned`]).
pub(super) fn owned_refusing_posts(
    argv: &[&str],
    formats: &[(&str, bool)],
) -> (
    Result<(), String>,
    Vec<Vec<u8>>,
    Vec<Option<String>>,
    Vec<u8>,
) {
    let called = search_owned(argv, formats, false, None, None);
    (called.result, called.sinks, called.refused, called.posts)
}

/// The words of the command line `argv` as typed: a path under `tests/` (one, or several apart by a
/// space, as `-db`'s list) is the crate's, as cargo runs a crate's tests in its directory, and the
/// reports that write a path as typed (the archive's `subject database`, the `# Database:` line of
/// outfmt 7) write it as the frozen runs of NCBI BLAST+ in that directory and the command line's
/// tests do (TTW's archives of `tests/db_search/tchar/tc_pst_n`, `diverge.rs`).
fn typed_argv(argv: &[&str]) -> Vec<String> {
    argv.iter().map(|word| (*word).to_owned()).collect()
}

/// The command of `argv` ([`typed_argv`]'s words), its search strategy imported.
fn parsed_command(argv: &[String]) -> crate::cli::Commands {
    let command = crate::cli::try_parse_from(argv).expect("argv").command;
    let Some(path) = crate::api::strategy::import_name(&command).map(Path::to_path_buf) else {
        return command;
    };
    let bytes = std::fs::read(&path).expect("the imported strategy");
    crate::api::strategy::apply(command, Some(&bytes))
        .expect("the strategy's import")
        .command
}

/// The command of `argv` ([`parsed_command`]) as a search of a call takes it: psiblast's with a
/// search strategy file as BLASTP's arguments (as LOSAT Web and the command line make them), and its
/// file of `-export_search_strategy` made where `files` (as LOSAT Web makes it, on the disk,
/// with the first format's number `outfmt`), else written by no one (a run alone's, which writes it
/// nowhere): the null device's of LOSAT Web's run, so that the file's name is not read. LOSAT Web's
/// run reads a name as Linux does, where a Windows path is a file of the working directory, which
/// it refuses though the call's own file, made on the disk, is not refused.
pub(super) fn call_command(
    argv: &[String],
    outfmt: Option<i32>,
    files: bool,
) -> crate::cli::Commands {
    use crate::report::archive::strategy::open_strategy_file_in;
    use crate::report::run_files::RunFiles;
    let mut command = parsed_command(argv);
    let strategy = match files {
        true => crate::web_adapter::open_strategy_file(&command, &RunFiles::Disk),
        false => {
            let nowhere = crate::web_adapter::export_search_strategy_of(&command)
                .map(|_| Path::new("/dev/null"));
            open_strategy_file_in(&RunFiles::unkept(), nowhere, "run alone", &[])
        }
    }
    .expect("the strategy file");
    if let Some(file) = strategy {
        if let crate::cli::Commands::Psiblast(args) = command {
            command = crate::cli::Commands::Blastp(args.into_blastp_args().expect("psiblast args"));
        }
        crate::web_adapter::give_strategy(&mut command, file, outfmt);
    }
    command
}

/// [`search_owned`]'s call as the library's `api::run` and LOSAT Web make it: one search through
/// the owner of a format's run alone per search of the call (`api::run::search_groups`: one per
/// hit list size, psiblast's formats that cut the lists before each round's PSSM apart), each with
/// the `-outfmt` values of the others (`ReportOutputs::other_outfmts`), in the order of the
/// searches, a failing search ending the call (the kept harness of 0af08fe9b3, branch -2lk: one
/// search of psiblast's [6, 15] is refused before the search, the library's two are not; `api::run`
/// orders the errors of several failing searches by their formats' places, `call_steps`, whose
/// composition with the runs alone `api::alone`'s tests and `tests/library_api.rs` test). A later
/// search's diagnostics repeat the first's and are dropped, and its `-html` posts follow the
/// first's (`api::run`'s `later_html_posts`); the hit lists, the later formats' receivers and the
/// observer are the first search's. The searches and the runs alone share the call's databases
/// (`api::held`), as the library's.
fn search_grouped(
    argv: &[&str],
    formats: &[(&str, bool)],
    (hits, side_files): (bool, bool),
    mut later: Option<&mut [Vec<u8>]>,
    mut observer: Option<&mut (dyn crate::api::local_blast::FormatObserver + Send)>,
) -> Called {
    let numbers: Option<Vec<i32>> = formats
        .iter()
        .map(|(outfmt, _)| {
            crate::blastinput::app::parse_formatting_string(outfmt)
                .ok()
                .map(|choice| choice.number)
        })
        .collect();
    let mut databases = HeldDatabases::default();
    let groups = match numbers {
        Some(numbers) => {
            let command = parsed_command(&typed_argv(argv));
            crate::api::run::search_groups(&command, &numbers, None)
        }
        // A value that does not parse fails the call's one search.
        None => vec![(0..formats.len()).collect()],
    };
    if groups.len() < 2 {
        return search_group(
            &mut databases,
            argv,
            formats,
            (hits, side_files),
            later,
            observer,
            Some((&[], false)),
        );
    }
    let mut called = Called {
        result: Ok(()),
        sinks: vec![Vec::new(); formats.len()],
        refused: vec![None; formats.len()],
        posts: Vec::new(),
        hit_lists: 0,
        hit_records: Vec::new(),
        received: Vec::new(),
    };
    for (ordinal, group) in groups.iter().enumerate() {
        let own: Vec<(&str, bool)> = group.iter().map(|&at| formats[at]).collect();
        let others: Vec<&str> = (0..formats.len())
            .filter(|at| !group.contains(at))
            .map(|at| formats[at].0)
            .collect();
        let first = ordinal == 0;
        let mut searched = search_group(
            &mut databases,
            argv,
            &own,
            (hits && first, side_files),
            later.take().filter(|_| first),
            observer.take().filter(|_| first),
            Some((&others, !first)),
        );
        for (slot, &at) in group.iter().enumerate() {
            called.sinks[at] = std::mem::take(&mut searched.sinks[slot]);
            called.refused[at] = searched.refused[slot].take();
        }
        match first {
            true => {
                called.posts = searched.posts;
                called.hit_lists = searched.hit_lists;
                called.hit_records = searched.hit_records;
                called.received = searched.received;
            }
            false => called.posts.extend_from_slice(&searched.posts),
        }
        if let Err(error) = searched.result {
            called.result = Err(error);
            break;
        }
    }
    called
}

/// One search of the call of `formats` of `argv` ([`search_called_to`]'s `hits`, `side_files`,
/// `later`, `observer`): the engines' own call where `owner` is `None`, else one through the owner
/// of a format's run alone of the formats `others` of the call's other searches and, where
/// `later_search`, a later search of the call (`ReportOutputs::html_posts`: its posts are its
/// `-html` posts, its diagnostics, which repeat the first search's, are dropped). A `-db` search
/// and its runs alone read the databases `databases` of the call.
fn search_group(
    databases: &mut HeldDatabases,
    argv: &[&str],
    formats: &[(&str, bool)],
    (hits, side_files): (bool, bool),
    later: Option<&mut [Vec<u8>]>,
    mut observer: Option<&mut (dyn crate::api::local_blast::FormatObserver + Send)>,
    owner: Option<(&[&str], bool)>,
) -> Called {
    use crate::api::local_blast::FormatRefusal;
    use crate::cli::Commands;
    let argv = typed_argv(argv);
    let file = |option: &str| match argv.iter().position(|word| word == option) {
        Some(at) => std::fs::read(&argv[at + 1]).expect(option),
        None => Vec::new(),
    };
    let (others, later_search) = owner.unwrap_or((&[], false));
    let outfmt = formats.first().and_then(|(outfmt, _)| outfmt.parse().ok());
    let command_of = |files: bool| call_command(&argv, outfmt, files);
    // The call's strategy file is its first search's, as in LOSAT Web.
    let mut command = command_of(!later_search);
    let program = match command {
        Commands::Blastp(_) if argv[1] != "psiblast" => crate::api::Program::Blastp,
        Commands::Blastn(_) => crate::api::Program::Blastn,
        Commands::Blastx(_) => crate::api::Program::Blastx,
        Commands::Tblastn(_) => crate::api::Program::Tblastn,
        Commands::Tblastx(_) => crate::api::Program::Tblastx,
        _ => crate::api::Program::Psiblast,
    };
    let crate::api::InputRecords {
        query,
        query_end,
        subject,
        id_scope,
        ..
    } = crate::api::input::read_search_inputs(
        program,
        &command,
        None,
        true,
        &file("-query")[..],
        &file("-subject")[..],
    )
    .expect("records");
    crate::api::input::set_id_scope(&mut command, id_scope.as_ref());
    let mut sinks: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
    let mut received = later
        .as_ref()
        .map(|later| vec![crate::api::local_blast::LaterPosts::default(); later.len()]);
    let mut diagnostics = Vec::new();
    // A later search's diagnostics, which repeat the first's, and its `-html` posts.
    let (mut repeated, mut later_posts) = (Vec::new(), Vec::new());
    let mut hit_lists = 0;
    let mut hit_records: Vec<PairwiseHit> = Vec::new();
    let mut on_hits = |list: Arc<Vec<PairwiseHit>>| {
        hit_lists += 1;
        hit_records.extend_from_slice(&list);
    };
    let mut outputs = ReportOutputs {
        other_outfmts: others,
        html_posts: later_search.then_some(&mut later_posts as &mut (dyn Write + Send)),
        formats: formats
            .iter()
            .zip(sinks.iter_mut())
            .map(|(&(outfmt, fails_alone), sink)| FormatOutput {
                outfmt: outfmt.as_bytes(),
                refusal: if fails_alone {
                    FormatRefusal::FailsAlone
                } else {
                    FormatRefusal::FailsCall
                },
                sink: match side_files
                    && matches!(outfmt.split_whitespace().next(), Some("13" | "14"))
                {
                    true => OutputSink::Files(
                        sink,
                        crate::report::blast_xml2::SideFileSink::new("results", Arc::new(Dropped)),
                    ),
                    false => OutputSink::Writer(sink),
                },
            })
            .collect(),
        diagnostics: match later_search {
            true => &mut repeated as &mut (dyn Write + Send),
            false => &mut diagnostics,
        },
        later_warnings: received.as_deref_mut(),
        hits: match hits {
            true => Some(&mut on_hits),
            false => None,
        },
        observer: observer.as_mut().map(|observer| {
            &mut **observer as &mut (dyn crate::api::local_blast::FormatObserver + Send)
        }),
    };
    let records = (&query[..], &query_end, &subject[..]);
    let database = !argv.iter().any(|word| word == "-subject");
    let result = match owner {
        None => search_records(
            command,
            records,
            database.then_some(databases),
            &mut outputs,
        ),
        Some(_) => {
            let mut command = Some(command);
            outputs.search_formats_alone(&mut |place, outputs| {
                let command = match place {
                    None => command.take().expect("the call's search runs once"),
                    Some(place) => {
                        let mut alone = command_of(false);
                        crate::api::input::set_id_scope(&mut alone, id_scope.as_ref());
                        // The call's PSSM files are its first search's first format's.
                        crate::api::alone::alone_command(alone, place == 0 && !later_search)
                    }
                };
                search_records(
                    command,
                    records,
                    database.then_some(&mut *databases),
                    outputs,
                )
            })
        }
    };
    let refused: Vec<Option<String>> = outputs
        .formats
        .iter_mut()
        .map(|format| format.refusal.take_refused().map(|error| error.to_string()))
        .collect();
    drop(outputs);
    let received = received.unwrap_or_default();
    for (later, posts) in later.into_iter().flatten().zip(&received) {
        *later = match &posts.alone {
            Some(alone) => alone.whole.clone(),
            None => posts.own.clone(),
        };
    }
    Called {
        result: result.map_err(|error| error.to_string()),
        sinks,
        refused,
        posts: match later_search {
            true => later_posts,
            false => diagnostics,
        },
        hit_lists,
        hit_records,
        received,
    }
}

/// The search of `command` (blastn's, blastp's, blastx's, tblastn's, tblastx's or psiblast's) over
/// the query records, their end and the subject records of `records` into `outputs`, by the
/// program's entry of records; with `databases`, a search of `-db` (no subject record) through the
/// dispatch of the library and LOSAT Web (`api::run::search_database`), with the default
/// application settings, on those databases of the call.
fn search_records(
    command: crate::cli::Commands,
    (query, query_end, subject): (&[FastaRecord], &crate::api::input::QueryEnd, &[FastaRecord]),
    databases: Option<&mut HeldDatabases>,
    outputs: &mut ReportOutputs<'_>,
) -> anyhow::Result<()> {
    use crate::api::local_blast::{
        run_local_blastn, run_local_blastp, run_local_blastx, run_local_tblastn, run_local_tblastx,
    };
    use crate::cli::Commands;
    let command = match command {
        Commands::Psiblast(args) => {
            Commands::Blastp(args.into_blastp_args().expect("psiblast args"))
        }
        command => command,
    };
    if let Some(databases) = databases {
        let settings = crate::blastinput::ncbi_environment::ApplicationSettings::default();
        return crate::api::search_database(
            command, query, None, query_end, settings, databases, outputs,
        );
    }
    match command {
        Commands::Blastn(args) => run_local_blastn(args, query, query_end, subject, outputs),
        Commands::Blastx(args) => run_local_blastx(args, query, query_end, subject, outputs),
        Commands::Tblastn(args) => run_local_tblastn(args, query, query_end, subject, outputs),
        Commands::Tblastx(args) => run_local_tblastx(args, query, query_end, subject, outputs),
        Commands::Blastp(args) => {
            run_local_blastp(args, query, query_end, subject, "", "", outputs)
        }
        _ => unreachable!("the five programs' arguments, psiblast's as blastp's"),
    }
}

/// Each format of `formats` (outfmt, whether its command line alone refuses) of the command line
/// `argv` is judged in one library call as its command line alone (line RG item X7-2h, lead
/// answers L8 and Q1): the formats marked refuse alone and the others write; the call where the
/// marked formats fail alone (`FailsAlone`, the Web's) holds their alone errors and writes the
/// others' alone bytes; the call where every format fails the call (`FailsCall`, the library's)
/// fails with the first marked format's alone error.
pub(super) fn assert_formats_as_alone(argv: &[&str], formats: &[(&str, bool)]) {
    assert_formats_as_alone_with(argv, formats, false);
}

/// [`assert_formats_as_alone`], whose calls of several formats take the hits where `hits` (LOSAT
/// Web's calls, [`search_refusing_posts_with`]); each format's run alone is its command line's (no
/// hits).
pub(super) fn assert_formats_as_alone_with(argv: &[&str], formats: &[(&str, bool)], hits: bool) {
    assert_calls_as_alone(argv, formats, &|formats: &[(&str, bool)]| {
        let (result, sinks, refused, _) = search_refusing_posts_with(argv, formats, hits);
        (result, sinks, refused)
    });
}

/// [`assert_formats_as_alone`] of calls through the owner of a format's run alone (as the
/// library's `api::run` and LOSAT Web's searches call the engines, [`search_owned`]): BLASTP's
/// later format whose batches' prefetch stops where the call's first format goes on takes its
/// run alone there, which gives its error (line RG-XT X7-2h unit U1b).
pub(super) fn assert_owned_formats_as_alone(argv: &[&str], formats: &[(&str, bool)]) {
    assert_calls_as_alone(argv, formats, &|formats: &[(&str, bool)]| {
        owned_refusing(argv, formats)
    });
}

/// [`assert_formats_as_alone`] of the calls `call` of the command line `argv` (each its result,
/// each format's bytes and the error of each format that failed alone).
fn assert_calls_as_alone(
    argv: &[&str],
    formats: &[(&str, bool)],
    call: &dyn Fn(&[(&str, bool)]) -> (Result<(), String>, Vec<Vec<u8>>, Vec<Option<String>>),
) {
    let alone: Vec<Result<Vec<u8>, String>> = formats
        .iter()
        .map(|&(outfmt, _)| {
            let (result, mut sinks, _) = search_refusing(argv, &[(outfmt, false)]);
            result.map(|()| sinks.remove(0))
        })
        .collect();
    for (&(outfmt, refuses), alone) in formats.iter().zip(&alone) {
        assert_eq!(
            alone.as_ref().err().is_some(),
            refuses,
            "outfmt {outfmt} alone: {:?}",
            alone.as_ref().err()
        );
    }
    let alone_errors: Vec<Option<String>> = alone
        .iter()
        .map(|alone| alone.as_ref().err().cloned())
        .collect();
    let (result, sinks, refused) = call(formats);
    assert_eq!(result, Ok(()), "the call");
    assert_eq!(refused, alone_errors, "the formats that failed alone");
    for ((&(outfmt, _), sink), alone) in formats.iter().zip(&sinks).zip(&alone) {
        if let Ok(bytes) = alone {
            assert!(
                sink == bytes,
                "outfmt {outfmt} as the call of outfmt {outfmt} alone"
            );
        }
    }
    let fails_call: Vec<(&str, bool)> =
        formats.iter().map(|&(outfmt, _)| (outfmt, false)).collect();
    assert_eq!(
        call(&fails_call).0.err(),
        alone_errors.into_iter().flatten().next(),
        "the call that fails with the first refused format's alone error"
    );
}

/// [`assert_refused_beside_outfmt_5`] in a program whose outfmt 5 refuses the find alone (BLASTX
/// and TBLASTN, whose rows do not read the found query's letters): the other format writes alone
/// and refuses it beside outfmt 5 (`refusal`), and outfmt 5 fails with its alone error. Where the
/// formats fail alone, each holds its refusal; where every format fails the call, the call fails
/// with the error of the first format whose command line alone refuses, outfmt 5's (lead answer
/// Q1).
pub(super) fn assert_refused_beside_refused_outfmt_5(
    argv: &[&str],
    formats: &[&str],
    refusal: &str,
) {
    let xml_error = search_refusing(argv, &[("5", false)])
        .0
        .expect_err("outfmt 5 alone");
    assert!(
        !xml_error.contains(refusal),
        "outfmt 5 alone refuses the query that it finds: {xml_error}"
    );
    let assert_error = |outfmt: &str, error: &str| match outfmt {
        "5" => assert_eq!(error, xml_error, "outfmt 5 as the call of outfmt 5 alone"),
        _ => assert!(
            error.contains(refusal),
            "outfmt {outfmt} beside outfmt 5: {error}"
        ),
    };
    for &outfmt in formats.iter().filter(|&&outfmt| outfmt != "5") {
        let (result, ..) = search_refusing(argv, &[(outfmt, false)]);
        assert_eq!(result, Ok(()), "outfmt {outfmt} alone");
    }
    let fails_alone: Vec<(&str, bool)> = formats.iter().map(|&outfmt| (outfmt, true)).collect();
    let (result, _, refused) = search_refusing(argv, &fails_alone);
    assert_eq!(result, Ok(()), "the call where the formats fail alone");
    for (&outfmt, refused) in formats.iter().zip(&refused) {
        let error = refused.as_deref().unwrap_or("no refusal");
        assert_error(outfmt, error);
    }
    let fails_call: Vec<(&str, bool)> = formats.iter().map(|&outfmt| (outfmt, false)).collect();
    let error = search_refusing(argv, &fails_call)
        .0
        .expect_err("the call fails");
    assert_eq!(
        error, xml_error,
        "the call fails with outfmt 5's alone error"
    );
}

/// The FASTA file `fixture` (under `LOSAT/tests/`) with `pad` letters `letter` after its first
/// record's residues: a first record longer than the default query batch of a `-db` search
/// (10000 letters in blastp, `api::batches`; 5000 in blastn's first batch, `BatchSizeMixer`)
/// fills the first batch alone, so the second record is the first of the second batch.
pub(super) fn with_padded_first_record(fixture: &str, letter: u8, pad: usize) -> TempFasta {
    let text = std::fs::read(Path::new(env!("CARGO_MANIFEST_DIR")).join(fixture)).expect(fixture);
    let second = text
        .windows(2)
        .position(|pair| pair == b"\n>")
        .expect("a second record")
        + 1;
    let path = temp_path("padded_first_record.fa");
    let mut padded = text[..second].to_vec();
    padded.extend(std::iter::repeat_n(letter, pad));
    padded.push(b'\n');
    padded.extend_from_slice(&text[second..]);
    std::fs::write(&path, padded).expect("write the padded FASTA");
    TempFasta(path)
}

/// A call whose formats all failed alone ends the run there, as each format's run alone ended
/// with its refusal (line RG item X7-2h, review RV2H-1 A3; X7-2h PR 1 F7h): LOSAT Web's call of
/// outfmt 0 alone (FailsAlone; `-num_descriptions`/`-num_alignments` beside an own outfmt above 4)
/// holds 0's alone refusal of the first query batch and returns `Ok`, where until then it went on
/// to the second batch and failed with that batch's prefetch error, which the Web showed in place
/// of 0's refusal. The first query (padded past its batch with `pad`) holds the letters of
/// `pdbnorm`'s 1AB8 (record_letters(pdup, 2) of `make_pdbchain.py`; chain 200, no Bioseq), whose
/// description line `-show_gis` refuses (rows `db.pdbchain.norm.blastp.0gs`); the second query is
/// `q_dualx` (`pdbdualx`'s X, whose prefetch stops at the dual record, row
/// `db.pdbchain.pf9b.blastp.on.6slen`). `program`'s query is back-translated where it is
/// nucleotide (`make_pdbchain.py` BACK), and its databases the nucleotide twins where they are.
pub(super) fn assert_all_failed_call_ends_run(program: &str, padding: (u8, usize)) {
    let (_fasta, argv) = all_failed_call_argv(program, padding);
    let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
    assert_formats_as_alone(&argv, &[("0", true)]);
}

/// The command line of [`assert_all_failed_call_ends_run`] for `program`, with its query file
/// (kept in the returned `TempFasta`).
pub(super) fn all_failed_call_argv(
    program: &str,
    (letter, pad): (u8, usize),
) -> (TempFasta, Vec<String>) {
    let protein = pdbnorm_1ab8_letters();
    let nucleotide_query = matches!(program, "blastn" | "blastx" | "tblastx");
    let back = |residue: &u8| -> &'static [u8] {
        match residue {
            b'A' => b"GCT",
            b'R' => b"CGT",
            b'N' => b"AAC",
            b'D' => b"GAC",
            b'C' => b"TGC",
            b'Q' => b"CAG",
            b'E' => b"GAA",
            b'G' => b"GGC",
            b'H' => b"CAC",
            b'I' => b"ATC",
            b'L' => b"CTG",
            b'K' => b"AAA",
            b'M' => b"ATG",
            b'F' => b"TTC",
            b'P' => b"CCG",
            b'S' => b"TCT",
            b'T' => b"ACC",
            b'W' => b"TGG",
            b'Y' => b"TAC",
            b'V' => b"GTG",
            other => panic!("residue {other}"),
        }
    };
    let (mut first, second) = if nucleotide_query {
        let first: Vec<u8> = protein.iter().flat_map(back).copied().collect();
        (
            first,
            fixture_letters("tests/db_search/pdbchain/q_dualx.fna"),
        )
    } else {
        (
            protein,
            fixture_letters("tests/db_search/pdbchain/q_dualx.faa"),
        )
    };
    first.extend(std::iter::repeat_n(letter, pad));
    let fasta = TempFasta::new(
        &format!("all_failed_{program}.fa"),
        &[
            ("q8 the letters of pdbnorm's 1AB8", &first),
            ("qx", &second),
        ],
    );
    let query = fasta.0.display().to_string();
    let db = match program {
        "blastp" | "blastx" => "tests/db_search/pdbchain/pdbnorm tests/db_search/pdbchain/pdbdualx",
        _ => "tests/db_search/pdbchain/pdbnnorm tests/db_search/pdbchain/pdbndualx",
    };
    let argv = [
        "losat",
        program,
        "-db",
        db,
        "-query",
        &query,
        "-show_gis",
        "-num_descriptions",
        "1",
        "-num_alignments",
        "1",
    ];
    (fasta, argv.iter().map(|word| (*word).to_owned()).collect())
}

/// A call whose formats all failed alone at the `-db` list's sums check
/// (`common::database::check_formats_report_sums`) ends there, before the search, as each
/// format's run alone ended with its refusal (line RG item X7-2h PR 1, docs check FC2H-7 3): LOSAT
/// Web's call of outfmt 0 alone (FailsAlone) of `program` against `-db l5e18 l5e18`, whose alias
/// files' LENGTH sum past `Int8` (rows `db.cnt.sum2.*`), neither reads the query batch, whose
/// invalid residue the reader posts, nor searches it; until then it searched every batch (BLASTX:
/// a failure of the first batch's search failed the call in place of the refusal).
pub(super) fn assert_all_failed_at_the_sums_check_ends_there(program: &str) {
    let mut letters = fixture_letters(match program {
        "blastp" | "tblastn" => "tests/db_search/taxfilter/q.faa",
        _ => "tests/db_search/taxfilter/q.fna",
    });
    letters.insert(10, b'7');
    let fasta = TempFasta::new(
        &format!("sums_all_failed_{program}.fa"),
        &[("q1 an invalid residue", &letters)],
    );
    let query = fasta.0.display().to_string();
    let argv = [
        "losat",
        program,
        "-db",
        "tests/db_search/dbcounts/l5e18 tests/db_search/dbcounts/l5e18",
        "-query",
        &query,
    ];
    assert_failed_alone_as_alone(&argv, "0", &[]);
}

/// A call whose formats all failed alone at a query batch's `-parse_deflines` check of its found
/// queries (`query_batch::BatchQueries::held`) ends there, before that batch's prefetch and
/// later checks, as each format's run alone ended with its refusal (line RG item X7-2h PR 1,
/// review RV2H-2 N1): LOSAT Web's call of outfmt 0 alone (FailsAlone) of `program` for one query
/// of the letters of `pdbchain/q_pdb1ab1` (`.faa`, or `.fna` where the query is nucleotide) read
/// with `-parse_deflines` and `-query_loc`, under which the scope's find of the query for a
/// database sequence is refused, not shown (`common::database::refuse_id_of_a_query`). Against
/// the protein database `pdbdualx` the query is `gb|AB600001.1|`, the Seq-id of its record
/// `first`; its letters also find the dual record, whose load in the batch's prefetch fails
/// (`oid headers do not contain target gi/seq_id`, rows `db.pdbchain.pf9.*`). Against the
/// nucleotide databases `pdbn pdbndualx` it is `pdb|1AB1|A`, the Seq-id of `pdbn`'s first record
/// and one of the dual record's, which a later check refuses (for its Seq-align id NCBI BLAST+
/// writes `pdbn`'s record). Under `-export_search_strategy`, whose file holds what the run alone
/// left in it. Until then BLASTX, BLASTN, TBLASTN and TBLASTX went on past the refusal to that
/// failure or refusal, which no run alone reaches, and BLASTP, whose check of the call's reported
/// sequences (`resolve_seen_queries`) left the call without a report, released the call's search
/// strategy requests, which the run alone, ended by the refusal, does not write.
pub(super) fn assert_all_failed_at_the_found_check_ends_there(program: &str) {
    let nucleotide_query = matches!(program, "blastn" | "blastx" | "tblastx");
    let letters = fixture_letters(match nucleotide_query {
        true => "tests/db_search/pdbchain/q_pdb1ab1.fna",
        false => "tests/db_search/pdbchain/q_pdb1ab1.faa",
    });
    let (id, db) = match program {
        "blastp" | "blastx" => ("gb|AB600001.1| q1", "tests/db_search/pdbchain/pdbdualx"),
        _ => (
            "pdb|1AB1|A q1",
            "tests/db_search/pdbchain/pdbn tests/db_search/pdbchain/pdbndualx",
        ),
    };
    let fasta = TempFasta::new(&format!("found_all_failed_{program}.fa"), &[(id, &letters)]);
    let query = fasta.0.display().to_string();
    let range = if nucleotide_query { "1-600" } else { "1-200" };
    let strategy = temp_path(&format!("found_all_failed_{program}.asn"));
    let strategy_path = strategy.display().to_string();
    let argv = [
        "losat",
        program,
        "-db",
        db,
        "-query",
        &query,
        "-parse_deflines",
        "-query_loc",
        range,
        "-export_search_strategy",
        &strategy_path,
    ];
    assert_failed_alone_as_alone(&argv, "0", &[strategy.as_path()]);
}

/// A call whose formats all failed alone at the `-subject` records' finds of its first query
/// batch ends there, as each format's run alone ended with its refusal (line RG item X7-2h PR 1,
/// audit of the `-subject` finds checks): where the finds are resolved before the batch's search
/// (`query_batch::SubjectFinds::resolve`: BLASTP's and TBLASTN's
/// `QueryBatches::resolve_run_finds`) or where the batch's reported pairs are checked after it
/// (`report::query_bioseq::check` with `Named::Record`: BLASTP's
/// `check_subject_finds`, TBLASTN's `SubjectFound::check`). LOSAT's call of `outfmt` alone (FailsAlone), the library's
/// and LOSAT Web's (which takes the hits), of `program` with `options` against
/// `tests/db_search/x76/kcp.fa` (`kcn.fa` where the subjects are nucleotide) for the records of
/// `query`, a find of which `outfmt` refuses (rows `db.x76.*.reject`), a record of `pad` letters
/// `letter` with a hyphen and an invalid residue, which fills the batch and which the reader
/// posts, and a second batch's record that the reader posts too, under
/// `-export_search_strategy`: until then the call went on to the batch's request, search or
/// reports, or to the later batch, or left out the batch's messages at the stop that its end
/// made (`ReportOutputs::end_if_all_failed_before`), or wrote into the archive (outfmt 11) at its
/// end the error archive of the messages saved before, where its run alone, ended by LOSAT's
/// refusal, writes none (`ReportOutputs::finish_archive`), which no such run does.
pub(super) fn assert_all_failed_at_the_subject_finds_ends_there(
    program: &str,
    query: &str,
    (letter, pad): (u8, usize),
    (outfmt, options): (&str, &[&str]),
) {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(manifest.join(query)).expect(query);
    let mut records: Vec<(String, Vec<u8>)> = text
        .split('>')
        .filter(|record| !record.is_empty())
        .map(|record| {
            let (title, letters) = record.split_once('\n').unwrap_or((record, ""));
            let letters = letters.lines().flat_map(|line| line.trim().bytes());
            (title.to_owned(), letters.collect())
        })
        .collect();
    let mut second = records[0].1[..60].to_vec();
    second.extend_from_slice(b"-1");
    second.extend_from_slice(&records[0].1[60..120]);
    let mut filler = vec![letter; pad];
    filler.splice(60..60, *b"-1");
    records.push(("filler a hyphen and an invalid residue".to_owned(), filler));
    records.push(("second a hyphen and an invalid residue".to_owned(), second));
    let named: Vec<(&str, &[u8])> = records
        .iter()
        .map(|(title, letters)| (title.as_str(), letters.as_slice()))
        .collect();
    let stem = Path::new(query)
        .file_stem()
        .map_or_else(String::new, |stem| stem.to_string_lossy().into_owned());
    let name = format!("subject_finds_all_failed_{program}_{stem}_{outfmt}");
    let fasta = TempFasta::new(&format!("{name}.fa"), &named);
    let query = fasta.0.display().to_string();
    let strategy = temp_path(&format!("{name}.asn"));
    let strategy_path = strategy.display().to_string();
    let subject = match program {
        "blastp" | "blastx" => "tests/db_search/x76/kcp.fa",
        _ => "tests/db_search/x76/kcn.fa",
    };
    let mut argv = vec![
        "losat",
        program,
        "-query",
        &query,
        "-subject",
        subject,
        "-evalue",
        "1e-10",
        "-parse_deflines",
        "-export_search_strategy",
        &strategy_path,
    ];
    argv.extend_from_slice(options);
    for hits in [false, true] {
        assert_failed_alone_as_alone_with(&argv, outfmt, &[strategy.as_path()], hits);
    }
}

/// The letters of the FASTA file `path` (of the crate), its title lines left out.
pub(super) fn fixture_letters(path: &str) -> Vec<u8> {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(manifest.join(path)).expect(path);
    text.lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.trim().bytes())
        .collect()
}

/// The letters of `pdbnorm`'s 1AB8 (record_letters(pdup, 2) of `make_pdbchain.py`; chain 200, no
/// Bioseq), whose description line `-show_gis` refuses (rows `db.pdbchain.norm.blastp.0gs`).
pub(super) fn pdbnorm_1ab8_letters() -> Vec<u8> {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let text =
        std::fs::read_to_string(manifest.join("tests/db_search/ids/pdup.faa")).expect("pdup");
    let mut protein: Vec<u8> = text
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.trim().bytes())
        .collect();
    protein[30] = if protein[30] == b'W' { b'Y' } else { b'W' };
    protein
}

/// The call of the one format `outfmt` of the command line `argv` where it fails alone
/// (`FailsAlone`, LOSAT Web's call of a format alone) ends as the format's run alone ended with its
/// refusal (line RG item X7-2h PR 1, F7h, lead ruling 2026-12-17 04:53): it holds the run's
/// refusal and ends well, its format holds the bytes that the run wrote, the call posts what the
/// run posted, and the files `files` (a search strategy file, PSSM files) hold what the run left
/// in them (each is read, then removed, after each run).
pub(super) fn assert_failed_alone_as_alone(argv: &[&str], outfmt: &str, files: &[&Path]) {
    assert_failed_alone_as_alone_with(argv, outfmt, files, false);
}

/// [`assert_failed_alone_as_alone`], whose call takes the hits where `hits` (LOSAT Web's,
/// [`search_refusing_posts_with`]); the run alone is the command line's (no hits).
pub(super) fn assert_failed_alone_as_alone_with(
    argv: &[&str],
    outfmt: &str,
    files: &[&Path],
    hits: bool,
) {
    let take = || -> Vec<Option<String>> {
        files
            .iter()
            .map(|path| {
                let bytes = std::fs::read(path).ok();
                let _ = std::fs::remove_file(path);
                bytes.map(|bytes| String::from_utf8_lossy(&bytes).into_owned())
            })
            .collect()
    };
    let _ = take();
    let (alone, alone_bytes, _, alone_posts) = search_refusing_posts(argv, &[(outfmt, false)]);
    let alone_files = take();
    let refusal = alone.expect_err("the format's run alone refuses");
    let (call, bytes, refused, posts) = search_refusing_posts_with(argv, &[(outfmt, true)], hits);
    let call_files = take();
    assert_eq!(call, Ok(()), "the call");
    assert_eq!(refused, [Some(refusal)], "the call's refusal");
    assert!(bytes == alone_bytes, "outfmt {outfmt}'s bytes as alone");
    assert_eq!(
        String::from_utf8_lossy(&posts),
        String::from_utf8_lossy(&alone_posts),
        "the call's posts as alone"
    );
    assert_eq!(call_files, alone_files, "the files as alone");
}

/// The formats `formats` (outfmt 5 and another) of the `-db` command line `argv` each write
/// alone, and the other format refuses a find whose found query lies in an earlier query batch
/// than the reporting query's beside outfmt 5 (`refusal`), where outfmt 5 keeps the run's scope
/// and the other format one batch's (line RG item X7-2h step 6a, lead answer L17: the interim
/// refusal until each format writes with its own scope): the call where the formats fail alone
/// (the Web's) writes outfmt 5's alone bytes and holds the other format's refusal; the call where
/// every format fails the call (the library's) fails with it.
pub(super) fn assert_refused_beside_outfmt_5(argv: &[&str], formats: &[&str], refusal: &str) {
    let alone: Vec<Vec<u8>> = formats
        .iter()
        .map(|&outfmt| {
            let (result, mut sinks, _) = search_refusing(argv, &[(outfmt, false)]);
            assert_eq!(result, Ok(()), "outfmt {outfmt} alone");
            sinks.remove(0)
        })
        .collect();
    let fails_alone: Vec<(&str, bool)> = formats.iter().map(|&outfmt| (outfmt, true)).collect();
    let (result, sinks, refused) = search_refusing(argv, &fails_alone);
    assert_eq!(result, Ok(()), "the call where the formats fail alone");
    for (((&outfmt, sink), alone), refused) in formats.iter().zip(&sinks).zip(&alone).zip(&refused)
    {
        if outfmt == "5" {
            assert_eq!(refused, &None, "outfmt 5 beside outfmt {formats:?}");
            assert!(sink == alone, "outfmt 5 as the call of outfmt 5 alone");
        } else {
            assert!(
                refused
                    .as_ref()
                    .is_some_and(|error| error.contains(refusal)),
                "outfmt {outfmt} beside outfmt 5: {refused:?}"
            );
        }
    }
    let fails_call: Vec<(&str, bool)> = formats.iter().map(|&outfmt| (outfmt, false)).collect();
    let error = search_refusing(argv, &fails_call)
        .0
        .expect_err("the call fails");
    assert!(error.contains(refusal), "the call: {error}");
}

/// The formats outfmt 5 and `other` of the `-db` search of `program` (the database and options
/// `rest`) of the two records of `fixture`, whose first query finds a database sequence with the
/// generated id of the second query (`lcl|Query_2`, without `-parse_deflines`), with the first
/// record padded past the program's first query batch (`pad` letters `letter`,
/// `with_padded_first_record`): outfmt 5 alone refuses that find (NCBI's scope, which that format
/// keeps for the run, then takes the second batch's query for the sequence) and `other` alone
/// writes it (its scope holds one batch, which does not hold that query); a call of both, in
/// either order, judges each format as its run alone (`assert_formats_as_alone`; line RG item
/// X7-2h, review RV2H-1 F1). The pad puts the second query in a later batch: the fields that
/// show the found sequence (`SPLIT_FIELDS`) differ from those of the fixture as it is, one batch,
/// where NCBI takes the second query for the sequence (LOSAT writes that or refuses), while
/// NCBI 2.17.0 writes the same fields for the padded record as for the fixture under
/// `BATCH_SIZE=1` (`rest` keeps the padded query's HSPs those of the fixture).
pub(super) fn assert_later_batch_find_as_alone(
    program: &str,
    (fixture, letter, pad): (&str, u8, usize),
    rest: &[&str],
    other: &str,
) {
    const SPLIT_FIELDS: &str = "6 qseqid sseqid slen sseq";
    let argv = |query: &str| -> Vec<String> {
        ["losat", program, "-query", query]
            .iter()
            .chain(rest)
            .map(|word| (*word).to_owned())
            .collect()
    };
    let fasta = with_padded_first_record(fixture, letter, pad);
    let padded = argv(&fasta.0.display().to_string());
    let padded: Vec<&str> = padded.iter().map(String::as_str).collect();
    let one_batch = argv(fixture);
    let one_batch: Vec<&str> = one_batch.iter().map(String::as_str).collect();
    let shown = |argv: &[&str]| {
        let (result, mut sinks, _) = search_refusing(argv, &[(SPLIT_FIELDS, false)]);
        result.map(|()| sinks.remove(0))
    };
    let split = shown(&padded).expect("the padded record's fields");
    assert!(!split.is_empty(), "the padded record's fields");
    assert_ne!(shown(&one_batch), Ok(split), "the pad splits the batch");
    for formats in [[(other, false), ("5", true)], [("5", true), (other, false)]] {
        assert_formats_as_alone(&padded, &formats);
    }
}

/// The reports of the `-subject` search `argv` (`-parse_deflines`) whose one subject record NCBI's
/// scope finds as its one query, a record whose letters begin with the subject's (fixtures
/// `tests/db_search/x76/sp_loc.fa` for `qpp_own_lcl_1.faa`, `sn_loc.fa` for `qnn_own_lcl_1.fna`),
/// under `-subject_loc` at each of `locs`: outfmt 0's subject heading writes the found query's
/// length `length` (`Length=`), and the subject's rows read the found query's whole Bioseq at the
/// Seq-align's record coordinates, as NCBI BLAST+ 2.17.0 writes them: every row of the subject shows
/// the letters of its query's row (outfmt 0's rows, outfmt 6's `sseq` and its identities), the
/// interval's start shifting only the subject's own searched letters (line WUX item D-59-1,
/// 2026-12-18; rows `db.x76.*.sloc*`; the row `slen` already was the found query's). BLASTN shows the
/// record itself, so `length` is the record's, whose letters are the same.
pub(super) fn assert_found_subject_rows_at_records(argv: &[&str], locs: &[&str], length: usize) {
    const FIELDS: &str = "6 slen length nident qseq sseq";
    for loc in locs {
        let argv: Vec<&str> = argv
            .iter()
            .copied()
            .chain(["-subject_loc", loc, "-evalue", "1e-10"])
            .collect();
        let (result, sinks, _) = search_refusing(&argv, &[("0", false), (FIELDS, false)]);
        assert_eq!(result, Ok(()), "{argv:?}");
        let report = String::from_utf8_lossy(&sinks[0]);
        let lines: Vec<&str> = report.lines().collect();
        let heading = lines
            .iter()
            .position(|line| line.starts_with('>'))
            .unwrap_or_else(|| panic!("{loc}: no subject heading: {report}"));
        assert_eq!(
            lines[heading + 1],
            format!("Length={length}"),
            "{loc}: the subject heading's length"
        );
        let letters = |line: &str| {
            line.split_whitespace()
                .nth(2)
                .unwrap_or_default()
                .to_owned()
        };
        let mut rows = 0;
        for (at, line) in lines.iter().enumerate().skip(heading) {
            if line.starts_with("Query ") {
                let subject = lines[at + 2];
                assert!(subject.starts_with("Sbjct "), "{loc}: {report}");
                assert_eq!(letters(subject), letters(line), "{loc}: row at line {at}");
                rows += 1;
            }
        }
        assert!(rows > 0, "{loc}: no rows: {report}");
        let table = String::from_utf8_lossy(&sinks[1]);
        assert!(!table.is_empty(), "{loc}: no tabular rows");
        for row in table.lines() {
            let fields: Vec<&str> = row.split('\t').collect();
            assert_eq!(fields[0], length.to_string(), "{loc}: slen of {row}");
            assert_eq!(fields[1], fields[2], "{loc}: nident of {row}");
            assert_eq!(fields[3], fields[4], "{loc}: sseq of {row}");
        }
    }
}

/// The custom tabular report `fields` (`-outfmt 6 ...`) of the `-subject` search `argv` under
/// `-subject_loc loc` and `-evalue 1e-10`, as the command line writes it.
pub(super) fn subject_loc_table(argv: &[&str], loc: &str, fields: &str) -> String {
    let argv: Vec<&str> = argv
        .iter()
        .copied()
        .chain(["-subject_loc", loc, "-evalue", "1e-10"])
        .collect();
    let (result, sinks, _) = search_refusing(&argv, &[(fields, false)]);
    assert_eq!(result, Ok(()), "{argv:?}");
    String::from_utf8(sinks[0].clone()).expect("the rows are UTF-8")
}

/// The rows of `table` (a custom tabular report whose last field is `sseq`) with that field written
/// as the first slice `query[a..b]` of the letters of the one-record FASTA file `query` that it
/// equals (else as it is): which letters of the found query a row reads.
pub(super) fn sseq_as_query_slices(table: &str, query: &str) -> Vec<String> {
    let text = std::fs::read_to_string(query).expect("the query fixture");
    let letters: String = text
        .lines()
        .filter(|line| !line.starts_with('>'))
        .map(str::trim)
        .collect();
    table
        .lines()
        .map(|row| {
            let (head, sseq) = row.rsplit_once('\t').expect("a field before sseq");
            match letters.find(sseq) {
                Some(at) => format!("{head}\tquery[{at}..{}]", at + sseq.len()),
                None => row.to_owned(),
            }
        })
        .collect()
}

/// The `-subject` search `program` of each of `queries` against `subject` (`-parse_deflines`) under
/// `-subject_loc loc`, whose one subject record the scope finds as the query: the caller's hit
/// records (`ReportOutputs::hits`, LOSAT Web's) show each HSP's subject start, end, identities
/// and subject row as the custom tabular report of the same call writes them (`sstart send nident
/// sseq`, which NCBI BLAST+ 2.17.0 writes, `db.x76.*.sloc*` rows), for a pair whose Seq-align
/// `-subject_loc`'s remap moves as for one it keeps at the searched coordinates (line WUX item
/// D-59-3, 2026-12-18). BLASTN and TBLASTX show the `-subject` record itself, at its own
/// coordinates, in both.
pub(super) fn assert_hit_records_as_table(
    program: &str,
    queries: &[&str],
    subject: &str,
    loc: &str,
) {
    const FIELDS: &str = "6 qseqid sseqid sstart send nident sseq";
    for query in queries {
        let argv = [
            "losat",
            program,
            "-query",
            query,
            "-subject",
            subject,
            "-parse_deflines",
            "-subject_loc",
            loc,
            "-evalue",
            "1e-10",
        ];
        let Called {
            result,
            sinks,
            hit_records: records,
            ..
        } = search_called(&argv, &[(FIELDS, false)], true, None, None);
        assert_eq!(result, Ok(()), "{argv:?}");
        let table = String::from_utf8(sinks[0].clone()).expect("the rows are UTF-8");
        assert!(
            table.lines().any(|row| {
                let fields: Vec<&str> = row.split('\t').collect();
                if shows_own_records(program) {
                    ["gb|KCW91005.1|KCNAMEE", "gb|KCW91004|"].contains(&fields[1])
                } else {
                    fields[0] == fields[1]
                }
            }),
            "{query}: no row of the found pair: {table}"
        );
        let mut rows: Vec<String> = table
            .lines()
            .map(|row| row.splitn(3, '\t').nth(2).unwrap_or_default().to_owned())
            .collect();
        let mut shown: Vec<String> = records
            .iter()
            .map(|record| {
                let hit = &record.hit;
                format!(
                    "{}\t{}\t{}\t{}",
                    hit.s_start,
                    hit.s_end,
                    hit.num_ident,
                    record.subject_seq.as_deref().unwrap_or_default()
                )
            })
            .collect();
        rows.sort();
        shown.sort();
        assert_eq!(shown, rows, "{query} under -subject_loc {loc}");
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
/// The calls of outfmt 8, which prefetches nothing, and a later format on `tests/db_search/kb12i`'s
/// `database`, at one query a batch and with a damaged taxonomy database: the lookup of
/// `pdb|1ABC|` gives another sequence, whose load posts the warning of a short taxdb.btd and the (803.10) warning,
/// only where no batch that the later format's own run prefetched before loaded the sequence of
/// `pdb|1ABC|`. In `pq6_bib` the first batch hits it (one of each post); in `pq6_ybi` a batch before
/// loaded it by `gb|AAA00002|` (none). Each format's report and posts are those of NCBI BLAST+
/// 2.17.0's run of it alone (rows `db.walkf2.<program>.hist.*`), outfmt 0's report and posts those
/// of LOSAT's run of it alone.
pub(super) fn assert_loads_of_batches_before(program: &str, database: &str, extension: &str) {
    const SUBJECTS: &str = "6 qseqid sseqid sallseqid stitle slen evalue";
    let database = format!("tests/db_search/kb12i/{database}");
    for (queries, posts) in [("bib", 1), ("ybi", 0)] {
        let query = format!("tests/db_search/kb12i/pq6_{queries}.{extension}");
        let argv = [
            "losat", program, "-query", &query, "-db", &database, "-evalue", "1e-5",
        ];
        for (later, row) in [(SUBJECTS, Some("6s")), ("0", None)] {
            let what = format!("{program}, {queries}, outfmt 8 and {later}");
            let (refused, receivers) = assert_receivers_as_alone(&argv, &["8", later]);
            assert_eq!(refused, [None, None], "{what}: the call refuses nothing");
            let own = String::from_utf8_lossy(&receivers[1]);
            for post in ["The taxonomy database is damaged", "Warning: (803.10)"] {
                assert_eq!(own.matches(post).count(), posts, "{what}: {post}");
            }
            assert!(receivers[0].is_empty(), "{what}: outfmt 8 posts nothing");
            assert_formats_as_alone(&argv, &[("8", false), (later, false)]);
            let (_, sinks, ..) = search_refusing(&argv, &[("8", false), (later, true)]);
            for (sink, row) in sinks.iter().zip([Some("8"), row]) {
                let Some(row) = row else { continue };
                let row = format!("db.walkf2.{program}.hist.{queries}.{row}.out");
                let ncbi = std::fs::read(format!("tests/fixtures/db_search/{row}")).unwrap();
                assert!(*sink == ncbi, "{what}: NCBI's bytes of {row}");
            }
        }
    }
}

/// A record that a subject row can show: its Seq-ids as its definition line writes them, its title
/// and its letters.
pub(super) struct OwnRecord {
    ids: String,
    title: String,
    letters: Vec<u8>,
}

impl OwnRecord {
    /// The record of the definition line `defline` (Seq-ids, then the title) with `letters`.
    pub(super) fn new(defline: &str, letters: &[u8]) -> Self {
        let (ids, title) = defline.split_once(' ').unwrap_or((defline, ""));
        Self {
            ids: ids.to_owned(),
            title: title.to_owned(),
            letters: letters.to_vec(),
        }
    }

    /// Whether the row's `sseqid` names this record alone: each of its parts is one of the record's
    /// Seq-ids (the chain of a pdb id without one is a blank).
    fn has_id(&self, sseqid: &str) -> bool {
        let mut parts = sseqid
            .split('|')
            .filter(|part| !part.trim().is_empty())
            .peekable();
        parts.peek().is_some() && parts.all(|part| self.ids.split('|').any(|own| own == part))
    }

    /// Whether `stitle` is this record's title (`N/A` for none), which a database made without
    /// `-parse_seqids` stores with the first word of the definition line.
    fn has_title(&self, stitle: &str) -> bool {
        match self.title.as_str() {
            "" => stitle == "N/A",
            title => stitle == title || stitle == format!("{} {title}", self.ids),
        }
    }

    /// The record's letters from `start` to `end`, of the minus strand where `start` is the larger
    /// one, read from the input's letters: as they are in the rows of BLASTN and BLASTX, else their
    /// translation (genetic code 1), made here, not by the program. `None` past the record's end.
    fn row_letters(&self, program: &str, start: usize, end: usize) -> Option<String> {
        const BASES: &[u8; 4] = b"TCAG";
        if program == "blastx" {
            let letters = self.letters.get(start.checked_sub(1)?..end)?;
            return Some(String::from_utf8_lossy(letters).into_owned());
        }
        const CODE: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
        let (low, high) = (start.min(end), start.max(end));
        let mut bases: Vec<usize> = self
            .letters
            .get(low.checked_sub(1)?..high)?
            .iter()
            .map(|letter| {
                BASES
                    .iter()
                    .position(|base| base == letter)
                    .expect("a fixture of A, C, G and T")
            })
            .collect();
        if start > end {
            // T and A, C and G are two apart in `TCAG`.
            bases.reverse();
            bases.iter_mut().for_each(|base| *base = (*base + 2) % 4);
        }
        if program == "blastn" {
            return Some(bases.iter().map(|&base| char::from(BASES[base])).collect());
        }
        let residue = |codon: &[usize]| CODE[codon[0] * 16 + codon[1] * 4 + codon[2]];
        bases.len().is_multiple_of(3).then(|| {
            bases
                .chunks(3)
                .map(|codon| char::from(residue(codon)))
                .collect()
        })
    }
}

/// The records of the FASTA files `paths` (of the crate), of a definition line that holds several
/// its first.
pub(super) fn fasta_own_records(paths: &[&str]) -> Vec<OwnRecord> {
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut records = Vec::new();
    for path in paths {
        let text = std::fs::read_to_string(manifest.join(path)).expect(path);
        for record in text.split("\n>") {
            let record = record.strip_prefix('>').unwrap_or(record);
            let (defline, letters) = record.split_once('\n').expect("a definition line");
            let first = defline.split('\u{1}').next().unwrap_or(defline);
            let letters: Vec<u8> = letters
                .lines()
                .flat_map(|line| line.trim().bytes())
                .collect();
            records.push(OwnRecord::new(first, &letters));
        }
    }
    records
}

/// The fields `fields` of each record of the database `database` (a path under `tests/`), a line a
/// record, by their ordinal ids: `blastdbcmd -entry all`, which looks no Seq-id up.
pub(super) fn database_fields(database: &str, fields: &str) -> String {
    let words = ["-db", database, "-entry", "all", "-outfmt", fields];
    let mut output = Vec::new();
    crate::api::run_blastdbcmd(&words, &mut io::empty(), &mut output, &mut Vec::new())
        .unwrap_or_else(|error| panic!("blastdbcmd {database}: {error}"));
    String::from_utf8(output).expect("ASCII records")
}

/// The records of the database `database` by their ordinal ids, for one whose input file is no
/// fixture. Their Seq-ids are `blastdbcmd`'s `%i`, which leaves a GI out.
pub(super) fn database_own_records(database: &str) -> Vec<OwnRecord> {
    database_fields(database, "%i\t%t\t%s")
        .lines()
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            OwnRecord::new(
                &format!("{} {}", fields[0], fields[1]),
                fields[2].as_bytes(),
            )
        })
        .collect()
}

/// Each row of the search `argv` shows one record of `records`: the id, the title, the length and
/// the letters at `sstart` to `send` (without the row's gaps) are all of that one record, whatever
/// other record or query has its Seq-id ([`shows_own_records`]). The records whose Seq-ids are
/// `reported` have rows.
///
/// The `stitle` of every `-subject` row is `N/A`, in NCBI BLAST+ 2.17.0 too (a FASTA subject has no
/// stored definition lines, row `db.xj.sub.ps.pd.6t`): there outfmt 0 shows the title.
pub(super) fn assert_rows_show_their_records(
    argv: &[&str],
    records: &[OwnRecord],
    reported: &[&str],
) {
    const FIELDS: &str = "6 sseqid stitle slen sstart send sseq";
    let (result, sinks, _) = search_refusing(argv, &[(FIELDS, false)]);
    assert_eq!(result, Ok(()), "{argv:?}");
    let table = String::from_utf8(sinks[0].clone()).expect("the rows are UTF-8");
    let fasta_subject = argv.contains(&"-subject");
    let mut shown = Vec::new();
    for row in table.lines() {
        let fields: Vec<&str> = row.split('\t').collect();
        let [sseqid, stitle, slen, sstart, send, sseq] = fields[..] else {
            panic!("{argv:?}: the fields of {row}");
        };
        let number = |field: &str| field.parse::<usize>().expect("a number");
        let record = records.iter().find(|record| {
            record.has_id(sseqid)
                && match fasta_subject {
                    true => stitle == "N/A",
                    false => record.has_title(stitle),
                }
                && record.letters.len() == number(slen)
                && record.row_letters(argv[1], number(sstart), number(send))
                    == Some(sseq.replace('-', ""))
        });
        let record = record.unwrap_or_else(|| panic!("{argv:?}: no record is that of {row}"));
        shown.push(record.ids.as_str());
    }
    for ids in reported {
        assert!(shown.contains(ids), "{argv:?}: no row of {ids}: {table}");
    }
}

/// The records of the database `kb12c/kcn`, and of the `-subject` file `x76/kcn.fa`.
pub(super) const KCN: &str = "tests/db_search/x76/kcn.fa";

/// The query file, padded past the first query batch of `pad` nucleotides, of the calls whose one
/// format fails alone at a row of the first batch: `idlist/lnq1.fna`, whose hit in `idlist/pn`
/// (BLASTX: `idlist/ln`) has a definition line without a Seq-id, whose `sallacc` LOSAT refuses (rows
/// `db.il.bn.pn.q1.rej.6`, `db.il.tbx.pn.q1.rej.6` and `db.il.bx.ln.q1.rej.6`), then a record whose
/// hyphen and invalid residue the reader posts where the call goes on to the second batch.
fn failing_first_batch(pad: usize) -> TempFasta {
    let mut first = fixture_letters("tests/db_search/idlist/lnq1.fna");
    let mut second = first[..60].to_vec();
    second.extend_from_slice(b"-1");
    second.extend_from_slice(&first[60..120]);
    first.extend(std::iter::repeat_n(b'N', pad));
    TempFasta::new(
        "failing_first_batch.fna",
        &[
            ("q1", &first),
            ("second a hyphen and an invalid residue", &second),
        ],
    )
}

/// The call of `program` of `failing_first_batch`'s format, which takes the hits where `hits`, ends
/// as the format's run alone, with its refusal, bytes and posts: no later batch is read or searched
/// (line RG item X7-2h PR 1, F7h; with the hits, LOSAT Web's path, each batch is reported after its
/// search, not streamed: docs check FC2H-7 note 1).
pub(super) fn assert_failing_first_batch_ends_the_run(program: &str, pad: usize, hits: bool) {
    let file = failing_first_batch(pad);
    let query = file.0.display().to_string();
    let database = match program {
        "blastx" => "tests/db_search/idlist/ln",
        _ => "tests/db_search/idlist/pn",
    };
    let argv = [
        "losat", program, "-query", &query, "-db", database, "-evalue", "1e-5",
    ];
    let outfmt = "6 qseqid sallacc";
    let error = search_refusing(&argv, &[(outfmt, false)])
        .0
        .expect_err("the format's run alone refuses");
    assert!(
        error.contains("has a definition line without a Seq-id"),
        "{error}"
    );
    assert_failed_alone_as_alone_with(&argv, outfmt, &[], hits);
}

/// A database sequence whose Seq-id is an earlier batch's query's under `-parse_deflines`: lcl|kco1,
/// padded past `program`'s query batch of `pad` nucleotides, fills the first batch alone and has no
/// hit (its letters are lcl|qa's reversed), and lcl|qa of the second batch hits the database sequence
/// lcl|kco1, which every format writes, alone and in one call.
pub(super) fn assert_earlier_batchs_query_id_shows_itself(program: &str, pad: usize) {
    let fasta = with_padded_first_record("tests/db_search/x76/qnn_batch_rev.fna", b'N', pad);
    let query = fasta.0.display().to_string();
    let argv = [
        "losat",
        program,
        "-query",
        &query,
        "-db",
        "tests/db_search/kb12c/kcn",
        "-parse_deflines",
        "-evalue",
        "1e-10",
    ];
    for formats in [["5", "6"], ["0", "5"]] {
        assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
    }
    assert_rows_show_their_records(&argv, &fasta_own_records(&[KCN]), &["lcl|kco1"]);
    let xml = search_refusing(&argv, &[("5", false)]).1.remove(0);
    let xml = String::from_utf8_lossy(&xml);
    for line in [
        "<Hit_def>kc12c own_lcl subject</Hit_def>",
        "<Hit_len>360</Hit_len>",
    ] {
        assert!(xml.contains(line), "outfmt 5: {line}");
    }
}

/// A database sequence whose Seq-id is a query's generated id, `x7r/nq2`'s `lcl|Query_2`, which the
/// first query hits, whether the second query is of its batch or (the first record padded past
/// `program`'s query batch of `pad` nucleotides) of a later one: the same fields, the sequence's own,
/// and each format as its command line alone. `-evalue 0.01` keeps the padded query's HSPs those of
/// the fixture (the pad raises their E-values).
pub(super) fn assert_generated_query_id_shows_itself(program: &str, pad: usize) {
    let fixture = "tests/db_search/x7r/n2.fa";
    let database = "tests/db_search/x7r/nq2";
    let padded = with_padded_first_record(fixture, b'N', pad);
    let padded = padded.0.display().to_string();
    let own = database_own_records(database);
    let mut fields = Vec::new();
    for query in [fixture, &padded] {
        let argv = [
            "losat", program, "-query", query, "-db", database, "-evalue", "0.01",
        ];
        assert_rows_show_their_records(&argv, &own, &["lcl|Query_2"]);
        for formats in [["6", "5"], ["5", "6"]] {
            assert_formats_as_alone(&argv, &formats.map(|outfmt| (outfmt, false)));
        }
        let shown = [("6 qseqid sseqid slen sseq", false)];
        let (result, mut sinks, _) = search_refusing(&argv, &shown);
        assert_eq!(result, Ok(()), "{query}");
        fields.push(sinks.remove(0));
    }
    assert!(!fields[0].is_empty() && fields[0] == fields[1]);
}

/// The description lines of outfmt 0 of the search `argv` hold `line`.
pub(super) fn assert_pairwise_title(argv: &[&str], line: &str) {
    let (result, sinks, _) = search_refusing(argv, &[("0", false)]);
    assert_eq!(result, Ok(()), "{argv:?}");
    let report = String::from_utf8_lossy(&sinks[0]);
    assert!(report.contains(line), "{argv:?}: {line:?}: {report}");
}

/// The search of `program` of the query `pdb|1AB1|A` against `pdbn`, whose first record has that
/// Seq-id, and `pdbndualx`, whose second record has it as one of two (NCBI BLAST+ 2.17.0 writes
/// `pdbn`'s record for it, and fails to load it alone): every hit is written with its own title and
/// letters. Each record differs from the query in one codon (`record_letters` of `make_pdbchain.py`).
pub(super) fn assert_two_hits_with_the_querys_pdb_id_are_their_own_records(program: &str) {
    let query = fixture_letters("tests/db_search/pdbchain/q_pdb1ab1.fna");
    let changed = |codon: usize| {
        let mut letters = query.clone();
        letters[3 * codon..3 * codon + 3].copy_from_slice(b"TGG");
        letters
    };
    let (first, second) = (changed(10), changed(20));
    let own = [
        OwnRecord::new("pdb|1AB1|A", &first),
        OwnRecord::new("pdb|1AB2|A", &second),
        OwnRecord::new("gb|AB600001.1| first", &first),
        OwnRecord::new("pdb|1AB1|A|pdb|1AB1|B dual", &second),
    ];
    let argv = [
        "losat",
        program,
        "-db",
        "tests/db_search/pdbchain/pdbn tests/db_search/pdbchain/pdbndualx",
        "-query",
        "tests/db_search/pdbchain/q_pdb1ab1.fna",
        "-parse_deflines",
        "-query_loc",
        "1-600",
        "-evalue",
        "1e-10",
    ];
    assert_formats_as_alone(&argv, &["0", "6", "5"].map(|outfmt| (outfmt, false)));
    let reported = [
        "pdb|1AB1|A",
        "pdb|1AB2|A",
        "gb|AB600001.1|",
        "pdb|1AB1|A|pdb|1AB1|B",
    ];
    assert_rows_show_their_records(&argv, &own, &reported);
}

/// The search of `program` of q0 (`t5/hd_q0.fna`), which hits `gb|DUP00001.1|` of `nds`, a record
/// that `ndo_same` before it holds with a UTF8String title: no format, beside another, has a line of
/// its own, and the rows are `nds`'s record's.
pub(super) fn assert_no_format_reads_another_copy(program: &str) {
    let database = db_search_volumes(&["t5/ndo_same", "t5/nds"]);
    let argv = [
        "losat",
        program,
        "-query",
        "tests/db_search/t5/hd_q0.fna",
        "-db",
        &database,
        "-evalue",
        "1e-5",
        "-max_target_seqs",
        "1",
    ];
    for formats in [["6", "0"], ["0", "6"], ["0", "7"], ["5", "6"]] {
        let (refused, receivers) = assert_receivers_as_alone(&argv, &formats);
        assert_eq!(refused, [None, None], "{formats:?}");
        assert!(
            receivers.iter().all(Vec::is_empty),
            "{formats:?}: {receivers:?}"
        );
    }
    let letters = fixture_letters("tests/db_search/t5/hd_q0.fna");
    let own = OwnRecord::new("gb|DUP00001.1| subject record", &letters);
    assert_rows_show_their_records(&argv, &[own], &["gb|DUP00001.1|"]);
}

/// The outfmt 0 to 4 reports of the search `argv` of the query file `query` are those of the same
/// search whose query has the id `other` in place of `id`, a subject's: that id apart, byte for
/// byte. Gives the outfmt 0 report.
pub(super) fn assert_pairwise_reports_as_of_another_id(
    argv: &[&str],
    query: &str,
    (id, other): (&str, &str),
) -> String {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(query);
    let records = std::fs::read_to_string(path).expect(query);
    assert_eq!(id.len(), other.len());
    let reports = [id, other].map(|shown| {
        let file = TempFasta(temp_path("another_id.fna"));
        std::fs::write(&file.0, records.replace(id, shown)).expect("write the query");
        let mut argv = argv.to_vec();
        argv.extend(["-parse_deflines", "-query", file.0.to_str().unwrap()]);
        let formats = ["0", "1", "2", "3", "4"].map(|outfmt| (outfmt, false));
        let (result, sinks, _) = search_refusing(&argv, &formats);
        assert_eq!(result, Ok(()), "{argv:?}");
        (sinks.into_iter())
            .map(|sink| {
                String::from_utf8(sink)
                    .expect("UTF-8 report")
                    .replace(other, id)
            })
            .collect::<Vec<_>>()
    });
    for (outfmt, (report, expected)) in reports[0].iter().zip(&reports[1]).enumerate() {
        assert_eq!(report, expected, "{argv:?}: outfmt {outfmt}");
    }
    reports[0][0].clone()
}

/// The reports `formats` of `program`, BLASTX or TBLASTX, of `ids/ndup_q.fna` against three databases,
/// listed in this order: `ndup.fna`, `ndupe.fna` (the same letters, another id and no title) and
/// `ndup.fna` again (BLASTX: `pdup.faa` and `pdupe.faa`), each with its taxid of
/// `taxids`. The last one's hit is written first, that of the second between the two copies. The
/// reports are those of the same search in which the last copy has the id `gb|EEN00015.1|` (`gb|EEE00015.1|`), that id
/// apart, byte for byte.
pub(super) fn reports_of_copies_around_another_hit(
    program: &str,
    taxids: [Option<&str>; 3],
    formats: &[&str],
) -> Vec<String> {
    let folder = temp_path(&format!("copies_around_{program}"));
    std::fs::create_dir_all(&folder).expect("database folder");
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/ids");
    let (files, kind, id, other) = match program {
        "blastx" => (["pdup.faa", "pdupe.faa"], "prot", "EEE00005", "EEE00015"),
        _ => (["ndup.fna", "ndupe.fna"], "nucl", "EEN00005", "EEN00015"),
    };
    let reports = [id, other].map(|last| {
        let databases: Vec<String> = [files[0], files[1], files[0]]
            .iter()
            .zip(taxids)
            .enumerate()
            .map(|(index, (file, taxid))| {
                let mut records = std::fs::read_to_string(directory.join(file)).expect(file);
                if index == 2 {
                    records = records.replace(id, last);
                }
                let path = |name: &str| folder.join(name).display().to_string();
                let (fasta, database) = (path("records.fna"), path(&format!("{last}_{index}")));
                std::fs::write(&fasta, records).expect("write the records");
                let title = index.to_string();
                let mut argv = vec!["-in", &fasta, "-dbtype", kind, "-parse_seqids"];
                argv.extend(["-title", &title, "-out", &database]);
                argv.extend(taxid.iter().flat_map(|&taxid| ["-taxid", taxid]));
                let (mut out, mut err) = (Vec::new(), Vec::new());
                crate::api::run_makeblastdb(&argv, &mut std::io::empty(), &mut out, &mut err)
                    .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
                database
            })
            .collect();
        let databases = databases.join(" ");
        let argv = [
            "losat",
            program,
            "-query",
            "tests/db_search/ids/ndup_q.fna",
            "-db",
            &databases,
            "-evalue",
            "1e-10",
            "-max_hsps",
            "1",
        ];
        let formats: Vec<(&str, bool)> = formats.iter().map(|&outfmt| (outfmt, false)).collect();
        let (result, sinks, _) = search_refusing(&argv, &formats);
        assert_eq!(result, Ok(()), "{argv:?}");
        (sinks.into_iter())
            .map(|sink| {
                String::from_utf8(sink)
                    .expect("UTF-8 report")
                    .replace(other, id)
            })
            .collect::<Vec<_>>()
    });
    let _ = std::fs::remove_dir_all(&folder);
    let [reports, expected] = reports;
    for ((outfmt, report), expected) in formats.iter().zip(&reports).zip(&expected) {
        assert_eq!(report, expected, "{taxids:?}: outfmt {outfmt}");
    }
    reports
}
