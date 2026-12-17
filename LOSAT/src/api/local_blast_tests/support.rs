//! The harness shared by the in-crate `run_local` tests of every program: one sink per requested
//! format, the collected hit records, and the byte range that the observer reports for
//! every HSP in every format. (The tests that compare with the `losat` binary are integration
//! tests and use `losat::api`: `tests/run_local_support/mod.rs`.)

use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{SystemTime, UNIX_EPOCH};

use crate::api::local_blast::{FormatObserver, FormatOutput, HspIndex, OutputSink, ReportOutputs};
use crate::blastinput::fasta_reader::{read_all, FastaInputSource, FastaRecord, ReaderConfig};
use crate::report::PairwiseHit;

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

/// A library `-db` call of the command line `argv` (blastn's, blastp's, blastx's, tblastn's,
/// tblastx's or psiblast's; its words under `tests/` are paths of the crate's) that writes the
/// formats `formats` (outfmt, whether it fails alone: `FormatRefusal::FailsAlone`, else
/// `FailsCall`), each to its own writer, through the program's `run_local_database`, once per search
/// of the library's call (`api::run::search_groups`), a failed search ending the call: the call's
/// result, each format's bytes and the error of each format that failed alone. The query records
/// are read as the library's call reads them (`api::input::read_search_inputs`).
pub(super) fn database_refusing(
    argv: &[&str],
    formats: &[(&str, bool)],
) -> (Result<(), String>, Vec<Vec<u8>>, Vec<Option<String>>) {
    use crate::api::local_blast::{
        run_local_database_blastn, run_local_database_blastp, run_local_database_blastx,
        run_local_database_tblastn, run_local_database_tblastx, FormatRefusal,
    };
    use crate::api::Program;
    use crate::blastinput::ncbi_environment::ApplicationSettings;
    use crate::cli::Commands;
    let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
    let argv: Vec<String> = argv
        .iter()
        .map(|word| match word.starts_with("tests/") {
            true => word
                .split(' ')
                .map(|path| manifest.join(path).display().to_string())
                .collect::<Vec<_>>()
                .join(" "),
            false => (*word).to_owned(),
        })
        .collect();
    let query = argv
        .iter()
        .position(|word| word == "-query")
        .map(|at| std::fs::read(&argv[at + 1]).expect("-query"))
        .unwrap_or_default();
    let command = crate::cli::try_parse_from(&argv).expect("argv").command;
    let program = match &command {
        Commands::Blastn(_) => Program::Blastn,
        Commands::Blastp(_) => Program::Blastp,
        Commands::Blastx(_) => Program::Blastx,
        Commands::Tblastn(_) => Program::Tblastn,
        Commands::Tblastx(_) => Program::Tblastx,
        Commands::Psiblast(_) => Program::Psiblast,
        _ => unreachable!("a search program"),
    };
    let records = crate::api::input::read_search_inputs(program, &command, None, true, &query, &[])
        .expect("records");
    let (query, end) = (records.query, records.query_end);
    // The call's searches as the library's call makes them (`api::run::search_groups`: one per
    // hit list size, psiblast's formats that cut the lists before each round's PSSM apart), each
    // with the `-outfmt` values of the others (`ReportOutputs::other_outfmts`), in their order.
    let numbers: Vec<i32> = formats
        .iter()
        .map(|&(outfmt, _)| {
            let number = outfmt.split(' ').next().expect("outfmt");
            number.parse().expect("outfmt number")
        })
        .collect();
    let groups = crate::api::run::search_groups(&command, &numbers);
    let mut sinks: Vec<Vec<u8>> = vec![Vec::new(); formats.len()];
    let mut refused: Vec<Option<String>> = vec![None; formats.len()];
    let mut result = Ok(());
    for group in &groups {
        let others: Vec<&str> = (0..formats.len())
            .filter(|format| !group.contains(format))
            .map(|format| formats[format].0)
            .collect();
        let mut group_sinks: Vec<Vec<u8>> = vec![Vec::new(); group.len()];
        let mut diagnostics: Vec<u8> = Vec::new();
        let mut outputs = ReportOutputs {
            other_outfmts: &others,
            html_posts: None,
            formats: group
                .iter()
                .zip(group_sinks.iter_mut())
                .map(|(&format, sink)| FormatOutput {
                    outfmt: formats[format].0.as_bytes(),
                    refusal: if formats[format].1 {
                        FormatRefusal::FailsAlone
                    } else {
                        FormatRefusal::FailsCall
                    },
                    sink: OutputSink::Writer(sink),
                })
                .collect(),
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: None,
            observer: None,
        };
        let settings = ApplicationSettings::default();
        let command = crate::cli::try_parse_from(&argv).expect("argv").command;
        let searched = match command {
            Commands::Blastn(args) => {
                run_local_database_blastn(args, &query, &end, settings, &mut outputs)
            }
            Commands::Blastp(args) => {
                run_local_database_blastp(args, &query, &end, settings, &mut outputs)
            }
            Commands::Psiblast(args) => run_local_database_blastp(
                args.into_blastp_args().expect("psiblast args"),
                &query,
                &end,
                settings,
                &mut outputs,
            ),
            Commands::Blastx(args) => {
                run_local_database_blastx(args, &query, &end, settings, &mut outputs)
            }
            Commands::Tblastn(args) => {
                run_local_database_tblastn(args, &query, &end, settings, &mut outputs)
            }
            Commands::Tblastx(args) => {
                run_local_database_tblastx(args, &query, &end, settings, &mut outputs)
            }
            _ => unreachable!("a search program"),
        };
        for (&format, output) in group.iter().zip(outputs.formats.iter_mut()) {
            refused[format] = output.refusal.take_refused().map(|error| error.to_string());
        }
        drop(outputs);
        for (&format, sink) in group.iter().zip(group_sinks) {
            sinks[format] = sink;
        }
        if let Err(error) = searched {
            result = Err(error.to_string());
            break;
        }
    }
    (result, sinks, refused)
}

/// Each format of `outfmts` of the `-db` command line `argv` ([`database_refusing`]) is judged in
/// one library call as its command line alone (line RG item X7-2h, lead answers L1, L14 and Q1),
/// in the order given: the call where every format fails alone (`FailsAlone`, the Web's) holds the
/// errors of the formats that refuse alone and writes the others' alone bytes; the call where every
/// format fails the call (`FailsCall`, the library's) fails with the first refusing format's alone
/// error, else writes each format's alone bytes.
pub(super) fn assert_database_formats_as_alone(argv: &[&str], outfmts: &[&str]) {
    let alone: Vec<Result<Vec<u8>, String>> = outfmts
        .iter()
        .map(|&outfmt| {
            let (result, mut sinks, _) = database_refusing(argv, &[(outfmt, false)]);
            result.map(|()| sinks.remove(0))
        })
        .collect();
    let alone_errors: Vec<Option<String>> = alone
        .iter()
        .map(|alone| alone.as_ref().err().cloned())
        .collect();
    for fails_alone in [true, false] {
        let formats: Vec<(&str, bool)> = outfmts
            .iter()
            .map(|&outfmt| (outfmt, fails_alone))
            .collect();
        let (result, sinks, refused) = database_refusing(argv, &formats);
        let label = format!("{argv:?} {outfmts:?} fails alone {fails_alone}");
        if fails_alone {
            assert_eq!(result, Ok(()), "{label}: the call");
            assert_eq!(
                refused, alone_errors,
                "{label}: the formats that failed alone"
            );
        } else {
            assert_eq!(
                result.clone().err(),
                alone_errors.iter().flatten().next().cloned(),
                "{label}: the call fails with the first refusing format's alone error"
            );
            if result.is_err() {
                continue;
            }
        }
        for ((outfmt, sink), alone) in outfmts.iter().zip(&sinks).zip(&alone) {
            if let Ok(bytes) = alone {
                assert!(sink == bytes, "{label}: outfmt {outfmt} as alone");
            }
        }
    }
}

/// Formats of `outfmts` of the `-db` command line `argv` ([`database_refusing`]) that each refuse
/// alone, in one library call where every format fails alone (`FailsAlone`, line RG item X7-2h
/// kept case 3): no answer of the call has subjects, so it writes no report; the call succeeds,
/// and each format holds its alone error and the bytes of its run alone, which writes nothing after
/// its refusal.
pub(super) fn assert_database_formats_all_refuse_as_alone(argv: &[&str], outfmts: &[&str]) {
    let alone: Vec<(Result<(), String>, Vec<u8>)> = outfmts
        .iter()
        .map(|&outfmt| {
            let (result, mut sinks, _) = database_refusing(argv, &[(outfmt, false)]);
            (result, sinks.remove(0))
        })
        .collect();
    assert!(
        alone.iter().all(|(result, _)| result.is_err()),
        "{outfmts:?}: every format refuses alone"
    );
    let formats: Vec<(&str, bool)> = outfmts.iter().map(|&outfmt| (outfmt, true)).collect();
    let (result, sinks, refused) = database_refusing(argv, &formats);
    assert_eq!(result, Ok(()), "{outfmts:?}: the call");
    for (((outfmt, sink), refused), (alone_result, alone_bytes)) in
        outfmts.iter().zip(&sinks).zip(&refused).zip(&alone)
    {
        assert_eq!(
            refused.as_ref(),
            alone_result.as_ref().err(),
            "{outfmts:?}: outfmt {outfmt}'s refusal"
        );
        assert!(
            sink == alone_bytes,
            "{outfmts:?}: outfmt {outfmt}: the bytes of its run alone"
        );
    }
}
