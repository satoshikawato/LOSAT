//! `run_local_database` of RPSTBLASTN's arguments (`RpstblastnArgs::into_blastx_args`): the report
//! bytes of the frozen command lines (rows of `tests/db_search_manifest/rpstblastn.tsv`, NCBI's
//! bytes in LOSAT's words), each format alone and several in one call.

use std::io::{self, Write};
use std::path::Path;
use std::sync::{Arc, Mutex};

use super::run_local_database;
use crate::api::local_blast::{FormatObserver, HspIndex, OutputSink, ReportOutputs};
use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::cli::{try_parse_from, Cli, Commands};
use crate::report::blast_xml2::SideFileSink;
use crate::report::pairwise::PairwiseHit;
use crate::report::run_files::FileReceiver;
use crate::utils::test_dir::TempDir;

fn engine() -> &'static Path {
    Path::new(env!("CARGO_MANIFEST_DIR"))
}

/// The files of the databases `rps_mini` and `rps_mini3v` (three volumes) inflated into a
/// directory of the test, but those whose names end with `left_out`.
fn databases(left_out: Option<&str>) -> TempDir {
    let dir = TempDir::unique("local-rps");
    for entry in std::fs::read_dir(engine().join("tests/db_search/rps")).unwrap() {
        let entry = entry.unwrap();
        let file = entry.file_name().into_string().unwrap();
        let Some(name) = file.strip_suffix(".gz") else {
            continue;
        };
        if !(name.starts_with("rps_mini.") || name.starts_with("rps_mini3v."))
            || left_out.is_some_and(|extension| name.ends_with(extension))
        {
            continue;
        }
        let packed = std::fs::read(entry.path()).unwrap();
        let mut inflated = std::fs::File::create(dir.join(name)).unwrap();
        io::copy(
            &mut flate2::read::GzDecoder::new(packed.as_slice()),
            &mut inflated,
        )
        .unwrap();
    }
    dir
}

/// A row of the manifest: a command line of `losat rpstblastn`.
struct Row {
    id: String,
    db: String,
    query: String,
    extra: Vec<String>,
    outfmt: String,
}

impl Row {
    fn of(id: &str, db: &str, query: &str, extra: &str, outfmt: &str) -> Self {
        Self {
            id: id.to_string(),
            db: db.to_string(),
            query: query.to_string(),
            extra: extra.split_whitespace().map(str::to_string).collect(),
            outfmt: outfmt.to_string(),
        }
    }

    /// The frozen file of the row whose name ends with `end`.
    fn frozen(&self, end: &str) -> Vec<u8> {
        let name = format!("tests/fixtures/db_search/{}.out{end}", self.id);
        let bytes = std::fs::read(engine().join(&name)).unwrap_or_else(|e| panic!("{name}: {e}"));
        crate::wording::losat_output_bytes(&bytes).into_owned()
    }
}

/// The rows `ids` of the manifest, in the order of the manifest.
fn rows(ids: &[&str]) -> Vec<Row> {
    let manifest = engine().join("tests/db_search_manifest/rpstblastn.tsv");
    let text = std::fs::read_to_string(manifest).unwrap();
    let rows: Vec<Row> = text
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(|cells| ids.contains(&cells[0]))
        .map(|cells| {
            let db = cells[3].strip_prefix("rps-gz:").unwrap();
            Row::of(cells[0], db, cells[4], cells[5], cells[6])
        })
        .collect();
    assert_eq!(rows.len(), ids.len());
    rows
}

/// The side files of outfmt 13 and 14 of a call, by name.
#[derive(Default)]
struct SideFiles(Mutex<Vec<(String, Vec<u8>)>>);

impl FileReceiver for SideFiles {
    fn receive(&self, name: &[u8], bytes: &[u8]) -> io::Result<()> {
        let name = String::from_utf8(name.to_vec()).unwrap();
        self.0.lock().unwrap().push((name, bytes.to_vec()));
        Ok(())
    }
}

/// What a call takes besides its formats' bytes.
type Extras<'a> = (
    &'a mut (dyn FnMut(Arc<Vec<PairwiseHit>>) + Send),
    &'a mut (dyn FormatObserver + Send),
);

/// The call of the command line of `row` on the databases of `dir` at `threads` threads, with the
/// formats and the sinks of `formats` in place of its own.
fn call<'a>(
    dir: &Path,
    row: &Row,
    threads: &str,
    formats: Vec<(&'a [u8], OutputSink<'a>)>,
    extras: Option<Extras<'a>>,
) -> Result<(), String> {
    let query = engine().join(&row.query);
    let mut argv = vec!["losat", "rpstblastn", "-db", &row.db, "-query"];
    argv.push(query.to_str().unwrap());
    argv.extend(row.extra.iter().map(String::as_str));
    argv.extend(["-num_threads", threads]);
    let cli: Cli = try_parse_from(argv).unwrap();
    let Commands::Rpstblastn(args) = cli.command else {
        unreachable!("rpstblastn's arguments")
    };
    let args = args.into_blastx_args().unwrap();
    let config = ReaderConfig::query("RPSTBLASTN", false, true)
        .with_parse_deflines(args.parse_deflines)
        .with_defline(true);
    let file = std::fs::File::open(&query).unwrap();
    let mut source = FastaInputSource::from_file(file, config);
    let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
    // The database's name as the frozen command lines give it: found on the search path.
    let settings = ApplicationSettings {
        blastdb: Some(dir.to_str().unwrap().as_bytes().to_vec()),
        ..ApplicationSettings::default()
    };
    // It has no bytes to leak, and lives as long as the caller's sinks.
    let diagnostics = Box::leak(Box::new(io::sink()));
    let mut outputs = ReportOutputs::alone(formats, diagnostics, None);
    if let Some((hits, observer)) = extras {
        outputs.hits = Some(hits);
        outputs.observer = Some(observer);
    }
    run_local_database(
        args,
        &records,
        &crate::api::QueryEnd::Input,
        settings,
        &mut Default::default(),
        &mut outputs,
    )
    .map_err(|error| format!("{error:#}"))
}

/// The bytes of the formats `outfmts` of one call.
fn written(dir: &Path, row: &Row, threads: &str, outfmts: &[&str]) -> Vec<Vec<u8>> {
    let mut sinks = vec![Vec::new(); outfmts.len()];
    let formats = outfmts
        .iter()
        .zip(&mut sinks)
        .map(|(outfmt, sink)| (outfmt.as_bytes(), OutputSink::Writer(sink)))
        .collect();
    call(dir, row, threads, formats, None).unwrap();
    sinks
}

/// Asserts equal bytes; a difference shows its first place, not the whole reports.
fn assert_bytes(written: &[u8], expected: &[u8], context: &str) {
    if written == expected {
        return;
    }
    let same = written.iter().zip(expected).take_while(|(a, b)| a == b);
    let at = same.count();
    let piece = |bytes: &[u8]| {
        let from = at.saturating_sub(60);
        String::from_utf8_lossy(&bytes[from..bytes.len().min(at + 60)]).into_owned()
    };
    panic!(
        "{context}: differs at byte {at} of {} and {}\nwritten:  {:?}\nexpected: {:?}",
        written.len(),
        expected.len(),
        piece(written),
        piece(expected)
    );
}

/// Every `-outfmt`, on one and on three volumes, with the composition-based statistics' default
/// and without them, with the Smith-Waterman traceback, and queries without a hit or without a
/// valid frame: the bytes that the command line's fixtures freeze, at 1 and at 4 threads.
#[test]
fn a_call_of_one_format_writes_the_frozen_reports() {
    let rows = rows(&[
        "db.rpstbn.c1.nq.0",
        "db.rpstbn.qa.f1",
        "db.rpstbn.qa.f2",
        "db.rpstbn.qa.f3",
        "db.rpstbn.qa.f4",
        "db.rpstbn.of5.lcm",
        "db.rpstbn.c1.nq.6",
        "db.rpstbn.nq.7",
        "db.rpstbn.of8.lcm",
        "db.rpstbn.of9.lcm",
        "db.rpstbn.c1.fmt10.10",
        "db.rpstbn.of11.lcm",
        "db.rpstbn.of12.lcm",
        "db.rpstbn.of13.lcm",
        "db.rpstbn.of14.d",
        "db.rpstbn.of15.lcm",
        "db.rpstbn.of16.lcm",
        "db.rpstbn.of18.d",
        "db.rpstbn.of20.d",
        "db.rpstbn.sw.3v.6",
        "db.rpstbn.inv3v.0",
        "db.rpstbn.inv3v.7",
        "db.rpstbn.3v.0",
        "db.rpstbn.3v.6",
        "db.rpstbn.c1.3v.7",
        "db.rpstbn.of5.v3m",
        "db.rpstbn.of11.v3m",
        "db.rpstbn.of15.v3m",
    ]);
    let dir = databases(None);
    for row in &rows {
        for threads in ["1", "4"] {
            let context = format!("{} at {threads} threads", row.id);
            let mut report = Vec::new();
            let side_files = Arc::new(SideFiles::default());
            let sink = match row.outfmt.as_str() {
                "13" | "14" => OutputSink::Files(
                    &mut report,
                    SideFileSink::new(format!("{}.out", row.id), side_files.clone()),
                ),
                _ => OutputSink::Writer(&mut report),
            };
            let formats = vec![(row.outfmt.as_bytes(), sink)];
            call(&dir, row, threads, formats, None).unwrap_or_else(|e| panic!("{context}: {e}"));
            assert_bytes(&report, &row.frozen(""), &context);
            let side_files = side_files.0.lock().unwrap();
            for (name, bytes) in side_files.iter() {
                let end = name.strip_prefix(&format!("{}.out", row.id)).unwrap();
                assert_bytes(bytes, &row.frozen(end), &format!("{context}: {name}"));
            }
            let listed = match row.outfmt.as_str() {
                "13" | "14" => 5,
                _ => 0,
            };
            assert_eq!(side_files.len(), listed, "{context}: side files");
        }
    }
}

/// Several formats in one call write what each writes alone, at 1 and at 4 threads and with
/// `-num_threads 0`, on one and on three volumes, the lists cut by `-max_target_seqs` too. The
/// Seq-align's identities of a masked query (outfmt 8) are in a call with the formats that count
/// them on the rows; 11 and 18, whose lists are not cut, are searched apart by the caller
/// (`api::run::call_groups`).
#[test]
fn several_formats_in_one_call_write_each_what_it_writes_alone() {
    let nq = "tests/fasta/rps/nq.fna";
    // Its two counts differ: 169 in `db.rpstbn.of8.lcm`, 190 in `db.rpstbn.of5.lcm`.
    let masked = "tests/fasta/rps/ps15n.fna";
    let dir = databases(None);
    let calls: [(Row, &[&str]); 4] = [
        (
            Row::of("one", "rps_mini", masked, "-evalue 1e-3 -lcase_masking", ""),
            &["6", "0", "8", "5", "7 qseqid sseqid sseq", "10", "15", "16"],
        ),
        (
            Row::of("three", "rps_mini3v", nq, "-max_target_seqs 2", ""),
            &["0", "7", "5", "6", "15", "18"],
        ),
        (
            Row::of("one", "rps_mini", nq, "-comp_based_stats 0", ""),
            &["11", "8", "12", "9"],
        ),
        (
            Row::of("three", "rps_mini3v", nq, "-max_target_seqs 1", ""),
            &["8", "11"],
        ),
    ];
    for (row, outfmts) in &calls {
        let alone: Vec<Vec<u8>> = outfmts
            .iter()
            .map(|outfmt| written(&dir, row, "1", &[outfmt]).remove(0))
            .collect();
        for threads in ["1", "4", "0"] {
            let together = written(&dir, row, threads, outfmts);
            for ((outfmt, bytes), alone) in outfmts.iter().zip(&together).zip(&alone) {
                let context = format!(
                    "{} {:?}: {outfmt} of {outfmts:?} at {threads}",
                    row.db, row.extra
                );
                assert_bytes(bytes, alone, &context);
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:374-386
/// A database without `.freq` fails at the first batch where the statistics need it, with the
/// error of the command line's fixture, and serves a search without them.
#[test]
fn a_database_without_its_freq_file_fails_as_the_command_line() {
    let dir = databases(Some(".freq"));
    let row = Row::of(
        "db.rpstbn.nofreq",
        "rps_mini",
        "tests/fasta/rps/nq.fna",
        "",
        "",
    );
    let mut report = Vec::new();
    let formats = vec![(b"5".as_slice(), OutputSink::Writer(&mut report))];
    let error = call(&dir, &row, "1", formats, None).unwrap_err();
    let frozen = "tests/fixtures/db_search/db.rpstbn.nofreq.0.err";
    let stderr = std::fs::read(engine().join(frozen)).unwrap();
    let stderr = crate::wording::losat_output_bytes(&stderr).into_owned();
    let stderr = String::from_utf8(stderr).unwrap();
    assert!(
        !error.is_empty() && stderr.contains(error.trim_end()),
        "{error:?} is not in {stderr:?}"
    );
    let row = rows(&["db.rpstbn.nq.6"]).remove(0);
    let alone = written(&dir, &row, "1", &[&row.outfmt]).remove(0);
    assert_bytes(&alone, &row.frozen(""), "-comp_based_stats 0");
}

/// A report whose bytes the observer of its call reads.
#[derive(Clone, Default)]
struct Shared(Arc<Mutex<Vec<u8>>>);

impl Write for Shared {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(data);
        Ok(data.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// The rows of a call's tables, each with its format and the index of its HSP.
struct TableRows {
    reports: Vec<Shared>,
    begun: usize,
    rows: Vec<(usize, HspIndex, String)>,
}

impl FormatObserver for TableRows {
    fn hsp_begin(&mut self, format: usize, _hsp: HspIndex) {
        self.begun = self.reports[format].0.lock().unwrap().len();
    }
    fn hsp_end(&mut self, format: usize, hsp: HspIndex) {
        let report = self.reports[format].0.lock().unwrap();
        let row = String::from_utf8(report[self.begun..].to_vec()).unwrap();
        self.rows.push((format, hsp, row));
    }
}

/// Over several volumes the tables leave out the lists past `-max_target_seqs`, and so does their
/// call's hit list, whose hits are the rows, also of the queries after one with such lists; the
/// archive and its call's hit list hold every list.
#[test]
fn a_tables_rows_name_their_hits_after_cut_lists() {
    let dir = databases(None);
    let row = Row::of(
        "three",
        "rps_mini3v",
        "tests/fasta/rps/nq.fna",
        "-max_target_seqs 1",
        "",
    );
    let outfmts = [
        "6 qseqid score length qframe",
        "7 qseqid score length qframe",
    ];
    let mut table = TableRows {
        reports: outfmts.iter().map(|_| Shared::default()).collect(),
        begun: 0,
        rows: Vec::new(),
    };
    let mut sinks = table.reports.clone();
    let formats = outfmts
        .iter()
        .zip(&mut sinks)
        .map(|(outfmt, sink)| (outfmt.as_bytes(), OutputSink::Writer(sink)))
        .collect();
    let collected = Arc::new(Mutex::new(Vec::new()));
    let kept = collected.clone();
    let mut on_hits = move |hits: Arc<Vec<PairwiseHit>>| {
        kept.lock().unwrap().extend_from_slice(&hits);
    };
    call(&dir, &row, "1", formats, Some((&mut on_hits, &mut table))).unwrap();
    let hits = std::mem::take(&mut *collected.lock().unwrap());
    assert_eq!(hits.len(), table.rows.len() / 2, "the hits of a table");
    let mut archive = Vec::new();
    let formats = vec![(b"11".as_slice(), OutputSink::Writer(&mut archive))];
    call(&dir, &row, "1", formats, Some((&mut on_hits, &mut table))).unwrap();
    let uncut = collected.lock().unwrap().len();
    assert!(uncut > hits.len(), "the archive's {uncut} hits");
    let mut queries: Vec<(u32, String)> = Vec::new();
    for (format, hsp, text) in &table.rows {
        let fields: Vec<&str> = text.trim_end().split('\t').collect();
        let hit = &hits[*hsp];
        let of_hit = (
            hit.hit.raw_score.to_string(),
            hit.hit.length.to_string(),
            hit.query_frame.unwrap().to_string(),
        );
        assert_eq!(
            (fields[1], fields[2], fields[3]),
            (&*of_hit.0, &*of_hit.1, &*of_hit.2),
            "outfmt {format}, HSP {hsp}"
        );
        // A query's rows name one query of the hit list.
        match queries.iter().find(|(_, id)| id == fields[0]) {
            Some((q_idx, _)) => assert_eq!(*q_idx, hit.hit.q_idx, "outfmt {format}, HSP {hsp}"),
            None => queries.push((hit.hit.q_idx, fields[0].to_string())),
        }
    }
    assert!(queries.len() > 1, "rows of several queries");
}
